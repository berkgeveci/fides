//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/vtk/VTKDataSetWriter.h>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellTypes.h>
#include <vtkDataArray.h>
#include <vtkImageData.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkRectilinearGrid.h>
#include <vtkStructuredGrid.h>
#include <vtkUnsignedCharArray.h>
#include <vtkUnstructuredGrid.h>

#include <cstring>
#include <stdexcept>

namespace fides
{
namespace io
{

namespace
{

/// Convert VTK cell type to fides CellShape.
CellShape ConvertVTKCellType(int vtkType)
{
  switch (vtkType)
  {
    case 1: // VTK_VERTEX
      return CellShape::Vertex;
    case 3: // VTK_LINE
      return CellShape::Line;
    case 5: // VTK_TRIANGLE
      return CellShape::Triangle;
    case 9: // VTK_QUAD
      return CellShape::Quad;
    case 10: // VTK_TETRA
      return CellShape::Tetra;
    case 12: // VTK_HEXAHEDRON
      return CellShape::Hexahedron;
    case 13: // VTK_WEDGE
      return CellShape::Wedge;
    case 14: // VTK_PYRAMID
      return CellShape::Pyramid;
    default:
      throw std::runtime_error("ConvertVTKCellType: unsupported VTK cell type " +
                               std::to_string(vtkType));
  }
}

/// Wrap a VTK data array into a RawArray (copies data).
RawArray WrapVTKArray(vtkDataArray* arr)
{
  if (!arr)
  {
    return RawArray();
  }

  int numComp = arr->GetNumberOfComponents();
  vtkIdType numTuples = arr->GetNumberOfTuples();

  DataType dtype;
  size_t elemSize;
  int vtkElemType = arr->GetDataType();

  switch (vtkElemType)
  {
    case VTK_FLOAT:
      dtype = DataType::Float32;
      elemSize = sizeof(float);
      break;
    case VTK_DOUBLE:
      dtype = DataType::Float64;
      elemSize = sizeof(double);
      break;
    case VTK_INT:
      dtype = DataType::Int32;
      elemSize = sizeof(int32_t);
      break;
    case VTK_LONG_LONG:
      dtype = DataType::Int64;
      elemSize = sizeof(int64_t);
      break;
    case VTK_SHORT:
      dtype = DataType::Int16;
      elemSize = sizeof(int16_t);
      break;
    case VTK_SIGNED_CHAR:
    case VTK_CHAR:
      dtype = DataType::Int8;
      elemSize = sizeof(int8_t);
      break;
    case VTK_UNSIGNED_CHAR:
      dtype = DataType::UInt8;
      elemSize = sizeof(uint8_t);
      break;
    case VTK_UNSIGNED_SHORT:
      dtype = DataType::UInt16;
      elemSize = sizeof(uint16_t);
      break;
    case VTK_UNSIGNED_INT:
      dtype = DataType::UInt32;
      elemSize = sizeof(uint32_t);
      break;
    case VTK_UNSIGNED_LONG_LONG:
      dtype = DataType::UInt64;
      elemSize = sizeof(uint64_t);
      break;
    default:
      throw std::runtime_error("WrapVTKArray: unsupported VTK data type " +
                               std::to_string(vtkElemType));
  }

  size_t totalElems = static_cast<size_t>(numTuples) * static_cast<size_t>(numComp);
  auto raw = AllocateRawArray<char>(1, 1); // placeholder, will override
  // Allocate the correct type
  std::shared_ptr<void> buf(new char[totalElems * elemSize],
                            [](void* p) { delete[] static_cast<char*>(p); });
  std::memcpy(buf.get(), arr->GetVoidPointer(0), totalElems * elemSize);

  return RawArray(std::move(buf), static_cast<size_t>(numTuples), numComp, dtype);
}

/// Extract coordinates from a VTK points array as an explicit RawArray (Nx3 interleaved).
RawArray ExtractPoints(vtkPoints* points)
{
  if (!points || points->GetNumberOfPoints() == 0)
  {
    return RawArray();
  }

  vtkDataArray* data = points->GetData();
  vtkIdType nPts = points->GetNumberOfPoints();

  // Points are always 3-component
  if (data->GetDataType() == VTK_FLOAT)
  {
    auto raw = AllocateRawArray<float>(static_cast<size_t>(nPts), 3);
    std::memcpy(
      raw.Data.get(), data->GetVoidPointer(0), static_cast<size_t>(nPts) * 3 * sizeof(float));
    return raw;
  }
  else
  {
    // Convert to double
    auto raw = AllocateRawArray<double>(static_cast<size_t>(nPts), 3);
    double* dst = raw.GetWritePointer<double>();
    for (vtkIdType i = 0; i < nPts; i++)
    {
      double pt[3];
      points->GetPoint(i, pt);
      dst[i * 3 + 0] = pt[0];
      dst[i * 3 + 1] = pt[1];
      dst[i * 3 + 2] = pt[2];
    }
    return raw;
  }
}

/// Extract fields from VTK point/cell data.
void ExtractFields(vtkDataSet* ds,
                   std::vector<FieldInfo>& fields,
                   const std::set<std::string>& fieldsToWrite,
                   bool filterFields)
{
  // Point data
  vtkPointData* pd = ds->GetPointData();
  if (pd)
  {
    for (int i = 0; i < pd->GetNumberOfArrays(); i++)
    {
      vtkDataArray* arr = pd->GetArray(i);
      if (!arr || !arr->GetName())
      {
        continue;
      }
      std::string name = arr->GetName();
      if (filterFields && fieldsToWrite.find(name) == fieldsToWrite.end())
      {
        continue;
      }
      FieldInfo fi;
      fi.Name = name;
      fi.Association = FieldAssociation::Points;
      fi.Data = WrapVTKArray(arr);
      fields.push_back(std::move(fi));
    }
  }

  // Cell data
  vtkCellData* cd = ds->GetCellData();
  if (cd)
  {
    for (int i = 0; i < cd->GetNumberOfArrays(); i++)
    {
      vtkDataArray* arr = cd->GetArray(i);
      if (!arr || !arr->GetName())
      {
        continue;
      }
      std::string name = arr->GetName();
      if (filterFields && fieldsToWrite.find(name) == fieldsToWrite.end())
      {
        continue;
      }
      FieldInfo fi;
      fi.Name = name;
      fi.Association = FieldAssociation::Cells;
      fi.Data = WrapVTKArray(arr);
      fields.push_back(std::move(fi));
    }
  }
}

/// Extract PartitionInfo from VTK data.
std::vector<PartitionInfo> ExtractPartitionInfoFromVTK(vtkPartitionedDataSet* dataSets,
                                                       const std::set<std::string>& fieldsToWrite,
                                                       bool filterFields)
{
  std::vector<PartitionInfo> result;
  if (!dataSets)
  {
    return result;
  }

  unsigned int nParts = dataSets->GetNumberOfPartitions();
  for (unsigned int i = 0; i < nParts; i++)
  {
    vtkDataSet* ds = dataSets->GetPartition(i);
    if (!ds || ds->GetNumberOfPoints() == 0)
    {
      continue;
    }

    PartitionInfo pi;

    if (auto* imageData = vtkImageData::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Uniform;
      pi.Cells = PartitionInfo::CellType::Structured;

      int dims[3];
      imageData->GetDimensions(dims);
      double origin[3];
      imageData->GetOrigin(origin);
      double spacing[3];
      imageData->GetSpacing(spacing);

      for (int j = 0; j < 3; j++)
      {
        pi.Dims[j] = static_cast<size_t>(dims[j]);
        pi.Origin[j] = origin[j];
        pi.Spacing[j] = spacing[j];
      }
    }
    else if (auto* rectGrid = vtkRectilinearGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Rectilinear;
      pi.Cells = PartitionInfo::CellType::Structured;

      pi.XCoords = WrapVTKArray(rectGrid->GetXCoordinates());
      pi.YCoords = WrapVTKArray(rectGrid->GetYCoordinates());
      pi.ZCoords = WrapVTKArray(rectGrid->GetZCoordinates());
    }
    else if (auto* structGrid = vtkStructuredGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Explicit;
      pi.Cells = PartitionInfo::CellType::Structured;

      int dims[3];
      structGrid->GetDimensions(dims);
      for (int j = 0; j < 3; j++)
      {
        pi.Dims[j] = static_cast<size_t>(dims[j]);
      }

      pi.ExplicitCoords = ExtractPoints(structGrid->GetPoints());
    }
    else if (auto* ugrid = vtkUnstructuredGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Explicit;
      pi.ExplicitCoords = ExtractPoints(ugrid->GetPoints());

      // Determine cell type: single-type or explicit
      vtkIdType nCells = ugrid->GetNumberOfCells();
      if (nCells == 0)
      {
        pi.Cells = PartitionInfo::CellType::SingleType;
      }
      else
      {
        // Check if all cells are the same type
        bool singleType = true;
        int firstType = ugrid->GetCellType(0);
        for (vtkIdType c = 1; c < nCells; c++)
        {
          if (ugrid->GetCellType(c) != firstType)
          {
            singleType = false;
            break;
          }
        }

        if (singleType)
        {
          pi.Cells = PartitionInfo::CellType::SingleType;
          pi.SingleCellShape = ConvertVTKCellType(firstType);
          pi.VertsPerCell = ugrid->GetCell(0)->GetNumberOfPoints();

          // Extract connectivity
          size_t totalConn = static_cast<size_t>(nCells) * static_cast<size_t>(pi.VertsPerCell);
          auto connRaw = AllocateRawArray<int64_t>(totalConn, 1);
          int64_t* connBuf = connRaw.GetWritePointer<int64_t>();

          vtkCellArray* cells = ugrid->GetCells();
          vtkIdType offset = 0;
          for (vtkIdType c = 0; c < nCells; c++)
          {
            vtkIdType npts;
            const vtkIdType* pts;
            cells->GetCellAtId(c, npts, pts);
            for (vtkIdType v = 0; v < npts; v++)
            {
              connBuf[offset++] = static_cast<int64_t>(pts[v]);
            }
          }
          pi.SingleTypeConnectivity = connRaw;
        }
        else
        {
          pi.Cells = PartitionInfo::CellType::Explicit;

          // Cell types
          auto typesRaw = AllocateRawArray<uint8_t>(static_cast<size_t>(nCells), 1);
          uint8_t* typesBuf = typesRaw.GetWritePointer<uint8_t>();

          // Num verts
          auto nVertsRaw = AllocateRawArray<int32_t>(static_cast<size_t>(nCells), 1);
          int32_t* nVertsBuf = nVertsRaw.GetWritePointer<int32_t>();

          // Count total connectivity
          size_t totalConn = 0;
          vtkCellArray* cells = ugrid->GetCells();
          for (vtkIdType c = 0; c < nCells; c++)
          {
            vtkIdType npts;
            const vtkIdType* pts;
            cells->GetCellAtId(c, npts, pts);
            totalConn += static_cast<size_t>(npts);

            int vtkCellType = ugrid->GetCellType(c);
            CellShape shape = ConvertVTKCellType(vtkCellType);
            typesBuf[c] = static_cast<uint8_t>(shape);
            nVertsBuf[c] = static_cast<int32_t>(npts);
          }

          // Connectivity
          auto connRaw = AllocateRawArray<int64_t>(totalConn, 1);
          int64_t* connBuf = connRaw.GetWritePointer<int64_t>();
          size_t connOffset = 0;
          for (vtkIdType c = 0; c < nCells; c++)
          {
            vtkIdType npts;
            const vtkIdType* pts;
            cells->GetCellAtId(c, npts, pts);
            for (vtkIdType v = 0; v < npts; v++)
            {
              connBuf[connOffset++] = static_cast<int64_t>(pts[v]);
            }
          }

          pi.ExplicitCellTypes = typesRaw;
          pi.ExplicitNumVerts = nVertsRaw;
          pi.ExplicitConnectivity = connRaw;
        }
      }
    }
    else
    {
      throw std::runtime_error("VTKDataSetWriter: unsupported VTK dataset type");
    }

    // Extract fields
    ExtractFields(ds, pi.Fields, fieldsToWrite, filterFields);
    result.push_back(std::move(pi));
  }

  return result;
}

} // end anon namespace

VTKDataSetWriter::VTKDataSetWriter(const std::string& outputFile, const std::string& outputMode)
  : Writer(new FidesWriter(outputFile, outputMode))
{
}

#if FIDES_USE_MPI
VTKDataSetWriter::VTKDataSetWriter(const std::string& outputFile,
                                   MPI_Comm comm,
                                   const std::string& outputMode)
  : Writer(new FidesWriter(outputFile, comm, outputMode))
{
}
#endif

VTKDataSetWriter::~VTKDataSetWriter() = default;

void VTKDataSetWriter::Write(vtkPartitionedDataSet* dataSets)
{
  auto partitions = this->ExtractFromVTK(dataSets);
  if (this->FilterFields)
  {
    this->Writer->SetWriteFields(this->FieldsToWrite);
  }
  this->Writer->BeginStep();
  this->Writer->Write(partitions);
  this->Writer->EndStep();
  this->Writer->Close();
}

void VTKDataSetWriter::BeginStep()
{
  this->Writer->BeginStep();
}

void VTKDataSetWriter::WriteStep(vtkPartitionedDataSet* dataSets)
{
  auto partitions = this->ExtractFromVTK(dataSets);
  if (this->FilterFields)
  {
    this->Writer->SetWriteFields(this->FieldsToWrite);
  }
  this->Writer->Write(partitions);
}

void VTKDataSetWriter::EndStep()
{
  this->Writer->EndStep();
}

void VTKDataSetWriter::Close()
{
  this->Writer->Close();
}

void VTKDataSetWriter::SetWriteFields(const std::vector<std::string>& fields)
{
  this->FieldsToWrite.clear();
  for (const auto& f : fields)
  {
    this->FieldsToWrite.insert(f);
  }
  this->FilterFields = !this->FieldsToWrite.empty();
}

std::vector<PartitionInfo> VTKDataSetWriter::ExtractFromVTK(vtkPartitionedDataSet* dataSets)
{
  return ExtractPartitionInfoFromVTK(dataSets, this->FieldsToWrite, this->FilterFields);
}

std::string VTKDataSetWriter::GenerateSchema(vtkPartitionedDataSet* dataSets)
{
  std::set<std::string> noFilter;
  auto partitions = ExtractPartitionInfoFromVTK(dataSets, noFilter, false);
  return FidesWriter::GenerateSchema(partitions);
}

} // namespace io
} // namespace fides
