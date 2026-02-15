//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/vtk/VTKBuilder.h>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkIntArray.h>
#include <vtkLongLongArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkRectilinearGrid.h>
#include <vtkShortArray.h>
#include <vtkSignedCharArray.h>
#include <vtkStructuredGrid.h>
#include <vtkUnsignedCharArray.h>
#include <vtkUnsignedIntArray.h>
#include <vtkUnsignedLongLongArray.h>
#include <vtkUnsignedShortArray.h>
#include <vtkUnstructuredGrid.h>

#include <cstring>
#include <stdexcept>

namespace fides
{

namespace
{

int ConvertCellShapeToVTK(CellShape shape)
{
  switch (shape)
  {
    case CellShape::Vertex:
      return VTK_VERTEX;
    case CellShape::Line:
      return VTK_LINE;
    case CellShape::Triangle:
      return VTK_TRIANGLE;
    case CellShape::Quad:
      return VTK_QUAD;
    case CellShape::Tetra:
      return VTK_TETRA;
    case CellShape::Hexahedron:
      return VTK_HEXAHEDRON;
    case CellShape::Wedge:
      return VTK_WEDGE;
    case CellShape::Pyramid:
      return VTK_PYRAMID;
    default:
      throw std::runtime_error("ConvertCellShapeToVTK: unsupported cell shape");
  }
}

} // end anon namespace

vtkSmartPointer<vtkDataArray> VTKBuilder::MakeVTKArray(const RawArray& raw)
{
  vtkSmartPointer<vtkDataArray> arr;
  size_t totalElements = raw.NumValues * static_cast<size_t>(raw.NumComponents);

  switch (raw.Type)
  {
    case DataType::Float32:
    {
      auto a = vtkSmartPointer<vtkFloatArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<float>(), totalElements * sizeof(float));
      arr = a;
      break;
    }
    case DataType::Float64:
    {
      auto a = vtkSmartPointer<vtkDoubleArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<double>(), totalElements * sizeof(double));
      arr = a;
      break;
    }
    case DataType::Int8:
    {
      auto a = vtkSmartPointer<vtkSignedCharArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<int8_t>(), totalElements * sizeof(int8_t));
      arr = a;
      break;
    }
    case DataType::Int16:
    {
      auto a = vtkSmartPointer<vtkShortArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<int16_t>(), totalElements * sizeof(int16_t));
      arr = a;
      break;
    }
    case DataType::Int32:
    {
      auto a = vtkSmartPointer<vtkIntArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<int32_t>(), totalElements * sizeof(int32_t));
      arr = a;
      break;
    }
    case DataType::Int64:
    {
      auto a = vtkSmartPointer<vtkLongLongArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<int64_t>(), totalElements * sizeof(int64_t));
      arr = a;
      break;
    }
    case DataType::UInt8:
    {
      auto a = vtkSmartPointer<vtkUnsignedCharArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<uint8_t>(), totalElements * sizeof(uint8_t));
      arr = a;
      break;
    }
    case DataType::UInt16:
    {
      auto a = vtkSmartPointer<vtkUnsignedShortArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<uint16_t>(), totalElements * sizeof(uint16_t));
      arr = a;
      break;
    }
    case DataType::UInt32:
    {
      auto a = vtkSmartPointer<vtkUnsignedIntArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<uint32_t>(), totalElements * sizeof(uint32_t));
      arr = a;
      break;
    }
    case DataType::UInt64:
    {
      auto a = vtkSmartPointer<vtkUnsignedLongLongArray>::New();
      a->SetNumberOfComponents(raw.NumComponents);
      a->SetNumberOfTuples(static_cast<vtkIdType>(raw.NumValues));
      std::memcpy(a->GetPointer(0), raw.GetPointer<uint64_t>(), totalElements * sizeof(uint64_t));
      arr = a;
      break;
    }
    default:
      throw std::runtime_error("VTKBuilder::MakeVTKArray: unknown DataType");
  }

  return arr;
}

// --- Pre-Finalize: just record data and operations ---

size_t VTKBuilder::CreateArray(const RawArray& raw)
{
  if (!raw.IsValid())
  {
    return InvalidToken;
  }

  size_t token = this->AllocToken();
  this->StoredArrays[token] = raw;
  return token;
}

size_t VTKBuilder::CreateUniformCoordinates(const int dims[3],
                                            const double origin[3],
                                            const double spacing[3])
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Uniform;
  for (int i = 0; i < 3; i++)
  {
    entry.Dims[i] = dims[i];
    entry.Origin[i] = origin[i];
    entry.Spacing[i] = spacing[i];
  }
  this->StoredCoords[token] = entry;
  return token;
}

size_t VTKBuilder::CreateRectilinearCoordinates(size_t xToken, size_t yToken, size_t zToken)
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Rectilinear;
  entry.XToken = xToken;
  entry.YToken = yToken;
  entry.ZToken = zToken;
  this->StoredCoords[token] = entry;
  return token;
}

size_t VTKBuilder::CreateCompositeCoordinates(size_t xToken, size_t yToken, size_t zToken)
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Composite;
  entry.XToken = xToken;
  entry.YToken = yToken;
  entry.ZToken = zToken;
  this->StoredCoords[token] = entry;
  return token;
}

size_t VTKBuilder::CreateStructuredCellSet(const int dims[3])
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::Structured;
  for (int i = 0; i < 3; i++)
  {
    entry.Dims[i] = dims[i];
  }
  this->StoredCellSets[token] = entry;
  return token;
}

size_t VTKBuilder::CreateSingleTypeCellSet(CellShape shape, int vertsPerCell, size_t connToken)
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::SingleType;
  entry.Shape = shape;
  entry.VertsPerCell = vertsPerCell;
  entry.ConnToken = connToken;
  this->StoredCellSets[token] = entry;
  return token;
}

size_t VTKBuilder::CreateExplicitCellSet(size_t typesToken, size_t nVertsToken, size_t connToken)
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::Explicit;
  entry.TypesToken = typesToken;
  entry.NVertsToken = nVertsToken;
  entry.ConnTokenExplicit = connToken;
  this->StoredCellSets[token] = entry;
  return token;
}

size_t VTKBuilder::CreateDataSet()
{
  size_t token = this->AllocToken();
  this->DataSetTokens.push_back(token);
  return token;
}

void VTKBuilder::SetCoordinateSystem(size_t dsToken, size_t coordToken)
{
  if (coordToken == InvalidToken)
  {
    return;
  }
  this->DeferredCoordSystems.push_back({ dsToken, coordToken });
}

void VTKBuilder::SetCellSet(size_t dsToken, size_t cellSetToken)
{
  if (cellSetToken == InvalidToken)
  {
    return;
  }
  this->DeferredCellSets.push_back({ dsToken, cellSetToken });
}

void VTKBuilder::AddField(size_t dsToken,
                          const std::string& name,
                          FieldAssociation assoc,
                          size_t arrayToken)
{
  if (arrayToken == InvalidToken)
  {
    return;
  }
  this->DeferredFields.push_back({ dsToken, name, assoc, arrayToken });
}

void VTKBuilder::AddPartition(size_t dsToken)
{
  this->PartitionTokens.push_back(dsToken);
}

size_t VTKBuilder::GetArrayNumberOfValues(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumValues;
}

int VTKBuilder::GetArrayNumberOfComponents(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumComponents;
}

void VTKBuilder::Reset()
{
  this->NextToken = 1;
  this->StoredArrays.clear();
  this->StoredCoords.clear();
  this->StoredCellSets.clear();
  this->DeferredCoordSystems.clear();
  this->DeferredCellSets.clear();
  this->DeferredFields.clear();
  this->DataSetTokens.clear();
  this->DataSetTokenMap.clear();
  this->DataSetsVec.clear();
  this->PartitionTokens.clear();
}

// --- Finalize: build all VTK objects from populated data ---

void VTKBuilder::Finalize()
{
  this->DataSetsVec.clear();
  this->DataSetTokenMap.clear();

  // Build per-dataset lookup: dsToken -> coordToken, dsToken -> cellSetToken
  std::unordered_map<size_t, size_t> dsToCoord;
  std::unordered_map<size_t, size_t> dsToCellSet;

  for (auto& dc : this->DeferredCoordSystems)
  {
    dsToCoord[dc.DataSetToken] = dc.CoordToken;
  }
  for (auto& dcs : this->DeferredCellSets)
  {
    dsToCellSet[dcs.DataSetToken] = dcs.CellSetToken;
  }

  // For each dataset token, determine the VTK type and create it
  for (auto dsToken : this->DataSetTokens)
  {
    size_t index = this->DataSetsVec.size();
    this->DataSetTokenMap[dsToken] = index;

    // Look up coord and cell set entries
    CoordEntry::Type coordType = CoordEntry::Type::Array;
    CoordEntry* coordEntry = nullptr;
    auto coordIt = dsToCoord.find(dsToken);
    if (coordIt != dsToCoord.end())
    {
      auto ceIt = this->StoredCoords.find(coordIt->second);
      if (ceIt != this->StoredCoords.end())
      {
        coordEntry = &ceIt->second;
        coordType = ceIt->second.EntryType;
      }
      else
      {
        // Plain array token as coordinate - treat as Array type
        coordType = CoordEntry::Type::Array;
      }
    }

    CellSetEntry::Type cellSetType = CellSetEntry::Type::Structured;
    CellSetEntry* cellSetEntry = nullptr;
    auto csIt = dsToCellSet.find(dsToken);
    if (csIt != dsToCellSet.end())
    {
      auto seIt = this->StoredCellSets.find(csIt->second);
      if (seIt != this->StoredCellSets.end())
      {
        cellSetEntry = &seIt->second;
        cellSetType = seIt->second.EntryType;
      }
    }

    // Determine VTK dataset type
    if (cellSetType == CellSetEntry::Type::Structured)
    {
      if (coordType == CoordEntry::Type::Uniform && coordEntry)
      {
        // vtkImageData
        auto imageData = vtkSmartPointer<vtkImageData>::New();
        imageData->SetDimensions(coordEntry->Dims[0], coordEntry->Dims[1], coordEntry->Dims[2]);
        imageData->SetOrigin(coordEntry->Origin[0], coordEntry->Origin[1], coordEntry->Origin[2]);
        imageData->SetSpacing(
          coordEntry->Spacing[0], coordEntry->Spacing[1], coordEntry->Spacing[2]);
        this->DataSetsVec.push_back(imageData);
      }
      else if (coordType == CoordEntry::Type::Rectilinear && coordEntry)
      {
        // vtkRectilinearGrid
        auto rectGrid = vtkSmartPointer<vtkRectilinearGrid>::New();
        auto xIt = this->StoredArrays.find(coordEntry->XToken);
        auto yIt = this->StoredArrays.find(coordEntry->YToken);
        auto zIt = this->StoredArrays.find(coordEntry->ZToken);
        if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
            zIt == this->StoredArrays.end())
        {
          throw std::runtime_error("VTKBuilder::Finalize: invalid rectilinear coord tokens");
        }
        auto xArr = this->MakeVTKArray(xIt->second);
        auto yArr = this->MakeVTKArray(yIt->second);
        auto zArr = this->MakeVTKArray(zIt->second);
        rectGrid->SetDimensions(static_cast<int>(xIt->second.NumValues),
                                static_cast<int>(yIt->second.NumValues),
                                static_cast<int>(zIt->second.NumValues));
        rectGrid->SetXCoordinates(xArr);
        rectGrid->SetYCoordinates(yArr);
        rectGrid->SetZCoordinates(zArr);
        this->DataSetsVec.push_back(rectGrid);
      }
      else
      {
        // vtkStructuredGrid (Composite/Array coords + structured cell set)
        auto structGrid = vtkSmartPointer<vtkStructuredGrid>::New();

        // Set dimensions from cell set entry
        if (cellSetEntry)
        {
          structGrid->SetDimensions(
            cellSetEntry->Dims[0], cellSetEntry->Dims[1], cellSetEntry->Dims[2]);
        }

        // Build vtkPoints from coordinate data
        auto points = vtkSmartPointer<vtkPoints>::New();
        if (coordEntry && coordType == CoordEntry::Type::Composite)
        {
          // Three separate component arrays that need interleaving
          auto xIt = this->StoredArrays.find(coordEntry->XToken);
          auto yIt = this->StoredArrays.find(coordEntry->YToken);
          auto zIt = this->StoredArrays.find(coordEntry->ZToken);
          if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
              zIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid composite coord tokens");
          }
          vtkIdType nPts = static_cast<vtkIdType>(xIt->second.NumValues);
          points->SetNumberOfPoints(nPts);
          for (vtkIdType i = 0; i < nPts; i++)
          {
            double x = 0, y = 0, z = 0;
            if (xIt->second.Type == DataType::Float32)
            {
              x = static_cast<double>(xIt->second.GetPointer<float>()[i]);
              y = static_cast<double>(yIt->second.GetPointer<float>()[i]);
              z = static_cast<double>(zIt->second.GetPointer<float>()[i]);
            }
            else
            {
              x = xIt->second.GetPointer<double>()[i];
              y = yIt->second.GetPointer<double>()[i];
              z = zIt->second.GetPointer<double>()[i];
            }
            points->SetPoint(i, x, y, z);
          }
        }
        else if (coordIt != dsToCoord.end())
        {
          // Plain array token for coordinates (interleaved xyz)
          auto arrIt = this->StoredArrays.find(coordIt->second);
          if (arrIt != this->StoredArrays.end())
          {
            auto vtkArr = this->MakeVTKArray(arrIt->second);
            vtkArr->SetNumberOfComponents(3);
            points->SetData(vtkArr);
          }
        }
        structGrid->SetPoints(points);
        this->DataSetsVec.push_back(structGrid);
      }
    }
    else
    {
      // SingleType or Explicit -> vtkUnstructuredGrid
      auto ugrid = vtkSmartPointer<vtkUnstructuredGrid>::New();

      // Build points from coordinate data
      auto points = vtkSmartPointer<vtkPoints>::New();
      if (coordEntry)
      {
        if (coordType == CoordEntry::Type::Composite)
        {
          auto xIt = this->StoredArrays.find(coordEntry->XToken);
          auto yIt = this->StoredArrays.find(coordEntry->YToken);
          auto zIt = this->StoredArrays.find(coordEntry->ZToken);
          if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
              zIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid composite coord tokens");
          }
          vtkIdType nPts = static_cast<vtkIdType>(xIt->second.NumValues);
          points->SetNumberOfPoints(nPts);
          for (vtkIdType i = 0; i < nPts; i++)
          {
            double x = 0, y = 0, z = 0;
            if (xIt->second.Type == DataType::Float32)
            {
              x = static_cast<double>(xIt->second.GetPointer<float>()[i]);
              y = static_cast<double>(yIt->second.GetPointer<float>()[i]);
              z = static_cast<double>(zIt->second.GetPointer<float>()[i]);
            }
            else
            {
              x = xIt->second.GetPointer<double>()[i];
              y = yIt->second.GetPointer<double>()[i];
              z = zIt->second.GetPointer<double>()[i];
            }
            points->SetPoint(i, x, y, z);
          }
        }
        else if (coordType == CoordEntry::Type::Rectilinear)
        {
          throw std::runtime_error("VTKBuilder::Finalize: rectilinear coords with "
                                   "unstructured cell set is not supported");
        }
        else if (coordType == CoordEntry::Type::Uniform)
        {
          throw std::runtime_error("VTKBuilder::Finalize: uniform coords with "
                                   "unstructured cell set is not supported");
        }
      }
      else if (coordIt != dsToCoord.end())
      {
        // Plain array token for coordinates
        auto arrIt = this->StoredArrays.find(coordIt->second);
        if (arrIt != this->StoredArrays.end())
        {
          auto vtkArr = this->MakeVTKArray(arrIt->second);
          vtkArr->SetNumberOfComponents(3);
          points->SetData(vtkArr);
        }
      }
      ugrid->SetPoints(points);

      // Build cell array from connectivity
      if (cellSetEntry)
      {
        if (cellSetType == CellSetEntry::Type::SingleType)
        {
          auto connIt = this->StoredArrays.find(cellSetEntry->ConnToken);
          if (connIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid connectivity token");
          }
          const auto& connRaw = connIt->second;
          int vtkCellType = ConvertCellShapeToVTK(cellSetEntry->Shape);
          int vpc = cellSetEntry->VertsPerCell;
          vtkIdType nCells =
            static_cast<vtkIdType>(connRaw.NumValues) / static_cast<vtkIdType>(vpc);

          auto cellArray = vtkSmartPointer<vtkCellArray>::New();
          cellArray->AllocateExact(nCells, static_cast<vtkIdType>(connRaw.NumValues));

          for (vtkIdType c = 0; c < nCells; c++)
          {
            std::vector<vtkIdType> ids(vpc);
            for (int v = 0; v < vpc; v++)
            {
              size_t idx =
                static_cast<size_t>(c) * static_cast<size_t>(vpc) + static_cast<size_t>(v);
              switch (connRaw.Type)
              {
                case DataType::Int32:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int32_t>()[idx]);
                  break;
                case DataType::Int64:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int64_t>()[idx]);
                  break;
                case DataType::UInt32:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<uint32_t>()[idx]);
                  break;
                case DataType::UInt64:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<uint64_t>()[idx]);
                  break;
                default:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int64_t>()[idx]);
                  break;
              }
            }
            cellArray->InsertNextCell(vpc, ids.data());
          }

          ugrid->SetCells(vtkCellType, cellArray);
        }
        else if (cellSetType == CellSetEntry::Type::Explicit)
        {
          auto typesIt = this->StoredArrays.find(cellSetEntry->TypesToken);
          auto nVertsIt = this->StoredArrays.find(cellSetEntry->NVertsToken);
          auto connIt = this->StoredArrays.find(cellSetEntry->ConnTokenExplicit);
          if (typesIt == this->StoredArrays.end() || nVertsIt == this->StoredArrays.end() ||
              connIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid explicit cell set tokens");
          }

          const auto& typesRaw = typesIt->second;
          const auto& nVertsRaw = nVertsIt->second;
          const auto& connRaw = connIt->second;

          vtkIdType nCells = static_cast<vtkIdType>(typesRaw.NumValues);
          auto cellArray = vtkSmartPointer<vtkCellArray>::New();
          auto cellTypes = vtkSmartPointer<vtkUnsignedCharArray>::New();
          cellTypes->SetNumberOfValues(nCells);

          size_t connOffset = 0;
          for (vtkIdType c = 0; c < nCells; c++)
          {
            // Read cell type and convert from fides CellShape to VTK
            uint8_t fidesType = 0;
            switch (typesRaw.Type)
            {
              case DataType::UInt8:
                fidesType = typesRaw.GetPointer<uint8_t>()[c];
                break;
              case DataType::Int32:
                fidesType = static_cast<uint8_t>(typesRaw.GetPointer<int32_t>()[c]);
                break;
              case DataType::Int64:
                fidesType = static_cast<uint8_t>(typesRaw.GetPointer<int64_t>()[c]);
                break;
              default:
                fidesType = static_cast<uint8_t>(typesRaw.GetPointer<uint8_t>()[c]);
                break;
            }

            // Convert fides cell shape enum to VTK cell type
            int vtkCellType = ConvertCellShapeToVTK(static_cast<CellShape>(fidesType));
            cellTypes->SetValue(c, static_cast<unsigned char>(vtkCellType));

            // Read number of vertices for this cell
            int nVerts = 0;
            switch (nVertsRaw.Type)
            {
              case DataType::Int32:
                nVerts = static_cast<int>(nVertsRaw.GetPointer<int32_t>()[c]);
                break;
              case DataType::Int64:
                nVerts = static_cast<int>(nVertsRaw.GetPointer<int64_t>()[c]);
                break;
              case DataType::UInt8:
                nVerts = static_cast<int>(nVertsRaw.GetPointer<uint8_t>()[c]);
                break;
              default:
                nVerts = static_cast<int>(nVertsRaw.GetPointer<int32_t>()[c]);
                break;
            }

            std::vector<vtkIdType> ids(nVerts);
            for (int v = 0; v < nVerts; v++)
            {
              switch (connRaw.Type)
              {
                case DataType::Int32:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int32_t>()[connOffset + v]);
                  break;
                case DataType::Int64:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int64_t>()[connOffset + v]);
                  break;
                case DataType::UInt32:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<uint32_t>()[connOffset + v]);
                  break;
                case DataType::UInt64:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<uint64_t>()[connOffset + v]);
                  break;
                default:
                  ids[v] = static_cast<vtkIdType>(connRaw.GetPointer<int64_t>()[connOffset + v]);
                  break;
              }
            }
            cellArray->InsertNextCell(nVerts, ids.data());
            connOffset += static_cast<size_t>(nVerts);
          }

          ugrid->SetCells(cellTypes, cellArray);
        }
      }

      this->DataSetsVec.push_back(ugrid);
    }
  }

  // Apply fields to all datasets
  for (auto& df : this->DeferredFields)
  {
    auto dsIt = this->DataSetTokenMap.find(df.DataSetToken);
    if (dsIt == this->DataSetTokenMap.end())
    {
      continue;
    }

    auto arrIt = this->StoredArrays.find(df.ArrayToken);
    if (arrIt == this->StoredArrays.end())
    {
      continue;
    }

    auto vtkArr = this->MakeVTKArray(arrIt->second);
    vtkArr->SetName(df.Name.c_str());

    auto& ds = this->DataSetsVec[dsIt->second];
    switch (df.Assoc)
    {
      case FieldAssociation::Points:
        ds->GetPointData()->AddArray(vtkArr);
        break;
      case FieldAssociation::Cells:
        ds->GetCellData()->AddArray(vtkArr);
        break;
      case FieldAssociation::WholeDataSet:
        ds->GetFieldData()->AddArray(vtkArr);
        break;
    }
  }
}

vtkSmartPointer<vtkPartitionedDataSet> VTKBuilder::GetResult()
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  unsigned int idx = 0;
  for (auto token : this->PartitionTokens)
  {
    auto it = this->DataSetTokenMap.find(token);
    if (it != this->DataSetTokenMap.end())
    {
      pds->SetPartition(idx++, this->DataSetsVec[it->second]);
    }
  }
  return pds;
}

} // namespace fides
