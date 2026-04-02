//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetWriter.h>
#include <fides/internal/DataWrapHelper.h>

#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleCast.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/CoordinateSystem.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/UnknownCellSet.h>

#include <cstring>
#include <stdexcept>
#include <vector>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

namespace fides
{
namespace io
{

namespace
{

// When VTK converts to Viskores DataSet, it may do a cast of some arrays from 32-bit to 64-bit
// Integers. We need the type lists for GetDataSetType detection.
using CellSetSingleTypeList = viskores::List<
  viskores::cont::CellSetSingleType<>,
  viskores::cont::CellSetSingleType<
    viskores::cont::StorageTagCast<viskores::Int32, viskores::cont::StorageTagBasic>>>;

using CellSetExplicitList = viskores::List<
  viskores::cont::CellSetExplicit<>,
  viskores::cont::CellSetExplicit<
    viskores::cont::StorageTagBasic,
    viskores::cont::StorageTagCast<viskores::Int32, viskores::cont::StorageTagBasic>,
    viskores::cont::StorageTagCast<viskores::Int32, viskores::cont::StorageTagBasic>>>;

using FullCellSetExplicitList = viskores::ListAppend<CellSetSingleTypeList, CellSetExplicitList>;

struct GetDataSetTypeFunctor
{
  template <typename ConnectivityStorage>
  VISKORES_CONT void operator()(const viskores::cont::CellSetSingleType<ConnectivityStorage>&,
                                unsigned char& type,
                                DataSetWriter& self)
  {
    type = self.DATASET_TYPE_UNSTRUCTURED_SINGLE;
  }

  template <typename ShapesStorage, typename ConnectivityStorage, typename OffsetsStorage>
  VISKORES_CONT void operator()(
    const viskores::cont::CellSetExplicit<ShapesStorage, ConnectivityStorage, OffsetsStorage>&,
    unsigned char& type,
    DataSetWriter& self)
  {
    type = self.DATASET_TYPE_UNSTRUCTURED;
  }

  VISKORES_CONT void operator()(const viskores::cont::CellSet&,
                                unsigned char& type,
                                DataSetWriter& self)
  {
    type = self.DATASET_TYPE_ERROR;
  }
};

/// Helper to get connectivity array from potentially casted arrays
template <typename T>
viskores::cont::ArrayHandle<T> GetSourceConnectivityArray(
  const viskores::cont::ArrayHandle<T>& conn)
{
  return conn;
}

template <typename TOrig, typename TCast>
viskores::cont::ArrayHandle<TOrig> GetSourceConnectivityArray(
  const viskores::cont::ArrayHandle<
    TCast,
    viskores::cont::StorageTagCast<TOrig, viskores::cont::StorageTagBasic>>& conn)
{
  const viskores::cont::ArrayHandleCast<TCast, viskores::cont::ArrayHandle<TOrig>>& casted = conn;
  return casted.GetSourceArray();
}

/// Wrap a viskores basic array into a RawArray (zero-copy pointer sharing).
template <typename T>
RawArray WrapBasicArray(const viskores::cont::ArrayHandle<T>& arr)
{
  viskores::cont::ArrayHandleBasic<T> basic(arr);
  viskores::Id n = basic.GetNumberOfValues();
  if (n == 0)
  {
    return RawArray();
  }

  // Create a shared_ptr that holds a reference to the array handle, preventing deallocation
  auto handleCopy = std::make_shared<viskores::cont::ArrayHandleBasic<T>>(basic);
  const T* ptr = basic.GetReadPointer();
  std::shared_ptr<void> data(
    const_cast<T*>(ptr),
    [handleCopy](void*) { /* prevent deallocation; handle owns the buffer */ });

  return RawArray(std::move(data), static_cast<size_t>(n), 1, GetDataType<T>());
}

/// Wrap a Vec3 array into a RawArray with NumComponents=3.
template <typename T>
RawArray WrapVec3Array(const viskores::cont::ArrayHandle<viskores::Vec<T, 3>>& arr)
{
  viskores::cont::ArrayHandleBasic<viskores::Vec<T, 3>> basic(arr);
  viskores::Id n = basic.GetNumberOfValues();
  if (n == 0)
  {
    return RawArray();
  }

  auto handleCopy = std::make_shared<viskores::cont::ArrayHandleBasic<viskores::Vec<T, 3>>>(basic);
  const viskores::Vec<T, 3>* ptr = basic.GetReadPointer();
  std::shared_ptr<void> data(const_cast<viskores::Vec<T, 3>*>(ptr),
                             [handleCopy](void*) { /* prevent deallocation */ });

  return RawArray(std::move(data), static_cast<size_t>(n), 3, GetDataType<T>());
}

/// Extract a PartitionInfo from a single Viskores DataSet.
PartitionInfo ExtractPartition(const viskores::cont::DataSet& ds,
                               const std::set<std::string>& fieldsToWrite,
                               bool filterFields)
{
  using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  using RectilinearCoordType = viskores::cont::ArrayHandleCartesianProduct<
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>>;

  PartitionInfo pi;

  const auto& coordData = ds.GetCoordinateSystem().GetData();
  const auto& cellSet = ds.GetCellSet();

  // Determine coordinate type
  if (coordData.IsType<UniformCoordType>())
  {
    pi.Coordinates = PartitionInfo::CoordType::Uniform;
    pi.Cells = PartitionInfo::CellType::Structured;

    const auto& ucoords = coordData.AsArrayHandle<UniformCoordType>();
    auto origin = ucoords.ReadPortal().GetOrigin();
    auto spacing = ucoords.ReadPortal().GetSpacing();

    using StructuredType = viskores::cont::CellSetStructured<3>;
    const auto& structured = cellSet.AsCellSet<StructuredType>();
    auto dim = structured.GetPointDimensions();

    for (int j = 0; j < 3; j++)
    {
      pi.Dims[j] = static_cast<size_t>(dim[j]);
      pi.Origin[j] = static_cast<double>(origin[j]);
      pi.Spacing[j] = static_cast<double>(spacing[j]);
    }
  }
  else if (coordData.IsType<RectilinearCoordType>())
  {
    pi.Coordinates = PartitionInfo::CoordType::Rectilinear;
    pi.Cells = PartitionInfo::CellType::Structured;

    const auto& rcoords = coordData.AsArrayHandle<RectilinearCoordType>();
    pi.XCoords = WrapBasicArray(rcoords.GetFirstArray());
    pi.YCoords = WrapBasicArray(rcoords.GetSecondArray());
    pi.ZCoords = WrapBasicArray(rcoords.GetThirdArray());
  }
  else
  {
    // Explicit coordinates (Vec3f array)
    pi.Coordinates = PartitionInfo::CoordType::Explicit;

    using Vec3ArrayType = viskores::cont::ArrayHandle<viskores::Vec3f>;
    if (coordData.IsType<Vec3ArrayType>())
    {
      pi.ExplicitCoords = WrapVec3Array(coordData.AsArrayHandle<Vec3ArrayType>());
    }
    else
    {
      using Vec3dArrayType = viskores::cont::ArrayHandle<viskores::Vec<double, 3>>;
      if (coordData.IsType<Vec3dArrayType>())
      {
        pi.ExplicitCoords = WrapVec3Array(coordData.AsArrayHandle<Vec3dArrayType>());
      }
      else
      {
        throw std::runtime_error("DataSetWriter: unsupported coordinate array type");
      }
    }

    // Determine cell type for explicit coords
    if (cellSet.IsType<viskores::cont::CellSetStructured<1>>() ||
        cellSet.IsType<viskores::cont::CellSetStructured<2>>() ||
        cellSet.IsType<viskores::cont::CellSetStructured<3>>())
    {
      pi.Cells = PartitionInfo::CellType::Structured;
      if (cellSet.IsType<viskores::cont::CellSetStructured<3>>())
      {
        auto dim = cellSet.AsCellSet<viskores::cont::CellSetStructured<3>>().GetPointDimensions();
        for (int j = 0; j < 3; j++)
          pi.Dims[j] = static_cast<size_t>(dim[j]);
      }
    }
    else
    {
      // Check for single-type first
      bool isSingleType = false;
      viskores::cont::UncertainCellSet<CellSetSingleTypeList> singleTypeCheck(cellSet);
      try
      {
        singleTypeCheck.CastAndCall([&](const auto& typedCS) {
          using CSType = std::decay_t<decltype(typedCS)>;
          (void)typedCS; // use to suppress warning
          isSingleType = true;
        });
      }
      catch (...)
      {
        isSingleType = false;
      }

      if (isSingleType && cellSet.GetNumberOfCells() > 0)
      {
        pi.Cells = PartitionInfo::CellType::SingleType;
        pi.SingleCellShape = fides::internal::ConvertCellShapeFromViskores(
          static_cast<viskores::UInt8>(cellSet.GetCellShape(0)));
        pi.VertsPerCell = static_cast<int>(cellSet.GetNumberOfPointsInCell(0));

        // Extract connectivity - try each type in the list
        auto extractConn = [&](const auto& typedCS) {
          const auto& conn = typedCS.GetConnectivityArray(viskores::TopologyElementTagCell{},
                                                          viskores::TopologyElementTagPoint{});
          const auto& sourceConn = GetSourceConnectivityArray(conn);
          pi.SingleTypeConnectivity = WrapBasicArray(sourceConn);
        };

        singleTypeCheck.CastAndCall(extractConn);
      }
      else
      {
        pi.Cells = PartitionInfo::CellType::Explicit;

        // Extract explicit cell data
        viskores::cont::UncertainCellSet<CellSetExplicitList> explicitCheck(cellSet);
        explicitCheck.CastAndCall([&](const auto& typedCS) {
          viskores::Id nCells = typedCS.GetNumberOfCells();

          // Shapes
          const auto& shapes = typedCS.GetShapesArray(viskores::TopologyElementTagCell{},
                                                      viskores::TopologyElementTagPoint{});
          pi.ExplicitCellTypes = WrapBasicArray(shapes);

          // Offsets -> num_verts conversion
          auto numVertsRaw = AllocateRawArray<int32_t>(static_cast<size_t>(nCells), 1);
          int32_t* nvBuf = numVertsRaw.GetWritePointer<int32_t>();
          const auto& offsets = typedCS.GetOffsetsArray(viskores::TopologyElementTagCell{},
                                                        viskores::TopologyElementTagPoint{});
          auto rp = offsets.ReadPortal();
          for (viskores::Id c = 0; c < nCells; c++)
          {
            nvBuf[c] = static_cast<int32_t>(rp.Get(c + 1) - rp.Get(c));
          }
          pi.ExplicitNumVerts = numVertsRaw;

          // Connectivity
          const auto& conn = typedCS.GetConnectivityArray(viskores::TopologyElementTagCell{},
                                                          viskores::TopologyElementTagPoint{});
          const auto& sourceConn = GetSourceConnectivityArray(conn);
          pi.ExplicitConnectivity = WrapBasicArray(sourceConn);
        });
      }
    }
  }

  // Extract fields
  for (viskores::Id i = 0; i < ds.GetNumberOfFields(); i++)
  {
    const auto& field = ds.GetField(i);
    const std::string& name = field.GetName();

    // Skip coordinate systems
    if (ds.HasCoordinateSystem(name))
    {
      continue;
    }

    if (filterFields && fieldsToWrite.find(name) == fieldsToWrite.end())
    {
      continue;
    }

    FieldInfo fi;
    fi.Name = name;

    if (field.GetAssociation() == viskores::cont::Field::Association::Points)
    {
      fi.Association = FieldAssociation::Points;
    }
    else if (field.GetAssociation() == viskores::cont::Field::Association::Cells)
    {
      fi.Association = FieldAssociation::Cells;
    }
    else
    {
      continue;
    }

    const auto& data = field.GetData();
    int numComp = static_cast<int>(data.GetNumberOfComponents());

    if (numComp == 1)
    {
      // Scalar field
      bool extracted = false;
      auto tryExtract = [&](auto dummy) {
        using T = decltype(dummy);
        using BasicHandle = viskores::cont::ArrayHandleBasic<T>;
        if (!extracted && data.CanConvert<BasicHandle>())
        {
          fi.Data = WrapBasicArray(data.AsArrayHandle<BasicHandle>());
          extracted = true;
        }
      };

      tryExtract(viskores::FloatDefault{});
      tryExtract(float{});
      tryExtract(double{});
      tryExtract(viskores::Int32{});
      tryExtract(viskores::Int64{});
      tryExtract(viskores::UInt8{});
      tryExtract(viskores::UInt32{});

      if (!extracted)
      {
        continue;
      }
    }
    else if (numComp == 3)
    {
      // Vector field
      using Vec3fHandle = viskores::cont::ArrayHandleBasic<viskores::Vec3f>;
      using Vec3dHandle = viskores::cont::ArrayHandleBasic<viskores::Vec<double, 3>>;

      if (data.CanConvert<Vec3fHandle>())
      {
        fi.Data = WrapVec3Array(data.AsArrayHandle<Vec3fHandle>());
      }
      else if (data.CanConvert<Vec3dHandle>())
      {
        fi.Data = WrapVec3Array(data.AsArrayHandle<Vec3dHandle>());
      }
      else
      {
        continue;
      }
    }
    else
    {
      continue;
    }

    pi.Fields.push_back(std::move(fi));
  }

  return pi;
}

} // end anon namespace

// --- DataSetWriter ---

DataSetWriter::DataSetWriter(const std::string& outputFile)
  : OutputFile(outputFile)
  , WriteFieldSet(false)
{
}

#ifdef FIDES_USE_MPI
DataSetWriter::DataSetWriter(const std::string& outputFile, MPI_Comm comm)
  : OutputFile(outputFile)
  , WriteFieldSet(false)
  , Comm(comm)
{
}
#endif

std::vector<PartitionInfo> DataSetWriter::ExtractFromViskores(
  const viskores::cont::PartitionedDataSet& dataSets,
  const std::set<std::string>& fieldsToWrite,
  bool filterFields)
{
  std::vector<PartitionInfo> result;
  for (viskores::Id i = 0; i < dataSets.GetNumberOfPartitions(); i++)
  {
    const auto& ds = dataSets.GetPartition(i);
    if (ds.GetNumberOfPoints() == 0)
    {
      continue;
    }
    result.push_back(ExtractPartition(ds, fieldsToWrite, filterFields));
  }
  return result;
}

std::string DataSetWriter::GenerateSchema(const viskores::cont::PartitionedDataSet& dataSets)
{
  std::set<std::string> noFilter;
  auto partitions = ExtractFromViskores(dataSets, noFilter, false);
  return FidesWriter::GenerateSchema(partitions);
}

unsigned char DataSetWriter::GetDataSetType(const viskores::cont::DataSet& ds)
{
  using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  using RectilinearCoordType = viskores::cont::ArrayHandleCartesianProduct<
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>>;

  if (ds.GetNumberOfPoints() == 0)
  {
    return DATASET_TYPE_NONE;
  }

  const auto& coords = ds.GetCoordinateSystem();
  const auto& cellSet = ds.GetCellSet();

  if (cellSet.IsType<viskores::cont::CellSetStructured<1>>() ||
      cellSet.IsType<viskores::cont::CellSetStructured<2>>() ||
      cellSet.IsType<viskores::cont::CellSetStructured<3>>())
  {
    if (coords.GetData().IsType<UniformCoordType>())
    {
      return DATASET_TYPE_UNIFORM;
    }
    else if (coords.GetData().IsType<RectilinearCoordType>())
    {
      return DATASET_TYPE_RECTILINEAR;
    }
    else
    {
      return DATASET_TYPE_ERROR;
    }
  }
  else
  {
    viskores::cont::UncertainCellSet<FullCellSetExplicitList> uncertainCS(ds.GetCellSet());
    unsigned char type;
    uncertainCS.CastAndCall(GetDataSetTypeFunctor{}, type, *this);
    return type;
  }
}

void DataSetWriter::SetDataSetType(const viskores::cont::PartitionedDataSet& dataSets)
{
  int rank = 0, numRanks = 1;
#ifdef FIDES_USE_MPI
  MPI_Comm_rank(this->Comm, &rank);
  MPI_Comm_size(this->Comm, &numRanks);
#endif

  std::vector<unsigned char> myDataSetTypes;
  for (const auto& ds : dataSets)
  {
    myDataSetTypes.push_back(this->GetDataSetType(ds));
  }

  unsigned char dataSetType = this->DATASET_TYPE_NONE;
  for (const auto& v : myDataSetTypes)
  {
    dataSetType |= v;
  }
  if (!(dataSetType == DATASET_TYPE_NONE || dataSetType == DATASET_TYPE_UNIFORM ||
        dataSetType == DATASET_TYPE_RECTILINEAR ||
        dataSetType == DATASET_TYPE_UNSTRUCTURED_SINGLE ||
        dataSetType == DATASET_TYPE_UNSTRUCTURED))
  {
    dataSetType = DATASET_TYPE_ERROR;
  }

  std::vector<unsigned char> allDataSetTypes(numRanks, DATASET_TYPE_NONE);
  allDataSetTypes[rank] = dataSetType;
#ifdef FIDES_USE_MPI
  MPI_Allreduce(
    MPI_IN_PLACE, allDataSetTypes.data(), numRanks, MPI_UNSIGNED_CHAR, MPI_BOR, this->Comm);
#endif

  unsigned char globalDataSetType = DATASET_TYPE_NONE;
  for (const auto& v : allDataSetTypes)
  {
    globalDataSetType |= v;
  }

  if (!(globalDataSetType == DATASET_TYPE_NONE || globalDataSetType == DATASET_TYPE_UNIFORM ||
        globalDataSetType == DATASET_TYPE_RECTILINEAR ||
        globalDataSetType == DATASET_TYPE_UNSTRUCTURED_SINGLE ||
        globalDataSetType == DATASET_TYPE_UNSTRUCTURED))
  {
    globalDataSetType = DATASET_TYPE_ERROR;
  }

  this->DataSetType = globalDataSetType;
}

void DataSetWriter::Write(const viskores::cont::PartitionedDataSet& dataSets,
                          const std::string& outputMode)
{
  this->WriteImpl(dataSets, outputMode);
}

void DataSetWriter::Write(const viskores::cont::PartitionedDataSet& dataSets)
{
  this->WriteImpl(dataSets, "");
}

void DataSetWriter::WriteImpl(const viskores::cont::PartitionedDataSet& dataSets,
                              const std::string& outputMode)
{
  this->SetDataSetType(dataSets);

  if (this->DataSetType == DATASET_TYPE_NONE)
  {
    return;
  }
  if (this->DataSetType == DATASET_TYPE_ERROR)
  {
    throw std::runtime_error("Unsupported dataset type");
  }

  auto partitions = ExtractFromViskores(dataSets, this->FieldsToWrite, this->WriteFieldSet);

  std::string mode = outputMode.empty() ? "BPFile" : outputMode;
#ifdef FIDES_USE_MPI
  FidesWriter writer(this->OutputFile, this->Comm, mode, this->AdiosConfigFile);
#else
  FidesWriter writer(this->OutputFile, mode, this->AdiosConfigFile);
#endif

  if (this->WriteFieldSet)
  {
    writer.SetWriteFields(this->FieldsToWrite);
  }

  writer.Write(partitions);
}

// --- DataSetAppendWriter ---

DataSetAppendWriter::DataSetAppendWriter(const std::string& outputFile)
  : DataSetWriter(outputFile)
  , IsInitialized(false)
{
}

#ifdef FIDES_USE_MPI
DataSetAppendWriter::DataSetAppendWriter(const std::string& outputFile, MPI_Comm comm)
  : DataSetWriter(outputFile, comm)
  , IsInitialized(false)
{
}
#endif

void DataSetAppendWriter::Write(const viskores::cont::PartitionedDataSet& dataSets,
                                const std::string& outputMode)
{
  if (!this->IsInitialized)
  {
    this->Initialize(dataSets, outputMode);
  }

  auto partitions = ExtractFromViskores(dataSets, this->FieldsToWrite, this->WriteFieldSet);
  this->InternalWriter->WriteStep(partitions);
}

void DataSetAppendWriter::Write(const viskores::cont::PartitionedDataSet& dataSets)
{
  this->Write(dataSets, "");
}

void DataSetAppendWriter::Close()
{
  this->IsInitialized = false;
  if (this->InternalWriter)
  {
    this->InternalWriter->Close();
    this->InternalWriter.reset();
  }
}

void DataSetAppendWriter::Initialize(const viskores::cont::PartitionedDataSet& dataSets,
                                     const std::string& outputMode)
{
  this->SetDataSetType(dataSets);

  std::string mode = outputMode.empty() ? "BPFile" : outputMode;
#ifdef FIDES_USE_MPI
  this->InternalWriter.reset(
    new FidesWriter(this->OutputFile, this->Comm, mode, this->AdiosConfigFile));
#else
  this->InternalWriter.reset(new FidesWriter(this->OutputFile, mode, this->AdiosConfigFile));
#endif

  if (this->WriteFieldSet)
  {
    this->InternalWriter->SetWriteFields(this->FieldsToWrite);
  }

  this->InternalWriter->BeginStep();
  this->IsInitialized = true;
}

} // end namespace io
} // end namespace fides
