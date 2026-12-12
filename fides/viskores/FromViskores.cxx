//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/viskores/Adapter.h>

#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/internal/DataWrapHelper.h>
#include <fides/viskores/internal/FromViskoresInternal.h>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/CoordinateSystem.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/cont/UnknownArrayHandle.h>

#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace fides
{

namespace
{

// --- Buffer-extraction helpers (Viskores ArrayHandle → fides::Buffer) ---

template <typename T>
Buffer WrapBasicArray(const viskores::cont::ArrayHandleBasic<T>& handle, int numComponents = 1)
{
  auto handlePtr = std::make_shared<viskores::cont::ArrayHandleBasic<T>>(handle);
  const T* readPtr = handlePtr->GetReadPointer();
  std::shared_ptr<void> buf(const_cast<T*>(readPtr), [handlePtr](void*) {});

  size_t totalElements = static_cast<size_t>(handlePtr->GetNumberOfValues());
  size_t numValues =
    (numComponents > 1) ? totalElements / static_cast<size_t>(numComponents) : totalElements;
  return Buffer(std::move(buf), numValues, numComponents, fides::GetDataType<T>());
}

template <typename T, viskores::IdComponent N>
Buffer WrapVecArray(const viskores::cont::ArrayHandle<viskores::Vec<T, N>>& handle)
{
  viskores::cont::ArrayHandleBasic<viskores::Vec<T, N>> basic(handle);
  auto basicPtr = std::make_shared<viskores::cont::ArrayHandleBasic<viskores::Vec<T, N>>>(basic);
  const viskores::Vec<T, N>* vecPtr = basicPtr->GetReadPointer();
  const T* flatPtr = reinterpret_cast<const T*>(vecPtr);
  std::shared_ptr<void> buf(const_cast<T*>(flatPtr), [basicPtr](void*) {});

  size_t numValues = static_cast<size_t>(basicPtr->GetNumberOfValues());
  return Buffer(std::move(buf), numValues, N, fides::GetDataType<T>());
}

template <typename T>
Buffer WrapFlatArray(const viskores::cont::UnknownArrayHandle& handle, int numComponents)
{
  if (numComponents == 1 && handle.IsType<viskores::cont::ArrayHandleBasic<T>>())
  {
    return WrapBasicArray<T>(handle.AsArrayHandle<viskores::cont::ArrayHandleBasic<T>>(), 1);
  }
  if (numComponents == 2 && handle.IsType<viskores::cont::ArrayHandle<viskores::Vec<T, 2>>>())
  {
    return WrapVecArray<T, 2>(
      handle.AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec<T, 2>>>());
  }
  if (numComponents == 3 && handle.IsType<viskores::cont::ArrayHandle<viskores::Vec<T, 3>>>())
  {
    return WrapVecArray<T, 3>(
      handle.AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec<T, 3>>>());
  }

  // Any other array with basic or runtime-vec storage (Vec<T, 4>, tensors,
  // the ArrayHandleRuntimeVec that ToViskores produces for multi-component
  // buffers): its values already sit in one flat T array, share it.
  if (handle.CanConvert<viskores::cont::ArrayHandleRuntimeVec<T>>())
  {
    auto runtimeVec = handle.AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<T>>();
    return WrapBasicArray<T>(runtimeVec.GetComponentsArray(), numComponents);
  }

  static const bool debugWriter = []() {
    const char* env = std::getenv("FIDES_DEBUG_WRITER");
    return env != nullptr && env[0] != '\0' && env[0] != '0';
  }();
  if (debugWriter)
  {
    std::cerr << "FromViskores: falling back to ArrayCopy for Viskores storage '"
              << handle.GetStorageTypeName() << "' (component type '"
              << viskores::cont::TypeToString<T>() << "', " << numComponents
              << " components). This works but is not zero-copy." << std::endl;
  }
  // CopyFlag::On: implicit storages (uniform point coordinates, constant,
  // counting, ...) have no component arrays to point at. The values are
  // copied into the flat buffer below either way.
  auto recombine = handle.ExtractArrayFromComponents<T>(viskores::CopyFlag::On);
  viskores::cont::ArrayHandleRuntimeVec<T> runtimeVec(numComponents);
  viskores::cont::ArrayCopy(recombine, runtimeVec);
  viskores::cont::ArrayHandleBasic<T> componentsArray = runtimeVec.GetComponentsArray();
  return WrapBasicArray<T>(componentsArray, numComponents);
}

/// The values of a Viskores field as a Buffer. A field without values (the
/// cell field of a partition without cells) is a typed empty Buffer, which
/// the IR keeps as a typed zero-length leaf. A field whose component type
/// is not supported gives an absent Buffer, and a warning on std::cerr.
Buffer ExtractFieldArray(const viskores::cont::Field& field)
{
  const auto& handle = field.GetData();
  int numComponents = static_cast<int>(handle.GetNumberOfComponentsFlat());
  if (numComponents <= 0)
  {
    std::cerr << "FromViskores: skipping field '" << field.GetName() << "': it has no components"
              << std::endl;
    return Buffer();
  }

  Buffer result;
  bool extracted = false;
#define FIDES_TRY_EXTRACT(T)                          \
  if (!extracted && handle.IsBaseComponentType<T>())  \
  {                                                   \
    result = WrapFlatArray<T>(handle, numComponents); \
    extracted = true;                                 \
  }
  FIDES_FOREACH_ATTRIBUTE_PRIMITIVE_STDTYPE_1ARG(FIDES_TRY_EXTRACT)
#undef FIDES_TRY_EXTRACT
  if (!extracted)
  {
    std::cerr << "FromViskores: skipping field '" << field.GetName()
              << "': unsupported component type" << std::endl;
  }
  return result;
}

Buffer ExtractExplicitCoords(const viskores::cont::CoordinateSystem& coordSys)
{
  auto handle = coordSys.GetData();

  // Fast path: ArrayHandle<Vec<T,3>> in AOS storage — wrap zero-copy
  // by reinterpreting the Vec storage as a flat T[N*3].
  using Vec3Default = viskores::Vec<viskores::FloatDefault, 3>;
  if (handle.IsType<viskores::cont::ArrayHandle<Vec3Default>>())
  {
    return WrapVecArray<viskores::FloatDefault, 3>(
      handle.AsArrayHandle<viskores::cont::ArrayHandle<Vec3Default>>());
  }
  if (handle.IsType<viskores::cont::ArrayHandle<viskores::Vec<float, 3>>>())
  {
    return WrapVecArray<float, 3>(
      handle.AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec<float, 3>>>());
  }
  if (handle.IsType<viskores::cont::ArrayHandle<viskores::Vec<double, 3>>>())
  {
    return WrapVecArray<double, 3>(
      handle.AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec<double, 3>>>());
  }

  // Other Vec3 storages (SOA, composite, ...) are recombined into a
  // fresh AOS buffer through ExtractArrayFromComponents + ArrayCopy.
  // Not zero-copy, but keeps every producer writable.
  if (handle.IsBaseComponentType<viskores::FloatDefault>())
  {
    return WrapFlatArray<viskores::FloatDefault>(handle, 3);
  }
  if (handle.IsBaseComponentType<float>())
  {
    return WrapFlatArray<float>(handle, 3);
  }
  if (handle.IsBaseComponentType<double>())
  {
    return WrapFlatArray<double>(handle, 3);
  }

  throw std::runtime_error("FromViskores: unsupported coordinate-system component type");
}

// --- Per-partition emit ---

/// Point dimensions and global start (the index of the block's first point
/// in the whole grid) of a structured cell set, padded to three axes.
/// Returns false for any other kind of cell set.
bool StructuredLayout(const viskores::cont::DataSet& ds, int64_t dims[3], int64_t start[3])
{
  const auto& cellSet = ds.GetCellSet();
  dims[0] = dims[1] = dims[2] = 1;
  start[0] = start[1] = start[2] = 0;
  if (cellSet.IsType<viskores::cont::CellSetStructured<3>>())
  {
    auto c = cellSet.AsCellSet<viskores::cont::CellSetStructured<3>>();
    auto d = c.GetPointDimensions();
    auto s = c.GetGlobalPointIndexStart();
    for (int i = 0; i < 3; ++i)
    {
      dims[i] = static_cast<int64_t>(d[i]);
      start[i] = static_cast<int64_t>(s[i]);
    }
    return true;
  }
  if (cellSet.IsType<viskores::cont::CellSetStructured<2>>())
  {
    auto c = cellSet.AsCellSet<viskores::cont::CellSetStructured<2>>();
    auto d = c.GetPointDimensions();
    auto s = c.GetGlobalPointIndexStart();
    for (int i = 0; i < 2; ++i)
    {
      dims[i] = static_cast<int64_t>(d[i]);
      start[i] = static_cast<int64_t>(s[i]);
    }
    return true;
  }
  if (cellSet.IsType<viskores::cont::CellSetStructured<1>>())
  {
    auto c = cellSet.AsCellSet<viskores::cont::CellSetStructured<1>>();
    dims[0] = static_cast<int64_t>(c.GetPointDimensions());
    start[0] = static_cast<int64_t>(c.GetGlobalPointIndexStart());
    return true;
  }
  return false;
}

/// Emit a rectilinear coordinate system when \c handle is a cartesian
/// product of three basic arrays of \c T.
template <typename T>
bool TryEmitRectilinear(const viskores::cont::UnknownArrayHandle& handle,
                        OutputBuilder& builder,
                        conduit::Node& cs)
{
  using AxisType = viskores::cont::ArrayHandle<T>;
  using RectCoordType = viskores::cont::ArrayHandleCartesianProduct<AxisType, AxisType, AxisType>;
  if (!handle.IsType<RectCoordType>())
  {
    return false;
  }
  auto rc = handle.AsArrayHandle<RectCoordType>();
  cs["type"] = "rectilinear";
  builder.BindBuffer(
    cs, "x_values", WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetFirstArray())));
  builder.BindBuffer(
    cs, "y_values", WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetSecondArray())));
  builder.BindBuffer(
    cs, "z_values", WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetThirdArray())));
  return true;
}

void EmitCoordSystem(const viskores::cont::DataSet& ds,
                     OutputBuilder& builder,
                     conduit::Node& partition)
{
  const auto& coordSys = ds.GetCoordinateSystem();
  auto handle = coordSys.GetData();

  // The implicit coordinate types only exist together with structured
  // cells in the IR's wire format. Unstructured cells over uniform or
  // rectilinear points (the output of Threshold on an image, say) get
  // their points materialized as an "array" coordinate system instead.
  int64_t cellDims[3];
  int64_t start[3];
  const bool structured = StructuredLayout(ds, cellDims, start);

  using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;

  conduit::Node& cs = partition["coordinate_system"];

  if (structured && handle.IsType<UniformCoordType>())
  {
    auto uc = handle.AsArrayHandle<UniformCoordType>();
    auto portal = uc.ReadPortal();
    auto origin = portal.GetOrigin();
    auto spacing = portal.GetSpacing();
    auto range = portal.GetRange3();
    int64_t dims[3] = { static_cast<int64_t>(range[0]),
                        static_cast<int64_t>(range[1]),
                        static_cast<int64_t>(range[2]) };
    double spacingA[3] = { static_cast<double>(spacing[0]),
                           static_cast<double>(spacing[1]),
                           static_cast<double>(spacing[2]) };
    // Viskores keeps the block's own origin; the IR keeps the origin of the
    // whole grid and the block's start (cell_set/start) next to it.
    double originA[3];
    for (int i = 0; i < 3; ++i)
    {
      originA[i] = static_cast<double>(origin[i]) - spacingA[i] * static_cast<double>(start[i]);
    }
    cs["type"] = "uniform";
    cs["dims"].set(dims, 3);
    cs["origin"].set(originA, 3);
    cs["spacing"].set(spacingA, 3);
  }
  else if (structured &&
           (TryEmitRectilinear<viskores::Float32>(handle, builder, cs) ||
            TryEmitRectilinear<viskores::Float64>(handle, builder, cs)))
  {
    // emitted
  }
  else
  {
    Buffer pts = ExtractExplicitCoords(coordSys);
    cs["type"] = "array";
    builder.BindBuffer(cs, "values", pts);
  }
}

void EmitCellSet(const viskores::cont::DataSet& ds,
                 OutputBuilder& builder,
                 conduit::Node& partition)
{
  const auto& cellSet = ds.GetCellSet();
  conduit::Node& cs = partition["cell_set"];

  using SingleType = viskores::cont::CellSetSingleType<>;
  using Explicit = viskores::cont::CellSetExplicit<>;

  int64_t dims[3];
  int64_t start[3];
  if (StructuredLayout(ds, dims, start))
  {
    cs["type"] = "structured";
    cs["dims"].set(dims, 3);
    cs["start"].set(start, 3);
  }
  else if (cellSet.IsType<SingleType>())
  {
    auto c = cellSet.AsCellSet<SingleType>();
    const auto& conn = c.GetConnectivityArray(viskores::TopologyElementTagCell{},
                                              viskores::TopologyElementTagPoint{});
    Buffer connBuf =
      WrapBasicArray<viskores::Id>(viskores::cont::ArrayHandleBasic<viskores::Id>(conn));

    cs["type"] = "single_type";
    // A cell set without cells has no cell to ask for its shape: it gets
    // typed empty connectivity, and no shape or vertex count (the writer
    // takes them from the partitions with cells).
    if (c.GetNumberOfCells() > 0)
    {
      viskores::UInt8 shape = c.GetCellShape(0);
      fides::CellShape fidesShape = internal::ConvertCellShapeFromViskores(shape);
      cs["shape"] = fides::ConvertCellShapeToString(fidesShape);
      cs["verts_per_cell"] = static_cast<int>(c.GetNumberOfPointsInCell(0));
    }
    builder.BindBuffer(cs, "connectivity", connBuf);
  }
  else if (cellSet.IsType<Explicit>())
  {
    auto c = cellSet.AsCellSet<Explicit>();

    const auto& shapes =
      c.GetShapesArray(viskores::TopologyElementTagCell{}, viskores::TopologyElementTagPoint{});
    const auto& offsets =
      c.GetOffsetsArray(viskores::TopologyElementTagCell{}, viskores::TopologyElementTagPoint{});
    const auto& conn = c.GetConnectivityArray(viskores::TopologyElementTagCell{},
                                              viskores::TopologyElementTagPoint{});

    // Cell types: CellShape values match Viskores' so this is a direct wrap.
    Buffer typesBuf =
      WrapBasicArray<viskores::UInt8>(viskores::cont::ArrayHandleBasic<viskores::UInt8>(shapes));

    // Schema currently stores per-cell vertex counts, so derive from offsets.
    size_t nCells = static_cast<size_t>(c.GetNumberOfCells());
    auto nVertsRaw = AllocateBuffer<int32_t>(nCells, 1);
    int32_t* nVertsBuf = nVertsRaw.GetWritePointer<int32_t>();
    auto offsetsPortal = offsets.ReadPortal();
    for (size_t i = 0; i < nCells; i++)
    {
      auto o0 = offsetsPortal.Get(static_cast<viskores::Id>(i));
      auto o1 = offsetsPortal.Get(static_cast<viskores::Id>(i + 1));
      nVertsBuf[i] = static_cast<int32_t>(o1 - o0);
    }

    Buffer connBuf =
      WrapBasicArray<viskores::Id>(viskores::cont::ArrayHandleBasic<viskores::Id>(conn));

    cs["type"] = "explicit";
    builder.BindBuffer(cs, "cell_types", typesBuf);
    builder.BindBuffer(cs, "number_of_vertices", nVertsRaw);
    builder.BindBuffer(cs, "connectivity", connBuf);
  }
  else
  {
    throw std::runtime_error("FromViskores: unsupported Viskores cell set type");
  }
}

void EmitFields(const viskores::cont::DataSet& ds,
                OutputBuilder& builder,
                conduit::Node& partition,
                const std::set<std::string>* fieldsToWrite)
{
  for (viskores::IdComponent i = 0; i < ds.GetNumberOfFields(); i++)
  {
    const auto& field = ds.GetField(i);
    const std::string& name = field.GetName();
    if (ds.HasCoordinateSystem(name))
    {
      continue;
    }
    if (fieldsToWrite != nullptr && fieldsToWrite->find(name) == fieldsToWrite->end())
    {
      continue;
    }
    FieldAssociation fidesAssoc;
    switch (field.GetAssociation())
    {
      case viskores::cont::Field::Association::Points:
        fidesAssoc = FieldAssociation::Points;
        break;
      case viskores::cont::Field::Association::Cells:
        fidesAssoc = FieldAssociation::Cells;
        break;
      case viskores::cont::Field::Association::WholeDataSet:
        fidesAssoc = FieldAssociation::WholeDataSet;
        break;
      default:
        // Partition / global fields describe something other than this
        // data set; they have no place in its IR.
        continue;
    }

    // A field without values is kept, as a typed empty leaf: it defines
    // the field (its element type and component count) for the writer.
    Buffer data = ExtractFieldArray(field);
    if (!data.HasType())
    {
      continue;
    }
    conduit::Node& entry = partition["fields"].append();
    entry["name"] = name;
    entry["association"] = FieldAssociationToString(fidesAssoc);
    builder.BindBuffer(entry, "values", data);
  }
}

} // anonymous namespace

void FromViskores(const viskores::cont::PartitionedDataSet& dataSets,
                  OutputBuilder& builder,
                  const std::set<std::string>& fieldsToWrite,
                  const std::string& itemName)
{
  internal::ExtractViskores(
    dataSets, builder, fieldsToWrite.empty() ? nullptr : &fieldsToWrite, itemName);
}

void internal::ExtractViskores(const viskores::cont::PartitionedDataSet& dataSets,
                               OutputBuilder& builder,
                               const std::set<std::string>* fieldsToWrite,
                               const std::string& itemName)
{
  conduit::Node& item = builder.AddItem();
  if (!itemName.empty())
  {
    // Schema-declared dataset name for multi-item PDC writes; doubles
    // as the ADIOS variable group prefix on the writer side. Empty
    // keeps the legacy single-item shape so callers that don't care
    // about PDC don't accidentally trigger collection dispatch.
    item["name"] = itemName;
  }
  viskores::Id nParts = dataSets.GetNumberOfPartitions();
  for (viskores::Id i = 0; i < nParts; i++)
  {
    const auto& ds = dataSets.GetPartition(i);
    if (ds.GetNumberOfPoints() == 0)
    {
      continue;
    }
    conduit::Node& partition = builder.AddPartition(item);
    EmitCoordSystem(ds, builder, partition);
    EmitCellSet(ds, builder, partition);
    EmitFields(ds, builder, partition, fieldsToWrite);
  }
}

void FromViskoresCollection(const std::vector<std::string>& names,
                            const std::vector<viskores::cont::PartitionedDataSet>& datasets,
                            OutputBuilder& builder,
                            const std::set<std::string>& fieldsToWrite)
{
  if (names.size() != datasets.size())
  {
    throw std::runtime_error("FromViskoresCollection: names.size() (" +
                             std::to_string(names.size()) + ") and datasets.size() (" +
                             std::to_string(datasets.size()) +
                             ") must match — one name per partitioned dataset.");
  }
  for (size_t i = 0; i < datasets.size(); ++i)
  {
    FromViskores(datasets[i], builder, fieldsToWrite, names[i]);
  }
}

} // namespace fides
