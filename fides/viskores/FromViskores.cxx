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
#include <fides/IRDecode.h>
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

/// Emit a cartesian descriptor when \c handle is a cartesian product of
/// three basic arrays of \c T.
template <typename T>
bool TryEmitRectilinear(const viskores::cont::UnknownArrayHandle& handle,
                        OutputBuilder& builder,
                        conduit::Node& values)
{
  using AxisType = viskores::cont::ArrayHandle<T>;
  using RectCoordType = viskores::cont::ArrayHandleCartesianProduct<AxisType, AxisType, AxisType>;
  if (!handle.IsType<RectCoordType>())
  {
    return false;
  }
  auto rc = handle.AsArrayHandle<RectCoordType>();
  values["kind"] = "cartesian";
  values["dtype"] = DataTypeName(GetDataType<T>());
  values["num_tuples"] = static_cast<conduit::int64>(rc.GetNumberOfValues());
  values["num_components"] = static_cast<conduit::int64>(3);
  conduit::Node& axes = values["axes"];
  builder.BindBuffer(axes.append(),
                     "values",
                     WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetFirstArray())));
  builder.BindBuffer(axes.append(),
                     "values",
                     WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetSecondArray())));
  builder.BindBuffer(axes.append(),
                     "values",
                     WrapBasicArray<T>(viskores::cont::ArrayHandleBasic<T>(rc.GetThirdArray())));
  return true;
}

/// The geometry, in the tack layout's IR: H1 of order 1, its values the
/// points (a uniform or cartesian descriptor for an image or a rectilinear
/// grid's structured cells, the points otherwise).
void EmitGeometry(const viskores::cont::DataSet& ds,
                  OutputBuilder& builder,
                  conduit::Node& partition)
{
  const auto& coordSys = ds.GetCoordinateSystem();
  auto handle = coordSys.GetData();
  int64_t cellDims[3];
  int64_t start[3];
  const bool structured = StructuredLayout(ds, cellDims, start);

  using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  conduit::Node& geometry = partition["geometry"];
  geometry["space/family"] = "H1";
  geometry["space/order"] = static_cast<conduit::int32>(1);
  conduit::Node& values = geometry["values"];

  if (structured && handle.IsType<UniformCoordType>())
  {
    // The block's own origin, as Viskores keeps it.
    auto portal = handle.AsArrayHandle<UniformCoordType>().ReadPortal();
    auto origin = portal.GetOrigin();
    auto spacing = portal.GetSpacing();
    auto range = portal.GetRange3();
    values["kind"] = "uniform";
    values["dtype"] = "float64";
    values["num_tuples"] = static_cast<conduit::int64>(range[0] * range[1] * range[2]);
    values["num_components"] = static_cast<conduit::int64>(3);
    const conduit::int64 dims[3] = { range[0], range[1], range[2] };
    const double originA[3] = { origin[0], origin[1], origin[2] };
    const double spacingA[3] = { spacing[0], spacing[1], spacing[2] };
    values["dims"].set(dims, 3);
    values["origin"].set(originA, 3);
    values["spacing"].set(spacingA, 3);
    return;
  }
  if (structured &&
      (TryEmitRectilinear<viskores::Float32>(handle, builder, values) ||
       TryEmitRectilinear<viskores::Float64>(handle, builder, values)))
  {
    return;
  }
  geometry.remove("values");
  builder.BindBuffer(geometry, "values", ExtractExplicitCoords(coordSys));
}

/// The shape of a structured grid's cells, by how many axes have cells.
std::string StructuredShape(const int64_t dims[3])
{
  int axes = 0;
  for (int i = 0; i < 3; ++i)
  {
    axes += dims[i] > 1 ? 1 : 0;
  }
  static const char* shapes[] = { "vertex", "line", "quad", "hexahedron" };
  return shapes[axes];
}

/// The cells, in the tack layout's IR: one entry.
void EmitCells(const viskores::cont::DataSet& ds, OutputBuilder& builder, conduit::Node& partition)
{
  const auto& cellSet = ds.GetCellSet();
  conduit::Node& cells = partition["cells"];
  cells.set(conduit::DataType::list());
  conduit::Node& entry = cells.append();

  using SingleType = viskores::cont::CellSetSingleType<>;
  using Explicit = viskores::cont::CellSetExplicit<>;

  int64_t dims[3];
  int64_t start[3];
  if (StructuredLayout(ds, dims, start))
  {
    entry["shape"] = StructuredShape(dims);
    entry["structured/dims"].set(dims, 3);
    entry["structured/start"].set(start, 3);
  }
  else if (cellSet.IsType<SingleType>())
  {
    auto c = cellSet.AsCellSet<SingleType>();
    const auto& conn = c.GetConnectivityArray(viskores::TopologyElementTagCell{},
                                              viskores::TopologyElementTagPoint{});
    Buffer rows =
      WrapBasicArray<viskores::Id>(viskores::cont::ArrayHandleBasic<viskores::Id>(conn));
    // A cell set without cells has no cell to ask for its shape: the entry
    // has typed empty connectivity and no shape (the writer takes it from
    // the partitions with cells).
    if (c.GetNumberOfCells() > 0)
    {
      entry["shape"] =
        ConvertCellShapeToString(internal::ConvertCellShapeFromViskores(c.GetCellShape(0)));
      const int corners = static_cast<int>(c.GetNumberOfPointsInCell(0));
      rows.NumValues /= static_cast<size_t>(corners);
      rows.NumComponents = corners;
    }
    builder.BindBuffer(entry, "connectivity", rows);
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
    entry["shape"] = "mixed";
    builder.BindBuffer(
      entry,
      "cell_types",
      WrapBasicArray<viskores::UInt8>(viskores::cont::ArrayHandleBasic<viskores::UInt8>(shapes)));
    builder.BindBuffer(
      entry,
      "offsets",
      WrapBasicArray<viskores::Id>(viskores::cont::ArrayHandleBasic<viskores::Id>(offsets)));
    builder.BindBuffer(
      entry,
      "connectivity",
      WrapBasicArray<viskores::Id>(viskores::cont::ArrayHandleBasic<viskores::Id>(conn)));
  }
  else
  {
    throw std::runtime_error("FromViskores: unsupported Viskores cell set type");
  }
}

/// The fields, in the tack layout's IR: point data H1 of order 1, cell data
/// L2 of order 0, whole-data-set fields whole_dataset; vtkGhostType the
/// points' or the cells' ghosts.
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
    const auto association = field.GetAssociation();
    if (association != viskores::cont::Field::Association::Points &&
        association != viskores::cont::Field::Association::Cells &&
        association != viskores::cont::Field::Association::WholeDataSet)
    {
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
    if (name == "vtkGhostType" && data.Type == DataType::UInt8 && data.NumComponents == 1 &&
        association != viskores::cont::Field::Association::WholeDataSet)
    {
      builder.BindBuffer(association == viskores::cont::Field::Association::Points
                           ? partition["geometry"]
                           : partition["cells"].child(0),
                         "ghosts",
                         data);
      continue;
    }
    conduit::Node& entry = partition["fields"].append();
    entry["name"] = name;
    if (association == viskores::cont::Field::Association::Points)
    {
      entry["space/family"] = "H1";
      entry["space/order"] = static_cast<conduit::int32>(1);
      builder.BindBuffer(entry, "values", data);
    }
    else if (association == viskores::cont::Field::Association::Cells)
    {
      entry["space/family"] = "L2";
      entry["space/order"] = static_cast<conduit::int32>(0);
      conduit::Node& blocks = entry["cell_blocks"];
      blocks.set(conduit::DataType::list());
      builder.BindBuffer(blocks.append(), "values", data);
    }
    else
    {
      entry["space/family"] = "whole_dataset";
      builder.BindBuffer(entry, "values", data);
    }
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
    EmitGeometry(ds, builder, partition);
    EmitCells(ds, builder, partition);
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
