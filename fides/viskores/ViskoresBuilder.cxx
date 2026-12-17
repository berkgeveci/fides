//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/viskores/ViskoresBuilder.h>
#include <fides/viskores/internal/DataWrapHelper.h>
#include <fides/viskores/internal/FusionWorklets.h>
#include <fides/viskores/internal/GTCConnectivity.h>
#include <fides/viskores/internal/GXSynthesis.h>

#include <viskores/CellShape.h>
#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleCast.h>
#include <viskores/cont/ArrayHandleCounting.h>
#include <viskores/cont/ArrayHandleIndex.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/ArrayHandleSOA.h>
#include <viskores/cont/ArrayHandleStride.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/ArrayHandleView.h>
#include <viskores/cont/ArrayHandleXGCCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetExtrude.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/CoordinateSystem.h>
#include <viskores/cont/Invoker.h>
#include <viskores/filter/clean_grid/CleanGrid.h>

#include <array>
#include <cstring>
#include <stdexcept>
#include <string>

namespace fides
{

template <typename T>
viskores::cont::UnknownArrayHandle ViskoresBuilder::MakeViskoresArrayHandle(const Buffer& raw)
{
  size_t totalElements = raw.NumValues * static_cast<size_t>(raw.NumComponents);
  if (totalElements == 0)
  {
    // A typed empty buffer (a typed zero-length leaf of the IR): an empty
    // array of its type and component count, with no memory to share.
    viskores::cont::ArrayHandle<T> empty;
    if (raw.NumComponents > 1)
    {
      return viskores::cont::make_ArrayHandleRuntimeVec(raw.NumComponents, empty);
    }
    return empty;
  }

  // Viskores requires a mutable T*, const_cast is the only way to achieve it
  T* ptr = const_cast<T*>(raw.GetPointer<T>());

  // Allocate a copy of the shared_ptr itself on the heap (not the heavy data),
  // so that we increment the reference count of the underlying data buffer.
  auto* owner = new std::shared_ptr<void>(raw.Data);
  auto flatAH = viskores::cont::ArrayHandleBasic<T>(
    ptr,
    // Hide the heap-allocated shared_ptr behind a void* so Viskores can hold it
    static_cast<void*>(owner),
    static_cast<viskores::Id>(totalElements),
    // When Viskores is done with the array handle, it calls this deleter. We cast
    // back to shared_ptr<void>* and delete it, decrementing the reference count of
    // the underlying buffer.
    [](void* container) { delete static_cast<std::shared_ptr<void>*>(container); });

  if (raw.NumComponents > 1)
  {
    return viskores::cont::make_ArrayHandleRuntimeVec(raw.NumComponents, flatAH);
  }
  return flatAH;
}

viskores::cont::UnknownArrayHandle ViskoresBuilder::MakeHandle(const Buffer& raw)
{
  switch (raw.Type)
  {
    case DataType::Float32:
      return ViskoresBuilder::MakeViskoresArrayHandle<float>(raw);
    case DataType::Float64:
      return ViskoresBuilder::MakeViskoresArrayHandle<double>(raw);
    case DataType::Int8:
      return ViskoresBuilder::MakeViskoresArrayHandle<int8_t>(raw);
    case DataType::Int16:
      return ViskoresBuilder::MakeViskoresArrayHandle<int16_t>(raw);
    case DataType::Int32:
      return ViskoresBuilder::MakeViskoresArrayHandle<int32_t>(raw);
    case DataType::Int64:
      return ViskoresBuilder::MakeViskoresArrayHandle<int64_t>(raw);
    case DataType::UInt8:
      return ViskoresBuilder::MakeViskoresArrayHandle<uint8_t>(raw);
    case DataType::UInt16:
      return ViskoresBuilder::MakeViskoresArrayHandle<uint16_t>(raw);
    case DataType::UInt32:
      return ViskoresBuilder::MakeViskoresArrayHandle<uint32_t>(raw);
    case DataType::UInt64:
      return ViskoresBuilder::MakeViskoresArrayHandle<uint64_t>(raw);
    default:
      throw std::runtime_error("ViskoresBuilder::MakeHandle: unknown DataType");
  }
}

namespace
{

void ReadXYZBuffers(const OutputBuilder& ir,
                    const conduit::Node& coordNode,
                    Buffer& xBuf,
                    Buffer& yBuf,
                    Buffer& zBuf)
{
  xBuf = RequireBuffer(ir, coordNode, "x_values");
  yBuf = RequireBuffer(ir, coordNode, "y_values");
  zBuf = RequireBuffer(ir, coordNode, "z_values");
}

// Three per-axis or per-component buffers as one coordinate array:
// a cartesian product for rectilinear lattices, an SOA Vec3 otherwise.
template <typename T>
viskores::cont::UnknownArrayHandle MakeXYZCoordinates(const Buffer& xBuf,
                                                      const Buffer& yBuf,
                                                      const Buffer& zBuf,
                                                      bool cartesianProduct)
{
  using AH = viskores::cont::ArrayHandle<T>;
  auto x = ViskoresBuilder::MakeHandle(xBuf).template AsArrayHandle<AH>();
  auto y = ViskoresBuilder::MakeHandle(yBuf).template AsArrayHandle<AH>();
  auto z = ViskoresBuilder::MakeHandle(zBuf).template AsArrayHandle<AH>();
  if (cartesianProduct)
  {
    return viskores::cont::make_ArrayHandleCartesianProduct(x, y, z);
  }
  return viskores::cont::ArrayHandleSOA<viskores::Vec<T, 3>>{ x, y, z };
}

/// The planes of an XGC partition that this importer keeps, and whether its
/// cells wrap around the torus. The IR carries the blocks as the reader cut
/// them, with no decision made: with several blocks every block also holds
/// the next block's first plane, and the last block holds plane 0 again.
/// The data is periodic when the FUSION_PERIODIC_CELLSET option says so,
/// or by default when the data model declares it (cell_set/periodic) and
/// the stored planes cover the whole torus. The last block then keeps
/// plane 0; otherwise it drops it. Only a partition that is the whole
/// torus (a single block) has cells joining its last plane to its first.
struct XGCPlanes
{
  viskores::Id Owned = 0; // planes the IR holds for the block
  viskores::Id Kept = 0;  // planes this importer uses
  viskores::Id PointsPerPlane = 0;
  bool PeriodicCells = false;
};

XGCPlanes XGCPlanesOf(const conduit::Node& partition, const metadata::MetaData& selections)
{
  if (selections.Has(fides::keys::fusion::PLANE_INSERTION()) &&
      selections.Get<metadata::Size>(fides::keys::fusion::PLANE_INSERTION()).NumberOfItems > 0)
  {
    throw std::runtime_error(
      "XGC PLANE_INSERTION requires field-following interpolation and is not supported yet.");
  }
  const conduit::Node& cs = RequireChild(partition, "coordinate_system");
  XGCPlanes planes;
  planes.Owned = static_cast<viskores::Id>(RequireChild(cs, "num_planes_owned").to_int64());
  const auto stored = static_cast<viskores::Id>(RequireChild(cs, "num_stored_planes").to_int64());
  const auto total = static_cast<viskores::Id>(RequireChild(cs, "num_total_planes").to_int64());
  const auto start = static_cast<viskores::Id>(RequireChild(cs, "plane_start_id").to_int64());
  const auto blocks = RequireChild(cs, "num_blocks").to_int64();
  const auto rzValues = RequireChild(cs, "rz_values").dtype().number_of_elements();
  if (planes.Owned <= 0 || rzValues <= 0 || rzValues % 2 != 0)
  {
    throw std::runtime_error("Fides IR: " + cs.path() +
                             " needs a positive num_planes_owned and (r, z) pairs in rz_values.");
  }
  planes.PointsPerPlane = static_cast<viskores::Id>(rzValues / 2);

  bool periodic = false;
  if (selections.Has(fides::keys::fusion::FUSION_PERIODIC_CELLSET()))
  {
    periodic = selections.Get<metadata::Bool>(fides::keys::fusion::FUSION_PERIODIC_CELLSET()).Value;
  }
  else
  {
    const conduit::Node& cells = RequireChild(partition, "cell_set");
    const bool declared = !cells.has_child("periodic") || cells["periodic"].to_uint8() != 0;
    periodic = declared && stored == total;
  }
  const bool holdsPlaneZeroAgain = blocks > 1 && start + planes.Owned > stored;
  planes.Kept = holdsPlaneZeroAgain && !periodic ? planes.Owned - 1 : planes.Owned;
  planes.PeriodicCells = periodic && blocks == 1;
  return planes;
}

/// \c buffer cut to its first \c tuples tuples: a zero-copy prefix.
Buffer FirstTuples(Buffer buffer, viskores::Id tuples)
{
  if (static_cast<viskores::Id>(buffer.NumValues) > tuples)
  {
    buffer.NumValues = static_cast<size_t>(tuples);
  }
  return buffer;
}

// Extrude the shared RZ plane into this block's planes; field-following
// meshes are rotated by half a plane spacing (plane_offset).
template <typename T>
viskores::cont::UnknownArrayHandle MakeXGCCoordinates(const Buffer& flatRZ,
                                                      viskores::Id planesOwned,
                                                      viskores::Id totalPlanes,
                                                      viskores::Id planeStartId,
                                                      bool isCylindrical,
                                                      double planeOffset)
{
  auto rz = ViskoresBuilder::MakeHandle(flatRZ).AsArrayHandle<viskores::cont::ArrayHandle<T>>();
  auto coordinates = viskores::cont::make_ArrayHandleXGCCoordinates(
    rz, planesOwned, isCylindrical, totalPlanes, planeStartId);
  if (planeOffset == 0)
  {
    return coordinates;
  }
  const viskores::Float64 angle =
    planeOffset * viskores::TwoPi() / static_cast<viskores::Float64>(totalPlanes);
  viskores::cont::ArrayHandle<viskores::Vec<T, 3>> shifted;
  viskores::cont::Invoker invoke;
  invoke(viskores_internal::ShiftXGCCoordinates(angle, isCylindrical), coordinates, shifted);
  return shifted;
}

void MaterializeCoordinateSystem(const OutputBuilder& ir,
                                 const conduit::Node& partition,
                                 const XGCPlanes* xgc,
                                 viskores::cont::DataSet& dataSet)
{
  const conduit::Node& coordNode = partition["coordinate_system"];
  const std::string type = RequireChild(coordNode, "type").as_string();
  if (type == "fides/gtc")
  {
    // GTC points are SOA x/y/z of one plane-stacked mesh; the cell set and
    // any plane insertion follow in BuildGTC.
    Buffer xBuf, yBuf, zBuf;
    ReadXYZBuffers(ir, coordNode, xBuf, yBuf, zBuf);
    viskores::cont::UnknownArrayHandle result;
    if (xBuf.Type == DataType::Float32)
    {
      result = MakeXYZCoordinates<float>(xBuf, yBuf, zBuf, false);
    }
    else if (xBuf.Type == DataType::Float64)
    {
      result = MakeXYZCoordinates<double>(xBuf, yBuf, zBuf, false);
    }
    else
    {
      throw std::runtime_error(
        "ViskoresBuilder: fides/gtc coordinates require Float32 or Float64 buffers");
    }
    dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
    return;
  }
  if (type == "fides/xgc")
  {
    Buffer rz = BufferFromNode(ir, coordNode, "rz_values");
    if (!rz.IsValid())
    {
      throw std::runtime_error("ViskoresBuilder: fides/xgc coordinate_system is missing rz_values");
    }
    // The RZ plane is a flat interleaved (r, z) stream whatever component
    // count the producer declared.
    Buffer flat = rz;
    flat.NumValues *= static_cast<size_t>(flat.NumComponents);
    flat.NumComponents = 1;
    const viskores::Id planesOwned = xgc->Kept;
    const auto totalPlanes =
      static_cast<viskores::Id>(RequireChild(coordNode, "num_total_planes").to_int64());
    const auto planeStartId =
      static_cast<viskores::Id>(RequireChild(coordNode, "plane_start_id").to_int64());
    const bool isCylindrical = RequireChild(coordNode, "is_cylindrical").to_uint8() != 0;
    const double planeOffset =
      coordNode.has_child("plane_offset") ? coordNode["plane_offset"].to_float64() : 0.0;
    viskores::cont::UnknownArrayHandle result;
    if (flat.Type == DataType::Float32)
    {
      result = MakeXGCCoordinates<float>(
        flat, planesOwned, totalPlanes, planeStartId, isCylindrical, planeOffset);
    }
    else if (flat.Type == DataType::Float64)
    {
      result = MakeXGCCoordinates<double>(
        flat, planesOwned, totalPlanes, planeStartId, isCylindrical, planeOffset);
    }
    else
    {
      throw std::runtime_error(
        "ViskoresBuilder: fides/xgc coordinates require Float32 or Float64 rz_values");
    }
    dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
    return;
  }
  if (IsFusionType(type))
  {
    return; // completed later (GX: BuildGX)
  }
  if (type == "uniform")
  {
    int64_t dims[3];
    double origin[3];
    double spacing[3];
    ReadInt64Triple(RequireChild(coordNode, "dims"), dims);
    ReadFloat64Triple(RequireChild(coordNode, "origin"), origin);
    ReadFloat64Triple(RequireChild(coordNode, "spacing"), spacing);
    // Viskores works in local coordinates: fold the block start into the
    // global origin.
    int64_t start[3];
    ReadCellSetStart(partition["cell_set"], start);
    viskores::Vec3f localOrigin;
    for (int i = 0; i < 3; ++i)
    {
      localOrigin[i] =
        static_cast<viskores::FloatDefault>(origin[i] + spacing[i] * static_cast<double>(start[i]));
    }
    auto ah = viskores::cont::ArrayHandleUniformPointCoordinates(
      viskores::Id3(static_cast<viskores::Id>(dims[0]),
                    static_cast<viskores::Id>(dims[1]),
                    static_cast<viskores::Id>(dims[2])),
      localOrigin,
      viskores::Vec3f(static_cast<viskores::FloatDefault>(spacing[0]),
                      static_cast<viskores::FloatDefault>(spacing[1]),
                      static_cast<viskores::FloatDefault>(spacing[2])));
    dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", ah));
    return;
  }
  if (type == "rectilinear" || type == "composite")
  {
    Buffer xBuf, yBuf, zBuf;
    ReadXYZBuffers(ir, coordNode, xBuf, yBuf, zBuf);
    const bool cartesian = (type == "rectilinear");
    viskores::cont::UnknownArrayHandle result;
    if (xBuf.Type == DataType::Float32)
    {
      result = MakeXYZCoordinates<float>(xBuf, yBuf, zBuf, cartesian);
    }
    else if (xBuf.Type == DataType::Float64)
    {
      result = MakeXYZCoordinates<double>(xBuf, yBuf, zBuf, cartesian);
    }
    else
    {
      throw std::runtime_error("ViskoresBuilder: " + type +
                               " coordinates require Float32 or Float64 buffers");
    }
    dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
    return;
  }
  if (type == "array")
  {
    Buffer buf = BufferFromNode(ir, coordNode, "values");
    if (!buf.HasType())
    {
      throw std::runtime_error("ViskoresBuilder: array coordinate_system requires a values buffer");
    }
    if (!buf.IsValid())
    {
      // A partition without points: no Vec3 points.
      buf.NumValues = 0;
      buf.NumComponents = 3;
    }
    dataSet.AddCoordinateSystem(
      viskores::cont::CoordinateSystem("coords", ViskoresBuilder::MakeHandle(buf)));
    return;
  }
  throw std::runtime_error("ViskoresBuilder: unsupported coordinate_system type: " + type);
}

// Shallow-share the buffer when it already has the target value type,
// deep-copy cast otherwise.
template <typename T>
viskores::cont::ArrayHandle<T> AsArrayHandleOf(const Buffer& buf)
{
  viskores::cont::UnknownArrayHandle unknown = viskores::cont::ArrayHandle<T>{};
  unknown.CopyShallowIfPossible(ViskoresBuilder::MakeHandle(buf));
  return unknown.AsArrayHandle<viskores::cont::ArrayHandle<T>>();
}


void MaterializeCellSet(const OutputBuilder& ir,
                        const conduit::Node& partition,
                        const XGCPlanes* xgc,
                        viskores::cont::DataSet& dataSet)
{
  const conduit::Node& cellNode = partition["cell_set"];
  const std::string type = RequireChild(cellNode, "type").as_string();
  if (type == "fides/xgc")
  {
    Buffer conn = BufferFromNode(ir, cellNode, "connectivity");
    if (!conn.IsValid())
    {
      throw std::runtime_error("ViskoresBuilder: fides/xgc cell_set is missing connectivity");
    }
    if (RequireChild(cellNode, "num_planes").to_int64() != xgc->Owned)
    {
      throw std::runtime_error("Fides IR: " + cellNode.path() +
                               "/num_planes does not match the coordinate system's planes.");
    }
    const viskores::Id numPlanes = xgc->Kept;
    const bool periodic = xgc->PeriodicCells;
    const viskores::Id numCoords = dataSet.GetNumberOfPoints();
    if (numPlanes <= 0 || numCoords % numPlanes != 0)
    {
      throw std::runtime_error("XGC coordinates do not contain a whole number of planes.");
    }
    const viskores::Id ptsPerPlane = numCoords / numPlanes;
    viskores::cont::ArrayHandle<viskores::Int32> nextNode;
    nextNode.Allocate(ptsPerPlane);
    {
      auto portal = nextNode.WritePortal();
      for (viskores::Id pointId = 0; pointId < ptsPerPlane; ++pointId)
      {
        portal.Set(pointId, static_cast<viskores::Int32>(pointId));
      }
    }
    dataSet.SetCellSet(viskores::cont::CellSetExtrude(AsArrayHandleOf<viskores::Int32>(conn),
                                                      static_cast<viskores::Int32>(ptsPerPlane),
                                                      static_cast<viskores::Int32>(numPlanes),
                                                      nextNode,
                                                      periodic));
    return;
  }
  if (IsFusionType(type))
  {
    return; // completed later (GTC: BuildGTC; GX: BuildGX)
  }
  if (type == "structured")
  {
    int64_t dims[3];
    ReadInt64Triple(RequireChild(cellNode, "dims"), dims);
    int64_t start[3];
    const bool hasStart = cellNode.has_child("start");
    ReadCellSetStart(partition["cell_set"], start);
    if (dims[2] > 1)
    {
      viskores::cont::CellSetStructured<3> cellSet;
      cellSet.SetPointDimensions(viskores::Id3(dims[0], dims[1], dims[2]));
      if (hasStart)
      {
        cellSet.SetGlobalPointIndexStart(viskores::Id3(start[0], start[1], start[2]));
      }
      dataSet.SetCellSet(cellSet);
    }
    else if (dims[1] > 1)
    {
      viskores::cont::CellSetStructured<2> cellSet;
      cellSet.SetPointDimensions(viskores::Id2(dims[0], dims[1]));
      if (hasStart)
      {
        cellSet.SetGlobalPointIndexStart(viskores::Id2(start[0], start[1]));
      }
      dataSet.SetCellSet(cellSet);
    }
    else
    {
      viskores::cont::CellSetStructured<1> cellSet;
      cellSet.SetPointDimensions(dims[0]);
      if (hasStart)
      {
        cellSet.SetGlobalPointIndexStart(start[0]);
      }
      dataSet.SetCellSet(cellSet);
    }
    return;
  }
  if (type == "single_type")
  {
    Buffer connBuf = FlatBufferFromNode(ir, cellNode, "connectivity");
    viskores::cont::CellSetSingleType<> cellSet;
    if (!connBuf.IsValid())
    {
      // A partition with points but no cells: typed empty (or absent)
      // connectivity, and a shape and vertex count only when the producer
      // knew them. CellSetSingleType needs some shape with a non-zero vertex
      // count to hold no cells.
      viskores::UInt8 shapeId = viskores::CELL_SHAPE_VERTEX;
      int vpc = 1;
      if (cellNode.has_child("shape") && cellNode.has_child("verts_per_cell") &&
          cellNode["verts_per_cell"].to_int32() > 0)
      {
        shapeId = fides::internal::ConvertCellShapeToViskores(
          ConvertStringToCellShape(cellNode["shape"].as_string()));
        vpc = cellNode["verts_per_cell"].to_int32();
      }
      cellSet.Fill(
        dataSet.GetNumberOfPoints(), shapeId, vpc, viskores::cont::ArrayHandle<viskores::Id>{});
      dataSet.SetCellSet(cellSet);
      return;
    }
    CellShape shape = ConvertStringToCellShape(RequireChild(cellNode, "shape").as_string());
    const int vpc = RequireChild(cellNode, "verts_per_cell").to_int32();
    cellSet.Fill(dataSet.GetNumberOfPoints(),
                 fides::internal::ConvertCellShapeToViskores(shape),
                 vpc,
                 AsArrayHandleOf<viskores::Id>(connBuf));
    dataSet.SetCellSet(cellSet);
    return;
  }
  if (type == "explicit")
  {
    Buffer nVertsBuf = BufferFromNode(ir, cellNode, "number_of_vertices");
    Buffer connBuf = FlatBufferFromNode(ir, cellNode, "connectivity");
    const bool constantTypes =
      cellNode.has_child("cell_types") && cellNode["cell_types"].has_child("constant");
    if (!nVertsBuf.IsValid() &&
        (constantTypes || !BufferFromNode(ir, cellNode, "cell_types").IsValid()))
    {
      // A partition with points but no cells: no cell types and no vertex
      // counts (typed empty or absent), and so no connectivity.
      viskores::cont::CellSetExplicit<> cellSet;
      viskores::cont::ArrayHandle<viskores::Id> offsets;
      offsets.AllocateAndFill(1, 0);
      cellSet.Fill(dataSet.GetNumberOfPoints(),
                   viskores::cont::ArrayHandle<viskores::UInt8>{},
                   viskores::cont::ArrayHandle<viskores::Id>{},
                   offsets);
      dataSet.SetCellSet(cellSet);
      return;
    }
    if (!nVertsBuf.IsValid() || !connBuf.IsValid())
    {
      throw std::runtime_error(
        "ViskoresBuilder: explicit cell_set is missing number_of_vertices or connectivity");
    }
    auto nVerts = AsArrayHandleOf<viskores::IdComponent>(nVertsBuf);
    viskores::cont::ArrayHandle<viskores::Id> offsets;
    viskores::cont::Algorithm::ScanExtended(
      viskores::cont::make_ArrayHandleCast<viskores::Id>(nVerts), offsets);

    viskores::cont::ArrayHandle<viskores::UInt8> types;
    if (cellNode.has_child("cell_types") && cellNode["cell_types"].has_child("constant"))
    {
      if (!cellNode["cell_types"].has_child("value"))
      {
        throw std::runtime_error("ViskoresBuilder: explicit cell_set has cell_types/constant "
                                 "but no cell_types/value; the constant variant requires both.");
      }
      const auto value = static_cast<viskores::UInt8>(cellNode["cell_types/value"].to_int32());
      const viskores::Id nCells = static_cast<viskores::Id>(nVertsBuf.NumValues);
      types.Allocate(nCells);
      auto portal = types.WritePortal();
      for (viskores::Id i = 0; i < nCells; ++i)
      {
        portal.Set(i, value);
      }
    }
    else
    {
      Buffer typesBuf = BufferFromNode(ir, cellNode, "cell_types");
      if (!typesBuf.IsValid())
      {
        throw std::runtime_error("ViskoresBuilder: explicit cell_set is missing cell_types");
      }
      types = AsArrayHandleOf<viskores::UInt8>(typesBuf);
    }

    viskores::cont::CellSetExplicit<> cellSet;
    cellSet.Fill(
      dataSet.GetNumberOfPoints(), types, AsArrayHandleOf<viskores::Id>(connBuf), offsets);
    dataSet.SetCellSet(cellSet);
    return;
  }
  if (type == "polydata")
  {
    // Viskores has no native polydata; flattening the four roles into a
    // single CellSetExplicit (with strip expansion) is left as a
    // follow-up. Polydata reads through the VTK backend work.
    throw std::runtime_error("ViskoresBuilder: polydata is not yet supported by the Viskores "
                             "backend; use the VTK backend.");
  }
  throw std::runtime_error("ViskoresBuilder: unsupported cell_set type: " + type);
}

void MaterializeField(const OutputBuilder& ir,
                      const conduit::Node& fieldNode,
                      const XGCPlanes* xgc,
                      viskores::cont::DataSet& dataSet)
{
  const std::string name = RequireChild(fieldNode, "name").as_string();
  const FieldAssociation assoc =
    FieldAssociationFromString(RequireChild(fieldNode, "association").as_string());
  const auto viskoresAssoc = fides::internal::ConvertToViskoresFieldAssociation(assoc);

  if (fieldNode.has_child("components"))
  {
    // SOA-shaped field: K per-component buffers under components/[c]/values.
    const conduit::Node& comps = fieldNode["components"];
    const conduit::index_t K = comps.number_of_children();
    std::vector<Buffer> compBufs;
    compBufs.reserve(static_cast<size_t>(K));
    for (conduit::index_t c = 0; c < K; ++c)
    {
      Buffer cb = BufferFromNode(ir, comps.child(c), "values");
      if (!cb.IsValid())
      {
        return;
      }
      compBufs.push_back(std::move(cb));
    }
    if (compBufs.empty())
    {
      return;
    }
    auto trySOA = [&](auto sentinelT, auto sentinelN) -> bool {
      using T = decltype(sentinelT);
      constexpr int N = decltype(sentinelN)::value;
      if (static_cast<int>(K) != N || compBufs.front().Type != fides::GetDataType<T>())
      {
        return false;
      }
      viskores::cont::ArrayHandleSOA<viskores::Vec<T, N>> soa;
      for (int c = 0; c < N; ++c)
      {
        soa.SetArray(c, AsArrayHandleOf<T>(compBufs[static_cast<size_t>(c)]));
      }
      dataSet.AddField(viskores::cont::Field(name, viskoresAssoc, soa));
      return true;
    };
    if (trySOA(float{}, std::integral_constant<int, 2>{}) ||
        trySOA(float{}, std::integral_constant<int, 3>{}) ||
        trySOA(float{}, std::integral_constant<int, 4>{}) ||
        trySOA(double{}, std::integral_constant<int, 2>{}) ||
        trySOA(double{}, std::integral_constant<int, 3>{}) ||
        trySOA(double{}, std::integral_constant<int, 4>{}))
    {
      return;
    }
    throw std::runtime_error("ViskoresBuilder: SOA field '" + name +
                             "' has an unsupported component type or count");
  }

  Buffer buf = BufferFromNode(ir, fieldNode, "values");
  if (!buf.HasType())
  {
    return;
  }
  if (!buf.IsValid())
  {
    // A typed empty field is the field of a partition with no points (a
    // point field) or no cells (a cell field), or an empty whole-dataset
    // field: an empty array of its type. Where the partition has points
    // (cells), it holds no value for them, which is the same as no field.
    if ((assoc == FieldAssociation::Points && dataSet.GetNumberOfPoints() != 0) ||
        (assoc == FieldAssociation::Cells && dataSet.GetNumberOfCells() != 0))
    {
      return;
    }
  }
  if (xgc != nullptr && xgc->Kept != xgc->Owned && assoc == FieldAssociation::Points &&
      static_cast<viskores::Id>(buf.NumValues) == xgc->Owned * xgc->PointsPerPlane)
  {
    // A per-plane XGC field of a block whose last plane is dropped.
    buf = FirstTuples(buf, xgc->Kept * xgc->PointsPerPlane);
  }
  dataSet.AddField(viskores::cont::Field(name, viskoresAssoc, ViskoresBuilder::MakeHandle(buf)));
}


// --- Fusion post-processing -------------------------------------------------

/// Read the first value of a one-element whole-dataset field as an Id.
viskores::Id ReadFirstAsId(const viskores::cont::UnknownArrayHandle& uah)
{
  viskores::Id result = 0;
  uah.CastAndCallForTypes<viskores::TypeListBaseC, viskores::cont::StorageListBasic>(
    [&result](const auto& concrete) {
      result = static_cast<viskores::Id>(concrete.ReadPortal().Get(0));
    });
  return result;
}

size_t NumInsertPlanes(const metadata::MetaData& selections)
{
  if (selections.Has(fides::keys::fusion::PLANE_INSERTION()))
  {
    return selections.Get<metadata::Size>(fides::keys::fusion::PLANE_INSERTION()).NumberOfItems;
  }
  return 0;
}

bool SelectionFlag(const metadata::MetaData& selections, const fides::keys::KeyType& key)
{
  return selections.Has(key) && selections.Get<metadata::Bool>(key).Value;
}

/// Expand every point field of a plane-stacked mesh after plane insertion.
void ExpandPlaneInsertedFields(viskores::cont::DataSet& ds,
                               viskores::Id origPlanes,
                               viskores::Id ptsPerPlane,
                               viskores::Id numInsertPlanes)
{
  using FloatAH = viskores::cont::ArrayHandle<float>;
  using DoubleAH = viskores::cont::ArrayHandle<double>;
  if (numInsertPlanes <= 0)
  {
    return;
  }
  const viskores::Id totalPlanes = origPlanes * (1 + numInsertPlanes);
  const viskores::Id expected3DSize = origPlanes * ptsPerPlane;
  const viskores::Id expandedSize = totalPlanes * ptsPerPlane;
  viskores::cont::Invoker invoke;
  viskores_internal::PlaneInserterField planeInserter(origPlanes, ptsPerPlane, numInsertPlanes);
  viskores::IdComponent numFields = ds.GetNumberOfFields();
  for (viskores::IdComponent fi = 0; fi < numFields; ++fi)
  {
    auto field = ds.GetField(fi);
    if (field.GetAssociation() != viskores::cont::Field::Association::Points)
    {
      continue;
    }
    auto fieldArr = field.GetData();
    if (fieldArr.GetNumberOfValues() != expected3DSize)
    {
      continue;
    }
    if (fieldArr.IsType<FloatAH>())
    {
      FloatAH outArr;
      outArr.Allocate(expandedSize);
      invoke(planeInserter, fieldArr.AsArrayHandle<FloatAH>(), outArr);
      ds.AddPointField(field.GetName(), outArr);
    }
    else if (fieldArr.IsType<DoubleAH>())
    {
      DoubleAH outArr;
      outArr.Allocate(expandedSize);
      invoke(planeInserter, fieldArr.AsArrayHandle<DoubleAH>(), outArr);
      ds.AddPointField(field.GetName(), outArr);
    }
  }
}

/// GTC: insert planes into the SOA coordinates, compute the wedge cell
/// set from igrid / index_shift, expand fields and add optional R / Phi.
void BuildGTC(const OutputBuilder& ir,
              const conduit::Node& partition,
              viskores::cont::DataSet& ds,
              const metadata::MetaData& selections)
{
  using SOA32 = viskores::cont::ArrayHandleSOA<viskores::Vec3f_32>;
  using SOA64 = viskores::cont::ArrayHandleSOA<viskores::Vec3f_64>;

  const conduit::Node& cs = partition["cell_set"];
  Buffer igridBuf = BufferFromNode(ir, cs, "igrid");
  Buffer idxShiftBuf = BufferFromNode(ir, cs, "index_shift");
  if (!igridBuf.IsValid() || !idxShiftBuf.IsValid())
  {
    throw std::runtime_error("ViskoresBuilder: fides/gtc cell_set is missing igrid / index_shift");
  }
  // GTC data is periodic unless the FUSION_PERIODIC_CELLSET option says not.
  const bool isPeriodic = !selections.Has(fides::keys::fusion::FUSION_PERIODIC_CELLSET()) ||
    selections.Get<metadata::Bool>(fides::keys::fusion::FUSION_PERIODIC_CELLSET()).Value;
  const size_t numInsertPlanes = NumInsertPlanes(selections);
  const bool addR = SelectionFlag(selections, fides::keys::fusion::ADD_R_FIELD());
  const bool addPhi = SelectionFlag(selections, fides::keys::fusion::ADD_PHI_FIELD());

  if (!ds.HasField("num_planes") || !ds.HasField("num_pts_per_plane"))
  {
    throw std::runtime_error("num_planes and/or num_pts_per_plane not found.");
  }
  const viskores::Id origNumPlanes = ReadFirstAsId(ds.GetField("num_planes").GetData());
  const viskores::Id numPtsPerPlane = ReadFirstAsId(ds.GetField("num_pts_per_plane").GetData());
  const viskores::Id numPlanes = origNumPlanes * static_cast<viskores::Id>(1 + numInsertPlanes);

  // igrid is 1-based in the file.
  viskores::cont::ArrayHandle<int> igrid;
  viskores::cont::ArrayCopy(ViskoresBuilder::MakeHandle(igridBuf), igrid);
  {
    auto portal = igrid.WritePortal();
    for (viskores::Id k = 0; k < portal.GetNumberOfValues(); ++k)
    {
      portal.Set(k, portal.Get(k) - 1);
    }
  }
  viskores::cont::ArrayHandle<int> indexShift;
  viskores::cont::ArrayCopy(ViskoresBuilder::MakeHandle(idxShiftBuf), indexShift);

  auto coordData = ds.GetCoordinateSystem().GetData();
  if (numInsertPlanes > 0)
  {
    viskores_internal::PlaneInserter plnIns(
      origNumPlanes, numPtsPerPlane, static_cast<viskores::Id>(numInsertPlanes));
    viskores::cont::Invoker invoke;
    if (coordData.IsType<SOA32>())
    {
      SOA32 newCoords;
      newCoords.Allocate(numPlanes * numPtsPerPlane);
      invoke(plnIns, coordData.AsArrayHandle<SOA32>(), newCoords);
      coordData = newCoords;
    }
    else if (coordData.IsType<SOA64>())
    {
      SOA64 newCoords;
      newCoords.Allocate(numPlanes * numPtsPerPlane);
      invoke(plnIns, coordData.AsArrayHandle<SOA64>(), newCoords);
      coordData = newCoords;
    }
    else
    {
      throw std::runtime_error("ViskoresBuilder: unsupported GTC coordinates storage type");
    }
    ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", coordData));
  }

  std::vector<viskores::Id> connIds;
  viskores::Id numCoords = 0;
  if (coordData.IsType<SOA32>())
  {
    auto coords = coordData.AsArrayHandle<SOA32>();
    connIds = viskores_internal::ComputeGTCConnectivity(
      coords, igrid, indexShift, numPtsPerPlane, numPlanes, isPeriodic);
    numCoords = coords.GetNumberOfValues();
  }
  else if (coordData.IsType<SOA64>())
  {
    auto coords = coordData.AsArrayHandle<SOA64>();
    connIds = viskores_internal::ComputeGTCConnectivity(
      coords, igrid, indexShift, numPtsPerPlane, numPlanes, isPeriodic);
    numCoords = coords.GetNumberOfValues();
  }
  else
  {
    throw std::runtime_error("ViskoresBuilder: unsupported GTC coordinates storage type");
  }

  viskores::cont::CellSetSingleType<> cellSet;
  auto connIdsAH = viskores::cont::make_ArrayHandle(connIds, viskores::CopyFlag::On);
  cellSet.Fill(numCoords, viskores::CELL_SHAPE_WEDGE, 6, connIdsAH);
  ds.SetCellSet(cellSet);

  ExpandPlaneInsertedFields(
    ds, origNumPlanes, numPtsPerPlane, static_cast<viskores::Id>(numInsertPlanes));

  if (addR || addPhi)
  {
    viskores::cont::Invoker invoke;
    const auto& finalCoords = ds.GetCoordinateSystem().GetData();
    if (addR)
    {
      viskores::cont::ArrayHandle<viskores::Float32> var;
      invoke(viskores_internal::CalcRadius{}, finalCoords, var);
      ds.AddPointField("R", var);
    }
    if (addPhi)
    {
      viskores_internal::CalcPhi calcPhi(numPlanes, numPtsPerPlane);
      viskores::cont::ArrayHandle<viskores::Float32> var;
      invoke(calcPhi, finalCoords, var);
      ds.AddPointField("Phi", var);
    }
  }
}

/// GX: synthesize coordinates from Fourier amplitudes, add the Lambda
/// field and metadata fields, build quad cells, then clean the grid.
void BuildGX(const OutputBuilder& ir, const conduit::Node& partition, viskores::cont::DataSet& ds)
{
  using DoubleAH = viskores::cont::ArrayHandle<double>;
  using IdAH = viskores::cont::ArrayHandle<viskores::Id>;
  using IntAH = viskores::cont::ArrayHandle<int>;
  using Vec3AH = viskores::cont::ArrayHandle<viskores::Vec3f_64>;

  const conduit::Node& cs = partition["coordinate_system"];
  Buffer xmBuf = BufferFromNode(ir, cs, "xm_values");
  Buffer xnBuf = BufferFromNode(ir, cs, "xn_values");
  Buffer nfpBuf = BufferFromNode(ir, cs, "nfp_values");
  Buffer rmncBuf = BufferFromNode(ir, cs, "rmnc_values");
  Buffer zmnsBuf = BufferFromNode(ir, cs, "zmns_values");
  Buffer lmnsBuf = BufferFromNode(ir, cs, "lmns_values");
  if (!xmBuf.IsValid() || !xnBuf.IsValid() || !nfpBuf.IsValid() || !rmncBuf.IsValid() ||
      !zmnsBuf.IsValid() || !lmnsBuf.IsValid())
  {
    throw std::runtime_error(
      "ViskoresBuilder: fides/gx coordinate_system is missing amplitude/index buffers");
  }
  const bool fullTorus = RequireChild(cs, "full_torus").to_uint8() != 0;
  const bool thetaZeroMid = RequireChild(cs, "theta_zero_mid").to_uint8() != 0;
  const bool zetaZeroMid = RequireChild(cs, "zeta_zero_mid").to_uint8() != 0;
  const viskores::Id NumTheta = static_cast<viskores::Id>(RequireChild(cs, "num_theta").to_int64());
  const viskores::Id NumZeta = static_cast<viskores::Id>(RequireChild(cs, "num_zeta").to_int64());
  const int64_t surfMinIdxRaw = RequireChild(cs, "surface_min_idx").to_int64();
  const int64_t surfMaxIdxRaw = RequireChild(cs, "surface_max_idx").to_int64();

  if (!fullTorus)
  {
    throw std::runtime_error("ViskoresBuilder: GX only supports the full-torus case");
  }

  auto xm = ViskoresBuilder::MakeHandle(xmBuf).AsArrayHandle<DoubleAH>();
  auto xn = ViskoresBuilder::MakeHandle(xnBuf).AsArrayHandle<DoubleAH>();
  if (xm.GetNumberOfValues() != xn.GetNumberOfValues())
  {
    throw std::runtime_error("ViskoresBuilder: GX xm and xn must be the same size");
  }
  auto rmnc = ViskoresBuilder::MakeHandle(rmncBuf)
                .AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<double>>();
  auto zmns = ViskoresBuilder::MakeHandle(zmnsBuf)
                .AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<double>>();
  auto lmns = ViskoresBuilder::MakeHandle(lmnsBuf)
                .AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<double>>();
  if (rmnc.GetNumberOfValues() != zmns.GetNumberOfValues() ||
      rmnc.GetNumberOfValues() != lmns.GetNumberOfValues() ||
      rmnc.GetNumberOfComponents() != zmns.GetNumberOfComponents() ||
      rmnc.GetNumberOfComponents() != lmns.GetNumberOfComponents())
  {
    throw std::runtime_error("ViskoresBuilder: GX rmnc/zmns/lmns shape mismatch");
  }
  const viskores::Id numSurfacesAvailable = rmnc.GetNumberOfValues();

  // Surfaces [srfIdxMin, srfIdxMax) are synthesized; an unset bound (-1)
  // defaults to the first / one past the last surface in the file.
  const viskores::Id srfIdxMin = (surfMinIdxRaw < 0) ? 0 : static_cast<viskores::Id>(surfMinIdxRaw);
  const viskores::Id srfIdxMax =
    (surfMaxIdxRaw < 0) ? numSurfacesAvailable : static_cast<viskores::Id>(surfMaxIdxRaw);
  if (srfIdxMin > srfIdxMax || srfIdxMax > numSurfacesAvailable)
  {
    throw std::runtime_error("ViskoresBuilder: GX surface index range [" +
                             std::to_string(srfIdxMin) + ", " + std::to_string(srfIdxMax) +
                             ") is not within the " + std::to_string(numSurfacesAvailable) +
                             " surfaces available.");
  }
  const viskores::Id numSurfaces = srfIdxMax - srfIdxMin;

  const viskores::Id NFP = static_cast<viskores::Id>(
    ViskoresBuilder::MakeHandle(nfpBuf).AsArrayHandle<IntAH>().ReadPortal().Get(0));
  const auto z0 = viskores::Pi() / NFP;

  // Whole-dataset metadata fields visible to applications.
  auto addMeta = [&](const char* name, viskores::Id value) {
    ds.AddField(viskores::cont::make_Field(
      name, viskores::cont::Field::Association::WholeDataSet, &value, 1, viskores::CopyFlag::On));
  };
  addMeta("num_theta", NumTheta);
  addMeta("num_zeta", NumZeta);
  addMeta("nfp", NFP);
  addMeta("num_surfaces", numSurfaces);
  addMeta("surface_min_index", srfIdxMin);

  viskores::cont::ArrayHandleCounting<viskores::Float64> tax, zax;
  if (thetaZeroMid)
  {
    tax = viskores::cont::make_ArrayHandleCounting(
      -viskores::Pi(), viskores::Pi() / static_cast<double>(NumTheta - 1), NumTheta);
  }
  else
  {
    tax = viskores::cont::make_ArrayHandleCounting(
      0.0, viskores::TwoPi() / static_cast<double>(NumTheta - 1), NumTheta);
  }
  if (zetaZeroMid)
  {
    zax =
      viskores::cont::make_ArrayHandleCounting(-z0, z0 / static_cast<double>(NumZeta - 1), NumZeta);
  }
  else
  {
    zax = viskores::cont::make_ArrayHandleCounting(
      0.0, 2 * z0 / static_cast<double>(NumZeta - 1), NumZeta);
  }

  const viskores::Id numZetaTheta = NumZeta * NumTheta;
  const viskores::Id numAmplitudes = xm.GetNumberOfValues();

  viskores::cont::ArrayHandle<viskores::Float64> cosValuesBase, sinValuesBase, xValuesBase;
  cosValuesBase.Allocate(NumZeta * NumTheta * numAmplitudes);
  sinValuesBase.Allocate(NumZeta * NumTheta * numAmplitudes);
  xValuesBase.Allocate(NumZeta * NumTheta * numAmplitudes);
  auto cosValues = viskores::cont::make_ArrayHandleRuntimeVec(numAmplitudes, cosValuesBase);
  auto sinValues = viskores::cont::make_ArrayHandleRuntimeVec(numAmplitudes, sinValuesBase);
  auto xValues = viskores::cont::make_ArrayHandleRuntimeVec(numAmplitudes, xValuesBase);

  viskores::cont::Invoker invoke;
  viskores_internal::CalcCosSin calcCosSin(NumZeta, NumTheta, numAmplitudes);
  invoke(calcCosSin, zax, tax, xm, xn, cosValues, sinValues, xValues);

  Vec3AH RZLArray, XYZArrayGlobal;
  viskores::cont::ArrayHandle<viskores::Float64> LambdaArrayGlobal;
  RZLArray.Allocate(numZetaTheta);
  XYZArrayGlobal.Allocate(numSurfaces * numZetaTheta * NFP);
  LambdaArrayGlobal.Allocate(numSurfaces * numZetaTheta * NFP);

  const viskores::Id numPtsPerSrf = NumZeta * NumTheta * NFP;
  viskores::Id offset = 0;
  auto zn = viskores::cont::make_ArrayHandleCounting(
    0.0, viskores::TwoPi() / static_cast<double>(NFP), NFP);

  for (viskores::Id si = srfIdxMin; si < srfIdxMax; si++, offset += numPtsPerSrf)
  {
    viskores_internal::CalcRZL calcRZL(numAmplitudes, si);
    invoke(calcRZL, RZLArray, rmnc, zmns, lmns, cosValues, sinValues);

    auto XYZArray = viskores::cont::make_ArrayHandleView(XYZArrayGlobal, offset, numPtsPerSrf);
    auto LambdaArray =
      viskores::cont::make_ArrayHandleView(LambdaArrayGlobal, offset, numPtsPerSrf);

    viskores::cont::ArrayHandle<viskores::Float64> Phi_n;
    Vec3AH RZL_n;
    Phi_n.Allocate(NFP * NumZeta * NumTheta);
    RZL_n.Allocate(NFP * NumZeta * NumTheta);

    viskores_internal::CalcNFP calcNFP(NFP, NumZeta, NumTheta);
    invoke(calcNFP, RZLArray, zn, zax, Phi_n, RZL_n);

    viskores_internal::ConvertRZPhiToXYZ convertRZPhiToXYZ(NFP, NumZeta, NumTheta);
    invoke(convertRZPhiToXYZ, XYZArray, LambdaArray, Phi_n, RZL_n);
  }

  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coordinates", XYZArrayGlobal));
  ds.AddPointField("Lambda", LambdaArrayGlobal);

  // Quad cells per surface, then merge duplicate points / drop degenerate cells.
  const viskores::Id ptsPerPlane = NumTheta;
  const viskores::Id numPlanes = NumZeta * NFP;
  const viskores::Id numCellsPerSurface = (ptsPerPlane - 1) * (numPlanes - 1);
  const viskores::Id totNumCells = numSurfaces * numCellsPerSurface;

  viskores::cont::CellSetSingleType<> cellSet;
  IdAH connIds;
  viskores::cont::ArrayHandle<viskores::Id> surfaceIndices;
  connIds.Allocate(totNumCells * 4);
  cellSet.Fill(ds.GetNumberOfPoints(), viskores::CELL_SHAPE_QUAD, 4, connIds);
  viskores_internal::CalcGXCellSetConnIds connWorklet(numPlanes, NumTheta, srfIdxMin);
  invoke(connWorklet, cellSet, connIds, surfaceIndices);

  ds.SetCellSet(cellSet);
  ds.AddCellField("SurfaceIndex", surfaceIndices);

  viskores::filter::clean_grid::CleanGrid cleaner;
  cleaner.SetMergePoints(true);
  cleaner.SetCompactPointFields(false);
  cleaner.SetRemoveDegenerateCells(true);
  cleaner.SetTolerance(1e-6);
  ds = cleaner.Execute(ds);
}

// --- XGC completion --------------------------------------------------------

/// A 2D XGC field holds one plane; repeat it for every plane of the mesh.
struct SetPlaneField
{
  template <typename T>
  VISKORES_CONT void operator()(
    const viskores::cont::ArrayHandle<T, viskores::cont::StorageTagBasic>& array,
    viskores::cont::DataSet& dataSet,
    const std::string& fieldName,
    viskores::Id numberOfPlanes) const
  {
    dataSet.AddPointField(
      fieldName,
      viskores::cont::ArrayHandleStride<T>(
        array, array.GetNumberOfValues() * numberOfPlanes, 1, 0, array.GetNumberOfValues()));
  }
};

/// Interpolate a field-following XGC field (block planes plus one bounding
/// plane) onto the mesh points.
struct ApplyFieldFollowing
{
  template <typename T>
  VISKORES_CONT void operator()(
    const viskores::cont::ArrayHandle<T, viskores::cont::StorageTagBasic>& input,
    viskores::cont::DataSet& dataSet,
    const std::string& fieldName,
    const viskores::cont::ArrayHandle<viskores::Int32>& reverseIndices,
    const viskores::cont::ArrayHandle<viskores::Float64>& reverseWeights,
    const viskores::cont::ArrayHandle<viskores::Int32>& forwardIndices,
    const viskores::cont::ArrayHandle<viskores::Float64>& forwardWeights,
    viskores::Id numberOfPointsPerPlane,
    viskores::Id mappingWidth) const
  {
    viskores::cont::ArrayHandle<T> output;
    viskores::cont::Invoker invoke;
    invoke(viskores_internal::MapFieldFollowing(numberOfPointsPerPlane, mappingWidth),
           viskores::cont::ArrayHandleIndex(dataSet.GetNumberOfPoints()),
           input,
           reverseIndices,
           reverseWeights,
           forwardIndices,
           forwardWeights,
           output);
    dataSet.AddPointField(fieldName, output);
  }
};

/// Optional derived point fields on an XGC mesh: R, Phi and normalized Psi.
struct AddXGCDerivedFields
{
  template <typename T, typename S>
  VISKORES_CONT void operator()(const viskores::cont::ArrayHandle<T, S>& coordinates,
                                viskores::cont::DataSet& dataSet,
                                bool addR,
                                bool addPhi,
                                bool addPsi,
                                viskores::Id numberOfCoordinatePlanes,
                                viskores::Id numberOfPointsPerPlane,
                                viskores::Id planeStartId,
                                viskores::Float64 planeOffset) const
  {
    viskores::cont::Invoker invoke;
    if (addR)
    {
      viskores::cont::ArrayHandle<viskores::Float64> var;
      invoke(viskores_internal::CalcRadius{}, coordinates, var);
      dataSet.AddPointField("R", var);
    }
    if (addPhi)
    {
      viskores_internal::CalcPhi calcPhi(
        numberOfCoordinatePlanes, numberOfPointsPerPlane, planeStartId, planeOffset);
      viskores::cont::ArrayHandle<viskores::Float64> var;
      invoke(calcPhi, coordinates, var);
      dataSet.AddPointField("Phi", var);
    }
    if (addPsi)
    {
      viskores::Float64 psiX = dataSet.GetField("psi_x")
                                 .GetData()
                                 .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                                 .ReadPortal()
                                 .Get(0);
      auto psi = dataSet.GetField("PSI")
                   .GetData()
                   .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>();
      viskores::cont::ArrayHandle<viskores::Float64> var;
      var.Allocate(coordinates.GetNumberOfValues());
      viskores_internal::CalcPsi calcPsi(psiX, numberOfPointsPerPlane);
      invoke(calcPsi, psi, var);
      dataSet.AddPointField("Psi", var);
    }
  }
};

void BuildXGC(const OutputBuilder& ir,
              const conduit::Node& partition,
              const XGCPlanes& xgc,
              viskores::cont::DataSet& ds,
              const metadata::MetaData& selections)
{
  const conduit::Node& cs = partition["coordinate_system"];
  const viskores::Id planesOwned = xgc.Kept;
  const auto totalPlanes =
    static_cast<viskores::Id>(RequireChild(cs, "num_total_planes").to_int64());
  const auto planeStartId =
    static_cast<viskores::Id>(RequireChild(cs, "plane_start_id").to_int64());
  const double planeOffset = cs.has_child("plane_offset") ? cs["plane_offset"].to_float64() : 0.0;
  const viskores::Id numPoints = ds.GetNumberOfPoints();
  if (planesOwned <= 0 || numPoints % planesOwned != 0)
  {
    throw std::runtime_error("XGC coordinates do not contain a whole number of planes.");
  }
  const viskores::Id ptsPerPlane = numPoints / planesOwned;

  // The derived fields come first: Psi is computed from the one-plane PSI
  // array, which the loop below replaces with its per-plane expansion when
  // PSI is itself an xgc_field.
  const bool addR = SelectionFlag(selections, fides::keys::fusion::ADD_R_FIELD());
  const bool addPhi = SelectionFlag(selections, fides::keys::fusion::ADD_PHI_FIELD());
  const bool addPsi = SelectionFlag(selections, fides::keys::fusion::ADD_PSI_FIELD());
  if (addR || addPhi || addPsi)
  {
    using CoordinateTypes = viskores::List<viskores::Vec3f_32, viskores::Vec3f_64>;
    using CoordinateStorage =
      viskores::List<viskores::cont::StorageTagBasic, viskores::cont::StorageTagXGCCoordinates>;
    ds.GetCoordinateSystem().GetData().CastAndCallForTypes<CoordinateTypes, CoordinateStorage>(
      AddXGCDerivedFields{},
      ds,
      addR,
      addPhi,
      addPsi,
      totalPlanes,
      ptsPerPlane,
      planeStartId,
      planeOffset);
  }

  if (partition.has_child("fields"))
  {
    const conduit::Node& fields = partition["fields"];
    for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
    {
      const conduit::Node& fieldNode = fields[k];
      const std::string name = RequireChild(fieldNode, "name").as_string();
      if (fieldNode.has_child("xgc_2d") && fieldNode["xgc_2d"].to_uint8() != 0)
      {
        if (!ds.HasPointField(name))
        {
          continue;
        }
        auto arr = ds.GetField(name).GetData();
        const viskores::Id valuesPerPlane = arr.GetNumberOfValues();
        if (valuesPerPlane <= 0 || numPoints % valuesPerPlane != 0)
        {
          throw std::runtime_error("XGC 2D field size does not match the number of mesh points.");
        }
        arr.CastAndCallForTypes<viskores::TypeListScalarAll, viskores::cont::StorageListBasic>(
          SetPlaneField{}, ds, name, numPoints / valuesPerPlane);
      }
      else if (fieldNode.has_child("xgc_field_following") &&
               fieldNode["xgc_field_following"].to_uint8() != 0)
      {
        // The block's planes plus the bounding plane after them.
        Buffer input =
          FirstTuples(BufferFromNode(ir, fieldNode, "values"), (planesOwned + 1) * ptsPerPlane);
        const conduit::Node& mapping = RequireChild(fieldNode, "xgc_mapping");
        Buffer fwdIdx = BufferFromNode(ir, mapping, "forward_indices");
        Buffer fwdW = BufferFromNode(ir, mapping, "forward_weights");
        Buffer revIdx = BufferFromNode(ir, mapping, "reverse_indices");
        Buffer revW = BufferFromNode(ir, mapping, "reverse_weights");
        if (!input.IsValid())
        {
          throw std::runtime_error("Missing XGC input field for field-following mapping.");
        }
        if (!fwdIdx.IsValid() || !fwdW.IsValid() || !revIdx.IsValid() || !revW.IsValid())
        {
          throw std::runtime_error("Missing XGC field-following mapping arrays.");
        }
        if (fwdIdx.Type != DataType::Int32 || revIdx.Type != DataType::Int32 ||
            fwdW.Type != DataType::Float64 || revW.Type != DataType::Float64)
        {
          throw std::runtime_error(
            "XGC field-following eindex must be int32 and value must be float64.");
        }
        const viskores::Id expectedInputSize = (planesOwned + 1) * ptsPerPlane;
        if (static_cast<viskores::Id>(input.NumValues * input.NumComponents) != expectedInputSize)
        {
          throw std::runtime_error(
            "XGC field-following input does not contain both bounding planes.");
        }
        const viskores::Id mapSize = static_cast<viskores::Id>(fwdIdx.NumValues);
        if (mapSize != static_cast<viskores::Id>(fwdW.NumValues) ||
            mapSize != static_cast<viskores::Id>(revIdx.NumValues) ||
            mapSize != static_cast<viskores::Id>(revW.NumValues) || mapSize % ptsPerPlane != 0)
        {
          throw std::runtime_error(
            "XGC field-following mapping arrays have inconsistent dimensions.");
        }
        const viskores::Id mappingWidth = mapSize / ptsPerPlane;
        if (mappingWidth <= 0)
        {
          throw std::runtime_error("XGC field-following mapping width must be positive.");
        }
        const int32_t* fwd = fwdIdx.GetPointer<int32_t>();
        const int32_t* rev = revIdx.GetPointer<int32_t>();
        for (viskores::Id index = 0; index < mapSize; ++index)
        {
          if (fwd[index] < 1 || fwd[index] > ptsPerPlane || rev[index] < 1 ||
              rev[index] > ptsPerPlane)
          {
            throw std::runtime_error("XGC field-following eindex is outside the mesh.");
          }
        }
        Buffer flatInput = input;
        flatInput.NumValues *= static_cast<size_t>(flatInput.NumComponents);
        flatInput.NumComponents = 1;
        ViskoresBuilder::MakeHandle(flatInput)
          .CastAndCallForTypes<viskores::TypeListScalarAll, viskores::cont::StorageListBasic>(
            ApplyFieldFollowing{},
            ds,
            name,
            AsArrayHandleOf<viskores::Int32>(revIdx),
            AsArrayHandleOf<viskores::Float64>(revW),
            AsArrayHandleOf<viskores::Int32>(fwdIdx),
            AsArrayHandleOf<viskores::Float64>(fwdW),
            ptsPerPlane,
            mappingWidth);
      }
    }
  }
}

// --- The tack layout's IR (docs/dev/tack-layout.md) --------------------------

/// The array at \c parent[key], a leaf or a descriptor, as a Buffer (a
/// descriptor's values computed).
Buffer LayoutBuffer(const OutputBuilder& ir, const conduit::Node& parent, const std::string& key)
{
  return IsArrayDescriptor(parent, key) ? MaterializeArray(ir, parent, key)
                                        : BufferFromNode(ir, parent, key);
}

void LayoutGeometry(const OutputBuilder& ir,
                    const conduit::Node& geometry,
                    viskores::cont::DataSet& dataSet)
{
  if (geometry.has_path("space/order") && geometry["space/order"].dtype().is_number() &&
      geometry["space/order"].to_int32() > 1)
  {
    throw std::runtime_error("ViskoresBuilder: a geometry of order " +
                             std::to_string(geometry["space/order"].to_int32()) +
                             " (a curved mesh) is not representable in Viskores.");
  }
  if (IsArrayDescriptor(geometry, "values"))
  {
    const conduit::Node& values = geometry["values"];
    const std::string kind = values["kind"].as_string();
    if (kind == "uniform" && !values.has_child("direction"))
    {
      int64_t dims[3];
      double origin[3];
      double spacing[3];
      ReadInt64Triple(RequireChild(values, "dims"), dims);
      ReadFloat64Triple(RequireChild(values, "origin"), origin);
      ReadFloat64Triple(RequireChild(values, "spacing"), spacing);
      auto ah = viskores::cont::ArrayHandleUniformPointCoordinates(
        viskores::Id3(static_cast<viskores::Id>(dims[0]),
                      static_cast<viskores::Id>(dims[1]),
                      static_cast<viskores::Id>(dims[2])),
        viskores::Vec3f(static_cast<viskores::FloatDefault>(origin[0]),
                        static_cast<viskores::FloatDefault>(origin[1]),
                        static_cast<viskores::FloatDefault>(origin[2])),
        viskores::Vec3f(static_cast<viskores::FloatDefault>(spacing[0]),
                        static_cast<viskores::FloatDefault>(spacing[1]),
                        static_cast<viskores::FloatDefault>(spacing[2])));
      dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", ah));
      return;
    }
    if ((kind == "cartesian" || kind == "soa") &&
        RequireChild(values, kind == "cartesian" ? "axes" : "components").number_of_children() == 3)
    {
      const conduit::Node& parts = values[kind == "cartesian" ? "axes" : "components"];
      Buffer x = LayoutBuffer(ir, parts.child(0), "values");
      Buffer y = LayoutBuffer(ir, parts.child(1), "values");
      Buffer z = LayoutBuffer(ir, parts.child(2), "values");
      viskores::cont::UnknownArrayHandle result;
      if (x.Type == DataType::Float32 && y.Type == x.Type && z.Type == x.Type)
      {
        result = MakeXYZCoordinates<float>(x, y, z, kind == "cartesian");
      }
      else if (x.Type == DataType::Float64 && y.Type == x.Type && z.Type == x.Type)
      {
        result = MakeXYZCoordinates<double>(x, y, z, kind == "cartesian");
      }
      if (result.IsValid())
      {
        dataSet.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
        return;
      }
    }
  }
  Buffer buf = LayoutBuffer(ir, geometry, "values");
  if (!buf.HasType())
  {
    throw std::runtime_error("ViskoresBuilder: the geometry has no values.");
  }
  if (!buf.IsValid())
  {
    // A partition without points: no Vec3 points.
    buf.NumValues = 0;
    buf.NumComponents = 3;
  }
  dataSet.AddCoordinateSystem(
    viskores::cont::CoordinateSystem("coords", ViskoresBuilder::MakeHandle(buf)));
}

/// Values of \c type as int64.
std::vector<int64_t> AsInt64(const Buffer& buffer)
{
  std::vector<int64_t> result(buffer.NumValues * static_cast<size_t>(buffer.NumComponents));
  auto copy = [&](auto sentinel) {
    using T = decltype(sentinel);
    const T* data = static_cast<const T*>(buffer.Data.get());
    for (size_t i = 0; i < result.size(); ++i)
    {
      result[i] = static_cast<int64_t>(data[i]);
    }
  };
  switch (buffer.Type)
  {
    case DataType::Int8:
      copy(int8_t{});
      break;
    case DataType::Int16:
      copy(int16_t{});
      break;
    case DataType::Int32:
      copy(int32_t{});
      break;
    case DataType::Int64:
      copy(int64_t{});
      break;
    case DataType::UInt8:
      copy(uint8_t{});
      break;
    case DataType::UInt16:
      copy(uint16_t{});
      break;
    case DataType::UInt32:
      copy(uint32_t{});
      break;
    case DataType::UInt64:
      copy(uint64_t{});
      break;
    default:
      throw std::runtime_error("ViskoresBuilder: cell arrays must be integers.");
  }
  return result;
}

void LayoutCells(const OutputBuilder& ir,
                 const conduit::Node& cells,
                 viskores::cont::DataSet& dataSet)
{
  const viskores::Id numPoints = dataSet.GetNumberOfPoints();
  const conduit::index_t entries = cells.number_of_children();
  if (entries == 1)
  {
    const conduit::Node& entry = cells.child(0);
    const std::string shape = entry.has_child("shape") ? entry["shape"].as_string() : "";
    if (shape.empty())
    {
      // An entry without cells and without a shape: CellSetSingleType needs
      // some shape with a non-zero vertex count to hold no cells.
      viskores::cont::CellSetSingleType<> cellSet;
      cellSet.Fill(
        numPoints, viskores::CELL_SHAPE_VERTEX, 1, viskores::cont::ArrayHandle<viskores::Id>{});
      dataSet.SetCellSet(cellSet);
      return;
    }
    if (entry.has_child("structured"))
    {
      int64_t dims[3];
      int64_t start[3] = { 0, 0, 0 };
      ReadInt64Triple(RequireChild(RequireChild(entry, "structured"), "dims"), dims);
      if (entry.has_path("structured/start"))
      {
        ReadInt64Triple(entry["structured/start"], start);
      }
      if (dims[2] > 1)
      {
        viskores::cont::CellSetStructured<3> cellSet;
        cellSet.SetPointDimensions(viskores::Id3(dims[0], dims[1], dims[2]));
        cellSet.SetGlobalPointIndexStart(viskores::Id3(start[0], start[1], start[2]));
        dataSet.SetCellSet(cellSet);
      }
      else if (dims[1] > 1)
      {
        viskores::cont::CellSetStructured<2> cellSet;
        cellSet.SetPointDimensions(viskores::Id2(dims[0], dims[1]));
        cellSet.SetGlobalPointIndexStart(viskores::Id2(start[0], start[1]));
        dataSet.SetCellSet(cellSet);
      }
      else
      {
        viskores::cont::CellSetStructured<1> cellSet;
        cellSet.SetPointDimensions(dims[0]);
        cellSet.SetGlobalPointIndexStart(start[0]);
        dataSet.SetCellSet(cellSet);
      }
      return;
    }
    if (entry.has_child("refined") || entry.has_child("boxes"))
    {
      throw std::runtime_error("ViskoresBuilder: octrees and AMR boxes are not read yet.");
    }
    if (shape != "mixed" && entry.has_child("connectivity") && !entry.has_child("offsets"))
    {
      Buffer conn = LayoutBuffer(ir, entry, "connectivity");
      const int corners = conn.NumComponents > 1
        ? conn.NumComponents
        : GetCellShapeNumberOfPoints(ConvertStringToCellShape(shape));
      conn.NumValues *= static_cast<size_t>(conn.NumComponents);
      conn.NumComponents = 1;
      viskores::cont::CellSetSingleType<> cellSet;
      cellSet.Fill(numPoints,
                   fides::internal::ConvertCellShapeToViskores(ConvertStringToCellShape(shape)),
                   corners,
                   AsArrayHandleOf<viskores::Id>(conn));
      dataSet.SetCellSet(cellSet);
      return;
    }
  }
  // Any other cells: one explicit cell set over every entry (types and
  // offsets made for entries of one shape).
  std::vector<uint8_t> types;
  std::vector<int64_t> offsets{ 0 };
  std::vector<int64_t> connectivity;
  for (conduit::index_t b = 0; b < entries; ++b)
  {
    const conduit::Node& entry = cells.child(b);
    const std::string shape = RequireChild(entry, "shape").as_string();
    if (entry.has_child("structured") || entry.has_child("boxes"))
    {
      throw std::runtime_error("ViskoresBuilder: a structured entry beside other cells.");
    }
    if (shape == "poly_vertex" || shape == "polyline" || shape == "polygon" ||
        shape == "triangle_strip")
    {
      throw std::runtime_error("ViskoresBuilder: polydata is not yet supported by the Viskores "
                               "backend; use the VTK backend.");
    }
    const Buffer connBuf = LayoutBuffer(ir, entry, "connectivity");
    const auto conn = connBuf.HasType() ? AsInt64(connBuf) : std::vector<int64_t>{};
    const int64_t base = offsets.back();
    connectivity.insert(connectivity.end(), conn.begin(), conn.end());
    if (shape == "mixed")
    {
      const auto own = AsInt64(LayoutBuffer(ir, entry, "offsets"));
      const auto ownTypes = AsInt64(LayoutBuffer(ir, entry, "cell_types"));
      for (size_t c = 0; c + 1 < own.size(); ++c)
      {
        offsets.push_back(base + own[c + 1]);
        types.push_back(static_cast<uint8_t>(ownTypes.at(c)));
      }
      continue;
    }
    const auto shapeId = static_cast<uint8_t>(
      fides::internal::ConvertCellShapeToViskores(ConvertStringToCellShape(shape)));
    const auto corners = static_cast<size_t>(std::max(connBuf.NumComponents, 1));
    for (size_t c = 0; c < conn.size() / corners; ++c)
    {
      offsets.push_back(base + static_cast<int64_t>((c + 1) * corners));
      types.push_back(shapeId);
    }
  }
  viskores::cont::CellSetExplicit<> cellSet;
  cellSet.Fill(numPoints,
               viskores::cont::make_ArrayHandle(types, viskores::CopyFlag::On),
               viskores::cont::make_ArrayHandleCast<viskores::Id>(
                 viskores::cont::make_ArrayHandle(connectivity, viskores::CopyFlag::On)),
               viskores::cont::make_ArrayHandleCast<viskores::Id>(
                 viskores::cont::make_ArrayHandle(offsets, viskores::CopyFlag::On)));
  dataSet.SetCellSet(cellSet);
}

/// Cell entries' arrays at \c key (cell_blocks/[b]/key or cells/[b]/key)
/// as one buffer: the entry's own when there is one, joined (copied)
/// otherwise.
Buffer JoinedPerEntry(const OutputBuilder& ir, const conduit::Node& entries, const std::string& key)
{
  std::vector<Buffer> parts;
  for (conduit::index_t b = 0; b < entries.number_of_children(); ++b)
  {
    const Buffer part = LayoutBuffer(ir, entries.child(b), key);
    if (part.HasType())
    {
      parts.push_back(part);
    }
  }
  if (parts.empty())
  {
    return Buffer{};
  }
  if (parts.size() == 1)
  {
    return parts.front();
  }
  size_t tuples = 0;
  for (const auto& part : parts)
  {
    tuples += part.NumValues;
  }
  const size_t width = static_cast<size_t>(parts.front().NumComponents);
  const size_t element = SizeOfDataType(parts.front().Type);
  std::shared_ptr<void> data(new char[tuples * width * element],
                             [](void* p) { delete[] static_cast<char*>(p); });
  char* at = static_cast<char*>(data.get());
  for (const auto& part : parts)
  {
    const size_t bytes = part.NumValues * width * element;
    if (bytes > 0)
    {
      std::memcpy(at, part.Data.get(), bytes);
    }
    at += bytes;
  }
  return Buffer(data, tuples, parts.front().NumComponents, parts.front().Type, MemorySpace::Host);
}

void LayoutField(const OutputBuilder& ir,
                 const conduit::Node& field,
                 viskores::cont::DataSet& dataSet)
{
  const std::string name = RequireChild(field, "name").as_string();
  const std::string family = RequireChild(RequireChild(field, "space"), "family").as_string();
  const bool hasOrder = field.has_path("space/order") && field["space/order"].dtype().is_number();
  const int order = hasOrder ? field["space/order"].to_int32() : -1;
  FieldAssociation assoc;
  Buffer buf;
  if (family == "whole_dataset")
  {
    assoc = FieldAssociation::WholeDataSet;
    buf = LayoutBuffer(ir, field, "values");
  }
  else if (family == "points" || (family == "H1" && order <= 1 && !field.has_child("cell_blocks")))
  {
    assoc = FieldAssociation::Points;
    buf = LayoutBuffer(ir, field, "values");
  }
  else if (family == "cells" || (family == "L2" && order <= 0))
  {
    assoc = FieldAssociation::Cells;
    if (!field.has_child("cell_blocks"))
    {
      return;
    }
    buf = JoinedPerEntry(ir, field["cell_blocks"], "values");
  }
  else
  {
    throw std::runtime_error("ViskoresBuilder: field '" + name + "' is " + family + " of order " +
                             std::to_string(order) +
                             "; Viskores reads point data (H1 of order 1) and cell data (L2 of "
                             "order 0).");
  }
  if (!buf.HasType())
  {
    return;
  }
  if (!buf.IsValid() &&
      ((assoc == FieldAssociation::Points && dataSet.GetNumberOfPoints() != 0) ||
       (assoc == FieldAssociation::Cells && dataSet.GetNumberOfCells() != 0)))
  {
    return; // a typed empty field where there are values: no field
  }
  dataSet.AddField(viskores::cont::Field(name,
                                         fides::internal::ConvertToViskoresFieldAssociation(assoc),
                                         ViskoresBuilder::MakeHandle(buf)));
}

/// A partition of the tack layout's IR, which every model but the fusion
/// types and cell grids gives.
viskores::cont::DataSet MaterializeLayoutPartition(const OutputBuilder& ir,
                                                   const conduit::Node& partition)
{
  viskores::cont::DataSet ds;
  LayoutGeometry(ir, partition["geometry"], ds);
  if (partition.has_child("cells"))
  {
    LayoutCells(ir, partition["cells"], ds);
  }
  // Ghost marks, as VTK's vtkGhostType arrays.
  const Buffer pointGhosts = LayoutBuffer(ir, partition["geometry"], "ghosts");
  if (pointGhosts.IsValid())
  {
    ds.AddPointField("vtkGhostType", ViskoresBuilder::MakeHandle(pointGhosts));
  }
  if (partition.has_child("cells"))
  {
    const Buffer cellGhosts = JoinedPerEntry(ir, partition["cells"], "ghosts");
    if (cellGhosts.IsValid())
    {
      ds.AddCellField("vtkGhostType", ViskoresBuilder::MakeHandle(cellGhosts));
    }
  }
  if (partition.has_child("fields"))
  {
    const conduit::Node& fields = partition["fields"];
    for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
    {
      LayoutField(ir, fields.child(k), ds);
    }
  }
  return ds;
}

viskores::cont::DataSet MaterializePartition(const OutputBuilder& ir,
                                             const conduit::Node& partition,
                                             const metadata::MetaData& selections)
{
  if (partition.has_child("geometry"))
  {
    return MaterializeLayoutPartition(ir, partition);
  }
  if (partition.has_child("cell_grid"))
  {
    throw std::runtime_error("ViskoresBuilder: cell_grid partitions are not representable in "
                             "Viskores. Materialize this dataset on the VTK side (vtkCellGrid).");
  }
  viskores::cont::DataSet ds;
  const std::string coordType = partition.has_path("coordinate_system/type")
    ? partition["coordinate_system/type"].as_string()
    : std::string();
  XGCPlanes xgcPlanes;
  const XGCPlanes* xgc = nullptr;
  if (coordType == "fides/xgc")
  {
    xgcPlanes = XGCPlanesOf(partition, selections);
    xgc = &xgcPlanes;
  }
  if (partition.has_child("coordinate_system"))
  {
    MaterializeCoordinateSystem(ir, partition, xgc, ds);
  }
  if (partition.has_child("cell_set"))
  {
    MaterializeCellSet(ir, partition, xgc, ds);
  }
  if (partition.has_child("fields"))
  {
    const conduit::Node& fields = partition["fields"];
    for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
    {
      MaterializeField(ir, fields[k], xgc, ds);
    }
  }

  // Fusion completion (needs the fields above: GTC reads num_planes /
  // num_pts_per_plane, GX's CleanGrid must see every field).
  const std::string cellType =
    partition.has_path("cell_set/type") ? partition["cell_set/type"].as_string() : std::string();
  if (coordType == "fides/gx")
  {
    BuildGX(ir, partition, ds);
  }
  else if (cellType == "fides/gtc")
  {
    BuildGTC(ir, partition, ds, selections);
  }
  else if (xgc != nullptr)
  {
    BuildXGC(ir, partition, *xgc, ds, selections);
  }
  return ds;
}

} // anonymous namespace

ViskoresBuilder::ViskoresBuilder(const OutputBuilder& ir, const metadata::MetaData& selections)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items"))
  {
    return;
  }
  const conduit::Node& items = root["items"];
  for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
  {
    const conduit::Node& item = items[i];
    this->ItemNames.push_back(item.has_child("name") ? item["name"].as_string() : std::string());
    this->ItemDataSets.emplace_back();
    if (!item.has_child("partitions"))
    {
      continue;
    }
    const conduit::Node& partitions = item["partitions"];
    for (conduit::index_t j = 0; j < partitions.number_of_children(); ++j)
    {
      this->ItemDataSets.back().push_back(MaterializePartition(ir, partitions[j], selections));
    }
  }
}

bool ViskoresBuilder::IsMultiItem() const
{
  return this->ItemNames.size() > 1 ||
    (this->ItemNames.size() == 1 && !this->ItemNames.front().empty());
}

std::vector<viskores::cont::DataSet>& ViskoresBuilder::GetDataSets(size_t item)
{
  if (item >= this->ItemDataSets.size())
  {
    this->Empty.clear();
    return this->Empty;
  }
  return this->ItemDataSets[item];
}

viskores::cont::PartitionedDataSet ViskoresBuilder::GetResult(size_t item) const
{
  if (item >= this->ItemDataSets.size())
  {
    return viskores::cont::PartitionedDataSet();
  }
  return viskores::cont::PartitionedDataSet(this->ItemDataSets[item]);
}

std::vector<viskores::cont::PartitionedDataSet> ViskoresBuilder::GetResultCollection() const
{
  std::vector<viskores::cont::PartitionedDataSet> result;
  result.reserve(this->ItemDataSets.size());
  for (const auto& datasets : this->ItemDataSets)
  {
    result.emplace_back(datasets);
  }
  return result;
}

} // namespace fides
