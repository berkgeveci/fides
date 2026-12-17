//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/WriterPartition.h>

#include <fides/IRDecode.h>
#include <fides/OutputBuilder.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>

namespace fides
{
namespace internal
{

namespace
{

/// \c in as a buffer of \c T. The file stores explicit cell types as uint8
/// and vertex counts as int32, whatever integer type the producer used
/// (int64 comes naturally out of numpy); the same buffer when it already
/// has that type, an owned converted copy otherwise. An absent buffer stays
/// absent, and a typed empty one (no cells) becomes a typed empty \c T.
template <typename T>
Buffer AsIntegersOf(const Buffer& in, const std::string& what)
{
  if (!in.HasType() || in.Type == GetDataType<T>())
  {
    return in;
  }
  if (!in.IsValid())
  {
    return Buffer(nullptr, 0, in.NumComponents, GetDataType<T>());
  }
  const size_t count = in.NumValues * static_cast<size_t>(in.NumComponents);
  Buffer out = AllocateBuffer<T>(in.NumValues, in.NumComponents);
  T* dst = out.GetWritePointer<T>();
  auto convert = [&](const auto* src) {
    for (size_t i = 0; i < count; ++i)
    {
      const auto value = src[i];
      dst[i] = static_cast<T>(value);
      if (static_cast<decltype(value)>(dst[i]) != value || (value < 0) != (dst[i] < 0))
      {
        throw std::runtime_error("DataSetWriter: " + what + " holds the value " +
                                 std::to_string(value) + ", which the file format cannot store.");
      }
    }
  };
  switch (in.Type)
  {
    case DataType::Int8:
      convert(in.GetPointer<int8_t>());
      break;
    case DataType::Int16:
      convert(in.GetPointer<int16_t>());
      break;
    case DataType::Int32:
      convert(in.GetPointer<int32_t>());
      break;
    case DataType::Int64:
      convert(in.GetPointer<int64_t>());
      break;
    case DataType::UInt8:
      convert(in.GetPointer<uint8_t>());
      break;
    case DataType::UInt16:
      convert(in.GetPointer<uint16_t>());
      break;
    case DataType::UInt32:
      convert(in.GetPointer<uint32_t>());
      break;
    case DataType::UInt64:
      convert(in.GetPointer<uint64_t>());
      break;
    default:
      throw std::runtime_error("DataSetWriter: " + what + " must be an integer array.");
  }
  return out;
}

/// The array at \c parent[key], a leaf or a descriptor (computed), as a Buffer.
Buffer LayoutBuffer(const OutputBuilder& ir, const conduit::Node& parent, const std::string& key)
{
  return IsArrayDescriptor(parent, key) ? MaterializeArray(ir, parent, key)
                                        : BufferFromNode(ir, parent, key);
}

/// \c buffer as flat scalars (its tuples' components one after another).
Buffer Flat(Buffer buffer)
{
  buffer.NumValues *= static_cast<size_t>(buffer.NumComponents);
  buffer.NumComponents = 1;
  return buffer;
}

/// Buffers of one type and width joined end to end (copied), or the one
/// buffer itself.
Buffer Joined(const std::vector<Buffer>& parts)
{
  std::vector<const Buffer*> typed;
  for (const auto& part : parts)
  {
    if (part.HasType())
    {
      typed.push_back(&part);
    }
  }
  if (typed.empty())
  {
    return Buffer{};
  }
  if (typed.size() == 1)
  {
    return *typed.front();
  }
  size_t tuples = 0;
  for (const auto* part : typed)
  {
    if (part->Type != typed.front()->Type || part->NumComponents != typed.front()->NumComponents)
    {
      throw std::runtime_error("DataSetWriter: cell entries' arrays differ in type or width.");
    }
    tuples += part->NumValues;
  }
  const size_t width = static_cast<size_t>(typed.front()->NumComponents);
  const size_t element = SizeOfDataType(typed.front()->Type);
  std::shared_ptr<void> data(new char[std::max<size_t>(tuples * width * element, 1)],
                             [](void* p) { delete[] static_cast<char*>(p); });
  char* at = static_cast<char*>(data.get());
  for (const auto* part : typed)
  {
    const size_t bytes = part->NumValues * width * element;
    if (bytes > 0)
    {
      std::memcpy(at, part->Data.get(), bytes);
    }
    at += bytes;
  }
  return Buffer(data, tuples, typed.front()->NumComponents, typed.front()->Type);
}

/// Integers of any type, widened.
std::vector<int64_t> Int64s(const Buffer& buffer, const std::string& what)
{
  const Buffer wide = AsIntegersOf<int64_t>(buffer, what);
  std::vector<int64_t> result;
  if (wide.IsValid())
  {
    const int64_t* data = wide.GetPointer<int64_t>();
    result.assign(data, data + wide.NumValues * static_cast<size_t>(wide.NumComponents));
  }
  return result;
}

void TranslateGeometry(const OutputBuilder& ir, const conduit::Node& partition, PartitionInfo& pi)
{
  const conduit::Node& geometry = partition["geometry"];
  if (geometry.has_path("space/order") && geometry["space/order"].dtype().is_number() &&
      geometry["space/order"].to_int32() > 1)
  {
    throw std::runtime_error("DataSetWriter: a geometry of order above 1 (a curved mesh) cannot "
                             "be written yet.");
  }
  if (IsArrayDescriptor(geometry, "values"))
  {
    const conduit::Node& values = geometry["values"];
    const std::string kind = values["kind"].as_string();
    if (kind == "uniform" && !values.has_child("direction"))
    {
      // The origin is the partition's; TranslateCells moves it back to the
      // whole grid's by the start, as the file holds it.
      pi.Coordinates = PartitionInfo::CoordType::Uniform;
      int64_t dims[3];
      ReadInt64Triple(RequireChild(values, "dims"), dims);
      ReadFloat64Triple(RequireChild(values, "origin"), pi.Origin);
      ReadFloat64Triple(RequireChild(values, "spacing"), pi.Spacing);
      for (int i = 0; i < 3; ++i)
      {
        pi.Dims[i] = dims[i] > 0 ? static_cast<size_t>(dims[i]) : 0;
      }
      return;
    }
    if (kind == "cartesian" && RequireChild(values, "axes").number_of_children() == 3)
    {
      pi.Coordinates = PartitionInfo::CoordType::Rectilinear;
      pi.XCoords = LayoutBuffer(ir, values["axes"].child(0), "values");
      pi.YCoords = LayoutBuffer(ir, values["axes"].child(1), "values");
      pi.ZCoords = LayoutBuffer(ir, values["axes"].child(2), "values");
      return;
    }
  }
  pi.Coordinates = PartitionInfo::CoordType::Explicit;
  Buffer values = LayoutBuffer(ir, geometry, "values");
  if (values.IsTypedEmpty())
  {
    // No points: the writer drops the partition (rule 3).
    values.NumComponents = 3;
  }
  if (values.IsValid() && values.NumComponents == 1)
  {
    // A flat xyz stream is still Vec3 points.
    if (values.NumValues % 3 != 0)
    {
      throw std::runtime_error("DataSetWriter: the geometry's values are not a multiple of 3.");
    }
    values.NumValues /= 3;
    values.NumComponents = 3;
  }
  if (values.IsValid() && values.NumComponents != 3)
  {
    throw std::runtime_error("DataSetWriter: the geometry's values must have 3 components.");
  }
  pi.ExplicitCoords = values;
}

/// An entry's shape, or "" (an entry without cells may not know it).
std::string ShapeOf(const conduit::Node& entry)
{
  return entry.has_child("shape") ? entry["shape"].as_string() : std::string();
}

/// Polydata's kinds of cells, by the shape of their entries.
bool VariableShape(const std::string& shape)
{
  return shape == "poly_vertex" || shape == "polyline" || shape == "polygon" ||
    shape == "triangle_strip";
}

void TranslateCells(const OutputBuilder& ir, const conduit::Node& partition, PartitionInfo& pi)
{
  const conduit::Node& cells = partition["cells"];
  const conduit::index_t n = cells.number_of_children();
  for (conduit::index_t b = 0; b < n; ++b)
  {
    const conduit::Node& entry = cells.child(b);
    if (entry.has_child("boxes") || entry.has_child("refined"))
    {
      throw std::runtime_error("DataSetWriter: AMR boxes and octrees cannot be written yet.");
    }
  }
  if (n == 1 && cells.child(0).has_child("structured"))
  {
    const conduit::Node& grid = cells.child(0)["structured"];
    pi.Cells = PartitionInfo::CellType::Structured;
    int64_t dims[3];
    ReadInt64Triple(RequireChild(grid, "dims"), dims);
    if (grid.has_child("start"))
    {
      ReadInt64Triple(grid["start"], pi.Start);
    }
    if (pi.Coordinates == PartitionInfo::CoordType::Uniform)
    {
      // The file holds the whole grid's origin and each block's start.
      for (int i = 0; i < 3; ++i)
      {
        pi.Origin[i] -= static_cast<double>(pi.Start[i]) * pi.Spacing[i];
      }
    }
    else
    {
      for (int i = 0; i < 3; ++i)
      {
        pi.Dims[i] = dims[i] > 0 ? static_cast<size_t>(dims[i]) : 0;
      }
    }
    return;
  }
  bool variable = n == 0;
  for (conduit::index_t b = 0; b < n; ++b)
  {
    variable = variable || VariableShape(ShapeOf(cells.child(b)));
  }
  if (variable)
  {
    // vtkPolyData: an entry of each kind (no entry: no cells).
    pi.Cells = PartitionInfo::CellType::PolyData;
    for (conduit::index_t b = 0; b < n; ++b)
    {
      const conduit::Node& entry = cells.child(b);
      const std::string shape = ShapeOf(entry);
      Buffer offsets = Flat(LayoutBuffer(ir, entry, "offsets"));
      Buffer conn = Flat(LayoutBuffer(ir, entry, "connectivity"));
      if (offsets.NumValues < 2)
      {
        offsets = Buffer{};
        conn = Buffer{};
      }
      if (shape == "poly_vertex")
      {
        pi.PolyDataVertsOffsets = offsets;
        pi.PolyDataVertsConnectivity = conn;
      }
      else if (shape == "polyline")
      {
        pi.PolyDataLinesOffsets = offsets;
        pi.PolyDataLinesConnectivity = conn;
      }
      else if (shape == "polygon")
      {
        pi.PolyDataPolysOffsets = offsets;
        pi.PolyDataPolysConnectivity = conn;
      }
      else if (shape == "triangle_strip")
      {
        pi.PolyDataStripsOffsets = offsets;
        pi.PolyDataStripsConnectivity = conn;
      }
      else
      {
        throw std::runtime_error("DataSetWriter: polydata's kinds of cells cannot be written "
                                 "beside cells of shape '" +
                                 shape + "'.");
      }
    }
    return;
  }
  if (n == 1 && ShapeOf(cells.child(0)) != "mixed")
  {
    // Cells of one shape. An entry without cells may leave out its shape:
    // the schema takes it from the partitions with cells (rule 7 of the
    // write rules).
    const conduit::Node& entry = cells.child(0);
    pi.Cells = PartitionInfo::CellType::SingleType;
    const Buffer rows = LayoutBuffer(ir, entry, "connectivity");
    pi.SingleTypeConnectivity = Flat(rows);
    if (!ShapeOf(entry).empty())
    {
      pi.SingleCellShape = ConvertStringToCellShape(ShapeOf(entry));
      pi.VertsPerCell = rows.HasType() && rows.NumComponents > 1
        ? rows.NumComponents
        : GetCellShapeNumberOfPoints(pi.SingleCellShape);
    }
    return;
  }
  // VTK's explicit cells: one mixed entry, or several entries joined. The
  // file holds the cells' counts of points.
  pi.Cells = PartitionInfo::CellType::Explicit;
  std::vector<Buffer> types;
  std::vector<int64_t> counts;
  std::vector<Buffer> connectivity;
  bool any = false;
  for (conduit::index_t b = 0; b < n; ++b)
  {
    const conduit::Node& entry = cells.child(b);
    const std::string shape = ShapeOf(entry);
    const Buffer conn = LayoutBuffer(ir, entry, "connectivity");
    connectivity.push_back(Flat(conn));
    if (shape == "mixed")
    {
      const auto offsets = Int64s(LayoutBuffer(ir, entry, "offsets"), "cells/offsets");
      for (size_t c = 0; c + 1 < offsets.size(); ++c)
      {
        counts.push_back(offsets[c + 1] - offsets[c]);
      }
      types.push_back(
        AsIntegersOf<uint8_t>(LayoutBuffer(ir, entry, "cell_types"), "cells/cell_types"));
      any = any || offsets.size() > 1;
      continue;
    }
    const CellShape cellShape = ConvertStringToCellShape(shape);
    const int corners =
      conn.NumComponents > 1 ? conn.NumComponents : GetCellShapeNumberOfPoints(cellShape);
    const size_t cellCount =
      conn.HasType() ? conn.NumValues * static_cast<size_t>(conn.NumComponents) / corners : 0;
    Buffer own = AllocateBuffer<uint8_t>(cellCount);
    std::fill(own.GetWritePointer<uint8_t>(),
              own.GetWritePointer<uint8_t>() + cellCount,
              static_cast<uint8_t>(cellShape));
    types.push_back(own);
    counts.insert(counts.end(), cellCount, corners);
    any = any || cellCount > 0;
  }
  pi.ExplicitCellTypes = any ? Joined(types) : Buffer(nullptr, 0, 1, DataType::UInt8);
  Buffer numVerts = AllocateBuffer<int32_t>(counts.size());
  for (size_t c = 0; c < counts.size(); ++c)
  {
    numVerts.GetWritePointer<int32_t>()[c] = static_cast<int32_t>(counts[c]);
  }
  pi.ExplicitNumVerts = counts.empty() ? Buffer(nullptr, 0, 1, DataType::Int32) : numVerts;
  pi.ExplicitConnectivity = Joined(connectivity);
}

void TranslateFields(const OutputBuilder& ir, const conduit::Node& partition, PartitionInfo& pi)
{
  // Ghost marks are vtkGhostType arrays in the file.
  const Buffer pointGhosts = LayoutBuffer(ir, partition["geometry"], "ghosts");
  if (pointGhosts.HasType())
  {
    pi.Fields.push_back({ "vtkGhostType", FieldAssociation::Points, pointGhosts });
  }
  if (partition.has_child("cells"))
  {
    std::vector<Buffer> ghosts;
    const conduit::Node& cells = partition["cells"];
    for (conduit::index_t b = 0; b < cells.number_of_children(); ++b)
    {
      ghosts.push_back(LayoutBuffer(ir, cells.child(b), "ghosts"));
    }
    const Buffer cellGhosts = Joined(ghosts);
    if (cellGhosts.HasType())
    {
      pi.Fields.push_back({ "vtkGhostType", FieldAssociation::Cells, cellGhosts });
    }
  }
  if (!partition.has_child("fields"))
  {
    return;
  }
  const conduit::Node& fields = partition["fields"];
  for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
  {
    const conduit::Node& f = fields[k];
    FieldInfo info;
    info.Name = RequireChild(f, "name").as_string();
    const std::string family = RequireChild(RequireChild(f, "space"), "family").as_string();
    const int order = f.has_path("space/order") && f["space/order"].dtype().is_number()
      ? f["space/order"].to_int32()
      : -1;
    if (family == "whole_dataset")
    {
      info.Association = FieldAssociation::WholeDataSet;
      info.Data = LayoutBuffer(ir, f, "values");
    }
    else if (family == "points" || (family == "H1" && order <= 1))
    {
      info.Association = FieldAssociation::Points;
      info.Data = LayoutBuffer(ir, f, "values");
    }
    else if (family == "cells" || (family == "L2" && order <= 0))
    {
      info.Association = FieldAssociation::Cells;
      std::vector<Buffer> parts;
      if (f.has_child("cell_blocks"))
      {
        const conduit::Node& blocks = f["cell_blocks"];
        for (conduit::index_t b = 0; b < blocks.number_of_children(); ++b)
        {
          parts.push_back(LayoutBuffer(ir, blocks.child(b), "values"));
        }
      }
      info.Data = Joined(parts);
    }
    else
    {
      throw std::runtime_error("DataSetWriter: field '" + info.Name + "' is " + family +
                               " of order " + std::to_string(order) +
                               "; the writer writes point data (H1 of order 1), cell data (L2 "
                               "of order 0) and whole-data-set fields.");
    }
    pi.Fields.push_back(std::move(info));
  }
}

CellGridPartitionInfo TranslateCellGrid(const OutputBuilder& ir, const conduit::Node& cg)
{
  CellGridPartitionInfo out;
  const conduit::Node& cellTypes = RequireChild(cg, "cell_types");
  for (conduit::index_t i = 0; i < cellTypes.number_of_children(); ++i)
  {
    CellGridPartitionInfo::CellTypeEntry ct;
    ct.CellTypeName = RequireChild(cellTypes[i], "cell_type_name").as_string();
    ct.ShapeName = RequireChild(cellTypes[i], "shape_name").as_string();
    out.CellTypes.push_back(std::move(ct));
  }
  const conduit::Node& attrs = RequireChild(cg, "attributes");
  for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
  {
    const conduit::Node& a = attrs[j];
    CellGridPartitionInfo::Attribute attr;
    attr.Name = RequireChild(a, "name").as_string();
    attr.Space = RequireChild(a, "space").as_string();
    attr.Components = RequireChild(a, "components").to_int32();
    attr.IsShape = RequireChild(a, "is_shape").to_uint8() != 0;
    const conduit::Node& perTypes = RequireChild(a, "per_cell_type");
    for (conduit::index_t k = 0; k < perTypes.number_of_children(); ++k)
    {
      const conduit::Node& p = perTypes[k];
      CellGridPartitionInfo::AttributePerType pt;
      pt.CellTypeName = RequireChild(p, "cell_type_name").as_string();
      pt.FunctionSpace = RequireChild(p, "function_space").as_string();
      pt.Basis = RequireChild(p, "basis").as_string();
      pt.Order = RequireChild(p, "order").to_int32();
      pt.DOFSharing = RequireChild(p, "dof_sharing").as_string();
      pt.Offset = p.has_child("offset") ? p["offset"].to_int64() : 0;
      pt.Blanked = p.has_child("blanked") && p["blanked"].to_uint8() != 0;
      if (p.has_child("roles"))
      {
        const conduit::Node& roles = p["roles"];
        for (conduit::index_t r = 0; r < roles.number_of_children(); ++r)
        {
          const conduit::Node& role = roles.child(r);
          CellGridPartitionInfo::RoleArray ra;
          ra.Group = RequireChild(role, "group").as_string();
          ra.ArrayName = RequireChild(role, "array_name").as_string();
          ra.Data = BufferFromNode(ir, role, "data");
          pt.Roles[role.name()] = std::move(ra);
        }
      }
      attr.PerCellType.push_back(std::move(pt));
    }
    out.Attributes.push_back(std::move(attr));
  }
  return out;
}

} // anonymous namespace

std::vector<IRItem> ItemsFromIR(const OutputBuilder& ir)
{
  std::vector<IRItem> result;
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items"))
  {
    return result;
  }
  const conduit::Node& items = root["items"];
  for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
  {
    const conduit::Node& item = items[i];
    IRItem out;
    out.Name = item.has_child("name") ? item["name"].as_string() : std::string();
    if (item.has_child("partitions"))
    {
      const conduit::Node& partitions = item["partitions"];
      for (conduit::index_t j = 0; j < partitions.number_of_children(); ++j)
      {
        const conduit::Node& partition = partitions[j];
        if (partition.has_child("cell_grid"))
        {
          out.CellGrids.push_back(TranslateCellGrid(ir, partition["cell_grid"]));
          continue;
        }
        PartitionInfo pi;
        if (partition.has_child("coordinate_system") || partition.has_child("cell_set"))
        {
          throw std::runtime_error(
            "DataSetWriter: the partition has a coordinate_system or cell_set: fusion partitions "
            "cannot be written (they are read-only data models), and a data set's IR has "
            "geometry, cells and fields (docs/dev/tack-layout.md).");
        }
        if (!partition.has_child("geometry"))
        {
          // A partition without points has no data, and the writer drops it
          // (rule 3 of the write rules): pass it on as one without points.
          // One that has cells or fields all the same is a producer that
          // forgot its geometry, not an empty partition.
          if ((partition.has_child("cells") && partition["cells"].number_of_children() > 0) ||
              (partition.has_child("fields") && partition["fields"].number_of_children() > 0))
          {
            throw std::runtime_error(
              "DataSetWriter: partition has cells or fields but no geometry.");
          }
          pi.Coordinates = PartitionInfo::CoordType::Explicit;
          out.DataSets.push_back(std::move(pi));
          continue;
        }
        TranslateGeometry(ir, partition, pi);
        if (pi.NumberOfPoints() == 0)
        {
          out.DataSets.push_back(std::move(pi));
          continue;
        }
        if (!partition.has_child("cells"))
        {
          throw std::runtime_error("DataSetWriter: partition with points is missing cells.");
        }
        TranslateCells(ir, partition, pi);
        TranslateFields(ir, partition, pi);
        out.DataSets.push_back(std::move(pi));
      }
    }
    if (!out.DataSets.empty() && !out.CellGrids.empty())
    {
      throw std::runtime_error("DataSetWriter: item '" + out.Name +
                               "' mixes data set and cell grid partitions.");
    }
    result.push_back(std::move(out));
  }
  return result;
}

namespace
{
void AssemblyNodeFromConduit(const conduit::Node& in, AssemblyNode& out)
{
  out.Name = in.has_child("name") ? in["name"].as_string() : std::string();
  if (in.has_child("datasets"))
  {
    const conduit::Node& ds = in["datasets"];
    for (conduit::index_t i = 0; i < ds.number_of_children(); ++i)
    {
      out.Datasets.push_back(ds[i].as_string());
    }
  }
  if (in.has_child("children"))
  {
    const conduit::Node& ch = in["children"];
    for (conduit::index_t i = 0; i < ch.number_of_children(); ++i)
    {
      out.Children.emplace_back();
      AssemblyNodeFromConduit(ch[i], out.Children.back());
    }
  }
}
}

bool AssemblyFromIR(const OutputBuilder& ir, AssemblyNode& out)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("assembly") || root["assembly"].number_of_children() == 0)
  {
    return false;
  }
  out = AssemblyNode{};
  AssemblyNodeFromConduit(root["assembly"], out);
  return true;
}

} // namespace internal
} // namespace fides
