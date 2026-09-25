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

#include <fides/OutputBuilder.h>

#include <cstdint>
#include <stdexcept>
#include <string>

namespace fides
{
namespace internal
{

namespace
{

const conduit::Node& Require(const conduit::Node& node,
                             const std::string& key,
                             const std::string& context)
{
  if (!node.has_child(key))
  {
    throw std::runtime_error("DataSetWriter: IR is missing required key '" + key +
                             "' (context: " + context + ").");
  }
  return node[key];
}

/// The first three values of a numeric leaf, read with the layout the
/// leaf declares. Conduit leaves can be strided (a numpy slice) or in a
/// byte order other than the machine's; indexing the raw pointer as a
/// native contiguous array would read the wrong values.
template <typename T>
void ReadTripleValues(const conduit::Node& node, T out[3])
{
  const conduit::DataType& dt = node.dtype();
  if (dt.stride() == dt.element_bytes() && dt.endianness_matches_machine())
  {
    const T* p = static_cast<const T*>(node.element_ptr(0));
    out[0] = p[0];
    out[1] = p[1];
    out[2] = p[2];
    return;
  }
  conduit::Node compact;
  node.compact_to(compact);
  if (!compact.dtype().endianness_matches_machine())
  {
    compact.endian_swap_to_machine_default();
  }
  const T* p = static_cast<const T*>(compact.element_ptr(0));
  out[0] = p[0];
  out[1] = p[1];
  out[2] = p[2];
}

void ReadInt64Triple(const conduit::Node& node, const char* context, int64_t out[3])
{
  if (!node.dtype().is_int64() || node.dtype().number_of_elements() < 3)
  {
    throw std::runtime_error(std::string("DataSetWriter: ") + context +
                             " expected an int64 triple but got Conduit dtype " +
                             node.dtype().name() + ".");
  }
  ReadTripleValues(node, out);
}

void ReadDoubleTriple(const conduit::Node& node, const char* context, double out[3])
{
  if (!node.dtype().is_float64() || node.dtype().number_of_elements() < 3)
  {
    throw std::runtime_error(std::string("DataSetWriter: ") + context +
                             " expected a float64 triple but got Conduit dtype " +
                             node.dtype().name() + ".");
  }
  ReadTripleValues(node, out);
}

/// Connectivity is a flat index stream to the writer. A reader may hand
/// it back as [cells, verts-per-cell] tuples (a 2-D variable read as a
/// vector); flatten that so the element counts come out right.
Buffer FlatBufferFromNode(const OutputBuilder& ir, const conduit::Node& parent, const char* key)
{
  Buffer buffer = BufferFromNode(ir, parent, key);
  if (buffer.NumComponents > 1)
  {
    buffer.NumValues *= static_cast<size_t>(buffer.NumComponents);
    buffer.NumComponents = 1;
  }
  return buffer;
}

/// \c in as a buffer of \c T. The file stores explicit cell types as uint8
/// and vertex counts as int32, whatever integer type the producer used
/// (int64 comes naturally out of numpy); the same buffer when it already
/// has that type, an owned converted copy otherwise.
template <typename T>
Buffer AsIntegersOf(const Buffer& in, const std::string& what)
{
  if (!in.IsValid() || in.Type == GetDataType<T>())
  {
    return in;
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

bool IsFusionType(const std::string& type)
{
  return type.rfind("fides/", 0) == 0;
}

void TranslateCoordinates(const OutputBuilder& ir,
                          const conduit::Node& partition,
                          PartitionInfo& pi)
{
  const conduit::Node& cs = partition["coordinate_system"];
  const std::string type = Require(cs, "type", "coordinate_system").as_string();
  if (IsFusionType(type))
  {
    throw std::runtime_error("DataSetWriter: fusion partitions (" + type +
                             ") cannot be written; they are read-only data models.");
  }
  if (type == "uniform")
  {
    pi.Coordinates = PartitionInfo::CoordType::Uniform;
    int64_t dims[3];
    ReadInt64Triple(Require(cs, "dims", "uniform coordinate_system"), "uniform dims", dims);
    ReadDoubleTriple(
      Require(cs, "origin", "uniform coordinate_system"), "uniform origin", pi.Origin);
    ReadDoubleTriple(
      Require(cs, "spacing", "uniform coordinate_system"), "uniform spacing", pi.Spacing);
    for (int i = 0; i < 3; ++i)
    {
      pi.Dims[i] = dims[i] > 0 ? static_cast<size_t>(dims[i]) : 0;
    }
    return;
  }
  if (type == "rectilinear")
  {
    pi.Coordinates = PartitionInfo::CoordType::Rectilinear;
    pi.XCoords = BufferFromNode(ir, cs, "x_values");
    pi.YCoords = BufferFromNode(ir, cs, "y_values");
    pi.ZCoords = BufferFromNode(ir, cs, "z_values");
    return;
  }
  if (type == "array")
  {
    pi.Coordinates = PartitionInfo::CoordType::Explicit;
    Buffer values = BufferFromNode(ir, cs, "values");
    if (values.IsValid() && values.NumComponents == 1)
    {
      // A flat xyz stream is still Vec3 points.
      if (values.NumValues % 3 != 0)
      {
        throw std::runtime_error(
          "DataSetWriter: array coordinate_system values are not a multiple of 3.");
      }
      values.NumValues /= 3;
      values.NumComponents = 3;
    }
    if (values.IsValid() && values.NumComponents != 3)
    {
      throw std::runtime_error("DataSetWriter: array coordinate_system values must have 3 "
                               "components.");
    }
    pi.ExplicitCoords = values;
    return;
  }
  if (type == "composite")
  {
    throw std::runtime_error(
      "DataSetWriter: composite (SOA) coordinates are not supported by the writer yet.");
  }
  throw std::runtime_error("DataSetWriter: unsupported coordinate_system type: " + type);
}

void TranslateCells(const OutputBuilder& ir, const conduit::Node& partition, PartitionInfo& pi)
{
  const conduit::Node& cells = partition["cell_set"];
  const std::string type = Require(cells, "type", "cell_set").as_string();
  if (IsFusionType(type))
  {
    throw std::runtime_error("DataSetWriter: fusion partitions (" + type +
                             ") cannot be written; they are read-only data models.");
  }
  if (cells.has_child("start"))
  {
    ReadInt64Triple(cells["start"], "cell_set/start", pi.Start);
  }
  if (type == "structured")
  {
    pi.Cells = PartitionInfo::CellType::Structured;
    if (cells.has_child("dims"))
    {
      int64_t dims[3];
      ReadInt64Triple(cells["dims"], "structured cell_set/dims", dims);
      if (pi.Coordinates != PartitionInfo::CoordType::Uniform)
      {
        for (int i = 0; i < 3; ++i)
        {
          pi.Dims[i] = dims[i] > 0 ? static_cast<size_t>(dims[i]) : 0;
        }
      }
    }
    else if (pi.Coordinates == PartitionInfo::CoordType::Explicit)
    {
      throw std::runtime_error(
        "DataSetWriter: structured cell_set over array coordinates requires cell_set/dims.");
    }
    return;
  }
  if (type == "single_type")
  {
    pi.Cells = PartitionInfo::CellType::SingleType;
    pi.SingleCellShape =
      ConvertStringToCellShape(Require(cells, "shape", "single_type cell_set").as_string());
    pi.VertsPerCell = Require(cells, "verts_per_cell", "single_type cell_set").to_int64();
    pi.SingleTypeConnectivity = FlatBufferFromNode(ir, cells, "connectivity");
    return;
  }
  if (type == "explicit")
  {
    pi.Cells = PartitionInfo::CellType::Explicit;
    if (cells.has_path("cell_types/constant"))
    {
      throw std::runtime_error(
        "DataSetWriter: constant cell_types are not supported by the writer yet.");
    }
    pi.ExplicitCellTypes =
      AsIntegersOf<uint8_t>(BufferFromNode(ir, cells, "cell_types"), "cell_set/cell_types");
    pi.ExplicitNumVerts = AsIntegersOf<int32_t>(BufferFromNode(ir, cells, "number_of_vertices"),
                                                "cell_set/number_of_vertices");
    pi.ExplicitConnectivity = FlatBufferFromNode(ir, cells, "connectivity");
    return;
  }
  if (type == "polydata")
  {
    pi.Cells = PartitionInfo::CellType::PolyData;
    auto role = [&](const char* name, Buffer& offsets, Buffer& conn) {
      if (!cells.has_child(name))
      {
        return;
      }
      offsets = FlatBufferFromNode(ir, cells[name], "offsets");
      conn = FlatBufferFromNode(ir, cells[name], "connectivity");
      if (offsets.NumValues < 2)
      {
        // No cells of this kind (offsets [0], or nothing): the same as an
        // absent role.
        offsets = Buffer{};
        conn = Buffer{};
      }
    };
    role("verts", pi.PolyDataVertsOffsets, pi.PolyDataVertsConnectivity);
    role("lines", pi.PolyDataLinesOffsets, pi.PolyDataLinesConnectivity);
    role("polys", pi.PolyDataPolysOffsets, pi.PolyDataPolysConnectivity);
    role("strips", pi.PolyDataStripsOffsets, pi.PolyDataStripsConnectivity);
    return;
  }
  throw std::runtime_error("DataSetWriter: unsupported cell_set type: " + type);
}

void TranslateFields(const OutputBuilder& ir, const conduit::Node& partition, PartitionInfo& pi)
{
  if (!partition.has_child("fields"))
  {
    return;
  }
  const conduit::Node& fields = partition["fields"];
  for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
  {
    const conduit::Node& f = fields[k];
    FieldInfo info;
    info.Name = Require(f, "name", "field").as_string();
    info.Association = FieldAssociationFromString(Require(f, "association", "field").as_string());
    if (f.has_child("components"))
    {
      throw std::runtime_error("DataSetWriter: SOA field '" + info.Name +
                               "' is not supported by the writer yet.");
    }
    if (f.has_child("xgc_2d") || f.has_child("xgc_field_following"))
    {
      throw std::runtime_error("DataSetWriter: XGC field '" + info.Name + "' cannot be written.");
    }
    info.Data = BufferFromNode(ir, f, "values");
    pi.Fields.push_back(std::move(info));
  }
}

CellGridPartitionInfo TranslateCellGrid(const OutputBuilder& ir, const conduit::Node& cg)
{
  CellGridPartitionInfo out;
  const conduit::Node& cellTypes = Require(cg, "cell_types", "cell_grid");
  for (conduit::index_t i = 0; i < cellTypes.number_of_children(); ++i)
  {
    CellGridPartitionInfo::CellTypeEntry ct;
    ct.CellTypeName = Require(cellTypes[i], "cell_type_name", "cell_types entry").as_string();
    ct.ShapeName = Require(cellTypes[i], "shape_name", "cell_types entry").as_string();
    out.CellTypes.push_back(std::move(ct));
  }
  const conduit::Node& attrs = Require(cg, "attributes", "cell_grid");
  for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
  {
    const conduit::Node& a = attrs[j];
    CellGridPartitionInfo::Attribute attr;
    attr.Name = Require(a, "name", "cell_grid attribute").as_string();
    const std::string ctx = "cell_grid attribute '" + attr.Name + "'";
    attr.Space = Require(a, "space", ctx).as_string();
    attr.Components = Require(a, "components", ctx).to_int32();
    attr.IsShape = Require(a, "is_shape", ctx).to_uint8() != 0;
    const conduit::Node& perTypes = Require(a, "per_cell_type", ctx);
    for (conduit::index_t k = 0; k < perTypes.number_of_children(); ++k)
    {
      const conduit::Node& p = perTypes[k];
      CellGridPartitionInfo::AttributePerType pt;
      pt.CellTypeName = Require(p, "cell_type_name", ctx).as_string();
      pt.FunctionSpace = Require(p, "function_space", ctx).as_string();
      pt.Basis = Require(p, "basis", ctx).as_string();
      pt.Order = Require(p, "order", ctx).to_int32();
      pt.DOFSharing = Require(p, "dof_sharing", ctx).as_string();
      pt.Offset = p.has_child("offset") ? p["offset"].to_int64() : 0;
      pt.Blanked = p.has_child("blanked") && p["blanked"].to_uint8() != 0;
      if (p.has_child("roles"))
      {
        const conduit::Node& roles = p["roles"];
        for (conduit::index_t r = 0; r < roles.number_of_children(); ++r)
        {
          const conduit::Node& role = roles.child(r);
          CellGridPartitionInfo::RoleArray ra;
          ra.Group = Require(role, "group", ctx + " role").as_string();
          ra.ArrayName = Require(role, "array_name", ctx + " role").as_string();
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
        if (!partition.has_child("coordinate_system") || !partition.has_child("cell_set"))
        {
          throw std::runtime_error(
            "DataSetWriter: partition is missing coordinate_system or cell_set.");
        }
        PartitionInfo pi;
        TranslateCoordinates(ir, partition, pi);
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
