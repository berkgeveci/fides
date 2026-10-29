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

#include <cstdint>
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

void TranslateCoordinates(const OutputBuilder& ir,
                          const conduit::Node& partition,
                          PartitionInfo& pi)
{
  const conduit::Node& cs = partition["coordinate_system"];
  const std::string type = RequireChild(cs, "type").as_string();
  if (IsCustomType(type))
  {
    throw std::runtime_error("DataSetWriter: partitions of the custom type " + type +
                             " cannot be written; only their consumer can read them.");
  }
  if (type == "uniform")
  {
    pi.Coordinates = PartitionInfo::CoordType::Uniform;
    int64_t dims[3];
    ReadInt64Triple(RequireChild(cs, "dims"), dims);
    ReadFloat64Triple(RequireChild(cs, "origin"), pi.Origin);
    ReadFloat64Triple(RequireChild(cs, "spacing"), pi.Spacing);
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
  const std::string type = RequireChild(cells, "type").as_string();
  if (IsCustomType(type))
  {
    throw std::runtime_error("DataSetWriter: partitions of the custom type " + type +
                             " cannot be written; only their consumer can read them.");
  }
  if (cells.has_child("start"))
  {
    ReadInt64Triple(cells["start"], pi.Start);
  }
  if (type == "structured")
  {
    pi.Cells = PartitionInfo::CellType::Structured;
    if (cells.has_child("dims"))
    {
      int64_t dims[3];
      ReadInt64Triple(cells["dims"], dims);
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
    pi.SingleTypeConnectivity = FlatBufferFromNode(ir, cells, "connectivity");
    // A cell set without cells (typed empty or absent connectivity) may
    // leave out its shape and vertex count: the schema takes them from the
    // partitions with cells (rule 7 of the write rules).
    const bool hasCells = pi.SingleTypeConnectivity.IsValid();
    if (hasCells || cells.has_child("shape"))
    {
      pi.SingleCellShape = ConvertStringToCellShape(RequireChild(cells, "shape").as_string());
    }
    if (hasCells || cells.has_child("verts_per_cell"))
    {
      pi.VertsPerCell = RequireChild(cells, "verts_per_cell").to_int64();
    }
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
        // No cells of this kind (offsets [0], typed empty, or nothing): the
        // same as an absent role, which is what the writer takes for a
        // partition without cells of a kind (an invalid buffer).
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
    info.Name = RequireChild(f, "name").as_string();
    info.Association = FieldAssociationFromString(RequireChild(f, "association").as_string());
    if (f.has_child("components"))
    {
      throw std::runtime_error("DataSetWriter: SOA field '" + info.Name +
                               "' is not supported by the writer yet.");
    }
    if (f.has_child("custom"))
    {
      throw std::runtime_error("DataSetWriter: field '" + info.Name +
                               "' has a custom block, which cannot be written.");
    }
    info.Data = BufferFromNode(ir, f, "values");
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
        if (!partition.has_child("coordinate_system"))
        {
          // A partition without points has no data, and the writer drops it
          // (rule 3 of the write rules): pass it on as one without points.
          // One that has cells or fields all the same is a producer that
          // forgot its coordinates, not an empty partition.
          if (partition.has_child("cell_set") ||
              (partition.has_child("fields") && partition["fields"].number_of_children() > 0))
          {
            throw std::runtime_error(
              "DataSetWriter: partition has a cell_set or fields but no coordinate_system.");
          }
          pi.Coordinates = PartitionInfo::CoordType::Explicit;
          out.DataSets.push_back(std::move(pi));
          continue;
        }
        TranslateCoordinates(ir, partition, pi);
        if (pi.NumberOfPoints() == 0)
        {
          out.DataSets.push_back(std::move(pi));
          continue;
        }
        if (!partition.has_child("cell_set"))
        {
          throw std::runtime_error("DataSetWriter: partition with points is missing cell_set.");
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
