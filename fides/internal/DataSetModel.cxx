//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/DataSetModel.h>

#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/CellSet.h>
#include <fides/internal/CoordinateSystem.h>
#include <fides/internal/Field.h>
#include <fides/internal/ReadPlan.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>
#include <fides/internal/predefined/InternalMetadataSource.h>

#include <fides/internal/XGCCommon.h>

#include <algorithm>
#include <array>
#include <cstring>
#include <stdexcept>

namespace fides
{
namespace datamodel
{

namespace
{

const rapidjson::Value& FindAndReturnObject(const rapidjson::Value& root, const std::string& name)
{
  if (!root.HasMember(name.c_str()))
  {
    throw std::runtime_error("Missing " + name + " member.");
  }
  const auto& val = root[name.c_str()];
  if (!val.IsObject())
  {
    throw std::runtime_error(name + " is expected to be an object.");
  }
  return val;
}

/// Whether the cell set of \c partition is known to have no cells: none,
/// or a single-type, explicit or polydata cell set whose arrays are empty
/// or absent. Structured and fusion cell sets are taken to have cells.
bool HasNoCells(const fides::OutputBuilder& builder, const conduit::Node& partition)
{
  if (!partition.has_child("cell_set"))
  {
    return true;
  }
  const conduit::Node& cells = partition["cell_set"];
  const std::string type = cells.has_child("type") ? cells["type"].as_string() : std::string();
  if (type == "single_type")
  {
    return !fides::BufferFromNode(builder, cells, "connectivity").IsValid();
  }
  if (type == "explicit")
  {
    return !cells.has_path("cell_types/constant") &&
      !fides::BufferFromNode(builder, cells, "cell_types").IsValid();
  }
  if (type == "polydata")
  {
    // The reader emits only the kinds with cells (see CellSetPolyData::Emit).
    const std::array<const char*, 4> kinds = { "verts", "lines", "polys", "strips" };
    return std::none_of(
      kinds.begin(), kinds.end(), [&cells](const char* kind) { return cells.has_child(kind); });
  }
  return false;
}

}

namespace
{

/// A view of \c tuples tuples of \c buffer from tuple \c start, sharing its
/// memory and its owner.
fides::Buffer SliceOf(const fides::Buffer& buffer, size_t start, size_t tuples)
{
  if (!buffer.Data)
  {
    return fides::Buffer(nullptr, 0, buffer.NumComponents, buffer.Type, buffer.Space);
  }
  const size_t bytes =
    start * static_cast<size_t>(buffer.NumComponents) * fides::SizeOfDataType(buffer.Type);
  std::shared_ptr<void> data(buffer.Data, static_cast<char*>(buffer.Data.get()) + bytes);
  return fides::Buffer(std::move(data), tuples, buffer.NumComponents, buffer.Type, buffer.Space);
}

/// Moves the leaf \c from[fromKey] to \c to[toKey], keeping its buffer (and
/// the buffer's owner): nothing is copied.
void Rebind(fides::OutputBuilder& builder,
            const conduit::Node& from,
            const std::string& fromKey,
            conduit::Node& to,
            const std::string& toKey)
{
  const fides::Buffer buffer = fides::BufferFromNode(builder, from, fromKey);
  if (buffer.HasType())
  {
    builder.BindBuffer(to, toKey, buffer);
  }
}

/// The shape of a structured grid's cells, by how many axes have cells.
std::string StructuredShape(const conduit::Node& dims)
{
  int axes = 0;
  conduit::Node wide;
  dims.to_int64_array(wide);
  for (conduit::index_t i = 0; i < wide.dtype().number_of_elements(); ++i)
  {
    axes += wide.as_int64_ptr()[i] > 1 ? 1 : 0;
  }
  static const std::array<const char*, 4> shapes = { "vertex", "line", "quad", "hexahedron" };
  return shapes[static_cast<size_t>(std::min(axes, 3))];
}

/// A descriptor's header in the IR (ArrayDescriptor's layout).
void DescriptorHeader(conduit::Node& node,
                      const std::string& kind,
                      fides::DataType type,
                      size_t tuples,
                      int components)
{
  node["kind"] = kind;
  node["dtype"] = fides::DataTypeName(type);
  node["num_tuples"] = static_cast<conduit::int64>(tuples);
  node["num_components"] = static_cast<conduit::int64>(components);
}

/// The regular data model's partition (coordinate_system, cell_set, fields
/// with an association) in the tack layout's IR (geometry, cells, fields
/// with a space; docs/dev/tack-layout.md), every array rebound, not copied:
///
/// - coordinates: uniform, rectilinear and composite become the uniform,
///   cartesian and soa descriptors (the uniform origin moved by the cell
///   set's start to the partition's), stored points the geometry's values;
/// - cells: a structured grid an entry with `structured` (dims and start),
///   single_type an entry of one shape (rows), explicit a `mixed` entry
///   (offsets made from the counts: the one array made here), polydata an
///   entry for each kind it has (poly_vertex, polyline, polygon,
///   triangle_strip);
/// - fields: point data H1 of order 1, cell data L2 of order 0 (one array
///   over polydata's kinds split into a view per entry), whole-data-set
///   fields whole_dataset; vtkGhostType the points' or cells' ghosts.
///
/// The fusion types are left as they are.
void ToLayout(fides::OutputBuilder& builder, conduit::Node& partition)
{
  const auto typeOf = [&partition](const char* key) {
    return partition.has_path(std::string(key) + "/type")
      ? partition[std::string(key) + "/type"].as_string()
      : std::string();
  };
  if (fides::IsFusionType(typeOf("coordinate_system")) || fides::IsFusionType(typeOf("cell_set")))
  {
    return;
  }
  conduit::Node old;
  old.swap(partition);

  // Cells first: the geometry's uniform origin needs their start.
  std::vector<int64_t> start{ 0, 0, 0 };
  conduit::Node& cells = partition["cells"];
  cells.set(conduit::DataType::list());
  std::vector<size_t> cellCounts;
  if (old.has_child("cell_set"))
  {
    const conduit::Node& cs = old["cell_set"];
    const std::string type = cs.has_child("type") ? cs["type"].as_string() : std::string();
    if (cs.has_child("start"))
    {
      int64_t triple[3];
      fides::ReadInt64Triple(cs["start"], triple);
      start.assign(triple, triple + 3);
    }
    if (type == "structured")
    {
      conduit::Node& entry = cells.append();
      entry["shape"] = StructuredShape(cs["dims"]);
      conduit::Node wide;
      cs["dims"].to_int64_array(wide);
      entry["structured/dims"].set(wide);
      entry["structured/start"].set(start);
      size_t count = 1;
      for (conduit::index_t i = 0; i < wide.dtype().number_of_elements(); ++i)
      {
        const auto d = wide.as_int64_ptr()[i];
        count *= d > 1 ? static_cast<size_t>(d - 1) : 1;
      }
      cellCounts.push_back(count);
    }
    else if (type == "single_type")
    {
      conduit::Node& entry = cells.append();
      if (cs.has_child("shape"))
      {
        entry["shape"] = cs["shape"].as_string(); // none without cells, at times
      }
      fides::Buffer rows = fides::BufferFromNode(builder, cs, "connectivity");
      const int corners = cs.has_child("verts_per_cell") ? cs["verts_per_cell"].to_int32() : 0;
      if (rows.HasType() && corners > 0)
      {
        const size_t total = rows.NumValues * static_cast<size_t>(rows.NumComponents);
        rows.NumComponents = corners;
        rows.NumValues = total / static_cast<size_t>(corners);
        builder.BindBuffer(entry, "connectivity", rows);
      }
      cellCounts.push_back(rows.HasType() ? rows.NumValues : 0);
    }
    else if (type == "explicit")
    {
      conduit::Node& entry = cells.append();
      entry["shape"] = "mixed";
      const fides::Buffer counts = fides::BufferFromNode(builder, cs, "number_of_vertices");
      const size_t n = counts.HasType() ? counts.NumValues : 0;
      auto offsets = fides::AllocateBuffer<int64_t>(n + 1);
      int64_t* o = offsets.template GetWritePointer<int64_t>();
      o[0] = 0;
      for (size_t c = 0; c < n; ++c)
      {
        o[c + 1] = o[c] + GetRawArrayValueAs<int64_t>(counts, c);
      }
      builder.BindBuffer(entry, "offsets", offsets);
      if (cs.has_path("cell_types/constant"))
      {
        // One type for every cell: a constant descriptor.
        conduit::Node& types = entry["cell_types"];
        DescriptorHeader(types, "constant", fides::DataType::UInt8, n, 1);
        types["size"] = static_cast<conduit::int64>(n);
        types["value"].set(cs["cell_types/value"].to_uint8());
      }
      else
      {
        Rebind(builder, cs, "cell_types", entry, "cell_types");
      }
      Rebind(builder, cs, "connectivity", entry, "connectivity");
      cellCounts.push_back(n);
    }
    else if (type == "polydata")
    {
      static const std::array<std::pair<const char*, const char*>, 4> kinds = {
        { { "verts", "poly_vertex" },
          { "lines", "polyline" },
          { "polys", "polygon" },
          { "strips", "triangle_strip" } }
      };
      for (const auto& [kind, shape] : kinds)
      {
        if (!cs.has_child(kind))
        {
          continue;
        }
        conduit::Node& entry = cells.append();
        entry["shape"] = shape;
        Rebind(builder, cs[kind], "offsets", entry, "offsets");
        Rebind(builder, cs[kind], "connectivity", entry, "connectivity");
        const fides::Buffer offsets = fides::BufferFromNode(builder, cs[kind], "offsets");
        cellCounts.push_back(offsets.NumValues > 0 ? offsets.NumValues - 1 : 0);
      }
    }
    else if (!type.empty())
    {
      throw std::runtime_error("DataSetModel: cell set type '" + type +
                               "' has no form in the tack layout's IR.");
    }
  }

  if (old.has_child("coordinate_system"))
  {
    const conduit::Node& co = old["coordinate_system"];
    const std::string type = co.has_child("type") ? co["type"].as_string() : std::string();
    conduit::Node& geometry = partition["geometry"];
    geometry["space/family"] = "H1";
    geometry["space/order"] = static_cast<conduit::int32>(1);
    if (type == "uniform")
    {
      int64_t dims[3];
      double origin[3];
      double spacing[3];
      fides::ReadInt64Triple(co["dims"], dims);
      fides::ReadFloat64Triple(co["origin"], origin);
      fides::ReadFloat64Triple(co["spacing"], spacing);
      std::vector<double> local(3);
      for (int a = 0; a < 3; ++a)
      {
        local[a] = origin[a] + static_cast<double>(start[a]) * spacing[a];
      }
      conduit::Node& values = geometry["values"];
      DescriptorHeader(values,
                       "uniform",
                       fides::DataType::Float64,
                       static_cast<size_t>(dims[0] * dims[1] * dims[2]),
                       3);
      values["dims"].set(std::vector<conduit::int64>(dims, dims + 3));
      values["origin"].set(local);
      values["spacing"].set(std::vector<double>(spacing, spacing + 3));
    }
    else if (type == "rectilinear" || type == "composite")
    {
      const bool axes = type == "rectilinear";
      conduit::Node& values = geometry["values"];
      size_t tuples = axes ? 1 : 0;
      fides::DataType element = fides::DataType::Float64;
      for (const char* key : { "x_values", "y_values", "z_values" })
      {
        const fides::Buffer b = fides::BufferFromNode(builder, co, key);
        element = b.HasType() ? b.Type : element;
        tuples = axes ? tuples * b.NumValues : b.NumValues;
        Rebind(builder, co, key, values[axes ? "axes" : "components"].append(), "values");
      }
      conduit::Node header;
      DescriptorHeader(header, axes ? "cartesian" : "soa", element, tuples, 3);
      for (conduit::index_t i = 0; i < header.number_of_children(); ++i)
      {
        values[header.child(i).name()].set(header.child(i));
      }
    }
    else if (type == "array")
    {
      Rebind(builder, co, "values", geometry, "values");
    }
    else if (!type.empty())
    {
      throw std::runtime_error("DataSetModel: coordinate system type '" + type +
                               "' has no form in the tack layout's IR.");
    }
  }

  // Fields.
  if (old.has_child("fields"))
  {
    const conduit::Node& fields = old["fields"];
    for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
    {
      const conduit::Node& field = fields.child(k);
      const std::string name = field["name"].as_string();
      const auto association = fides::FieldAssociationFromString(field["association"].as_string());
      const fides::Buffer values = fides::BufferFromNode(builder, field, "values");
      if (name == "vtkGhostType" && values.Type == fides::DataType::UInt8 &&
          values.NumComponents == 1 && association != fides::FieldAssociation::WholeDataSet)
      {
        // VTK's ghost marks: the points' or each cell entry's ghosts.
        if (association == fides::FieldAssociation::Points)
        {
          builder.BindBuffer(partition["geometry"], "ghosts", values);
        }
        else
        {
          size_t at = 0;
          for (size_t b = 0; b < cellCounts.size(); ++b)
          {
            builder.BindBuffer(cells.child(static_cast<conduit::index_t>(b)),
                               "ghosts",
                               SliceOf(values, at, cellCounts[b]));
            at += cellCounts[b];
          }
        }
        continue;
      }
      conduit::Node& out = partition["fields"].append();
      out["name"] = name;
      if (association == fides::FieldAssociation::Points)
      {
        out["space/family"] = "H1";
        out["space/order"] = static_cast<conduit::int32>(1);
        builder.BindBuffer(out, "values", values);
      }
      else if (association == fides::FieldAssociation::WholeDataSet)
      {
        out["space/family"] = "whole_dataset";
        builder.BindBuffer(out, "values", values);
      }
      else
      {
        out["space/family"] = "L2";
        out["space/order"] = static_cast<conduit::int32>(0);
        conduit::Node& blocks = out["cell_blocks"];
        blocks.set(conduit::DataType::list());
        size_t at = 0;
        for (size_t b = 0; b < cellCounts.size(); ++b)
        {
          conduit::Node& entry = blocks.append();
          entry.set(conduit::DataType::object());
          builder.BindBuffer(
            entry, "values", cellCounts.size() == 1 ? values : SliceOf(values, at, cellCounts[b]));
          at += cellCounts[b];
        }
      }
    }
  }
  // Anything else the partition had (its name, say) stays.
  for (conduit::index_t i = 0; i < old.number_of_children(); ++i)
  {
    const std::string key = old.child(i).name();
    if (key != "coordinate_system" && key != "cell_set" && key != "fields")
    {
      MoveNodeInto(old.child(i), partition[key]);
    }
  }
}

}

void DataSetModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
  if (root.HasMember("number_of_planes"))
  {
    const auto& nPlanes = root["number_of_planes"];
    fides::datamodel::XGCCommon::ProcessNumberOfPlanes(nPlanes, sources);
  }

  if (!root.HasMember("coordinate_system"))
  {
    throw std::runtime_error("Missing coordinate_system member.");
  }
  this->ProcessCoordinateSystem(FindAndReturnObject(root, "coordinate_system"), sources);

  if (!root.HasMember("cell_set"))
  {
    throw std::runtime_error("Missing cell_set member.");
  }
  this->ProcessCellSet(FindAndReturnObject(root, "cell_set"), sources);

  if (root.HasMember("fields"))
  {
    this->ProcessFields(root["fields"], sources);
  }
}

void DataSetModel::ProcessCoordinateSystem(const rapidjson::Value& coordSys,
                                           DataSourcesType& sources)
{
  this->Coordinates = std::make_shared<fides::datamodel::CoordinateSystem>();
  this->Coordinates->ObjectName = "coordinate_system";

  this->Coordinates->ProcessJSON(coordSys, sources);
}

void DataSetModel::ProcessCellSet(const rapidjson::Value& cellSet, DataSourcesType& sources)
{
  this->Cells = std::make_shared<fides::datamodel::CellSet>();
  this->Cells->ObjectName = "cell_set";

  this->Cells->ProcessJSON(cellSet, sources);
}

std::shared_ptr<Field> DataSetModel::ProcessField(const rapidjson::Value& fieldJson,
                                                  DataSourcesType& sources)
{
  if (!fieldJson.IsObject())
  {
    throw std::runtime_error("field needs to be an object.");
  }
  auto field = std::make_shared<fides::datamodel::Field>();
  field->ProcessJSON(fieldJson, sources);
  field->ObjectName = "field";
  return field;
}

void DataSetModel::ProcessFields(const rapidjson::Value& fields, DataSourcesType& sources)
{
  this->Fields.clear();
  if (!fields.IsArray())
  {
    throw std::runtime_error("fields is not an array.");
  }
  auto fieldsArray = fields.GetArray();
  for (const auto& field : fieldsArray)
  {
    auto fieldPtr = this->ProcessField(field, sources);
    this->Fields[std::make_pair(fieldPtr->Name, fieldPtr->Association)] = fieldPtr;
  }
}

size_t DataSetModel::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                       DataSourcesType& sources,
                                       const std::string& groupName)
{
  if (!this->Coordinates)
  {
    throw std::runtime_error("Cannot read missing coordinate system.");
  }
  return this->Coordinates->GetNumberOfBlocks(paths, sources, groupName);
}

std::set<std::string> DataSetModel::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  if (!this->Coordinates)
  {
    throw std::runtime_error("Cannot read missing coordinate system.");
  }
  return this->Coordinates->GetGroupNames(paths, sources);
}

std::vector<fides::metadata::FieldInformation> DataSetModel::CollectFieldInformation(
  std::shared_ptr<fides::predefined::InternalMetadataSource>& metadataSource,
  DataSourcesType& sources)
{
  std::vector<fides::metadata::FieldInformation> result;
  if (this->Fields.empty())
  {
    return result;
  }
  this->ExpandWildcardFields(metadataSource, sources);
  for (auto& item : this->Fields)
  {
    auto& field = item.second;
    result.emplace_back(field->Name, field->Association);
  }
  return result;
}

fides::metadata::MetaData DataSetModel::ApplySpatialSelection(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections)
{
  if (!selections.Has(fides::keys::SPATIAL_SELECTION()))
  {
    return selections;
  }

  const auto& bounds =
    selections.Get<fides::metadata::SpatialBounds>(fides::keys::SPATIAL_SELECTION());
  bounds.Validate();

  std::vector<size_t> spatialBlocks;
  const bool supported = this->Coordinates->GetBlockSelectionForSpatialBounds(
    paths, sources, selections, bounds, spatialBlocks);
  if (!supported)
  {
    return selections;
  }

  fides::metadata::Vector<size_t> blockSelection;
  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    const auto& explicitBlocks =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    std::set<size_t> spatialSet(spatialBlocks.begin(), spatialBlocks.end());
    for (size_t blockId : explicitBlocks)
    {
      if (spatialSet.count(blockId) > 0)
      {
        blockSelection.Data.push_back(blockId);
      }
    }
  }
  else
  {
    blockSelection.Data = std::move(spatialBlocks);
  }

  fides::metadata::MetaData filtered = selections;
  filtered.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  return filtered;
}

void DataSetModel::Read(const std::unordered_map<std::string, std::string>& paths,
                        DataSourcesType& sources,
                        const fides::metadata::MetaData& selections,
                        fides::OutputBuilder& builder,
                        conduit::Node& item)
{
  if (!this->Coordinates)
  {
    throw std::runtime_error("Cannot read missing coordinate system.");
  }
  if (!this->Cells)
  {
    throw std::runtime_error("Cannot read missing cell set.");
  }

  fides::metadata::MetaData readSelections =
    this->ApplySpatialSelection(paths, sources, selections);

  // Resolve which fields participate in this Read up front; same set is
  // walked in plan and emit phases.
  std::vector<std::shared_ptr<fides::datamodel::Field>> activeFields;
  if (readSelections.Has(fides::keys::FIELDS()))
  {
    using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;
    const auto& fields = readSelections.Get<FieldInfoType>(fides::keys::FIELDS());
    activeFields.reserve(fields.Data.size());
    for (const auto& field : fields.Data)
    {
      auto itr = this->Fields.find(std::make_pair(field.Name, field.Association));
      if (itr != this->Fields.end())
      {
        activeFields.push_back(itr->second);
      }
    }
  }
  else
  {
    activeFields.reserve(this->Fields.size());
    for (auto& field : this->Fields)
    {
      activeFields.push_back(field.second);
    }
  }

  // Phase 1 — Plan: every component appends the read requests it would
  // have issued inline. Components that haven't been converted to the
  // two-pass flow contribute nothing here; their default Emit will fall
  // back to the legacy single-pass Read, ignoring the result map.
  std::vector<ReadRequest> requests;
  this->Coordinates->CollectReadRequests(paths, sources, readSelections, requests);
  // Coordinates that plan no reads either are cached or build their points
  // some other way (e.g. in PostRead), and may emit no tokens.
  const bool coordinatesPlanned = !requests.empty();
  this->Cells->CollectReadRequests(paths, sources, readSelections, requests);
  for (auto& field : activeFields)
  {
    field->CollectReadRequests(paths, sources, readSelections, requests);
  }

  // Phase 2 — Execute: one DataSource read per unique request.
  ReadResultMap results = ReadPlan::Execute(requests, paths, sources, readSelections);

  // Phase 3 — Emit the per-block IR nodes. Components that converted look
  // themselves up in `results`; legacy components see the default Emit,
  // which re-issues their inline reads.
  conduit::Node coordBlocks;
  this->Coordinates->Emit(paths, sources, readSelections, results, builder, coordBlocks);
  conduit::Node cellBlocks;
  this->Cells->Emit(paths, sources, readSelections, results, builder, cellBlocks);

  const conduit::index_t nCoords = coordBlocks.number_of_children();
  const conduit::index_t nCells = cellBlocks.number_of_children();
  conduit::index_t nPartitions = std::max(nCoords, nCells);
  // A data set whose coordinates were requested but are not in this step has
  // no data in it, whatever its other arrays hold: a static cell set cached
  // from another step (a mesh with fixed topology and moving points) must not
  // become a partition with cells but no points. The fields are still
  // emitted below, so that the builder keeps the buffers of their deferred
  // reads until the reads are performed.
  if (coordinatesPlanned && nCoords == 0)
  {
    nPartitions = 0;
  }

  // One partition per block: coordinate_system, cell_set, then fields.
  std::vector<conduit::Node*> partitions(static_cast<size_t>(nPartitions), nullptr);
  for (conduit::index_t i = 0; i < nPartitions; i++)
  {
    conduit::Node& partition = builder.AddPartition(item);
    partitions[static_cast<size_t>(i)] = &partition;
    if (i < nCoords && coordBlocks[i].number_of_children() > 0)
    {
      MoveNodeInto(coordBlocks[i], partition["coordinate_system"]);
    }
    if (i < nCells && cellBlocks[i].number_of_children() > 0)
    {
      MoveNodeInto(cellBlocks[i], partition["cell_set"]);
    }
    // A uniform coordinate system carries its block start on the way in;
    // the IR keeps it on the cell set (cell_set/start) unless the cell set
    // brought its own. The coordinate node never carries it.
    if (partition.has_path("coordinate_system/start"))
    {
      if (partition.has_child("cell_set") && !partition["cell_set"].has_child("start"))
      {
        partition["cell_set/start"].set(partition["coordinate_system/start"]);
      }
      partition["coordinate_system"].remove("start");
    }
    if (!partition.has_child("cell_set"))
    {
      // A cell set with no blocks to read (a polydata schema that lists no
      // kinds of cells) may still give the partition a cell set without
      // cells.
      this->Cells->CreateCellSetWithoutCells(partition);
    }
  }

  for (auto& field : activeFields)
  {
    conduit::Node fieldBlocks;
    field->Emit(paths, sources, readSelections, results, builder, fieldBlocks);
    const conduit::index_t nFields = std::min(nPartitions, fieldBlocks.number_of_children());
    for (conduit::index_t i = 0; i < nFields; i++)
    {
      // A block without values (no buffer, or an empty block of the file)
      // gives the partition no field: the writer puts an empty block for a
      // partition without a field that others have, so an empty block reads
      // back as absent. The exception is a cell field on a partition without
      // cells, where an empty block is the field's one value per cell: it is
      // kept as a typed empty field, so that the partition reads back with
      // the fields it was written with (and ToViskores gives it an empty
      // cell field, as FromViskores recorded it).
      const fides::Buffer values = fides::BufferFromNode(builder, fieldBlocks[i], "values");
      if (!values.HasType())
      {
        continue;
      }
      if (!values.IsValid() &&
          (field->Association != fides::FieldAssociation::Cells ||
           !HasNoCells(builder, *partitions[static_cast<size_t>(i)])))
      {
        continue;
      }
      conduit::Node& fn = (*partitions[static_cast<size_t>(i)])["fields"].append();
      fn["name"] = field->Name;
      fn["association"] = fides::FieldAssociationToString(field->Association);
      MoveNodeInto(fieldBlocks[i], fn);
    }
  }

  // The partitions in the tack layout's IR, the one IR every model gives.
  // Explicit cells' offsets are made from their counts, which must be read
  // by then: ADIOS2's reads are deferred to the end of the step otherwise.
  const bool counts = std::any_of(partitions.begin(), partitions.end(), [](conduit::Node* p) {
    return p->has_path("cell_set/type") &&
      p->fetch_existing("cell_set/type").as_string() == "explicit";
  });
  if (counts)
  {
    for (auto& source : sources)
    {
      if (source.second)
      {
        source.second->DoAllReads();
      }
    }
  }
  for (conduit::Node* partition : partitions)
  {
    ToLayout(builder, *partition);
  }
}

void DataSetModel::ExpandWildcardFields(
  std::shared_ptr<fides::predefined::InternalMetadataSource>& metadataSource,
  DataSourcesType& sources)
{
  auto it = this->Fields.begin();
  while (it != this->Fields.end())
  {
    auto& origField = it->second;
    // find fields to expand
    if (origField->IsWildcardField())
    {
      auto lists = origField->GetWildcardFieldLists(metadataSource);
      // need to add each name, association pair to Fields
      // as well as create the associated Field object
      auto& names = lists.Names;
      auto& associations = lists.Associations;

      for (size_t i = 0; i < names.size(); ++i)
      {
        std::string isVector = "auto";
        std::string source = "source";
        std::string arrayType = "basic";
        if (!lists.IsVector.empty() && i < lists.IsVector.size())
        {
          isVector = lists.IsVector[i];
        }
        if (!lists.Sources.empty() && i < lists.Sources.size())
        {
          source = lists.Sources[i];
        }
        if (!lists.ArrayTypes.empty() && i < lists.ArrayTypes.size())
        {
          arrayType = lists.ArrayTypes[i];
        }

        // the wildcard field uses an ArrayPlaceholder. Now we have enough info
        // to create the actual JSON for the Array object for this Field. This can
        // then be passed to Field.ProcessExpandedField which will use it to create
        // the actual array object.
        rapidjson::Document arrayObj;
        arrayObj = predefined::CreateFieldArrayDoc(names[i], source, arrayType, isVector);

        if (!arrayObj.HasMember("array"))
        {
          throw std::runtime_error("Field Array Object was not created correctly");
        }
        auto fieldPtr = std::make_shared<fides::datamodel::Field>();
        fieldPtr->ProcessExpandedField(names[i], associations[i], arrayObj, sources);
        fieldPtr->ObjectName = "field";
        this->Fields[std::make_pair(fieldPtr->Name, fieldPtr->Association)] = fieldPtr;
      }

      // remove the wildcard field now that we're done expanding it
      it = this->Fields.erase(it);
    }
    else
    {
      ++it;
    }
  }
}

}
}
