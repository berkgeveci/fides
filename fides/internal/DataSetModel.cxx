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

#include <fides/Keys.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/CellSet.h>
#include <fides/internal/CoordinateSystem.h>
#include <fides/internal/Field.h>
#include <fides/internal/ReadPlan.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>
#include <fides/internal/predefined/InternalMetadataSource.h>

#include <fides/internal/Partitioning.h>

#include <algorithm>
#include <array>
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

void DataSetModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
  if (root.HasMember("number_of_planes"))
  {
    throw std::runtime_error(
      "number_of_planes was removed: XGC planes are grouped into partitions with a "
      "\"partitioning\" of type \"unit_groups\" (docs/dev/ir.md, \"Custom types\"; "
      "tests/test-xgc.json is an example).");
  }
  this->Partitioning.reset();
  if (root.HasMember("partitioning"))
  {
    this->Partitioning = std::make_shared<UnitPartitioning>();
    this->Partitioning->ProcessJSON(root["partitioning"], sources);
  }

  // The custom types used, for consumers that refuse them up front.
  this->CustomTypes.clear();
  auto noteCustom = [this](const rapidjson::Value& obj, const char* typeKey) {
    if (obj.IsObject() && obj.HasMember(typeKey) && obj[typeKey].IsString() &&
        std::string(obj[typeKey].GetString()) == "custom" && obj.HasMember("name") &&
        obj["name"].IsString())
    {
      this->CustomTypes.insert(obj["name"].GetString());
    }
  };
  if (root.HasMember("coordinate_system") && root["coordinate_system"].IsObject() &&
      root["coordinate_system"].HasMember("array"))
  {
    noteCustom(root["coordinate_system"]["array"], "array_type");
  }
  if (root.HasMember("cell_set"))
  {
    noteCustom(root["cell_set"], "cell_set_type");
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

  // Built-in coordinate systems and cell sets read BLOCK_SELECTION as ADIOS
  // block ids, which with a partitioning are unit group ids: their points
  // and cells would not come from the groups' units.
  if (this->Partitioning)
  {
    const auto& coordinates = root["coordinate_system"];
    const auto& cells = root["cell_set"];
    const bool customCoordinates = coordinates.HasMember("array") &&
      coordinates["array"].IsObject() && coordinates["array"].HasMember("array_type") &&
      coordinates["array"]["array_type"].IsString() &&
      std::string(coordinates["array"]["array_type"].GetString()) == "custom";
    const bool customCells = cells.HasMember("cell_set_type") &&
      cells["cell_set_type"].IsString() &&
      std::string(cells["cell_set_type"].GetString()) == "custom";
    if (!customCoordinates || !customCells)
    {
      throw std::runtime_error(
        std::string("partitioning is only supported with a custom coordinate system and a custom "
                    "cell set (\"array_type\": \"custom\", \"cell_set_type\": \"custom\"), "
                    "but the ") +
        (!customCoordinates ? "coordinate system" : "cell set") + " is not custom.");
    }
  }

  if (root.HasMember("fields"))
  {
    this->ProcessFields(root["fields"], sources);
  }
  this->ApplyPartitioning();
}

void DataSetModel::ApplyPartitioning()
{
  if (!this->Partitioning)
  {
    return;
  }
  this->Coordinates->SetPartitioning(this->Partitioning);
  this->Cells->SetPartitioning(this->Partitioning);
  for (auto& field : this->Fields)
  {
    field.second->SetPartitioning(this->Partitioning);
  }
}

std::set<std::string> DataSetModel::GetCustomTypes() const
{
  std::set<std::string> types = this->CustomTypes;
  for (const auto& field : this->Fields)
  {
    const std::string name = field.second->GetCustomTypeName();
    if (!name.empty())
    {
      types.insert(name);
    }
  }
  return types;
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
  if (this->Partitioning)
  {
    // Outside a read: the count of the first step that holds it, in the
    // group asked for.
    fides::metadata::MetaData groupSelection;
    groupSelection.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(groupName));
    return this->Partitioning->NumberOfPartitions(paths, sources, groupSelection);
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

  // Every component asks the partitioning for the number of units: read
  // the count once for this read.
  struct PartitioningReadScope
  {
    UnitPartitioning* Partitioning;
    explicit PartitioningReadScope(UnitPartitioning* partitioning)
      : Partitioning(partitioning)
    {
      if (this->Partitioning)
      {
        this->Partitioning->BeginRead();
      }
    }
    ~PartitioningReadScope()
    {
      if (this->Partitioning)
      {
        this->Partitioning->EndRead();
      }
    }
    PartitioningReadScope(const PartitioningReadScope&) = delete;
    PartitioningReadScope& operator=(const PartitioningReadScope&) = delete;
  } partitioningScope(this->Partitioning.get());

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

  // With a partitioning, each partition records the units it holds, for
  // consumers that need to know how the partitions fit together.
  std::vector<std::pair<size_t, UnitRange>> units;
  int64_t numberOfUnits = 0;
  size_t numberOfGroups = 0;
  if (this->Partitioning)
  {
    numberOfUnits = this->Partitioning->NumberOfUnits(paths, sources, readSelections);
    numberOfGroups = this->Partitioning->Groups(numberOfUnits).size();
    units = this->Partitioning->Selected(paths, sources, readSelections);
    if (units.size() != static_cast<size_t>(nPartitions))
    {
      throw std::runtime_error("The coordinate system and cell set produced " +
                               std::to_string(nPartitions) + " partitions for " +
                               std::to_string(units.size()) + " selected unit groups.");
    }
  }

  // One partition per block: coordinate_system, cell_set, then fields.
  std::vector<conduit::Node*> partitions(static_cast<size_t>(nPartitions), nullptr);
  for (conduit::index_t i = 0; i < nPartitions; i++)
  {
    conduit::Node& partition = builder.AddPartition(item);
    partitions[static_cast<size_t>(i)] = &partition;
    if (this->Partitioning)
    {
      this->Partitioning->RecordUnits(
        partition["units"], units[static_cast<size_t>(i)].second, numberOfUnits, numberOfGroups);
    }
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
        if (this->Partitioning)
        {
          fieldPtr->SetPartitioning(this->Partitioning);
        }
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
