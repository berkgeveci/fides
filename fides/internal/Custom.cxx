//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/Custom.h>

#include <fides/Keys.h>
#include <fides/internal/Partitioning.h>
#include <fides/internal/Value.h>

#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace fides
{
namespace datamodel
{

struct CustomObject::ArrayEntry
{
  std::string Key;
  std::unique_ptr<fides::datamodel::Array> Array;
  bool Optional = false;
};

struct CustomObject::ValueEntry
{
  std::string Key;
  conduit::Node Constant;
  std::unique_ptr<Value> FromData;
  bool Optional = false;
};

namespace
{

bool IsOptional(const rapidjson::Value& json, const std::string& what)
{
  if (!json.HasMember("optional"))
  {
    return false;
  }
  if (!json["optional"].IsBool())
  {
    throw std::runtime_error(what + ": optional must be a boolean.");
  }
  return json["optional"].GetBool();
}

/// The IR name of a child of an array's block node, for an array bound
/// under \c key: "values" becomes key, "values_<x>" becomes key_<x>.
std::string RenameForKey(const std::string& child, const std::string& key)
{
  static const std::string values = "values";
  if (child == values)
  {
    return key;
  }
  if (child.compare(0, values.size() + 1, values + "_") == 0)
  {
    return key + child.substr(values.size());
  }
  return key + "_" + child;
}

/// A value read from the data, as an int64 or float64 leaf (a scalar for
/// one value, an array otherwise).
void SetFromRaw(const fides::RawArray& raw, conduit::Node& out)
{
  const size_t n = raw.NumValues * static_cast<size_t>(raw.NumComponents);
  const bool isFloat = raw.Type == fides::DataType::Float32 || raw.Type == fides::DataType::Float64;
  if (isFloat)
  {
    std::vector<double> v(n);
    for (size_t i = 0; i < n; ++i)
    {
      v[i] = GetRawArrayValueAs<double>(raw, i);
    }
    if (n == 1)
    {
      out.set(v[0]);
    }
    else
    {
      out.set(v);
    }
  }
  else
  {
    std::vector<conduit::int64> v(n);
    for (size_t i = 0; i < n; ++i)
    {
      v[i] = GetRawArrayValueAs<conduit::int64>(raw, i);
    }
    if (n == 1)
    {
      out.set(v[0]);
    }
    else
    {
      out.set(v);
    }
  }
}

/// Refuses array and value names that would overwrite something else in
/// the custom type's IR node. The node holds "type" (the name consumers
/// dispatch on), what every array writes (BlockChildNames, renamed for the
/// array's key: a uniform array "mesh" writes "mesh_dims") and every value
/// under its key: all in one namespace. A name is also a Conduit path, so
/// it cannot reach into another node.
void CheckNames(const rapidjson::Value& json, const std::string& objectName)
{
  // Name -> "array 'x'" or "value 'x'".
  std::map<std::string, std::string> keys;
  std::vector<std::pair<std::string, std::string>> arrays; // key, array_type
  for (const char* kind : { "array", "value" })
  {
    const std::string group = std::string(kind) + "s";
    if (!json.HasMember(group.c_str()) || !json[group.c_str()].IsObject())
    {
      continue;
    }
    for (const auto& member : json[group.c_str()].GetObject())
    {
      const std::string key = member.name.GetString();
      const std::string what = std::string(kind) + " '" + key + "'";
      if (key.empty() || key == ".." || key.find('/') != std::string::npos)
      {
        throw std::runtime_error(objectName + " " + what +
                                 ": a name is a path in the IR: it cannot be empty, \"..\" "
                                 "or contain a '/'.");
      }
      if (key == "type")
      {
        throw std::runtime_error(objectName + " " + what +
                                 ": 'type' is reserved: in the IR it holds the name of the "
                                 "custom type.");
      }
      const auto inserted = keys.emplace(key, what);
      if (!inserted.second)
      {
        throw std::runtime_error(objectName + ": the name '" + key + "' is used twice (" +
                                 inserted.first->second + " and " + what +
                                 "): the arrays and values of a custom type share one "
                                 "namespace in the IR.");
      }
      if (std::string(kind) == "array")
      {
        // An entry that is not an array is refused when it is parsed.
        const bool typed = member.value.IsObject() && member.value.HasMember("array_type") &&
          member.value["array_type"].IsString();
        arrays.emplace_back(key, typed ? member.value["array_type"].GetString() : "");
      }
    }
  }
  // What each array writes: not the name of another array or of a value,
  // nor something another array writes.
  std::map<std::string, std::string> written; // name -> the key of its array
  for (const auto& array : arrays)
  {
    for (const std::string& child : BlockChildNames(array.second))
    {
      const std::string name = RenameForKey(child, array.first);
      const auto key = keys.find(name);
      if (key != keys.end() && name != array.first)
      {
        throw std::runtime_error(objectName + " " + key->second + ": the name '" + name +
                                 "' is reserved for array '" + array.first + "' (" + array.second +
                                 "), which writes it in the IR.");
      }
      const auto inserted = written.emplace(name, array.first);
      if (!inserted.second)
      {
        throw std::runtime_error(objectName + ": arrays '" + inserted.first->second + "' and '" +
                                 array.first + "' both write the name '" + name + "' in the IR.");
      }
    }
  }
}

}

CustomObject::CustomObject() = default;
CustomObject::~CustomObject() = default;

void CustomObject::ProcessJSON(const rapidjson::Value& json,
                               DataSourcesType& sources,
                               const std::string& objectName,
                               const std::string& typeKey)
{
  this->ObjectName = objectName;
  // A misspelt key ("array" for "arrays") would silently pass nothing.
  for (const auto& member : json.GetObject())
  {
    const std::string key = member.name.GetString();
    if (key != "name" && key != "arrays" && key != "values" && (typeKey.empty() || key != typeKey))
    {
      throw std::runtime_error(objectName + ": unknown key '" + key +
                               "' in a custom type (it has name, arrays and values).");
    }
  }
  if (!json.HasMember("name") || !json["name"].IsString())
  {
    throw std::runtime_error(objectName + ": a custom type needs a name.");
  }
  this->Name = json["name"].GetString();
  const auto slash = this->Name.find('/');
  if (slash == std::string::npos || slash == 0 || slash + 1 == this->Name.size())
  {
    throw std::runtime_error(objectName + ": the custom type name '" + this->Name +
                             "' must be namespaced, as in \"fides/xgc\".");
  }
  CheckNames(json, objectName);

  this->Arrays.clear();
  if (json.HasMember("arrays"))
  {
    if (!json["arrays"].IsObject())
    {
      throw std::runtime_error(objectName + ": arrays must be an object.");
    }
    for (const auto& member : json["arrays"].GetObject())
    {
      auto entry = std::make_unique<ArrayEntry>();
      entry->Key = member.name.GetString();
      const std::string what = objectName + " array '" + entry->Key + "'";
      if (!member.value.IsObject())
      {
        throw std::runtime_error(what + " must be an array object.");
      }
      entry->Optional = IsOptional(member.value, what);
      entry->Array = std::make_unique<Array>();
      entry->Array->ObjectName = what;
      entry->Array->ProcessJSON(member.value, sources);
      this->Arrays.push_back(std::move(entry));
    }
  }

  this->Values.clear();
  if (json.HasMember("values"))
  {
    if (!json["values"].IsObject())
    {
      throw std::runtime_error(objectName + ": values must be an object.");
    }
    for (const auto& member : json["values"].GetObject())
    {
      auto entry = std::make_unique<ValueEntry>();
      entry->Key = member.name.GetString();
      const std::string what = objectName + " value '" + entry->Key + "'";
      const auto& v = member.value;
      if (v.IsBool())
      {
        entry->Constant.set(static_cast<conduit::uint8>(v.GetBool() ? 1 : 0));
      }
      else if (v.IsInt64())
      {
        entry->Constant.set(static_cast<conduit::int64>(v.GetInt64()));
      }
      else if (v.IsNumber())
      {
        entry->Constant.set(v.GetDouble());
      }
      else if (v.IsString())
      {
        entry->Constant.set(std::string(v.GetString()));
      }
      else if (v.IsObject())
      {
        entry->Optional = IsOptional(v, what);
        entry->FromData = std::make_unique<Value>();
        entry->FromData->ObjectName = what;
        entry->FromData->ProcessJSON(v, sources);
      }
      else
      {
        throw std::runtime_error(what +
                                 " must be a boolean, a number, a string or a value object.");
      }
      this->Values.push_back(std::move(entry));
    }
  }
}

void CustomObject::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->Partitioning = partitioning;
  for (auto& entry : this->Arrays)
  {
    entry->Array->SetPartitioning(partitioning);
  }
}

void CustomObject::ReadValues(const std::unordered_map<std::string, std::string>& paths,
                              DataSourcesType& sources,
                              const fides::metadata::MetaData& selections,
                              conduit::Node& values)
{
  // The values are one set for the whole read, bound in every partition.
  // With a partitioning, BLOCK_SELECTION selects unit groups, which are not
  // the blocks of a value's variable.
  fides::metadata::MetaData valueSelections = selections;
  if (this->Partitioning)
  {
    valueSelections.Remove(fides::keys::BLOCK_SELECTION());
    valueSelections.Remove(fides::keys::READ_AS_MULTIBLOCK());
  }
  for (auto& entry : this->Values)
  {
    if (!entry->FromData)
    {
      values[entry->Key].set(entry->Constant);
      continue;
    }
    // An optional value may be absent from the source; any other failure
    // to read it is an error.
    if (entry->Optional && !entry->FromData->HasVariable(paths, sources, valueSelections))
    {
      continue;
    }
    // Values are small and used right away: read them synchronously.
    std::vector<fides::RawArray> raw =
      entry->FromData->Read(paths, sources, valueSelections, fides::io::ReadMode::Sync);
    if (raw.empty() || !raw[0].IsValid())
    {
      if (entry->Optional)
      {
        continue;
      }
      throw std::runtime_error(this->ObjectName + " value '" + entry->Key + "' is empty.");
    }
    SetFromRaw(raw[0], values[entry->Key]);
  }
}

void CustomObject::Read(const std::unordered_map<std::string, std::string>& paths,
                        DataSourcesType& sources,
                        const fides::metadata::MetaData& selections,
                        OutputBuilder& builder,
                        conduit::Node& blocks)
{
  // An empty selection reads no blocks (with a partitioning, no unit
  // groups): the item has no partitions, and nothing is read.
  size_t numberOfSelected = 0;
  if (this->Partitioning)
  {
    numberOfSelected = this->Partitioning->Selected(paths, sources, selections).size();
    if (numberOfSelected == 0)
    {
      return;
    }
  }
  else if (selections.Has(fides::keys::BLOCK_SELECTION()) &&
           selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION())
             .Data.empty())
  {
    return;
  }

  // Each array's per-partition nodes ({values, values_num_components,
  // values_units}), or nothing for an optional array that is not there.
  std::vector<conduit::Node> arrayBlocks(this->Arrays.size());
  for (size_t a = 0; a < this->Arrays.size(); ++a)
  {
    // An optional array may be absent from the source; any other failure
    // to read it is an error.
    if (this->Arrays[a]->Optional &&
        !this->Arrays[a]->Array->HasVariable(paths, sources, selections))
    {
      continue;
    }
    this->Arrays[a]->Array->Read(paths, sources, selections, builder, arrayBlocks[a]);
    // A data source returns nothing for a variable it does not have in the
    // selected step.
    if (arrayBlocks[a].number_of_children() == 0 && !this->Arrays[a]->Optional)
    {
      throw std::runtime_error(this->ObjectName + " array '" + this->Arrays[a]->Key +
                               "' could not be read (mark it \"optional\": true if it may be "
                               "absent).");
    }
  }

  size_t numberOfPartitions = 1;
  if (this->Partitioning)
  {
    numberOfPartitions = numberOfSelected;
  }
  else
  {
    for (const auto& b : arrayBlocks)
    {
      numberOfPartitions =
        std::max(numberOfPartitions, static_cast<size_t>(b.number_of_children()));
    }
  }

  conduit::Node values;
  this->ReadValues(paths, sources, selections, values);

  for (size_t p = 0; p < numberOfPartitions; ++p)
  {
    conduit::Node& node = blocks.append();
    node["type"] = this->Name;
    for (conduit::index_t v = 0; v < values.number_of_children(); ++v)
    {
      node[values.child(v).name()].set(values.child(v));
    }
    for (size_t a = 0; a < this->Arrays.size(); ++a)
    {
      const conduit::Node& b = arrayBlocks[a];
      const auto n = static_cast<size_t>(b.number_of_children());
      if (n == 0)
      {
        continue;
      }
      if (n != 1 && n != numberOfPartitions)
      {
        throw std::runtime_error(this->ObjectName + " array '" + this->Arrays[a]->Key + "' has " +
                                 std::to_string(n) + " blocks for " +
                                 std::to_string(numberOfPartitions) +
                                 " partitions: an array needs one block, or one per partition.");
      }
      const conduit::Node& src = b.child(static_cast<conduit::index_t>(n == 1 ? 0 : p));
      for (conduit::index_t c = 0; c < src.number_of_children(); ++c)
      {
        const conduit::Node& child = src.child(c);
        const std::string name = RenameForKey(child.name(), this->Arrays[a]->Key);
        // CheckNames refuses the data models that would get here.
        if (node.has_child(name))
        {
          throw std::runtime_error(this->ObjectName + " array '" + this->Arrays[a]->Key +
                                   "' would overwrite '" + name +
                                   "', which the custom type already holds.");
        }
        MoveNodeInto(child, node[name]);
      }
    }
  }
}

size_t CustomObject::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                       DataSourcesType& sources,
                                       const std::string& groupName)
{
  if (this->Partitioning)
  {
    // Outside a read: the count of the first step that holds it, in the
    // group asked for.
    fides::metadata::MetaData groupSelection;
    groupSelection.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(groupName));
    return this->Partitioning->NumberOfPartitions(paths, sources, groupSelection);
  }
  size_t result = 1;
  for (auto& entry : this->Arrays)
  {
    if (entry->Optional)
    {
      continue;
    }
    result = std::max(result, entry->Array->GetNumberOfBlocks(paths, sources, groupName));
  }
  return result;
}

std::set<std::string> CustomObject::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  for (auto& entry : this->Arrays)
  {
    if (!entry->Optional)
    {
      return entry->Array->GetGroupNames(paths, sources);
    }
  }
  return {};
}

void ArrayCustom::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->Custom.ProcessJSON(
    json, sources, this->ObjectName.empty() ? "array" : this->ObjectName, "array_type");
}

void ArrayCustom::Read(const std::unordered_map<std::string, std::string>& paths,
                       DataSourcesType& sources,
                       const fides::metadata::MetaData& selections,
                       OutputBuilder& builder,
                       conduit::Node& blocks)
{
  this->Custom.Read(paths, sources, selections, builder, blocks);
}

size_t ArrayCustom::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                      DataSourcesType& sources,
                                      const std::string& groupName)
{
  return this->Custom.GetNumberOfBlocks(paths, sources, groupName);
}

std::set<std::string> ArrayCustom::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  return this->Custom.GetGroupNames(paths, sources);
}

void ArrayCustom::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->ArrayBase::SetPartitioning(partitioning);
  this->Custom.SetPartitioning(partitioning);
}

void CellSetCustom::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->Custom.ProcessJSON(json, sources, "cell_set", "cell_set_type");
}

void CellSetCustom::Read(const std::unordered_map<std::string, std::string>& paths,
                         DataSourcesType& sources,
                         const fides::metadata::MetaData& selections,
                         OutputBuilder& builder,
                         conduit::Node& blocks)
{
  this->Custom.Read(paths, sources, selections, builder, blocks);
}

void CellSetCustom::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->CellSetBase::SetPartitioning(partitioning);
  this->Custom.SetPartitioning(partitioning);
}

}
}
