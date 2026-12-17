//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/Partitioning.h>

#include <fides/Keys.h>
#include <fides/internal/Value.h>

#include <algorithm>
#include <stdexcept>

namespace fides
{
namespace datamodel
{

namespace
{
int64_t NonNegativeInt(const rapidjson::Value& json, const char* name, int64_t minimum)
{
  if (!json.HasMember(name))
  {
    return minimum;
  }
  if (!json[name].IsInt64() || json[name].GetInt64() < minimum)
  {
    throw std::runtime_error(std::string("partitioning: ") + name +
                             " must be an integer >= " + std::to_string(minimum) + ".");
  }
  return json[name].GetInt64();
}
}

UnitPartitioning::UnitPartitioning() = default;
UnitPartitioning::~UnitPartitioning() = default;

void UnitPartitioning::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.IsObject())
  {
    throw std::runtime_error("partitioning must be an object.");
  }
  if (!json.HasMember("type") || !json["type"].IsString() ||
      std::string(json["type"].GetString()) != "unit_groups")
  {
    throw std::runtime_error("partitioning: type must be \"unit_groups\".");
  }
  if (!json.HasMember("count"))
  {
    throw std::runtime_error("partitioning: count (an integer or a value object) is required.");
  }
  const auto& count = json["count"];
  if (count.IsInt64())
  {
    if (count.GetInt64() < 1)
    {
      throw std::runtime_error("partitioning: count must be positive.");
    }
    this->ConstantCount = count.GetInt64();
  }
  else if (count.IsObject())
  {
    this->Count.reset(new Value());
    this->Count->ObjectName = "partitioning count";
    this->Count->ProcessJSON(count, sources);
  }
  else
  {
    throw std::runtime_error("partitioning: count must be an integer or a value object.");
  }
  this->GroupSize = NonNegativeInt(json, "group_size", 1);
  this->Overlap = NonNegativeInt(json, "overlap", 0);
  if (json.HasMember("wrap"))
  {
    if (!json["wrap"].IsBool())
    {
      throw std::runtime_error("partitioning: wrap must be a boolean.");
    }
    this->Wrap = json["wrap"].GetBool();
  }
}

int64_t UnitPartitioning::NumberOfUnits(const std::unordered_map<std::string, std::string>& paths,
                                        DataSourcesType& sources,
                                        const fides::metadata::MetaData& selections)
{
  if (!this->Count)
  {
    return this->ConstantCount;
  }
  // The count is one value for the whole step: it is read in the step and
  // the group (a collection item's name) of the read it belongs to, without
  // its block selection.
  fides::metadata::MetaData countSelections;
  if (selections.Has(fides::keys::STEP_SELECTION()))
  {
    countSelections.Set(fides::keys::STEP_SELECTION(),
                        selections.Get<fides::metadata::Index>(fides::keys::STEP_SELECTION()));
  }
  if (selections.Has(fides::keys::GROUP_SELECTION()))
  {
    countSelections.Set(fides::keys::GROUP_SELECTION(),
                        selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()));
  }
  const DataModelBase::ReadCacheKey key(countSelections, false, fides::io::IsVector::Auto);
  if (this->Reading && this->CountOfRead && this->CountOfReadKey == key)
  {
    return *this->CountOfRead;
  }
  // The count is needed right away (it decides what is read), so it is read
  // synchronously.
  auto raw = this->Count->Read(paths, sources, countSelections, fides::io::ReadMode::Sync);
  if (raw.empty() || raw[0].NumValues < 1)
  {
    throw std::runtime_error("partitioning: the count value is empty.");
  }
  const auto count = GetRawArrayValueAs<int64_t>(raw[0], 0);
  if (count < 1)
  {
    throw std::runtime_error("partitioning: the count read from the data is " +
                             std::to_string(count) + "; it must be positive.");
  }
  if (this->Reading)
  {
    this->CountOfRead = count;
    this->CountOfReadKey = key;
  }
  return count;
}

void UnitPartitioning::BeginRead()
{
  this->Reading = true;
  this->CountOfRead.reset();
  this->CountOfReadKey.reset();
}

void UnitPartitioning::EndRead()
{
  this->Reading = false;
  this->CountOfRead.reset();
  this->CountOfReadKey.reset();
}

std::vector<UnitRange> UnitPartitioning::Groups(int64_t numberOfUnits) const
{
  std::vector<UnitRange> groups;
  const int64_t numberOfGroups = numberOfUnits / this->GroupSize;
  if (numberOfGroups <= 1)
  {
    groups.push_back(UnitRange{ 0, numberOfUnits });
    return groups;
  }
  const int64_t base = numberOfUnits / numberOfGroups;
  const int64_t remainder = numberOfUnits % numberOfGroups;
  // With wrap, a group's overlap continues at unit 0: a group with more
  // units than there are would hold some twice.
  const int64_t largest = base + (remainder > 0 ? 1 : 0);
  if (this->Wrap && largest + this->Overlap > numberOfUnits)
  {
    throw std::runtime_error(
      "partitioning: overlap " + std::to_string(this->Overlap) + " with wrap makes a group of " +
      std::to_string(largest) + " units hold " + std::to_string(largest + this->Overlap) +
      " of the " + std::to_string(numberOfUnits) + " units, some of them twice: with " +
      std::to_string(numberOfGroups) + " groups the overlap can be at most " +
      std::to_string(numberOfUnits - largest) + ".");
  }
  int64_t start = 0;
  for (int64_t g = 0; g < numberOfGroups; ++g)
  {
    const int64_t own = base + (g < remainder ? 1 : 0);
    int64_t count = own + this->Overlap;
    if (!this->Wrap && start + count > numberOfUnits)
    {
      count = numberOfUnits - start;
    }
    groups.push_back(UnitRange{ start, count });
    start += own;
  }
  return groups;
}

std::vector<std::pair<size_t, UnitRange>> UnitPartitioning::Selected(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections)
{
  const auto groups = this->Groups(this->NumberOfUnits(paths, sources, selections));
  std::vector<std::pair<size_t, UnitRange>> selected;
  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    const auto& ids =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    for (size_t id : ids)
    {
      if (id >= groups.size())
      {
        // Name the group read (a collection item's name), if any.
        std::string of;
        if (selections.Has(fides::keys::GROUP_SELECTION()))
        {
          const auto& group =
            selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
          if (!group.empty())
          {
            of = " of '" + group + "'";
          }
        }
        throw std::runtime_error("BLOCK_SELECTION has block " + std::to_string(id) +
                                 ", which is not a unit group of the partitioning" + of +
                                 ": there are " + std::to_string(groups.size()) + " groups.");
      }
      selected.emplace_back(id, groups[id]);
    }
  }
  else
  {
    for (size_t id = 0; id < groups.size(); ++id)
    {
      selected.emplace_back(id, groups[id]);
    }
  }
  return selected;
}

std::vector<size_t> UnitPartitioning::UnitsToRead(const UnitRange& group,
                                                  int64_t extraUnits,
                                                  int64_t numberOfUnits) const
{
  std::vector<size_t> units;
  for (int64_t u = group.Start; u < group.Start + group.Count + extraUnits; ++u)
  {
    if (u >= numberOfUnits && !this->Wrap)
    {
      break;
    }
    units.push_back(static_cast<size_t>(u % numberOfUnits));
  }
  return units;
}

void UnitPartitioning::CheckExtraUnits(int64_t extraUnits,
                                       int64_t numberOfUnits,
                                       const std::string& what) const
{
  if (!this->Wrap || extraUnits == 0)
  {
    return;
  }
  int64_t largest = 0;
  for (const auto& group : this->Groups(numberOfUnits))
  {
    largest = std::max(largest, group.Count);
  }
  // A group's units and its extra units may come back to the group's first
  // unit (closing the ring: a single group of a periodic model ends with
  // unit 0 again), but no further.
  if (largest + extraUnits > numberOfUnits + 1)
  {
    throw std::runtime_error(
      what + ": extra_units " + std::to_string(extraUnits) + " with wrap makes a group of " +
      std::to_string(largest) + " units read " + std::to_string(largest + extraUnits) + " of the " +
      std::to_string(numberOfUnits) + " units: a group's units and its extra units may end with " +
      "the group's first unit again, but no further, so extra_units can be at most " +
      std::to_string(numberOfUnits + 1 - largest) + ".");
  }
}

size_t UnitPartitioning::NumberOfPartitions(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections)
{
  return this->Groups(this->NumberOfUnits(paths, sources, selections)).size();
}

void UnitPartitioning::RecordUnits(conduit::Node& node,
                                   const UnitRange& group,
                                   int64_t numberOfUnits,
                                   size_t numberOfPartitions) const
{
  node["start"] = static_cast<conduit::int64>(group.Start);
  node["count"] = static_cast<conduit::int64>(group.Count);
  node["total"] = static_cast<conduit::int64>(numberOfUnits);
  node["partitions"] = static_cast<conduit::int64>(numberOfPartitions);
  // A single group has no overlap, whatever the data model says.
  node["overlap"] = static_cast<conduit::int64>(numberOfPartitions > 1 ? this->Overlap : 0);
  node["wrap"] = static_cast<conduit::uint8>(this->Wrap ? 1 : 0);
}

}
}
