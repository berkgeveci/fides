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
#include <limits>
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
                             " must be an integer >= " + std::to_string(minimum) +
                             (std::string(name) == "group_size" ? " or \"all\"." : "."));
  }
  return json[name].GetInt64();
}

/// Room for \c count entries of a list of \c what, or an error that names
/// them: a count of the data model can be more than memory holds.
template <typename T>
void ReserveFor(std::vector<T>& list, int64_t count, const std::string& what)
{
  try
  {
    list.reserve(static_cast<size_t>(count));
  }
  catch (const std::exception&)
  {
    throw std::runtime_error("partitioning: " + std::to_string(count) + " " + what +
                             " are more than can be listed in memory.");
  }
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
  // A misspelt key would silently leave its default (no overlap, say).
  for (const auto& member : json.GetObject())
  {
    const std::string key = member.name.GetString();
    if (key != "type" && key != "count" && key != "group_size" && key != "overlap" && key != "wrap")
    {
      throw std::runtime_error("partitioning: unknown key '" + key +
                               "' (it has type, count, group_size, overlap and wrap).");
    }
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
  else if (count.IsObject() && count.HasMember("source") && count["source"].IsString() &&
           std::string(count["source"].GetString()) == "number_of_blocks")
  {
    // One unit per ADIOS block of a variable.
    for (const auto& member : count.GetObject())
    {
      const std::string key = member.name.GetString();
      if (key != "source" && key != "data_source" && key != "variable" && key != "static")
      {
        throw std::runtime_error("partitioning: count from number_of_blocks has an unknown key '" +
                                 key + "'.");
      }
    }
    if (!count.HasMember("data_source") || !count["data_source"].IsString() ||
        !count.HasMember("variable") || !count["variable"].IsString())
    {
      throw std::runtime_error("partitioning: count from number_of_blocks needs a data_source "
                               "and a variable.");
    }
    this->BlocksDataSource = count["data_source"].GetString();
    if (sources.find(this->BlocksDataSource) == sources.end())
    {
      throw std::runtime_error("partitioning: count: data_source." + this->BlocksDataSource +
                               " was not found.");
    }
    this->BlocksVariable = count["variable"].GetString();
    if (count.HasMember("static"))
    {
      if (!count["static"].IsBool())
      {
        throw std::runtime_error("partitioning: count: static must be a boolean.");
      }
      this->BlocksStatic = count["static"].GetBool();
    }
    this->CountFromBlocks = true;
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
  this->AllInOneGroup = json.HasMember("group_size") && json["group_size"].IsString() &&
    std::string(json["group_size"].GetString()) == "all";
  this->GroupSize = this->AllInOneGroup ? 1 : NonNegativeInt(json, "group_size", 1);
  this->Overlap = NonNegativeInt(json, "overlap", 0);
  if (this->AllInOneGroup && this->Overlap != 0)
  {
    throw std::runtime_error("partitioning: group_size \"all\" makes a single group, which has "
                             "no overlap: overlap must be 0 or left out, not " +
                             std::to_string(this->Overlap) + ".");
  }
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
                                        const fides::metadata::MetaData& selections,
                                        bool zeroIfMissing)
{
  if (!this->Count && !this->CountFromBlocks)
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
  int64_t count = 0;
  if (this->CountFromBlocks)
  {
    count = this->NumberOfBlocks(paths, sources, countSelections);
    if (count < 1 && zeroIfMissing)
    {
      return 0;
    }
    if (count < 1)
    {
      throw std::runtime_error("partitioning: the count is the number of blocks of '" +
                               this->BlocksVariable + "', which has none in the step read.");
    }
  }
  else
  {
    // The count is needed right away (it decides what is read), so it is
    // read synchronously.
    auto raw = this->Count->Read(paths, sources, countSelections, fides::io::ReadMode::Sync);
    if ((raw.empty() || raw[0].NumValues < 1) && zeroIfMissing)
    {
      return 0;
    }
    if (raw.empty() || raw[0].NumValues < 1)
    {
      throw std::runtime_error("partitioning: the count value is empty.");
    }
    count = GetRawArrayValueAs<int64_t>(raw[0], 0);
    if (count < 1)
    {
      throw std::runtime_error("partitioning: the count read from the data is " +
                               std::to_string(count) + "; it must be positive.");
    }
  }
  if (this->Reading)
  {
    this->CountOfRead = count;
    this->CountOfReadKey = key;
  }
  return count;
}

int64_t UnitPartitioning::NumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& countSelections)
{
  std::string group;
  if (countSelections.Has(fides::keys::GROUP_SELECTION()))
  {
    group = countSelections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
  }
  // A static variable is counted once, in the first step that holds it:
  // read step by step, the later steps need not hold it.
  if (this->BlocksStatic)
  {
    auto counted = this->StaticNumberOfBlocks.find(group);
    if (counted != this->StaticNumberOfBlocks.end())
    {
      return counted->second;
    }
  }
  const auto& ds = sources[this->BlocksDataSource];
  ds->OpenSource(paths, this->BlocksDataSource);
  // The blocks of the step read, counted as a partitioned array counts its
  // own (ArrayBasic::ReadDistributed): GetNumberOfBlocks counts those of the
  // engine's current step, which in random access is not the selected one;
  // a static variable's are those of the first step that holds it.
  int64_t count = 0;
  if (this->BlocksStatic || countSelections.Has(fides::keys::STEP_SELECTION()))
  {
    fides::metadata::MetaData stepSelections = countSelections;
    if (this->BlocksStatic)
    {
      stepSelections.Remove(fides::keys::STEP_SELECTION());
    }
    count =
      static_cast<int64_t>(ds->GetVariableDimensions(
                               this->BlocksVariable, stepSelections, fides::FieldAssociation::Cells)
                             .size());
  }
  else
  {
    count = static_cast<int64_t>(ds->GetNumberOfBlocks(this->BlocksVariable, group));
  }
  if (this->BlocksStatic && count > 0)
  {
    this->StaticNumberOfBlocks[group] = count;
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
  const int64_t numberOfGroups = this->AllInOneGroup ? 1 : numberOfUnits / this->GroupSize;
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
  // The overlap is compared with the room left, never added first: it is
  // any int64 of the data model, and a sum with it can overflow.
  if (this->Wrap && this->Overlap > numberOfUnits - largest)
  {
    throw std::runtime_error(
      "partitioning: overlap " + std::to_string(this->Overlap) + " with wrap makes a group of " +
      std::to_string(largest) + " units hold more than the " + std::to_string(numberOfUnits) +
      " units there are, some of them twice: with " + std::to_string(numberOfGroups) +
      " groups the overlap can be at most " + std::to_string(numberOfUnits - largest) + ".");
  }
  ReserveFor(groups, numberOfGroups, "unit groups");
  int64_t start = 0;
  for (int64_t g = 0; g < numberOfGroups; ++g)
  {
    const int64_t own = base + (g < remainder ? 1 : 0);
    // Without wrap, the overlap is cut at the last unit.
    const int64_t overlap =
      this->Wrap ? this->Overlap : std::min(this->Overlap, numberOfUnits - start - own);
    groups.push_back(UnitRange{ start, own + overlap });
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
  // The extra units are compared with the room left, never added first
  // (extra_units is any int64 of the data model): without wrap they are cut
  // at the last unit; with wrap they go on at unit 0, as far as the group's
  // first unit again (CheckExtraUnits refuses more).
  // (Subtracting first: numberOfUnits + 1 overflows for the largest count.)
  const int64_t room =
    this->Wrap ? numberOfUnits - group.Count + 1 : numberOfUnits - group.Start - group.Count;
  const int64_t extra = std::min(extraUnits, std::max<int64_t>(room, 0));
  if (extra > std::numeric_limits<int64_t>::max() - group.Count)
  {
    throw std::runtime_error("partitioning: a group of " + std::to_string(group.Count) +
                             " units and " + std::to_string(extra) +
                             " extra units are more units than can be counted.");
  }
  const int64_t count = group.Count + extra;
  std::vector<size_t> units;
  ReserveFor(units, count, "units of a group");
  // The units before the last one, then (with wrap) those from unit 0 on.
  const int64_t toTheEnd = numberOfUnits - group.Start;
  for (int64_t i = 0; i < count; ++i)
  {
    units.push_back(static_cast<size_t>(i < toTheEnd ? group.Start + i : i - toTheEnd));
  }
  return units;
}

int64_t UnitPartitioning::UnitsNeeded(const UnitRange& group,
                                      int64_t extraUnits,
                                      int64_t numberOfUnits) const
{
  // Compared with the room left, as in UnitsToRead. A group that goes on
  // at unit 0 has read the last unit.
  const int64_t toTheEnd = numberOfUnits - group.Start;
  if (group.Count > toTheEnd || extraUnits >= toTheEnd - group.Count)
  {
    return numberOfUnits;
  }
  return group.Start + group.Count + extraUnits;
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
  // Subtracting first: numberOfUnits + 1 overflows for the largest count.
  const int64_t most = numberOfUnits - largest + 1;
  if (extraUnits > most)
  {
    throw std::runtime_error(
      what + ": extra_units " + std::to_string(extraUnits) + " with wrap makes a group of " +
      std::to_string(largest) + " units read past its first unit again, of the " +
      std::to_string(numberOfUnits) + " units there are: a group's units and its extra units " +
      "may end with the group's first unit again, but no further, so extra_units can be at most " +
      std::to_string(most) + ".");
  }
  // The units a group reads are counted in an int64.
  if (extraUnits > std::numeric_limits<int64_t>::max() - largest)
  {
    throw std::runtime_error(what + ": extra_units " + std::to_string(extraUnits) +
                             " with a group of " + std::to_string(largest) +
                             " units makes more units than can be counted (at most " +
                             std::to_string(std::numeric_limits<int64_t>::max()) + ").");
  }
}

size_t UnitPartitioning::NumberOfPartitions(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections)
{
  const int64_t numberOfUnits = this->NumberOfUnits(paths, sources, selections, true);
  return numberOfUnits < 1 ? 0 : this->Groups(numberOfUnits).size();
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
