//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/ADIOSDataSource.h>
#include <fides/internal/Array.h>
#include <fides/internal/Custom.h>
#include <fides/internal/Partitioning.h>

#include <algorithm>
#include <numeric>

namespace fides
{
namespace datamodel
{

namespace
{

// Returns a vector of candidate blocks. This list will be populated with the
// list of blocks selected with `BLOCK_SELECTION`. If no such selection was
// given, the list is initialized to all blocks.
std::vector<size_t> GetCandidateBlocks(const fides::metadata::MetaData& selections,
                                       size_t numberOfBlocks)
{
  std::vector<size_t> candidateBlocks;

  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    candidateBlocks =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    if (candidateBlocks.size() != numberOfBlocks)
    {
      throw std::runtime_error(
        "Cannot compute spatial selection: inconsistent selection metadata.");
    }
  }
  else
  {
    candidateBlocks.resize(numberOfBlocks);
    std::iota(candidateBlocks.begin(), candidateBlocks.end(), 0);
  }
  return candidateBlocks;
}

bool BufferRange(const fides::Buffer& raw,
                 size_t stride,
                 size_t component,
                 double& rangeMin,
                 double& rangeMax)
{
  const size_t numberOfValues = raw.NumValues * static_cast<size_t>(raw.NumComponents);
  if (!raw.IsValid() || stride == 0 || component >= stride || component >= numberOfValues)
  {
    return false;
  }

  rangeMin = GetRawArrayValueAs<double>(raw, component);
  rangeMax = rangeMin;
  for (size_t index = component + stride; index < numberOfValues; index += stride)
  {
    const double value = GetRawArrayValueAs<double>(raw, index);
    rangeMin = std::min(rangeMin, value);
    rangeMax = std::max(rangeMax, value);
  }
  return true;
}

bool ScalarCoordinateRange(const fides::Buffer& raw, double& rangeMin, double& rangeMax)
{
  if (raw.NumComponents != 1)
  {
    return false;
  }
  return BufferRange(raw, 1, 0, rangeMin, rangeMax);
}

size_t ExplicitCoordinateStride(const fides::Buffer& raw)
{
  if ((raw.NumComponents > 1) && (raw.NumComponents <= 3))
  {
    return raw.NumComponents;
  }
  if (raw.NumComponents == 1 && raw.NumValues % 3 == 0)
  {
    // Some explicit coordinate variables are read as scalar arrays from an
    // Nx3 ADIOS2 block. Treat those as interleaved xyz triples.
    return 3;
  }
  // Invalid stride
  return 0;
}

std::optional<fides::metadata::SpatialBounds> ExplicitCoordinateBounds(const fides::Buffer& raw)
{
  if (!raw.IsValid())
  {
    return {};
  }

  size_t stride = ExplicitCoordinateStride(raw);
  if (stride < 1)
  {
    return {};
  }

  double blockMin[3];
  double blockMax[3];
  for (size_t axis = 0; axis < 3; ++axis)
  {
    if (axis < stride)
    {
      if (!BufferRange(raw, stride, axis, blockMin[axis], blockMax[axis]))
      {
        return {};
      }
    }
    else
    {
      blockMin[axis] = 0.0;
      blockMax[axis] = 0.0;
    }
  }

  return fides::metadata::SpatialBounds(
    blockMin[0], blockMax[0], blockMin[1], blockMax[1], blockMin[2], blockMax[2]);
}

bool BoundsIntersect(const fides::metadata::SpatialBounds& blockBounds,
                     const fides::metadata::SpatialBounds& selectionBounds)
{
  if ((blockBounds.XMax() < selectionBounds.XMin()) || blockBounds.XMin() > selectionBounds.XMax())
  {
    return false;
  }
  if ((blockBounds.YMax() < selectionBounds.YMin()) || blockBounds.YMin() > selectionBounds.YMax())
  {
    return false;
  }
  if ((blockBounds.ZMax() < selectionBounds.ZMin()) || blockBounds.ZMin() > selectionBounds.ZMax())
  {
    return false;
  }
  return true;
}

// The values of each block in \c blocks, the per-block nodes that an array's
// Emit recorded on \c builder. Used to look at coordinate values themselves
// instead of building data structures from them. A block without values is an
// absent Buffer. The buffers share ownership with \c builder, so they stay
// alive when it goes away.
std::vector<fides::Buffer> BlockValues(const OutputBuilder& builder, const conduit::Node& blocks)
{
  std::vector<fides::Buffer> arrays;
  const conduit::index_t numberOfBlocks = blocks.number_of_children();
  arrays.reserve(static_cast<size_t>(numberOfBlocks));
  for (conduit::index_t i = 0; i < numberOfBlocks; ++i)
  {
    arrays.push_back(fides::BufferFromNode(builder, blocks.child(i), "values"));
  }
  return arrays;
}

} // anonymous namespace

void ArrayPlaceholder::ProcessJSON(const rapidjson::Value& json, DataSourcesType&)
{
  if (!json.HasMember("array_type") || !json["array_type"].IsString())
  {
    throw std::runtime_error(this->ObjectName + " must provide a valid array_type.");
  }
  this->ArrayType = json["array_type"].GetString();

  if (!json.HasMember("data_source") || !json["data_source"].IsString())
  {
    throw std::runtime_error(this->ObjectName + " must provide a valid data_source.");
  }
  this->DataSourceName = json["data_source"].GetString();
}

void ArrayPlaceholder::Read(const std::unordered_map<std::string, std::string>&,
                            DataSourcesType&,
                            const fides::metadata::MetaData&,
                            OutputBuilder&,
                            conduit::Node&)
{
  throw std::runtime_error("ArrayPlaceholder::Read should not be called");
}

size_t ArrayPlaceholder::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>&,
                                           DataSourcesType&,
                                           const std::string&)
{
  throw std::runtime_error("ArrayPlaceholder::GetNumberOfBlocks should not be called");
}

std::set<std::string> ArrayPlaceholder::GetGroupNames(
  const std::unordered_map<std::string, std::string>&,
  DataSourcesType&)
{
  throw std::runtime_error("ArrayPlaceholder::GetGroupNames should not be called");
}

void ArrayBase::CollectReadRequests(const std::unordered_map<std::string, std::string>&,
                                    DataSourcesType&,
                                    const fides::metadata::MetaData&,
                                    std::vector<ReadRequest>&)
{
  // Default: subclasses that haven't been converted to the two-pass
  // flow contribute no requests. The default Emit then falls back
  // to the legacy Read.
}

void ArrayBase::Emit(const std::unordered_map<std::string, std::string>& paths,
                     DataSourcesType& sources,
                     const fides::metadata::MetaData& selections,
                     const ReadResultMap& /*results*/,
                     OutputBuilder& builder,
                     conduit::Node& blocks)
{
  this->Read(paths, sources, selections, builder, blocks);
}

bool ArrayBase::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>&,
  DataSourcesType&,
  const fides::metadata::MetaData&,
  const fides::metadata::SpatialBounds&,
  std::vector<size_t>&)
{
  return false;
}

bool ArrayBase::GetBlockMinMax(const std::unordered_map<std::string, std::string>&,
                               DataSourcesType&,
                               const fides::metadata::MetaData&,
                               std::vector<std::pair<double, double>>& ranges)
{
  ranges.clear();
  return false;
}

ArrayBase& Array::Impl() const
{
  if (!this->ArrayImpl)
  {
    throw std::runtime_error(
      this->Placeholder
        ? "The array of a wildcard field was used before the field was expanded from the "
          "file's attributes."
        : "The " + this->ObjectName + " was used before its JSON was processed.");
  }
  return *this->ArrayImpl;
}

void Array::Read(const std::unordered_map<std::string, std::string>& paths,
                 DataSourcesType& sources,
                 const fides::metadata::MetaData& selections,
                 OutputBuilder& builder,
                 conduit::Node& blocks)
{
  this->Impl().Read(paths, sources, selections, builder, blocks);
}

void Array::CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                                DataSourcesType& sources,
                                const fides::metadata::MetaData& selections,
                                std::vector<ReadRequest>& out)
{
  this->Impl().CollectReadRequests(paths, sources, selections, out);
}

void Array::Emit(const std::unordered_map<std::string, std::string>& paths,
                 DataSourcesType& sources,
                 const fides::metadata::MetaData& selections,
                 const ReadResultMap& results,
                 OutputBuilder& builder,
                 conduit::Node& blocks)
{
  this->Impl().Emit(paths, sources, selections, results, builder, blocks);
}

size_t Array::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                DataSourcesType& sources,
                                const std::string& groupName /*=""*/)
{
  return this->Impl().GetNumberOfBlocks(paths, sources, groupName);
}

std::set<std::string> Array::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  return this->Impl().GetGroupNames(paths, sources);
}

bool Array::HasVariable(const std::unordered_map<std::string, std::string>& paths,
                        DataSourcesType& sources,
                        const fides::metadata::MetaData& selections)
{
  return this->Impl().HasVariable(paths, sources, selections);
}

bool Array::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  const fides::metadata::SpatialBounds& bounds,
  std::vector<size_t>& blocks)
{
  return this->ArrayImpl->GetBlockSelectionForSpatialBounds(
    paths, sources, selections, bounds, blocks);
}

bool Array::GetBlockMinMax(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<std::pair<double, double>>& ranges)
{
  return this->Impl().GetBlockMinMax(paths, sources, selections, ranges);
}

std::vector<std::string> BlockChildNames(const std::string& arrayType)
{
  // A bound buffer, with its siblings.
  auto buffer = [](const std::string& key) {
    return std::vector<std::string>{ key, key + "_num_components", key + "_type_hint" };
  };
  if (arrayType == "basic")
  {
    // ArrayBasic::Read and ReadDistributed.
    std::vector<std::string> names = buffer("values");
    names.push_back("values_units");
    return names;
  }
  if (arrayType == "uniform_point_coordinates")
  {
    // EmitUniform.
    return { "type", "dims", "origin", "spacing", "start" };
  }
  if (arrayType == "cartesian_product" || arrayType == "composite")
  {
    // EmitAxes.
    std::vector<std::string> names{ "type" };
    for (const char* axis : { "x_values", "y_values", "z_values" })
    {
      const auto ofAxis = buffer(axis);
      names.insert(names.end(), ofAxis.begin(), ofAxis.end());
    }
    return names;
  }
  return {};
}

void Array::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("array_type") || !json["array_type"].IsString())
  {
    throw std::runtime_error(this->ObjectName + " must provide a valid array_type.");
  }
  const std::string& arrayType = json["array_type"].GetString();
  if (arrayType == "basic")
  {
    this->ArrayImpl.reset(new ArrayBasic());
  }
  else if (arrayType == "uniform_point_coordinates")
  {
    this->ArrayImpl.reset(new ArrayUniformPointCoordinates());
  }
  else if (arrayType == "cartesian_product")
  {
    this->ArrayImpl.reset(new ArrayCartesianProduct());
  }
  else if (arrayType == "composite")
  {
    this->ArrayImpl.reset(new ArrayComposite());
  }
  else if (arrayType == "custom")
  {
    if (!this->AllowCustom)
    {
      throw std::runtime_error(
        (this->ObjectName.empty() ? std::string() : this->ObjectName + ": ") +
        "array_type \"custom\" is only for the array of a coordinate_system: a cell_set is "
        "custom with \"cell_set_type\": \"custom\", a field has a custom block.");
    }
    this->ArrayImpl.reset(new ArrayCustom());
  }
  else if (arrayType == "xgc_coordinates" || arrayType == "xgc_field" ||
           arrayType == "gtc_coordinates" || arrayType == "gtc_field" ||
           arrayType == "gx_coordinates")
  {
    throw std::runtime_error(
      "array_type '" + arrayType +
      "' was removed: describe XGC, GTC and GX data with custom types and a partitioning "
      "(docs/dev/ir.md, \"Custom types\"; tests/test-xgc.json is an example).");
  }
  else
  {
    throw std::runtime_error(arrayType + " is not a valid array type.");
  }
  this->ArrayImpl->ObjectName = this->ObjectName;
  this->ArrayImpl->ProcessJSON(json, sources);
  if (this->Partitioning)
  {
    this->ArrayImpl->SetPartitioning(this->Partitioning);
  }
}

void Array::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->DataModelBase::SetPartitioning(partitioning);
  if (this->ArrayImpl)
  {
    this->ArrayImpl->SetPartitioning(partitioning);
  }
}

void Array::CreatePlaceholder(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (this->ArrayImpl)
  {
    throw std::runtime_error("ArrayPlaceholders should not have set ArrayImpl");
  }
  this->Placeholder.reset(new ArrayPlaceholder());
  this->Placeholder->ProcessJSON(json, sources);
}

void ArrayBasic::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->ArrayBase::ProcessJSON(json, sources);

  if (json.HasMember("is_vector"))
  {
    if (!json["is_vector"].IsString())
    {
      throw std::runtime_error(this->ObjectName +
                               ": is_vector must be the string \"true\", \"false\" or \"auto\".");
    }
    const std::string isVector = json["is_vector"].GetString();
    if (isVector == "true")
    {
      this->IsVector = fides::io::IsVector::Yes;
    }
    else if (isVector == "false")
    {
      this->IsVector = fides::io::IsVector::No;
    }
    else if (isVector == "auto")
    {
      this->IsVector = fides::io::IsVector::Auto;
    }
    else
    {
      throw std::runtime_error("Unrecognized value for is_vector: " + isVector);
    }
  }

  if (json.HasMember("distribution"))
  {
    const std::string distribution =
      json["distribution"].IsString() ? json["distribution"].GetString() : "";
    if (distribution == "auto")
    {
      this->Distribution = DistributionType::Auto;
    }
    else if (distribution == "shared")
    {
      this->Distribution = DistributionType::Shared;
    }
    else if (distribution == "partitioned")
    {
      this->Distribution = DistributionType::Partitioned;
    }
    else
    {
      throw std::runtime_error(this->ObjectName +
                               ": distribution must be \"auto\", \"shared\" or \"partitioned\".");
    }
  }
  if (json.HasMember("extra_units"))
  {
    if (!json["extra_units"].IsInt64() || json["extra_units"].GetInt64() < 0)
    {
      throw std::runtime_error(this->ObjectName + ": extra_units must be an integer >= 0.");
    }
    this->ExtraUnits = json["extra_units"].GetInt64();
    // A shared array is read whole: it has no units to add to.
    if (this->Distribution == DistributionType::Shared && this->ExtraUnits != 0)
    {
      throw std::runtime_error(this->ObjectName +
                               ": extra_units is for a partitioned array, not a \"shared\" one.");
    }
  }
}

namespace
{
/// One IR node per block carrying the block's buffer under \c values.
/// An empty block (a typed empty buffer) is a typed zero-length leaf, so the
/// block keeps the children of its siblings; a buffer without a type leaves
/// the block node empty, and the consumer skips it.
void EmitValues(const std::vector<fides::RawArray>& rawArrays,
                OutputBuilder& builder,
                conduit::Node& blocks)
{
  for (const auto& raw : rawArrays)
  {
    builder.BindBuffer(blocks.append(), "values", raw);
  }
}

/// The selections of a shared array's read: the whole array, not the
/// selected unit groups.
fides::metadata::MetaData WholeSelections(const fides::metadata::MetaData& selections)
{
  fides::metadata::MetaData whole = selections;
  whole.Remove(fides::keys::BLOCK_SELECTION());
  whole.Remove(fides::keys::READ_AS_MULTIBLOCK());
  return whole;
}

/// The selections of a partitioned array's read for one partition: the
/// blocks of \c units, as one array.
fides::metadata::MetaData UnitSelections(const fides::metadata::MetaData& selections,
                                         const std::vector<size_t>& units)
{
  fides::metadata::MetaData unitSelections = selections;
  unitSelections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>(units));
  unitSelections.Set(fides::keys::READ_AS_MULTIBLOCK(), fides::metadata::Bool(true));
  return unitSelections;
}

std::string GroupOf(const fides::metadata::MetaData& selections)
{
  if (selections.Has(fides::keys::GROUP_SELECTION()))
  {
    return selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
  }
  return std::string();
}
} // anonymous namespace

void ArrayBasic::Read(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      OutputBuilder& builder,
                      conduit::Node& blocks)
{
  if (this->Partitioning)
  {
    this->ReadDistributed(paths, sources, selections, builder, blocks);
    return;
  }
  this->CheckNoDistribution();
  EmitValues(this->ReadSelf(paths, sources, selections, this->IsVector), builder, blocks);
}

void ArrayBasic::CheckNoDistribution() const
{
  if (this->Distribution != DistributionType::Unspecified || this->ExtraUnits != 0)
  {
    throw std::runtime_error(this->ObjectName + " ('" + this->VariableName +
                             "'): distribution and extra_units need a partitioning in the data "
                             "model.");
  }
}

void ArrayBasic::ReadDistributed(const std::unordered_map<std::string, std::string>& paths,
                                 DataSourcesType& sources,
                                 const fides::metadata::MetaData& selections,
                                 OutputBuilder& builder,
                                 conduit::Node& blocks)
{
  const int64_t numberOfUnits = this->Partitioning->NumberOfUnits(paths, sources, selections);
  const auto selected = this->Partitioning->Selected(paths, sources, selections);
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);

  // The blocks of the selected step, which the count is read in too:
  // GetNumberOfBlocks counts those of the engine's current step, which
  // in random access is not the selected one. A static array is read
  // from the first step that holds it, which is what it counts.
  const std::string group = GroupOf(selections);
  auto countBlocks = [&]() -> size_t {
    if (this->IsStatic || selections.Has(fides::keys::STEP_SELECTION()))
    {
      fides::metadata::MetaData stepSelections = selections;
      stepSelections.Remove(fides::keys::BLOCK_SELECTION());
      stepSelections.Remove(fides::keys::READ_AS_MULTIBLOCK());
      if (this->IsStatic)
      {
        stepSelections.Remove(fides::keys::STEP_SELECTION());
      }
      return ds
        ->GetVariableDimensions(this->VariableName, stepSelections, fides::FieldAssociation::Cells)
        .size();
    }
    return ds->GetNumberOfBlocks(this->VariableName, group);
  };

  bool partitioned = this->Distribution == DistributionType::Partitioned;
  if (this->Distribution == DistributionType::Unspecified ||
      this->Distribution == DistributionType::Auto)
  {
    auto decided = this->StaticIsPartitioned.find(group);
    if (this->IsStatic && decided != this->StaticIsPartitioned.end())
    {
      partitioned = decided->second;
    }
    else
    {
      const size_t numberOfBlocks = countBlocks();
      partitioned = numberOfBlocks == static_cast<size_t>(numberOfUnits);
      if (this->IsStatic && numberOfBlocks > 0)
      {
        this->StaticIsPartitioned[group] = partitioned;
      }
    }
  }

  if (!partitioned)
  {
    // One array, bound in every partition.
    auto raw = this->ReadSelf(paths, sources, WholeSelections(selections), this->IsVector);
    if (raw.empty())
    {
      return;
    }
    if (raw.size() != 1)
    {
      throw std::runtime_error(this->ObjectName + " ('" + this->VariableName +
                               "') is shared by every partition and must read as one array, "
                               "but it reads as " +
                               std::to_string(raw.size()) + ".");
    }
    for (size_t p = 0; p < selected.size(); ++p)
    {
      builder.BindBuffer(blocks.append(), "values", raw[0]);
    }
    return;
  }

  // Reading a unit's block needs block selection, which ADIOS2's inline
  // engine does not offer.
  if (auto* adios = dynamic_cast<fides::io::ADIOSDataSource*>(ds.get()))
  {
    if (adios->GetEngineType() == fides::io::EngineType::Inline)
    {
      throw std::runtime_error(this->ObjectName + " ('" + this->VariableName +
                               "') is partitioned, which the ADIOS2 inline engine does not "
                               "support: use BP files or SST.");
    }
  }
  this->Partitioning->CheckExtraUnits(
    this->ExtraUnits, numberOfUnits, this->ObjectName + " ('" + this->VariableName + "')");
  // A unit is a block of the array: a group that reads units the array has
  // no block for is refused before its units are listed (the count is any
  // int64 of the data model or the data, and the list one entry per unit).
  // An "auto" array is partitioned because it has a block per unit; one
  // without blocks is not in the step, which the read below finds. The
  // blocks of an array with empty ones cannot be counted this way
  // (GetVariableDimensions refuses a zero-sized block): it is left to the
  // read, which names a block that is not there.
  // A static array keeps the count of the step it was first read from: step
  // by step, the current step may hold the variable with other blocks, and
  // the groups read before come from the cache, not from that step.
  size_t numberOfBlocks = 0;
  const auto counted = this->StaticNumberOfBlocks.find(group);
  if (this->IsStatic && counted != this->StaticNumberOfBlocks.end())
  {
    numberOfBlocks = counted->second;
  }
  else if (this->Distribution == DistributionType::Partitioned)
  {
    try
    {
      numberOfBlocks = countBlocks();
    }
    catch (const std::exception&)
    {
      numberOfBlocks = 0;
    }
  }
  size_t numberRead = 0;
  for (const auto& entry : selected)
  {
    const int64_t needed =
      this->Partitioning->UnitsNeeded(entry.second, this->ExtraUnits, numberOfUnits);
    if (numberOfBlocks > 0 && static_cast<uint64_t>(needed) > numberOfBlocks)
    {
      throw std::runtime_error(this->ObjectName + " ('" + this->VariableName +
                               "') is partitioned, with a block for each unit: unit group " +
                               std::to_string(entry.first) + " reads up to unit " +
                               std::to_string(needed - 1) + ", but there are only " +
                               std::to_string(numberOfBlocks) + " blocks.");
    }
    const auto units =
      this->Partitioning->UnitsToRead(entry.second, this->ExtraUnits, numberOfUnits);
    auto raw = this->ReadUnits(paths, sources, UnitSelections(selections, units));
    if (raw.empty())
    {
      // The variable is not in the selected step: no partition gets the
      // array, as for an array without a partitioning. It cannot be in the
      // step for some partitions only.
      if (numberRead > 0)
      {
        throw std::runtime_error(this->ObjectName + " ('" + this->VariableName +
                                 "') could be read for " + std::to_string(numberRead) +
                                 " partitions but not for unit group " +
                                 std::to_string(entry.first) + ".");
      }
      blocks.reset();
      return;
    }
    ++numberRead;
    if (this->IsStatic && numberOfBlocks > 0)
    {
      this->StaticNumberOfBlocks.emplace(group, numberOfBlocks);
    }
    conduit::Node& block = blocks.append();
    builder.BindBuffer(block, "values", raw[0]);
    block["values_units/start"] = static_cast<conduit::int64>(entry.second.Start);
    block["values_units/count"] = static_cast<conduit::int64>(units.size());
  }
}

std::vector<fides::RawArray> ArrayBasic::ReadUnits(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& unitSelections)
{
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  // The units' blocks as one array, with the components is_vector gives a
  // block, as for a shared array ("auto" by default).
  if (!this->IsStatic)
  {
    return ds->ReadMultiBlockVariable(this->VariableName, unitSelections, this->UnitsIsVector());
  }
  const DataModelBase::ReadCacheKey cacheKey(unitSelections, true, this->UnitsIsVector());
  for (const auto& entry : this->UnitsCache)
  {
    if (entry.first == cacheKey)
    {
      return entry.second;
    }
  }
  fides::metadata::MetaData firstStep = unitSelections;
  firstStep.Remove(fides::keys::STEP_SELECTION());
  auto raw = ds->ReadMultiBlockVariable(this->VariableName, firstStep, this->UnitsIsVector());
  if (!raw.empty())
  {
    this->UnitsCache.emplace_back(cacheKey, raw);
  }
  return raw;
}

bool ArrayBasic::HasCachedRead(const std::unordered_map<std::string, std::string>& paths,
                               DataSourcesType& sources,
                               const fides::metadata::MetaData& selections)
{
  if (!this->IsStatic)
  {
    return false;
  }
  if (!this->Partitioning)
  {
    return !this->Cache.empty() &&
      (this->CacheKey == ReadCacheKey(selections, true, this->IsVector));
  }
  // Shared or partitioned as ReadDistributed reads it; with "auto", as
  // decided at the array's first read (before it, nothing is cached).
  bool partitioned = this->Distribution == DistributionType::Partitioned;
  if (this->Distribution == DistributionType::Unspecified ||
      this->Distribution == DistributionType::Auto)
  {
    auto decided = this->StaticIsPartitioned.find(GroupOf(selections));
    if (decided == this->StaticIsPartitioned.end())
    {
      return false;
    }
    partitioned = decided->second;
  }
  if (!partitioned)
  {
    return !this->Cache.empty() &&
      (this->CacheKey == ReadCacheKey(WholeSelections(selections), true, this->IsVector));
  }
  const int64_t numberOfUnits = this->Partitioning->NumberOfUnits(paths, sources, selections);
  const auto selected = this->Partitioning->Selected(paths, sources, selections);
  if (selected.empty())
  {
    return false;
  }
  for (const auto& entry : selected)
  {
    const auto units =
      this->Partitioning->UnitsToRead(entry.second, this->ExtraUnits, numberOfUnits);
    const ReadCacheKey cacheKey(UnitSelections(selections, units), true, this->UnitsIsVector());
    if (std::none_of(this->UnitsCache.begin(),
                     this->UnitsCache.end(),
                     [&cacheKey](const auto& cached) { return cached.first == cacheKey; }))
    {
      return false;
    }
  }
  return true;
}

ReadRequest ArrayBasic::MakeReadRequest(const fides::metadata::MetaData& selections) const
{
  ReadRequest req;
  req.DataSourceName = this->DataSourceName;
  req.VariableName = this->VariableName;
  req.IsVector = this->IsVector;
  // ReadSelf dispatches on READ_AS_MULTIBLOCK in the selections; preserve
  // that behavior by promoting it to the explicit MultiBlock dispatch
  // flag here.
  req.MultiBlock = selections.Has(fides::keys::READ_AS_MULTIBLOCK()) &&
    selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  req.Selection = SelectionKey::From(selections, this->IsStatic);
  return req;
}

void ArrayBasic::CollectReadRequests(const std::unordered_map<std::string, std::string>&,
                                     DataSourcesType&,
                                     const fides::metadata::MetaData& selections,
                                     std::vector<ReadRequest>& out)
{
  // A partitioned data model reads per partition, outside the plan.
  if (this->Partitioning)
  {
    return;
  }
  this->CheckNoDistribution();
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, this->IsVector);
  // Static-cache hit: nothing to read this pass; Emit will use
  // this->Cache directly.
  if (this->IsStatic && !this->Cache.empty() && (this->CacheKey == cacheKey))
  {
    return;
  }
  out.push_back(this->MakeReadRequest(selections));
}

void ArrayBasic::Emit(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      const ReadResultMap& results,
                      OutputBuilder& builder,
                      conduit::Node& blocks)
{
  if (this->Partitioning)
  {
    this->ReadDistributed(paths, sources, selections, builder, blocks);
    return;
  }
  std::vector<fides::RawArray> rawArrays;
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, this->IsVector);
  if (this->IsStatic && !this->Cache.empty() && (this->CacheKey == cacheKey))
  {
    rawArrays = this->Cache;
  }
  else
  {
    auto req = this->MakeReadRequest(selections);
    auto it = results.find(req);
    if (it == results.end())
    {
      throw std::runtime_error("ArrayBasic::Emit: missing read result for variable '" +
                               this->VariableName + "'.");
    }
    rawArrays = it->second;
    if (this->IsStatic)
    {
      this->Cache = rawArrays;
      this->CacheKey = cacheKey;
    }
  }
  EmitValues(rawArrays, builder, blocks);
}

size_t ArrayBasic::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                     DataSourcesType& sources,
                                     const std::string& groupName /*=""*/)
{
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  return ds->GetNumberOfBlocks(this->VariableName, groupName);
}

std::set<std::string> ArrayBasic::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  return ds->GetGroupNames(this->VariableName);
}

bool ArrayBasic::GetBlockMinMax(const std::unordered_map<std::string, std::string>& paths,
                                DataSourcesType& sources,
                                const fides::metadata::MetaData& selections,
                                std::vector<std::pair<double, double>>& ranges)
{
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  return ds->GetVariableBlockMinMax(this->VariableName, selections, ranges);
}

bool ArrayBasic::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  const fides::metadata::SpatialBounds& bounds,
  std::vector<size_t>& blocks)
{
  blocks.clear();

  std::vector<std::optional<fides::metadata::SpatialBounds>> blockBounds;
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, this->IsVector);
  if (this->IsStatic && !this->SpatialBoundsCache.empty() &&
      (this->SpatialBoundsCacheKey == cacheKey))
  {
    // Spatial bounds should not have changed from last query.
    blockBounds = this->SpatialBoundsCache;
  }
  else
  {
    std::vector<ReadRequest> requests;
    this->CollectReadRequests(paths, sources, selections, requests);
    ReadResultMap results = ReadPlan::Execute(requests, paths, sources, selections);
    // The coordinates are read into a scratch IR, which keeps the buffers of
    // the deferred reads alive until the reads are performed below.
    fides::OutputBuilder scratch;
    conduit::Node coordinateBlocks;
    this->Emit(paths, sources, selections, results, scratch, coordinateBlocks);
    std::vector<fides::Buffer> coordinateArrays = BlockValues(scratch, coordinateBlocks);
    for (auto&& source : sources)
    {
      source.second->DoAllReads();
    }

    for (const auto& raw : coordinateArrays)
    {
      if (raw.IsValid() && ExplicitCoordinateStride(raw) < 1)
      {
        return false;
      }
    }

    blockBounds.reserve(coordinateArrays.size());
    for (size_t i = 0; i < coordinateArrays.size(); ++i)
    {
      blockBounds.push_back(ExplicitCoordinateBounds(coordinateArrays[i]));
    }
    if (this->IsStatic)
    {
      this->SpatialBoundsCache = blockBounds;
      this->SpatialBoundsCacheKey = cacheKey;
    }
    else
    {
      this->SpatialBoundsCache.clear();
      this->SpatialBoundsCacheKey.reset();
    }
  }

  std::vector<size_t> candidateBlocks = GetCandidateBlocks(selections, blockBounds.size());
  if (candidateBlocks.empty())
  {
    return true;
  }
  if (blockBounds.size() != candidateBlocks.size())
  {
    // Arrays read does not match number of candidate blocks.
    return false;
  }

  for (size_t i = 0; i < blockBounds.size(); ++i)
  {
    const auto& candidateBlockBounds = blockBounds[i];
    if (candidateBlockBounds && BoundsIntersect(*candidateBlockBounds, bounds))
    {
      blocks.push_back(candidateBlocks[i]);
    }
  }
  return true;
}

void ArrayUniformPointCoordinates::ProcessJSON(const rapidjson::Value& json,
                                               DataSourcesType& sources)
{
  if (!json.HasMember("dimensions") || !json["dimensions"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide a dimensions object.");
  }
  this->Dimensions.reset(new Value());
  const auto& dimensions = json["dimensions"];
  this->Dimensions->ProcessJSON(dimensions, sources);

  if (json.HasMember("origin") && json["origin"].IsObject())
  {
    this->Origin.reset(new Value());
    const auto& origin = json["origin"];
    this->Origin->ProcessJSON(origin, sources);
  }

  if (json.HasMember("spacing") && json["spacing"].IsObject())
  {
    this->Spacing.reset(new Value());
    const auto& spacing = json["spacing"];
    this->Spacing->ProcessJSON(spacing, sources);
  }

  if (json.HasMember("start") && json["start"].IsObject())
  {
    this->Start.reset(new Value());
    const auto& start = json["start"];
    this->Start->ProcessJSON(start, sources);
  }

  //See if we are using variable shape, or variables for dims/origin/spacing.
  this->DefinedFromVariableShape = true;
  if (dimensions.HasMember("source"))
  {
    std::string dimSrc, originSrc, spacingSrc;
    dimSrc = dimensions["source"].GetString();

    if (this->Spacing)
    {
      const auto& spacing = json["spacing"];
      if (spacing.HasMember("source"))
      {
        spacingSrc = spacing["source"].GetString();
      }
    }

    if (this->Origin)
    {
      const auto& origin = json["origin"];
      if (origin.HasMember("source"))
      {
        originSrc = origin["source"].GetString();
      }
    }

    if (dimSrc == "array_variable" && originSrc == "array_variable" &&
        spacingSrc == "array_variable")
    {
      this->DefinedFromVariableShape = false;
    }
  }
}

namespace
{
/// A "uniform" coordinate_system node. The origin stays global; the
/// per-block start (when known) rides along under \c start and is moved
/// onto \c cell_set/start by DataSetModel, so the coordinate node
/// itself never carries it in the final IR.
void EmitUniform(conduit::Node& blocks,
                 const int64_t dims[3],
                 const double origin[3],
                 const double spacing[3],
                 const int64_t* start)
{
  conduit::Node& cs = blocks.append();
  cs["type"] = "uniform";
  SetInt64Triple(cs["dims"], dims);
  SetDoubleTriple(cs["origin"], origin);
  SetDoubleTriple(cs["spacing"], spacing);
  if (start != nullptr)
  {
    SetInt64Triple(cs["start"], start);
  }
}
} // anonymous namespace

void ArrayUniformPointCoordinates::Read(const std::unordered_map<std::string, std::string>& paths,
                                        DataSourcesType& sources,
                                        const fides::metadata::MetaData& selections,
                                        OutputBuilder& /*builder*/,
                                        conduit::Node& blocks)
{

  if (this->DefinedFromVariableShape)
  {
    // Sync: dims/origins/spacings are dereferenced inline below via
    // GetRawArrayValueAs<>, before the next EndStep() / PerformGets() flush.
    std::vector<fides::RawArray> dims =
      this->Dimensions->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    std::vector<fides::RawArray> origins;
    if (this->Origin)
    {
      origins = this->Origin->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    }
    std::vector<fides::RawArray> spacings;
    if (this->Spacing)
    {
      spacings = this->Spacing->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    }

    for (const auto& dimRaw : dims)
    {
      const auto numDimValues = dimRaw.NumValues;
      int64_t dimValues[3] = { static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 0)),
                               static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 1)),
                               static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 2)) };
      double originA[3] = { 0.0, 0.0, 0.0 };
      double spacingA[3] = { 1.0, 1.0, 1.0 };
      if (this->Origin)
      {
        originA[0] = GetRawArrayValueAs<double>(origins[0], 0);
        originA[1] = GetRawArrayValueAs<double>(origins[0], 1);
        originA[2] = GetRawArrayValueAs<double>(origins[0], 2);
      }
      if (this->Spacing)
      {
        spacingA[0] = GetRawArrayValueAs<double>(spacings[0], 0);
        spacingA[1] = GetRawArrayValueAs<double>(spacings[0], 1);
        spacingA[2] = GetRawArrayValueAs<double>(spacings[0], 2);
      }
      // The per-block start index (present in the raw array only when the
      // dimensions come from variable_dimensions) ends up as
      // cell_set/start; consumers fold it into a local origin (Viskores) or
      // use it for extents (VTK).
      int64_t startA[3] = { 0, 0, 0 };
      if (numDimValues >= 6)
      {
        for (int i = 0; i < 3; i++)
        {
          startA[i] = static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, i + 3));
        }
      }
      EmitUniform(blocks, dimValues, originA, spacingA, startA);
    }
  }
  else
  {
    // Per-block dims/origin/spacing from ADIOS variables.
    // Sync: dimRaw/originRaw/spacingRaw are dereferenced inline below via
    // GetRawArrayValueAs<>, before the next EndStep() / PerformGets() flush.
    this->DimensionArrays =
      this->Dimensions->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    this->OriginArrays = this->Origin->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    this->SpacingArrays =
      this->Spacing->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    // Optional extent start: present only when the file recorded it. Consumed
    // inline below (Sync), so a local is sufficient. When absent, the extent
    // defaults to starting at 0 -- the historical behavior.
    std::vector<fides::RawArray> startArrays;
    if (this->Start)
    {
      startArrays = this->Start->Read(paths, sources, selections, fides::io::ReadMode::Sync);
    }

    size_t nBlocks = this->DimensionArrays.size();
    for (size_t i = 0; i < nBlocks; i++)
    {
      const auto& dimRaw = this->DimensionArrays[i];
      const auto& originRaw = this->OriginArrays[i];
      const auto& spacingRaw = this->SpacingArrays[i];

      int64_t dimValues[3] = { static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 0)),
                               static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 1)),
                               static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 2)) };
      double originA[3] = { GetRawArrayValueAs<double>(originRaw, 0),
                            GetRawArrayValueAs<double>(originRaw, 1),
                            GetRawArrayValueAs<double>(originRaw, 2) };
      double spacingA[3] = { GetRawArrayValueAs<double>(spacingRaw, 0),
                             GetRawArrayValueAs<double>(spacingRaw, 1),
                             GetRawArrayValueAs<double>(spacingRaw, 2) };

      if (i < startArrays.size())
      {
        const auto& startRaw = startArrays[i];
        int64_t startA[3] = { GetRawArrayValueAs<int64_t>(startRaw, 0),
                              GetRawArrayValueAs<int64_t>(startRaw, 1),
                              GetRawArrayValueAs<int64_t>(startRaw, 2) };
        EmitUniform(blocks, dimValues, originA, spacingA, startA);
      }
      else
      {
        EmitUniform(blocks, dimValues, originA, spacingA, nullptr);
      }
    }

    this->DimensionArrays.clear();
    this->OriginArrays.clear();
    this->SpacingArrays.clear();
  }
}


size_t ArrayUniformPointCoordinates::GetNumberOfBlocks(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const std::string& groupName /*=""*/)
{
  return this->Dimensions->GetNumberOfBlocks(paths, sources, groupName);
}

std::set<std::string> ArrayUniformPointCoordinates::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  return this->Dimensions->GetGroupNames(paths, sources);
}

bool ArrayUniformPointCoordinates::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  const fides::metadata::SpatialBounds& bounds,
  std::vector<size_t>& blocks)
{
  blocks.clear();

  fides::metadata::MetaData metadataSelections = selections;
  metadataSelections.Remove(fides::keys::SPATIAL_SELECTION());

  std::vector<fides::Buffer> dims =
    this->Dimensions->Read(paths, sources, metadataSelections, fides::io::ReadMode::Sync);

  std::vector<size_t> candidateBlocks = GetCandidateBlocks(metadataSelections, dims.size());
  if (candidateBlocks.empty())
  {
    return true;
  }

  std::vector<fides::Buffer> origins;
  if (this->Origin)
  {
    origins = this->Origin->Read(paths, sources, metadataSelections, fides::io::ReadMode::Sync);
  }
  std::vector<fides::Buffer> spacings;
  if (this->Spacing)
  {
    spacings = this->Spacing->Read(paths, sources, metadataSelections, fides::io::ReadMode::Sync);
  }
  std::vector<fides::Buffer> starts;
  if (!this->DefinedFromVariableShape && this->Start)
  {
    starts = this->Start->Read(paths, sources, metadataSelections, fides::io::ReadMode::Sync);
  }

  if (!this->DefinedFromVariableShape)
  {
    if (origins.size() != dims.size() || spacings.size() != dims.size())
    {
      throw std::runtime_error(
        "Cannot compute spatial selection: inconsistent uniform coordinate metadata.");
    }
  }

  const double queryMin[3] = { bounds.XMin(), bounds.YMin(), bounds.ZMin() };
  const double queryMax[3] = { bounds.XMax(), bounds.YMax(), bounds.ZMax() };

  for (size_t i = 0; i < dims.size(); ++i)
  {
    const fides::Buffer& dimRaw = dims[i];
    const size_t numDimValues = dimRaw.NumValues * static_cast<size_t>(dimRaw.NumComponents);
    if (numDimValues < 3)
    {
      throw std::runtime_error(
        "Cannot compute spatial selection: uniform dimensions must contain 3 values.");
    }

    size_t dimValues[3] = { GetRawArrayValueAs<std::size_t>(dimRaw, 0),
                            GetRawArrayValueAs<std::size_t>(dimRaw, 1),
                            GetRawArrayValueAs<std::size_t>(dimRaw, 2) };
    int64_t startValues[3] = { 0, 0, 0 };
    if (this->DefinedFromVariableShape && numDimValues >= 6)
    {
      startValues[0] = static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 3));
      startValues[1] = static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 4));
      startValues[2] = static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(dimRaw, 5));
    }
    else if (!this->DefinedFromVariableShape && i < starts.size())
    {
      const fides::Buffer& startRaw = starts[i];
      const size_t numStartValues =
        startRaw.NumValues * static_cast<size_t>(startRaw.NumComponents);
      if (numStartValues < 3)
      {
        throw std::runtime_error(
          "Cannot compute spatial selection: uniform starts must contain 3 values.");
      }
      startValues[0] = GetRawArrayValueAs<int64_t>(startRaw, 0);
      startValues[1] = GetRawArrayValueAs<int64_t>(startRaw, 1);
      startValues[2] = GetRawArrayValueAs<int64_t>(startRaw, 2);
    }

    double originValues[3] = { 0.0, 0.0, 0.0 };
    if (!origins.empty())
    {
      const size_t originIndex = this->DefinedFromVariableShape ? 0 : i;
      const fides::Buffer& originRaw = origins[std::min(originIndex, origins.size() - 1)];
      originValues[0] = GetRawArrayValueAs<double>(originRaw, 0);
      originValues[1] = GetRawArrayValueAs<double>(originRaw, 1);
      originValues[2] = GetRawArrayValueAs<double>(originRaw, 2);
    }

    double spacingValues[3] = { 1.0, 1.0, 1.0 };
    if (this->Spacing && !spacings.empty())
    {
      const size_t spacingIndex = this->DefinedFromVariableShape ? 0 : i;
      const fides::Buffer& spacingRaw = spacings[std::min(spacingIndex, spacings.size() - 1)];
      spacingValues[0] = GetRawArrayValueAs<double>(spacingRaw, 0);
      spacingValues[1] = GetRawArrayValueAs<double>(spacingRaw, 1);
      spacingValues[2] = GetRawArrayValueAs<double>(spacingRaw, 2);
    }

    bool intersects = true;
    for (int axis = 0; axis < 3; ++axis)
    {
      if (dimValues[axis] == 0)
      {
        intersects = false;
        break;
      }
      // Fold the block start into the physical coordinate range so spatial
      // filtering matches the coordinates materialized later.
      const double first =
        originValues[axis] + spacingValues[axis] * static_cast<double>(startValues[axis]);
      const double last = originValues[axis] +
        spacingValues[axis] *
          (static_cast<double>(startValues[axis]) + static_cast<double>(dimValues[axis]) - 1.0);
      const double blockMin = std::min(first, last);
      const double blockMax = std::max(first, last);
      if (blockMax < queryMin[axis] || blockMin > queryMax[axis])
      {
        intersects = false;
        break;
      }
    }

    if (intersects)
    {
      blocks.push_back(candidateBlocks[i]);
    }
  }

  return true;
}

void ArrayCartesianProduct::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("x_array") || !json["x_array"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide a x_array object.");
  }
  this->XArray.reset(new Array());
  this->XArray->ObjectName = this->ObjectName + " x_array";
  const auto& xarray = json["x_array"];
  this->XArray->ProcessJSON(xarray, sources);

  if (!json.HasMember("y_array") || !json["y_array"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide a y_array object.");
  }
  this->YArray.reset(new Array());
  this->YArray->ObjectName = this->ObjectName + " y_array";
  const auto& yarray = json["y_array"];
  this->YArray->ProcessJSON(yarray, sources);

  if (!json.HasMember("z_array") || !json["z_array"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide a z_array object.");
  }
  this->ZArray.reset(new Array());
  this->ZArray->ObjectName = this->ObjectName + " z_array";
  const auto& zarray = json["z_array"];
  this->ZArray->ProcessJSON(zarray, sources);
}

void ArrayCartesianProduct::Read(const std::unordered_map<std::string, std::string>& paths,
                                 DataSourcesType& sources,
                                 const fides::metadata::MetaData& selections,
                                 OutputBuilder& builder,
                                 conduit::Node& blocks)
{
  std::vector<ReadRequest> reqs;
  this->CollectReadRequests(paths, sources, selections, reqs);
  ReadResultMap results = ReadPlan::Execute(reqs, paths, sources, selections);
  this->Emit(paths, sources, selections, results, builder, blocks);
}

namespace
{
/// Emit one x/y/z-axis coordinate_system node per block of the given
/// \c type ("rectilinear" or "composite") from the three children's
/// per-block \c values nodes.
void EmitAxes(const char* type,
              Array& xArray,
              Array& yArray,
              Array& zArray,
              const std::unordered_map<std::string, std::string>& paths,
              DataSourcesType& sources,
              const fides::metadata::MetaData& selections,
              const ReadResultMap& results,
              OutputBuilder& builder,
              conduit::Node& blocks)
{
  conduit::Node xBlocks, yBlocks, zBlocks;
  xArray.Emit(paths, sources, selections, results, builder, xBlocks);
  yArray.Emit(paths, sources, selections, results, builder, yBlocks);
  zArray.Emit(paths, sources, selections, results, builder, zBlocks);
  const conduit::index_t nArrays = xBlocks.number_of_children();
  for (conduit::index_t i = 0; i < nArrays; i++)
  {
    conduit::Node& cs = blocks.append();
    cs["type"] = type;
    builder.BindBuffer(cs, "x_values", BufferFromNode(builder, xBlocks[i], "values"));
    builder.BindBuffer(cs, "y_values", BufferFromNode(builder, yBlocks[i], "values"));
    builder.BindBuffer(cs, "z_values", BufferFromNode(builder, zBlocks[i], "values"));
  }
}
} // anonymous namespace

void ArrayCartesianProduct::CollectReadRequests(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  std::vector<ReadRequest>& out)
{
  // Forward to each child Array; the inner ArrayBasic appends its
  // request, and the outer Array wrapper plumbs it through. If two
  // children point at the same variable (rare, but possible), the
  // ReadPlan dedup folds them.
  this->XArray->CollectReadRequests(paths, sources, selections, out);
  this->YArray->CollectReadRequests(paths, sources, selections, out);
  this->ZArray->CollectReadRequests(paths, sources, selections, out);
}

void ArrayCartesianProduct::Emit(const std::unordered_map<std::string, std::string>& paths,
                                 DataSourcesType& sources,
                                 const fides::metadata::MetaData& selections,
                                 const ReadResultMap& results,
                                 OutputBuilder& builder,
                                 conduit::Node& blocks)
{
  EmitAxes("rectilinear",
           *this->XArray,
           *this->YArray,
           *this->ZArray,
           paths,
           sources,
           selections,
           results,
           builder,
           blocks);
}

size_t ArrayCartesianProduct::GetNumberOfBlocks(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const std::string& groupName /*=""*/)
{
  return this->XArray->GetNumberOfBlocks(paths, sources, groupName);
}

std::set<std::string> ArrayCartesianProduct::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  return this->XArray->GetGroupNames(paths, sources);
}

bool ArrayCartesianProduct::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  const fides::metadata::SpatialBounds& selectBounds,
  std::vector<size_t>& blocks)
{
  blocks.clear();

  std::vector<std::pair<double, double>> xRanges;
  std::vector<std::pair<double, double>> yRanges;
  std::vector<std::pair<double, double>> zRanges;
  const bool hasMetadataRanges =
    this->XArray->GetBlockMinMax(paths, sources, selections, xRanges) &&
    this->YArray->GetBlockMinMax(paths, sources, selections, yRanges) &&
    this->ZArray->GetBlockMinMax(paths, sources, selections, zRanges);
  if (hasMetadataRanges)
  {
    if (xRanges.size() != yRanges.size() || xRanges.size() != zRanges.size())
    {
      throw std::runtime_error(
        "Cannot compute spatial selection: inconsistent rectilinear coordinate metadata.");
    }

    std::vector<size_t> candidateBlocks = GetCandidateBlocks(selections, xRanges.size());
    if (candidateBlocks.empty())
    {
      return true;
    }

    for (size_t i = 0; i < xRanges.size(); ++i)
    {
      fides::metadata::SpatialBounds blockBounds(std::min(xRanges[i].first, xRanges[i].second),
                                                 std::max(xRanges[i].first, xRanges[i].second),
                                                 std::min(yRanges[i].first, yRanges[i].second),
                                                 std::max(yRanges[i].first, yRanges[i].second),
                                                 std::min(zRanges[i].first, zRanges[i].second),
                                                 std::max(zRanges[i].first, zRanges[i].second));
      if (BoundsIntersect(blockBounds, selectBounds))
      {
        blocks.push_back(candidateBlocks[i]);
      }
    }
    return true;
  }

  std::vector<ReadRequest> requests;
  this->XArray->CollectReadRequests(paths, sources, selections, requests);
  this->YArray->CollectReadRequests(paths, sources, selections, requests);
  this->ZArray->CollectReadRequests(paths, sources, selections, requests);
  ReadResultMap results = ReadPlan::Execute(requests, paths, sources, selections);
  // The axes are read into a scratch IR, which keeps the buffers of the
  // deferred reads alive until the reads are performed below.
  fides::OutputBuilder scratch;
  conduit::Node xBlocks, yBlocks, zBlocks;
  this->XArray->Emit(paths, sources, selections, results, scratch, xBlocks);
  this->YArray->Emit(paths, sources, selections, results, scratch, yBlocks);
  this->ZArray->Emit(paths, sources, selections, results, scratch, zBlocks);
  std::vector<fides::Buffer> xArrays = BlockValues(scratch, xBlocks);
  std::vector<fides::Buffer> yArrays = BlockValues(scratch, yBlocks);
  std::vector<fides::Buffer> zArrays = BlockValues(scratch, zBlocks);
  for (auto&& source : sources)
  {
    source.second->DoAllReads();
  }

  if (xArrays.size() != yArrays.size() || xArrays.size() != zArrays.size())
  {
    throw std::runtime_error(
      "Cannot compute spatial selection: inconsistent rectilinear coordinate metadata.");
  }
  for (size_t i = 0; i < xArrays.size(); ++i)
  {
    if (xArrays[i].NumComponents != 1 || yArrays[i].NumComponents != 1 ||
        zArrays[i].NumComponents != 1)
    {
      return false;
    }
  }

  std::vector<size_t> candidateBlocks = GetCandidateBlocks(selections, xArrays.size());
  if (candidateBlocks.empty())
  {
    return true;
  }

  for (size_t i = 0; i < xArrays.size(); ++i)
  {
    double blockMin[3] = { 0.0, 0.0, 0.0 };
    double blockMax[3] = { 0.0, 0.0, 0.0 };
    if (ScalarCoordinateRange(xArrays[i], blockMin[0], blockMax[0]) &&
        ScalarCoordinateRange(yArrays[i], blockMin[1], blockMax[1]) &&
        ScalarCoordinateRange(zArrays[i], blockMin[2], blockMax[2]) &&
        BoundsIntersect(
          { blockMin[0], blockMax[0], blockMin[1], blockMax[1], blockMin[2], blockMax[2] },
          selectBounds))
    {
      blocks.push_back(candidateBlocks[i]);
    }
  }
  return true;
}

void ArrayComposite::Read(const std::unordered_map<std::string, std::string>& paths,
                          DataSourcesType& sources,
                          const fides::metadata::MetaData& selections,
                          OutputBuilder& builder,
                          conduit::Node& blocks)
{
  std::vector<ReadRequest> reqs;
  this->CollectReadRequests(paths, sources, selections, reqs);
  ReadResultMap results = ReadPlan::Execute(reqs, paths, sources, selections);
  this->Emit(paths, sources, selections, results, builder, blocks);
}

void ArrayComposite::Emit(const std::unordered_map<std::string, std::string>& paths,
                          DataSourcesType& sources,
                          const fides::metadata::MetaData& selections,
                          const ReadResultMap& results,
                          OutputBuilder& builder,
                          conduit::Node& blocks)
{
  EmitAxes("composite",
           *this->XArray,
           *this->YArray,
           *this->ZArray,
           paths,
           sources,
           selections,
           results,
           builder,
           blocks);
}

}
}
