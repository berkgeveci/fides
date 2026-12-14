//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/DataModel.h>

#include <fides/DataSource.h>
#include <fides/Keys.h>

namespace fides
{
namespace datamodel
{

void MoveNodeInto(const conduit::Node& src, conduit::Node& dst)
{
  const conduit::DataType& dt = src.dtype();
  if (dt.is_empty())
  {
    return;
  }
  if (dt.is_object())
  {
    for (conduit::index_t i = 0; i < src.number_of_children(); ++i)
    {
      const conduit::Node& child = src.child(i);
      MoveNodeInto(child, dst[child.name()]);
    }
  }
  else if (dt.is_list())
  {
    for (conduit::index_t i = 0; i < src.number_of_children(); ++i)
    {
      MoveNodeInto(src.child(i), dst.append());
    }
  }
  else if (src.is_data_external())
  {
    dst.set_external(dt, const_cast<void*>(src.data_ptr()));
  }
  else
  {
    dst.set(src);
  }
}

void SetInt64Triple(conduit::Node& node, const int64_t v[3])
{
  const conduit::int64 tmp[3] = { static_cast<conduit::int64>(v[0]),
                                  static_cast<conduit::int64>(v[1]),
                                  static_cast<conduit::int64>(v[2]) };
  node.set(tmp, 3);
}

void SetDoubleTriple(conduit::Node& node, const double v[3])
{
  node.set(v, 3);
}

DataModelBase::ReadCacheKey::ReadCacheKey(const fides::metadata::MetaData& selections,
                                          bool isStatic,
                                          fides::io::IsVector isItVector)
{
  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    this->BlockSelection =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
  }
  if (!isStatic && selections.Has(fides::keys::STEP_SELECTION()))
  {
    this->StepSelection =
      selections.Get<fides::metadata::Index>(fides::keys::STEP_SELECTION()).Data;
  }
  if (selections.Has(fides::keys::GROUP_SELECTION()))
  {
    this->GroupSelection =
      selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
  }
  this->ReadAsMultiBlock = selections.Has(fides::keys::READ_AS_MULTIBLOCK()) &&
    selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  this->IsVector = isItVector;
}

bool DataModelBase::ReadCacheKey::operator==(const ReadCacheKey& other) const
{
  return (this->BlockSelection == other.BlockSelection) &&
    (this->StepSelection == other.StepSelection) &&
    (this->GroupSelection == other.GroupSelection) &&
    (this->ReadAsMultiBlock == other.ReadAsMultiBlock) && (this->IsVector == other.IsVector);
}

bool DataModelBase::HasVariable(const std::unordered_map<std::string, std::string>& paths,
                                DataSourcesType& sources,
                                const fides::metadata::MetaData& selections)
{
  if (this->DataSourceName.empty() || this->VariableName.empty())
  {
    return true;
  }
  // Read step by step, the steps after the one a static variable was read
  // in need not hold it: they use the cached value.
  if (this->IsStatic && this->HasCachedRead(paths, sources, selections))
  {
    return true;
  }
  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  try
  {
    if (ds->GetBackendType() == fides::io::DataSourceBackend::ADIOS)
    {
      // The variable's blocks in the step the read is for, chosen as the
      // read chooses it: GetNumberOfBlocks counts those of the engine's
      // current step, which in random access is not the selected one. A
      // static variable is read from the first step that holds it.
      fides::metadata::MetaData stepSelections = selections;
      stepSelections.Remove(fides::keys::BLOCK_SELECTION());
      stepSelections.Remove(fides::keys::READ_AS_MULTIBLOCK());
      if (this->IsStatic)
      {
        stepSelections.Remove(fides::keys::STEP_SELECTION());
      }
      return !ds->GetVariableDimensions(
                  this->VariableName, stepSelections, fides::FieldAssociation::Cells)
                .empty();
    }
    // A Conduit node has no steps.
    std::string groupName;
    if (selections.Has(fides::keys::GROUP_SELECTION()))
    {
      groupName = selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
    }
    return ds->GetNumberOfBlocks(this->VariableName, groupName) > 0;
  }
  catch (const std::exception&)
  {
    // The source has something under that name it cannot count blocks of
    // (a Conduit scalar has data but no shape): the read decides.
    return true;
  }
}

bool DataModelBase::HasCachedRead(const std::unordered_map<std::string, std::string>&,
                                  DataSourcesType&,
                                  const fides::metadata::MetaData& selections)
{
  // Values (ValueBase) cache with IsVector::Auto.
  return this->IsStatic && !this->Cache.empty() &&
    (this->CacheKey == ReadCacheKey(selections, true, fides::io::IsVector::Auto));
}

std::vector<fides::RawArray> DataModelBase::ReadSelf(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  fides::io::IsVector isItVector)
{
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, isItVector);
  if (this->IsStatic && !this->Cache.empty() && (this->CacheKey == cacheKey))
  {
    // RawArray uses shared_ptr internally, so returning a copy of the cache
    // shares the underlying data buffer without extra ownership machinery.
    return this->Cache;
  }

  const auto& ds = sources[this->DataSourceName];
  ds->OpenSource(paths, this->DataSourceName);
  // A static variable is read from the first step that holds it, which need
  // not be the selected step: it may have been written only once.
  fides::metadata::MetaData stepSelections = selections;
  if (this->IsStatic)
  {
    stepSelections.Remove(fides::keys::STEP_SELECTION());
  }
  std::vector<fides::RawArray> var;
  bool readAsMultiBlock = false;
  if (selections.Has(fides::keys::READ_AS_MULTIBLOCK()))
  {
    readAsMultiBlock =
      selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  }

  if (readAsMultiBlock)
  {
    var = ds->ReadMultiBlockVariable(this->VariableName, stepSelections);
  }
  else
  {
    var = ds->ReadVariable(this->VariableName, stepSelections, isItVector);
  }
  if (this->IsStatic)
  {
    this->Cache = var;
    this->CacheKey = cacheKey;
  }
  return var;
}

std::string DataModelBase::FindDataSource(const rapidjson::Value& dataModel,
                                          DataSourcesType& sources) const
{
  if (!dataModel.HasMember("data_source"))
  {
    throw std::runtime_error(this->ObjectName + " must provide a data_source.");
  }
  std::string dsname = dataModel["data_source"].GetString();
  auto iter = sources.find(dsname);
  if (iter == sources.end())
  {
    throw std::runtime_error("data_source." + dsname + " was not found.");
  }
  return dsname;
}

void DataModelBase::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("variable"))
  {
    throw std::runtime_error(this->ObjectName + " must provide a variable.");
  }

  std::string varName = json["variable"].GetString();
  this->VariableName = varName;
  this->DataSourceName = this->FindDataSource(json, sources);

  if (json.HasMember("static") && json["static"].IsBool())
  {
    if (json["static"].GetBool())
    {
      this->IsStatic = true;
    }
  }
}
}
}
