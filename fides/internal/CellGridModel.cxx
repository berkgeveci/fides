//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/CellGridModel.h>

#include <fides/internal/CellGridAttribute.h>

#include <stdexcept>

namespace fides
{
namespace datamodel
{

CellGridModel::CellGridModel() = default;
CellGridModel::~CellGridModel() = default;

void CellGridModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
  if (!root.HasMember("cell_attributes") || !root["cell_attributes"].IsArray())
  {
    throw std::runtime_error("cell_grid model is missing required cell_attributes array.");
  }
  const auto& attrs = root["cell_attributes"].GetArray();
  this->Attributes.clear();
  this->Attributes.reserve(attrs.Size());
  for (const auto& entry : attrs)
  {
    auto attr = std::make_unique<CellGridAttribute>();
    attr->ProcessJSON(entry, sources);
    this->Attributes.push_back(std::move(attr));
  }
}

size_t CellGridModel::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>&,
                                        DataSourcesType&,
                                        const std::string&)
{
  // Phase 2 produces a single partition. Multi-block cellgrids are a future
  // extension; the BP files written by the reference converter contain one
  // global step.
  return 1;
}

std::set<std::string> CellGridModel::GetGroupNames(
  const std::unordered_map<std::string, std::string>&,
  DataSourcesType&)
{
  return {};
}

std::vector<fides::metadata::FieldInformation> CellGridModel::CollectFieldInformation(
  std::shared_ptr<fides::predefined::InternalMetadataSource>&,
  DataSourcesType&)
{
  return {};
}

void CellGridModel::Read(const std::unordered_map<std::string, std::string>&,
                         DataSourcesType&,
                         const fides::metadata::MetaData&,
                         fides::OutputBuilder&)
{
  throw std::runtime_error("CellGridModel::Read is not implemented yet.");
}

void CellGridModel::PostRead(fides::DataContainer&, const fides::metadata::MetaData&) {}

}
}
