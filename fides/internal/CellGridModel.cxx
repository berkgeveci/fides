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

#include <fides/DataSource.h>
#include <fides/internal/CellGridAttribute.h>
#include <fides/internal/OutputBuilder.h>

#include <cstdint>
#include <stdexcept>
#include <utility>

namespace fides
{
namespace datamodel
{

namespace
{

/// Splits an ADIOS2 variable name like "coordinates/dg points" into the
/// vtkCellGrid attribute group ("coordinates") and the array name within
/// that group ("dg points"). The split is on the first '/'; group names
/// don't contain slashes per the schema.
void SplitVariableName(const std::string& varName, std::string& group, std::string& arrayName)
{
  auto pos = varName.find('/');
  if (pos == std::string::npos)
  {
    group.clear();
    arrayName = varName;
    return;
  }
  group = varName.substr(0, pos);
  arrayName = varName.substr(pos + 1);
}

template <typename T>
T ReadScalarAttribute(fides::io::DataSource& source, const std::string& name, T fallback)
{
  auto vec = source.ReadAttribute<T>(name);
  return vec.empty() ? fallback : vec.front();
}

std::string ReadStringAttribute(fides::io::DataSource& source,
                                const std::string& name,
                                const std::string& fallback = std::string())
{
  auto vec = source.ReadAttribute<std::string>(name);
  return vec.empty() ? fallback : vec.front();
}

}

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
  std::vector<fides::metadata::FieldInformation> result;
  result.reserve(this->Attributes.size());
  for (const auto& attr : this->Attributes)
  {
    // Cell-grid attributes don't map cleanly onto the traditional
    // points/cells distinction; report them with WholeDataSet association.
    result.emplace_back(attr->ObjectName, fides::FieldAssociation::WholeDataSet);
  }
  return result;
}

void CellGridModel::Read(const std::unordered_map<std::string, std::string>& paths,
                         DataSourcesType& sources,
                         const fides::metadata::MetaData& selections,
                         fides::OutputBuilder& builder)
{
  if (this->Attributes.empty())
  {
    throw std::runtime_error("cell_grid model has no attributes to read.");
  }

  const std::string& primarySourceName = this->Attributes.front()->DataSourceName;
  auto primaryIt = sources.find(primarySourceName);
  if (primaryIt == sources.end() || !primaryIt->second)
  {
    throw std::runtime_error("cell_grid attribute references unknown data source '" +
                             primarySourceName + "'.");
  }
  auto& primarySource = *primaryIt->second;
  primarySource.OpenSource(paths, primarySourceName);
  // BP5 random-access does not populate AvailableAttributes until a step is
  // active. Drive a BeginStep so the per-attribute and cell_types ADIOS2
  // attributes used below are visible. EndStep is called by the existing
  // streaming path or implicitly by DoAllReads in random-access mode.
  primarySource.BeginStep();

  auto cellTypes = primarySource.ReadAttribute<std::string>("cell_types");
  if (cellTypes.empty())
  {
    throw std::runtime_error("cell_grid file is missing required ADIOS2 attribute 'cell_types'.");
  }

  size_t cgToken = builder.CreateCellGrid();
  for (const auto& cellTypeName : cellTypes)
  {
    auto shapeName = ReadStringAttribute(primarySource, cellTypeName + "/shape");
    builder.AddCellTypeToCellGrid(cgToken, cellTypeName, shapeName);
  }

  for (const auto& attribute : this->Attributes)
  {
    auto attrSourceIt = sources.find(attribute->DataSourceName);
    if (attrSourceIt == sources.end() || !attrSourceIt->second)
    {
      throw std::runtime_error("cell_grid attribute '" + attribute->ObjectName +
                               "' references unknown data source '" + attribute->DataSourceName +
                               "'.");
    }
    auto& source = *attrSourceIt->second;
    source.OpenSource(paths, attribute->DataSourceName);

    const std::string& name = attribute->ObjectName;
    auto space = ReadStringAttribute(source, name + "/space");
    if (space.empty())
    {
      throw std::runtime_error("cell_grid attribute '" + name +
                               "' is missing in the file (no '/space' ADIOS2 attribute).");
    }
    int components = ReadScalarAttribute<std::int32_t>(source, name + "/components", 1);
    bool isShape = ReadScalarAttribute<std::int32_t>(source, name + "/is_shape", 0) != 0;

    size_t attrToken = builder.CreateCellAttribute(name, space, components, isShape);

    for (const auto& cellTypeName : cellTypes)
    {
      const std::string prefix = name + "/" + cellTypeName;
      auto fnSpace = ReadStringAttribute(source, prefix + "/function_space");
      if (fnSpace.empty())
      {
        // Attribute is not defined for this cell type — skip.
        continue;
      }
      auto basis = ReadStringAttribute(source, prefix + "/basis");
      int order = ReadScalarAttribute<std::int32_t>(source, prefix + "/order", 1);
      auto dofSharing = ReadStringAttribute(source, prefix + "/dof_sharing");

      auto valuesVar = ReadStringAttribute(source, prefix + "/values");
      size_t valuesToken = OutputBuilder::InvalidToken;
      std::string valuesGroup;
      std::string valuesArrayName;
      if (!valuesVar.empty())
      {
        auto raw = source.ReadVariable(valuesVar, selections);
        if (!raw.empty())
        {
          valuesToken = builder.CreateArray(raw.front());
        }
        SplitVariableName(valuesVar, valuesGroup, valuesArrayName);
      }

      auto connVar = ReadStringAttribute(source, prefix + "/connectivity");
      size_t connToken = OutputBuilder::InvalidToken;
      std::string connGroup;
      std::string connArrayName;
      if (!connVar.empty())
      {
        auto raw = source.ReadVariable(connVar, selections);
        if (!raw.empty())
        {
          connToken = builder.CreateArray(raw.front());
        }
        SplitVariableName(connVar, connGroup, connArrayName);
      }

      builder.SetCellAttributeForType(attrToken,
                                      cellTypeName,
                                      fnSpace,
                                      basis,
                                      order,
                                      dofSharing,
                                      valuesGroup,
                                      valuesArrayName,
                                      valuesToken,
                                      connGroup,
                                      connArrayName,
                                      connToken);
    }

    builder.AddCellAttributeToCellGrid(cgToken, attrToken);
  }

  builder.AddPartition(cgToken);
}

void CellGridModel::PostRead(fides::DataContainer&, const fides::metadata::MetaData&) {}

}
}
