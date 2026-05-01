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
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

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

/// Open a data source for cell-grid reads. Cell-grid metadata reads pull
/// from ADIOS2 attributes; for those to be visible, the engine must
/// either be in random-access mode (attributes processed at Open time)
/// or have an active step (streaming mode + a prior BeginStep). The
/// reader's streamSteps choice — propagated to the source's
/// StreamingMode in DataSetReaderImpl::SetupReader — selects which mode
/// is used at Open time, and in streaming mode the existing
/// PrepareNextStep flow drives BeginStep before any cell-grid method
/// runs. Either way, by the time we reach this function attributes are
/// (or will be after Open) visible.
void OpenAndPrepareForReads(fides::io::DataSource& source,
                            const std::unordered_map<std::string, std::string>& paths,
                            const std::string& sourceName)
{
  source.OpenSource(paths, sourceName);
}

/// Per-(attribute, cell-type) info collected during the read pass before
/// per-block tokens are emitted to the OutputBuilder. Variable blocks are
/// stored as the deferred RawArray vectors returned by ReadVariable; the
/// vector index is the ADIOS2 block index.
struct PerCellTypeInfo
{
  std::string FunctionSpace;
  std::string Basis;
  int Order = 1;
  std::string DOFSharing;
  std::string ValuesGroup;
  std::string ValuesArrayName;
  std::vector<fides::RawArray> ValuesBlocks;
  std::string ConnGroup;
  std::string ConnArrayName;
  std::vector<fides::RawArray> ConnBlocks;
};

struct AttributeInfo
{
  std::string Name;
  std::string Space;
  int Components = 1;
  bool IsShape = false;
  // Only contains cell types where the attribute is defined.
  std::map<std::string, PerCellTypeInfo> PerCellType;
};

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

size_t CellGridModel::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                        DataSourcesType& sources,
                                        const std::string& /*groupName*/)
{
  if (this->Attributes.empty())
  {
    return 0;
  }
  const std::string& sourceName = this->Attributes.front()->DataSourceName;
  auto it = sources.find(sourceName);
  if (it == sources.end() || !it->second)
  {
    return 0;
  }
  auto& source = *it->second;
  OpenAndPrepareForReads(source, paths, sourceName);

  // Find the first attribute / cell-type / values variable defined in the
  // file. Its ADIOS2 block count is the cellgrid partition count: every
  // per-(attr,ct) variable in a well-formed cellgrid file is written in
  // lockstep, so any defined values variable answers the question.
  auto cellTypes = source.ReadAttribute<std::string>("cell_types");
  for (const auto& attr : this->Attributes)
  {
    for (const auto& cellTypeName : cellTypes)
    {
      auto valuesVar =
        ReadStringAttribute(source, attr->ObjectName + "/" + cellTypeName + "/values");
      if (!valuesVar.empty())
      {
        return source.GetNumberOfBlocks(valuesVar);
      }
    }
  }
  return 0;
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
  OpenAndPrepareForReads(primarySource, paths, primarySourceName);

  auto cellTypes = primarySource.ReadAttribute<std::string>("cell_types");
  if (cellTypes.empty())
  {
    throw std::runtime_error("cell_grid file is missing required ADIOS2 attribute 'cell_types'.");
  }

  // Read the global (cell-type) shape names once.
  std::map<std::string, std::string> shapeByCellType;
  for (const auto& cellTypeName : cellTypes)
  {
    shapeByCellType[cellTypeName] = ReadStringAttribute(primarySource, cellTypeName + "/shape");
  }

  // Pass 1: read all per-attribute / per-(attr, cell-type) ADIOS2 attributes
  // and queue all variable reads (deferred). Each ReadVariable returns one
  // RawArray per ADIOS2 block, so a multi-block file naturally yields N
  // cellgrid partitions.
  //
  // Attributes marked "static": true in the schema cache their values and
  // connectivity RawArray vectors on first call and reuse them on
  // subsequent calls — typical for geometry (the shape attribute) and any
  // topology that is constant across steps. The structural ADIOS2
  // attributes (function space, basis, order, dof_sharing, variable name
  // strings) are re-read every call regardless because they're cheap; only
  // the variable data goes through the cache.
  std::vector<AttributeInfo> attrData;
  attrData.reserve(this->Attributes.size());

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
    OpenAndPrepareForReads(source, paths, attribute->DataSourceName);

    const bool useCache = attribute->IsStatic && attribute->CacheValid;

    AttributeInfo info;
    info.Name = attribute->ObjectName;
    info.Space = ReadStringAttribute(source, info.Name + "/space");
    if (info.Space.empty())
    {
      throw std::runtime_error("cell_grid attribute '" + info.Name +
                               "' is missing in the file (no '/space' ADIOS2 attribute).");
    }
    info.Components = ReadScalarAttribute<std::int32_t>(source, info.Name + "/components", 1);
    info.IsShape = ReadScalarAttribute<std::int32_t>(source, info.Name + "/is_shape", 0) != 0;

    for (const auto& cellTypeName : cellTypes)
    {
      const std::string prefix = info.Name + "/" + cellTypeName;
      auto fnSpace = ReadStringAttribute(source, prefix + "/function_space");
      if (fnSpace.empty())
      {
        // Attribute is not defined for this cell type — skip.
        continue;
      }
      PerCellTypeInfo perType;
      perType.FunctionSpace = fnSpace;
      perType.Basis = ReadStringAttribute(source, prefix + "/basis");
      perType.Order = ReadScalarAttribute<std::int32_t>(source, prefix + "/order", 1);
      perType.DOFSharing = ReadStringAttribute(source, prefix + "/dof_sharing");

      auto valuesVar = ReadStringAttribute(source, prefix + "/values");
      if (!valuesVar.empty())
      {
        SplitVariableName(valuesVar, perType.ValuesGroup, perType.ValuesArrayName);
        if (useCache)
        {
          auto it = attribute->CachedValues.find(cellTypeName);
          if (it != attribute->CachedValues.end())
          {
            perType.ValuesBlocks = it->second;
          }
        }
        else
        {
          perType.ValuesBlocks = source.ReadVariable(valuesVar, selections);
          if (attribute->IsStatic)
          {
            attribute->CachedValues[cellTypeName] = perType.ValuesBlocks;
          }
        }
      }

      auto connVar = ReadStringAttribute(source, prefix + "/connectivity");
      if (!connVar.empty())
      {
        SplitVariableName(connVar, perType.ConnGroup, perType.ConnArrayName);
        if (useCache)
        {
          auto it = attribute->CachedConnectivity.find(cellTypeName);
          if (it != attribute->CachedConnectivity.end())
          {
            perType.ConnBlocks = it->second;
          }
        }
        else
        {
          perType.ConnBlocks = source.ReadVariable(connVar, selections);
          if (attribute->IsStatic)
          {
            attribute->CachedConnectivity[cellTypeName] = perType.ConnBlocks;
          }
        }
      }

      info.PerCellType.emplace(cellTypeName, std::move(perType));
    }

    if (attribute->IsStatic && !attribute->CacheValid)
    {
      attribute->CacheValid = true;
    }

    attrData.push_back(std::move(info));
  }

  // Determine the partition (ADIOS2 block) count. Variables are written in
  // lockstep, so the first non-empty block vector answers it. When a block
  // selection limits reads, the vector size is already filtered.
  size_t nBlocks = 0;
  for (const auto& info : attrData)
  {
    for (const auto& [_, perType] : info.PerCellType)
    {
      if (!perType.ValuesBlocks.empty())
      {
        nBlocks = perType.ValuesBlocks.size();
        break;
      }
      if (!perType.ConnBlocks.empty())
      {
        nBlocks = perType.ConnBlocks.size();
        break;
      }
    }
    if (nBlocks > 0)
    {
      break;
    }
  }
  if (nBlocks == 0)
  {
    throw std::runtime_error(
      "cell_grid file has no readable variable blocks for the schema-listed attributes.");
  }

  // Pass 2: emit one cellgrid token per block.
  for (size_t blockIndex = 0; blockIndex < nBlocks; ++blockIndex)
  {
    size_t cgToken = builder.CreateCellGrid();
    for (const auto& cellTypeName : cellTypes)
    {
      builder.AddCellTypeToCellGrid(cgToken, cellTypeName, shapeByCellType[cellTypeName]);
    }

    for (const auto& info : attrData)
    {
      size_t attrToken =
        builder.CreateCellAttribute(info.Name, info.Space, info.Components, info.IsShape);

      for (const auto& [cellTypeName, perType] : info.PerCellType)
      {
        size_t valuesToken = OutputBuilder::InvalidToken;
        if (blockIndex < perType.ValuesBlocks.size())
        {
          valuesToken = builder.CreateArray(perType.ValuesBlocks[blockIndex]);
        }
        size_t connToken = OutputBuilder::InvalidToken;
        if (blockIndex < perType.ConnBlocks.size())
        {
          connToken = builder.CreateArray(perType.ConnBlocks[blockIndex]);
        }

        builder.SetCellAttributeForType(attrToken,
                                        cellTypeName,
                                        perType.FunctionSpace,
                                        perType.Basis,
                                        perType.Order,
                                        perType.DOFSharing,
                                        perType.ValuesGroup,
                                        perType.ValuesArrayName,
                                        valuesToken,
                                        perType.ConnGroup,
                                        perType.ConnArrayName,
                                        connToken);
      }

      builder.AddCellAttributeToCellGrid(cgToken, attrToken);
    }

    builder.AddPartition(cgToken);
  }
}

void CellGridModel::PostRead(fides::DataContainer&, const fides::metadata::MetaData&) {}

}
}
