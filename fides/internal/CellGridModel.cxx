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

#include <fides/ADIOSDataSource.h>
#include <fides/DataSource.h>
#include <fides/internal/CellGridAttribute.h>
#include <fides/internal/OutputBuilder.h>
#include <fides/internal/ReadPlan.h>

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
T ReadScalarAttribute(fides::io::ADIOSDataSource& source, const std::string& name, T fallback)
{
  auto vec = source.ReadAttribute<T>(name);
  return vec.empty() ? fallback : vec.front();
}

std::string ReadStringAttribute(fides::io::ADIOSDataSource& source,
                                const std::string& name,
                                const std::string& fallback = std::string())
{
  auto vec = source.ReadAttribute<std::string>(name);
  return vec.empty() ? fallback : vec.front();
}

/// Cell-grid models are ADIOS-only — metadata reads pull from ADIOS2
/// attributes, which only ADIOSDataSource exposes. Cast and throw with
/// context if the configured source isn't ADIOS-backed.
fides::io::ADIOSDataSource& AsAdiosSource(fides::io::DataSource& source,
                                          const std::string& sourceName)
{
  auto* adios = dynamic_cast<fides::io::ADIOSDataSource*>(&source);
  if (!adios)
  {
    throw std::runtime_error("cell_grid model requires an ADIOS2-backed data source; '" +
                             sourceName + "' is not ADIOS-backed.");
  }
  return *adios;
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
  /// Full ADIOS2 variable name (group + '/' + array). Recorded even when
  /// the cache supplies the data so the wire phase can reconstruct the
  /// matching ReadRequest key.
  std::string ValuesVariable;
  std::string ValuesGroup;
  std::string ValuesArrayName;
  std::vector<fides::RawArray> ValuesBlocks;
  std::string ConnVariable;
  std::string ConnGroup;
  std::string ConnArrayName;
  std::vector<fides::RawArray> ConnBlocks;
  /// Data source the values/conn reads were keyed against. Stored
  /// per-cell-type for symmetry with the request key, even though
  /// today every entry under one attribute uses the same source.
  std::string SourceForReads;
};

struct AttributeInfo
{
  std::string Name;
  std::string Space;
  int Components = 1;
  bool IsShape = false;
  // Only contains cell types where the attribute is defined.
  std::map<std::string, PerCellTypeInfo> PerCellType;
  /// Back-pointer to the schema-level attribute; used in the wire pass
  /// to populate the static cache. Lifetime is bounded by Read().
  CellGridAttribute* OwningAttribute = nullptr;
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
  auto& adiosSource = AsAdiosSource(source, sourceName);

  // Find the first attribute / cell-type / values variable defined in the
  // file. Its ADIOS2 block count is the cellgrid partition count: every
  // per-(attr,ct) variable in a well-formed cellgrid file is written in
  // lockstep, so any defined values variable answers the question.
  auto cellTypes = adiosSource.ReadAttribute<std::string>("cell_types");
  for (const auto& attr : this->Attributes)
  {
    for (const auto& cellTypeName : cellTypes)
    {
      auto valuesVar =
        ReadStringAttribute(adiosSource, attr->ObjectName + "/" + cellTypeName + "/values");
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

namespace
{

/// Build a \c ReadRequest matching what the legacy inline path issued
/// for a cell-grid variable: \c source.ReadVariable(varName, selections).
/// The shared SelectionKey-from-MetaData logic captures BLOCK / STEP /
/// GROUP selections so dedup is safe against block subsetting etc.
ReadRequest MakeCellGridRequest(const std::string& dataSourceName,
                                const std::string& variableName,
                                const fides::metadata::MetaData& selections)
{
  ReadRequest req;
  req.DataSourceName = dataSourceName;
  req.VariableName = variableName;
  req.IsVector = fides::io::IsVector::Auto;
  req.MultiBlock = false;
  req.Selection = SelectionKey::From(selections);
  return req;
}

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
  auto& primaryAdiosSource = AsAdiosSource(primarySource, primarySourceName);

  auto cellTypes = primaryAdiosSource.ReadAttribute<std::string>("cell_types");
  if (cellTypes.empty())
  {
    throw std::runtime_error("cell_grid file is missing required ADIOS2 attribute 'cell_types'.");
  }

  // Read the global (cell-type) shape names once.
  std::map<std::string, std::string> shapeByCellType;
  for (const auto& cellTypeName : cellTypes)
  {
    shapeByCellType[cellTypeName] =
      ReadStringAttribute(primaryAdiosSource, cellTypeName + "/shape");
  }

  // Phase 1 — Plan: walk attributes, read structural ADIOS2 attributes
  // (cheap), and emit a ReadRequest for each variable (values /
  // connectivity) that isn't satisfied by the static cache. The
  // PerCellTypeInfo records its variable name strings even when cached
  // so the emit pass can still split them into (group, arrayName) pairs
  // for the OutputBuilder.
  //
  // Attributes marked "static": true in the schema cache their values
  // and connectivity RawArray vectors on first call and reuse them on
  // subsequent calls — typical for geometry (the shape attribute) and
  // any topology that is constant across steps.
  //
  // Multiple attributes may reference the same connectivity variable
  // (e.g. shape, scalar0, scalar1, ... all reference vtkDGHex/conn);
  // ReadPlan::Execute coalesces those into a single ReadVariable call.
  std::vector<AttributeInfo> attrData;
  attrData.reserve(this->Attributes.size());
  std::vector<ReadRequest> requests;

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
    auto& adiosSource = AsAdiosSource(source, attribute->DataSourceName);

    const bool useCachedValues = attribute->IsStaticValues && attribute->CachedValuesValid;
    const bool useCachedConn =
      attribute->IsStaticConnectivity && attribute->CachedConnectivityValid;

    AttributeInfo info;
    info.Name = attribute->ObjectName;
    info.Space = ReadStringAttribute(adiosSource, info.Name + "/space");
    if (info.Space.empty())
    {
      throw std::runtime_error("cell_grid attribute '" + info.Name +
                               "' is missing in the file (no '/space' ADIOS2 attribute).");
    }
    info.Components = ReadScalarAttribute<std::int32_t>(adiosSource, info.Name + "/components", 1);
    info.IsShape = ReadScalarAttribute<std::int32_t>(adiosSource, info.Name + "/is_shape", 0) != 0;

    for (const auto& cellTypeName : cellTypes)
    {
      const std::string prefix = info.Name + "/" + cellTypeName;
      auto fnSpace = ReadStringAttribute(adiosSource, prefix + "/function_space");
      if (fnSpace.empty())
      {
        // Attribute is not defined for this cell type — skip.
        continue;
      }
      PerCellTypeInfo perType;
      perType.FunctionSpace = fnSpace;
      perType.Basis = ReadStringAttribute(adiosSource, prefix + "/basis");
      perType.Order = ReadScalarAttribute<std::int32_t>(adiosSource, prefix + "/order", 1);
      perType.DOFSharing = ReadStringAttribute(adiosSource, prefix + "/dof_sharing");

      perType.ValuesVariable = ReadStringAttribute(adiosSource, prefix + "/values");
      if (!perType.ValuesVariable.empty())
      {
        SplitVariableName(perType.ValuesVariable, perType.ValuesGroup, perType.ValuesArrayName);
        if (useCachedValues)
        {
          auto it = attribute->CachedValues.find(cellTypeName);
          if (it != attribute->CachedValues.end())
          {
            perType.ValuesBlocks = it->second;
          }
        }
        else
        {
          requests.push_back(
            MakeCellGridRequest(attribute->DataSourceName, perType.ValuesVariable, selections));
        }
      }

      perType.ConnVariable = ReadStringAttribute(adiosSource, prefix + "/connectivity");
      if (!perType.ConnVariable.empty())
      {
        SplitVariableName(perType.ConnVariable, perType.ConnGroup, perType.ConnArrayName);
        if (useCachedConn)
        {
          auto it = attribute->CachedConnectivity.find(cellTypeName);
          if (it != attribute->CachedConnectivity.end())
          {
            perType.ConnBlocks = it->second;
          }
        }
        else
        {
          requests.push_back(
            MakeCellGridRequest(attribute->DataSourceName, perType.ConnVariable, selections));
        }
      }

      perType.SourceForReads = attribute->DataSourceName;
      info.PerCellType.emplace(cellTypeName, std::move(perType));
    }

    info.OwningAttribute = attribute.get();
    attrData.push_back(std::move(info));
  }

  // Phase 2 — Execute: one DataSource read per unique request. Two
  // attributes naming the same variable share one read.
  ReadResultMap results = ReadPlan::Execute(requests, paths, sources, selections);

  // Phase 3 — Wire results back into per-(attr, cell-type) RawArray
  // vectors. Cached entries are already populated; new reads come from
  // the result map. Static roles get their cache populated here, and
  // values vs connectivity are tracked independently so a schema can
  // freeze just one of them.
  for (auto& info : attrData)
  {
    auto* attribute = info.OwningAttribute;
    const bool useCachedValues = attribute->IsStaticValues && attribute->CachedValuesValid;
    const bool useCachedConn =
      attribute->IsStaticConnectivity && attribute->CachedConnectivityValid;
    for (auto& [cellTypeName, perType] : info.PerCellType)
    {
      if (!perType.ValuesVariable.empty() && !useCachedValues)
      {
        auto req = MakeCellGridRequest(perType.SourceForReads, perType.ValuesVariable, selections);
        auto it = results.find(req);
        if (it != results.end())
        {
          perType.ValuesBlocks = it->second;
        }
        if (attribute->IsStaticValues)
        {
          attribute->CachedValues[cellTypeName] = perType.ValuesBlocks;
        }
      }
      if (!perType.ConnVariable.empty() && !useCachedConn)
      {
        auto req = MakeCellGridRequest(perType.SourceForReads, perType.ConnVariable, selections);
        auto it = results.find(req);
        if (it != results.end())
        {
          perType.ConnBlocks = it->second;
        }
        if (attribute->IsStaticConnectivity)
        {
          attribute->CachedConnectivity[cellTypeName] = perType.ConnBlocks;
        }
      }
    }
    if (attribute->IsStaticValues && !attribute->CachedValuesValid)
    {
      attribute->CachedValuesValid = true;
    }
    if (attribute->IsStaticConnectivity && !attribute->CachedConnectivityValid)
    {
      attribute->CachedConnectivityValid = true;
    }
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
