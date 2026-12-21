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
#include <fides/internal/ReadPlan.h>

#include <algorithm>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fides
{
namespace datamodel
{

namespace
{

/// Splits a data-source variable name like "coordinates/dg points" into
/// the vtkCellGrid attribute group ("coordinates") and the array name
/// within that group ("dg points"). The split is on the first '/'; group
/// names don't contain slashes per the schema.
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
/// from the data source's attributes, which every backend must make
/// visible once the source is open. Some backends impose extra
/// conditions: ADIOS2, for instance, only surfaces attributes when the
/// engine is in random-access mode (attributes processed at Open time)
/// or has an active step (streaming mode + a prior BeginStep). The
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

/// Per-(attribute, cell-type) metadata keys that are scalar structural
/// fields rather than array roles. Everything else discovered under
/// "{attr}/{ct}/" names an array role pointing at a data-source variable.
bool IsReservedPerTypeKey(const std::string& key)
{
  return key == "function_space" || key == "basis" || key == "order" || key == "dof_sharing" ||
    key == "offset" || key == "blanked";
}

/// One array role on a (attribute, cell-type) pair. Variable blocks are
/// stored as the deferred RawArray vectors returned by ReadVariable; the
/// vector index is the block index.
struct RoleInfo
{
  /// Full data-source variable name (group + '/' + array). Recorded even
  /// when the cache supplies the data so the wire phase can reconstruct
  /// the matching ReadRequest key.
  std::string Variable;
  std::string Group;
  std::string ArrayName;
  std::vector<fides::RawArray> Blocks;
};

/// Per-(attribute, cell-type) info collected during the read pass before
/// the per-block cell_grid nodes are emitted.
struct PerCellTypeInfo
{
  std::string FunctionSpace;
  std::string Basis;
  int Order = 1;
  std::string DOFSharing;
  /// Array roles discovered for this pair, keyed by role name
  /// ("values", "connectivity", "ghost-node", ...). The "ghost-node"
  /// role, when present on the shape attribute, drives the vtkDGCell
  /// source's NodalGhostMarks; all other roles become attribute arrays.
  std::map<std::string, RoleInfo> Roles;
  /// vtkDGCell source-spec scalars (read from the shape attribute's
  /// "offset" / "blanked" metadata; default to 0 / false).
  int64_t Offset = 0;
  bool Blanked = false;
  /// Data source the role reads were keyed against. Stored per-cell-type
  /// for symmetry with the request key, even though today every entry
  /// under one attribute uses the same source.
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

// Filter the source's cell_types with the (possibly empty) filter, preserving the
// source's order. An empty filter returns all types.
std::vector<std::string> ApplyCellTypeFilter(const std::vector<std::string>& all,
                                             const std::vector<std::string>& filter)
{
  if (filter.empty())
  {
    return all;
  }
  std::vector<std::string> result;
  for (const auto& cellType : all)
  {
    if (std::find(filter.begin(), filter.end(), cellType) != filter.end())
    {
      result.push_back(cellType);
    }
  }
  return result;
}

}

CellGridModel::CellGridModel() = default;
CellGridModel::~CellGridModel() = default;

void CellGridModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
  if (root.HasMember("partitioning"))
  {
    throw std::runtime_error("partitioning is not supported in a cell grid: it is only supported "
                             "with a custom coordinate system and a custom cell set.");
  }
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

  // Check for the "cell_types" array, and load it if present.
  this->CellTypeFilter.clear();
  if (root.HasMember("cell_types") && root["cell_types"].IsArray())
  {
    for (const auto& cellType : root["cell_types"].GetArray())
    {
      if (cellType.IsString())
      {
        this->CellTypeFilter.emplace_back(cellType.GetString());
      }
    }
  }
}

size_t CellGridModel::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                        DataSourcesType& sources,
                                        const std::string& groupName)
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
  // file. Its block count is the cellgrid partition count: every
  // per-(attr,ct) variable in a well-formed cellgrid file is written in
  // lockstep, so any defined values variable answers the question. In a
  // collection the variables live under the item name, the attributes
  // naming them do not.
  auto cellTypes =
    ApplyCellTypeFilter(source.ReadAttribute<std::string>("cell_types"), this->CellTypeFilter);
  for (const auto& attr : this->Attributes)
  {
    for (const auto& cellTypeName : cellTypes)
    {
      auto valuesVar =
        ReadStringAttribute(source, attr->ObjectName + "/" + cellTypeName + "/values");
      if (!valuesVar.empty())
      {
        return source.GetNumberOfBlocks(valuesVar, groupName);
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
    // points/cells distinction; tag them so consumers can present a
    // dedicated selection UI separate from regular field data.
    result.emplace_back(attr->ObjectName, fides::FieldAssociation::CellGrid);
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
                                const fides::metadata::MetaData& selections,
                                bool isStatic)
{
  ReadRequest req;
  req.DataSourceName = dataSourceName;
  req.VariableName = variableName;
  req.IsVector = fides::io::IsVector::Auto;
  req.MultiBlock = false;
  req.Selection = SelectionKey::From(selections, isStatic);
  return req;
}

}

void CellGridModel::Read(const std::unordered_map<std::string, std::string>& paths,
                         DataSourcesType& sources,
                         const fides::metadata::MetaData& selections,
                         fides::OutputBuilder& builder,
                         conduit::Node& item)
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
    throw std::runtime_error("cell_grid source is missing required 'cell_types' metadata.");
  }
  cellTypes = ApplyCellTypeFilter(cellTypes, this->CellTypeFilter);
  if (cellTypes.empty())
  {
    throw std::runtime_error("None of the sources 'cell_types' survived schema-defined filter");
  }

  // Read the global (cell-type) shape names once.
  std::map<std::string, std::string> shapeByCellType;
  for (const auto& cellTypeName : cellTypes)
  {
    shapeByCellType[cellTypeName] = ReadStringAttribute(primarySource, cellTypeName + "/shape");
  }

  // Honor a per-attribute selection passed in via the FIELDS metadata key.
  // Filtering is active whenever FIELDS is present at all — that's how a
  // consumer signals "I am being explicit about which fields to read."
  // Only entries whose Association is FieldAssociation::CellGrid count
  // toward cellgrid attribute selection; entries with other associations
  // belong to other models (Points/Cells/WholeDataSet field data) and
  // are ignored here.
  //
  // An empty CellGrid set under an active FIELDS therefore means "read
  // no cellgrid attributes" (the user disabled all of them in the UI),
  // not "read everything by default." Consumers that don't set FIELDS at
  // all (e.g. Fides' own tests, which pass an empty MetaData) still get
  // the read-everything fallback.
  const bool filterByCellGridSelection = selections.Has(fides::keys::FIELDS());
  std::set<std::string> selectedCellGridAttrs;
  if (filterByCellGridSelection)
  {
    const auto& fieldsSel =
      selections.Get<fides::metadata::Vector<fides::metadata::FieldInformation>>(
        fides::keys::FIELDS());
    for (const auto& f : fieldsSel.Data)
    {
      if (f.Association == fides::FieldAssociation::CellGrid)
      {
        selectedCellGridAttrs.insert(f.Name);
      }
    }
  }

  // Phase 1 — Plan: walk attributes, read structural attributes
  // (cheap), and emit a ReadRequest for each variable (values /
  // connectivity) that isn't satisfied by the static cache. The
  // PerCellTypeInfo records its variable name strings even when cached
  // so the emit pass can still split them into (group, arrayName) pairs
  // for the IR.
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
  const DataModelBase::ReadCacheKey cacheKey(selections, true, fides::io::IsVector::Auto);

  for (const auto& attribute : this->Attributes)
  {
    if (filterByCellGridSelection &&
        selectedCellGridAttrs.find(attribute->ObjectName) == selectedCellGridAttrs.end())
    {
      // User deselected this attribute; skip planning + reading it.
      continue;
    }
    auto attrSourceIt = sources.find(attribute->DataSourceName);
    if (attrSourceIt == sources.end() || !attrSourceIt->second)
    {
      throw std::runtime_error("cell_grid attribute '" + attribute->ObjectName +
                               "' references unknown data source '" + attribute->DataSourceName +
                               "'.");
    }
    auto& source = *attrSourceIt->second;
    OpenAndPrepareForReads(source, paths, attribute->DataSourceName);

    AttributeInfo info;
    info.Name = attribute->ObjectName;
    info.Space = ReadStringAttribute(source, info.Name + "/space");
    if (info.Space.empty())
    {
      throw std::runtime_error("cell_grid attribute '" + info.Name +
                               "' is missing in the file (no '/space' metadata).");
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
      // vtkDGCell source-spec scalars (only meaningful on the shape
      // attribute). offset is read as int32 today — wide enough for the
      // picking start-id of grids up to ~2B cells.
      perType.Offset = ReadScalarAttribute<std::int32_t>(source, prefix + "/offset", 0);
      perType.Blanked = ReadScalarAttribute<std::int32_t>(source, prefix + "/blanked", 0) != 0;

      // Discover the array roles this (attribute, cell-type) carries from
      // the data source rather than assuming a fixed values/connectivity
      // pair. Every child key under the prefix that isn't a reserved
      // structural scalar names a role whose value is the variable name.
      for (const auto& role : source.GetAttributeNames(prefix))
      {
        if (IsReservedPerTypeKey(role))
        {
          continue;
        }
        auto variable = ReadStringAttribute(source, prefix + "/" + role);
        if (variable.empty())
        {
          continue;
        }
        RoleInfo roleInfo;
        roleInfo.Variable = variable;
        SplitVariableName(variable, roleInfo.Group, roleInfo.ArrayName);

        const bool useCached = attribute->IsRoleCached(role, cacheKey);
        if (useCached)
        {
          auto& byCellType = attribute->CachedArraysByRole[role];
          auto it = byCellType.find(cellTypeName);
          if (it != byCellType.end())
          {
            roleInfo.Blocks = it->second;
          }
        }
        else
        {
          requests.push_back(MakeCellGridRequest(
            attribute->DataSourceName, variable, selections, attribute->IsRoleStatic(role)));
        }
        perType.Roles.emplace(role, std::move(roleInfo));
      }

      perType.SourceForReads = attribute->DataSourceName;
      info.PerCellType.emplace(cellTypeName, std::move(perType));
    }

    info.OwningAttribute = attribute.get();
    attrData.push_back(std::move(info));
  }

  // The user may have disabled every cellgrid attribute via the FIELDS
  // selection. There's nothing to read, define, or emit; return without
  // adding any partition to the item. Treating this as an error would
  // break the perfectly reasonable workflow of unchecking all attributes
  // in the GUI to inspect just the geometry of a non-cellgrid partition
  // in the same dataset.
  if (attrData.empty())
  {
    return;
  }

  // Phase 2 — Execute: one DataSource read per unique request. Two
  // attributes naming the same variable share one read.
  ReadResultMap results = ReadPlan::Execute(requests, paths, sources, selections);

  // Phase 3 — Wire results back into per-(attr, cell-type, role) RawArray
  // vectors. Cached entries are already populated; new reads come from
  // the result map. Each role's cache is tracked independently so a
  // schema can freeze just one of them (e.g. connectivity) while letting
  // others change every step.
  for (auto& info : attrData)
  {
    auto* attribute = info.OwningAttribute;
    std::set<std::string> rolesPopulatedThisCall;
    std::set<std::string> rolesWithoutBlocks;
    for (auto& [cellTypeName, perType] : info.PerCellType)
    {
      for (auto& [role, roleInfo] : perType.Roles)
      {
        const bool useCached = attribute->IsRoleCached(role, cacheKey);
        if (roleInfo.Variable.empty() || useCached)
        {
          continue;
        }
        auto req = MakeCellGridRequest(
          perType.SourceForReads, roleInfo.Variable, selections, attribute->IsRoleStatic(role));
        auto it = results.find(req);
        if (it != results.end())
        {
          roleInfo.Blocks = it->second;
        }
        if (attribute->IsRoleStatic(role))
        {
          attribute->CachedArraysByRole[role][cellTypeName] = roleInfo.Blocks;
          rolesPopulatedThisCall.insert(role);
          if (roleInfo.Blocks.empty())
          {
            rolesWithoutBlocks.insert(role);
          }
        }
      }
    }
    // Mark each static role valid only after all of its cell types have
    // been cached, so the next call's useCached check is consistent. A role
    // without blocks in this step (read step by step before the step that
    // holds it) is read again in the next one.
    for (const auto& role : rolesPopulatedThisCall)
    {
      if (rolesWithoutBlocks.count(role) == 0)
      {
        attribute->SetRoleCached(role, cacheKey);
      }
    }
  }

  // Determine the partition (block) count. Variables are written in
  // lockstep, so the first non-empty block vector answers it. When a block
  // selection limits reads, the vector size is already filtered.
  size_t nBlocks = 0;
  for (const auto& info : attrData)
  {
    for (const auto& [_, perType] : info.PerCellType)
    {
      for (const auto& [role, roleInfo] : perType.Roles)
      {
        if (!roleInfo.Blocks.empty())
        {
          nBlocks = roleInfo.Blocks.size();
          break;
        }
      }
      if (nBlocks > 0)
      {
        break;
      }
    }
    if (nBlocks > 0)
    {
      break;
    }
  }
  // A writer leaves out every variable of a cell grid (or collection item)
  // without data in a step, so a step without blocks for any of them has no
  // partitions. Blocks of static roles cached from another step count: a
  // static role does not change between steps, so its data persists.
  if (nBlocks == 0)
  {
    return;
  }
  // Blocks are paired with partitions by position, so a variable with a
  // different block count would attach its arrays to the wrong partitions.
  for (const auto& info : attrData)
  {
    for (const auto& [cellTypeName, perType] : info.PerCellType)
    {
      for (const auto& [role, roleInfo] : perType.Roles)
      {
        if (!roleInfo.Blocks.empty() && roleInfo.Blocks.size() != nBlocks)
        {
          throw std::runtime_error(
            "cell_grid variable '" + roleInfo.Group + "/" + roleInfo.ArrayName + "' (attribute '" +
            info.Name + "', cell type '" + cellTypeName + "', role '" + role + "') has " +
            std::to_string(roleInfo.Blocks.size()) + " blocks but other variables have " +
            std::to_string(nBlocks) + "; every variable must have one block per partition.");
        }
      }
    }
  }

  // Pass 2: emit one cell_grid partition per block (docs/dev/ir.md).
  for (size_t blockIndex = 0; blockIndex < nBlocks; ++blockIndex)
  {
    // A partition without cells of a cell type has empty blocks for that
    // type's variables (the writer puts one block per partition of every
    // variable, on BP5). Leave such a type out of the partition, with its
    // attribute info: a type registered with zero cells is written the
    // same way, so the two cannot be told apart, and the data is the same.
    // A variable shared with a type that has cells (e.g. the points) is
    // not empty, so any empty role marks the type as absent.
    std::set<std::string> absentCellTypes;
    for (const auto& info : attrData)
    {
      for (const auto& [cellTypeName, perType] : info.PerCellType)
      {
        for (const auto& [role, roleInfo] : perType.Roles)
        {
          if (blockIndex < roleInfo.Blocks.size() && roleInfo.Blocks[blockIndex].NumValues == 0)
          {
            absentCellTypes.insert(cellTypeName);
          }
        }
      }
    }

    conduit::Node& cg = builder.AddPartition(item)["cell_grid"];
    for (const auto& cellTypeName : cellTypes)
    {
      if (absentCellTypes.count(cellTypeName) > 0)
      {
        continue;
      }
      conduit::Node& n = cg["cell_types"].append();
      n["cell_type_name"] = cellTypeName;
      n["shape_name"] = shapeByCellType[cellTypeName];
    }

    for (const auto& info : attrData)
    {
      conduit::Node& an = cg["attributes"].append();
      an["name"] = info.Name;
      an["space"] = info.Space;
      an["components"] = static_cast<conduit::int32>(info.Components);
      an["is_shape"] = static_cast<conduit::uint8>(info.IsShape ? 1 : 0);

      for (const auto& [cellTypeName, perType] : info.PerCellType)
      {
        if (absentCellTypes.count(cellTypeName) > 0)
        {
          continue;
        }
        conduit::Node& pn = an["per_cell_type"].append();
        pn["cell_type_name"] = cellTypeName;
        pn["function_space"] = perType.FunctionSpace;
        pn["basis"] = perType.Basis;
        pn["order"] = static_cast<conduit::int32>(perType.Order);
        pn["dof_sharing"] = perType.DOFSharing;
        pn["offset"] = static_cast<conduit::int64>(perType.Offset);
        pn["blanked"] = static_cast<conduit::uint8>(perType.Blanked ? 1 : 0);

        for (const auto& [role, roleInfo] : perType.Roles)
        {
          // A role named in the metadata but without data in this block
          // keeps its group / array_name and simply has no data buffer.
          conduit::Node& rn = pn["roles"][role];
          rn["group"] = roleInfo.Group;
          rn["array_name"] = roleInfo.ArrayName;
          if (blockIndex < roleInfo.Blocks.size())
          {
            builder.BindBuffer(rn, "data", roleInfo.Blocks[blockIndex]);
          }
        }
      }
    }
  }
}
}
}
