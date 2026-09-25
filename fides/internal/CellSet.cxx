//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/CellSet.h>

namespace fides
{
namespace datamodel
{

void CellSet::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("cell_set_type") || !json["cell_set_type"].IsString())
  {
    throw std::runtime_error(this->ObjectName + " must provide a valid cell_set_type.");
  }
  const std::string& cellSetType = json["cell_set_type"].GetString();
  if (cellSetType == "structured")
  {
    this->CellSetImpl.reset(new CellSetStructured());
  }
  else if (cellSetType == "single_type")
  {
    this->CellSetImpl.reset(new CellSetSingleType());
  }
  else if (cellSetType == "explicit")
  {
    this->CellSetImpl.reset(new CellSetExplicit());
  }
  else if (cellSetType == "polydata")
  {
    this->CellSetImpl.reset(new CellSetPolyData());
  }
  else if (cellSetType == "xgc")
  {
    this->CellSetImpl.reset(new CellSetXGC());
  }
  else if (cellSetType == "gtc")
  {
    this->CellSetImpl.reset(new CellSetGTC());
  }
  else if (cellSetType == "gx")
  {
    this->CellSetImpl.reset(new CellSetGX());
  }
  else
  {
    throw std::runtime_error(cellSetType + " is not a valid cell_set type.");
  }
  this->CellSetImpl->ProcessJSON(json, sources);
}

void CellSet::Read(const std::unordered_map<std::string, std::string>& paths,
                   DataSourcesType& sources,
                   const fides::metadata::MetaData& selections,
                   OutputBuilder& builder,
                   conduit::Node& blocks)
{
  this->CellSetImpl->Read(paths, sources, selections, builder, blocks);
}

void CellSet::CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                                  DataSourcesType& sources,
                                  const fides::metadata::MetaData& selections,
                                  std::vector<ReadRequest>& out)
{
  this->CellSetImpl->CollectReadRequests(paths, sources, selections, out);
}

void CellSet::Emit(const std::unordered_map<std::string, std::string>& paths,
                   DataSourcesType& sources,
                   const fides::metadata::MetaData& selections,
                   const ReadResultMap& results,
                   OutputBuilder& builder,
                   conduit::Node& blocks)
{
  this->CellSetImpl->Emit(paths, sources, selections, results, builder, blocks);
}

void CellSet::CreateCellSetWithoutCells(conduit::Node& partition)
{
  this->CellSetImpl->CreateCellSetWithoutCells(partition);
}

void CellSetBase::CollectReadRequests(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&,
                                      const fides::metadata::MetaData&,
                                      std::vector<ReadRequest>&)
{
  // Default: subclasses that haven't been converted to the two-pass
  // flow contribute no requests. The default Emit then falls back
  // to the legacy Read.
}

void CellSetBase::Emit(const std::unordered_map<std::string, std::string>& paths,
                       DataSourcesType& sources,
                       const fides::metadata::MetaData& selections,
                       const ReadResultMap& /*results*/,
                       OutputBuilder& builder,
                       conduit::Node& blocks)
{
  this->Read(paths, sources, selections, builder, blocks);
}

void CellSetSingleType::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->CellSetBase::ProcessJSON(json, sources);

  if (!json.HasMember("cell_type"))
  {
    throw std::runtime_error(this->ObjectName + " must provide a cell_type.");
  }
  std::string cellType = json["cell_type"].GetString();

  fides::CellShape shape = fides::ConvertStringToCellShape(cellType);
  this->CellInformation = std::pair<unsigned char, int>(static_cast<unsigned char>(shape),
                                                        fides::GetCellShapeNumberOfPoints(shape));
}

namespace
{
ReadRequest MakeCellSetSingleTypeRequest(const std::string& dataSourceName,
                                         const std::string& variableName,
                                         const fides::metadata::MetaData& selections,
                                         bool isStatic)
{
  ReadRequest req;
  req.DataSourceName = dataSourceName;
  req.VariableName = variableName;
  req.IsVector = fides::io::IsVector::Auto;
  req.MultiBlock = selections.Has(fides::keys::READ_AS_MULTIBLOCK()) &&
    selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  req.Selection = SelectionKey::From(selections, isStatic);
  return req;
}
}

void CellSetSingleType::Read(const std::unordered_map<std::string, std::string>& paths,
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

void CellSetSingleType::CollectReadRequests(
  const std::unordered_map<std::string, std::string>& /*paths*/,
  DataSourcesType& /*sources*/,
  const fides::metadata::MetaData& selections,
  std::vector<ReadRequest>& out)
{
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, fides::io::IsVector::No);
  // Static-cache hit: nothing to read this pass; Emit re-binds
  // this->ConnectivityArrays.
  if (this->IsStatic && !this->ConnectivityArrays.empty() && (this->CacheKey == cacheKey))
  {
    return;
  }
  out.push_back(MakeCellSetSingleTypeRequest(
    this->DataSourceName, this->VariableName, selections, this->IsStatic));
}

void CellSetSingleType::Emit(const std::unordered_map<std::string, std::string>& /*paths*/,
                             DataSourcesType& /*sources*/,
                             const fides::metadata::MetaData& selections,
                             const ReadResultMap& results,
                             OutputBuilder& builder,
                             conduit::Node& blocks)
{
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, fides::io::IsVector::No);
  // Every step gets its own IR, so the cell set is emitted every step. For
  // static cell sets the raw connectivity arrays are reused from
  // this->ConnectivityArrays; otherwise pull fresh ones from `results`.
  if (!(this->IsStatic && !this->ConnectivityArrays.empty() && (this->CacheKey == cacheKey)))
  {
    auto req = MakeCellSetSingleTypeRequest(
      this->DataSourceName, this->VariableName, selections, this->IsStatic);
    auto it = results.find(req);
    if (it == results.end())
    {
      throw std::runtime_error("CellSetSingleType::Emit: missing read result for variable '" +
                               this->VariableName + "'.");
    }
    this->ConnectivityArrays = it->second;
    this->CacheKey = cacheKey;
  }

  fides::CellShape shape = static_cast<fides::CellShape>(this->CellInformation.first);
  const std::string shapeName = fides::ConvertCellShapeToString(shape);
  const conduit::int32 vertsPerCell = static_cast<conduit::int32>(this->CellInformation.second);

  for (const auto& conn : this->ConnectivityArrays)
  {
    conduit::Node& cells = blocks.append();
    cells["type"] = "single_type";
    cells["shape"] = shapeName;
    cells["verts_per_cell"] = vertsPerCell;
    builder.BindBuffer(cells, "connectivity", conn);
  }
}


void CellSetExplicit::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (json.HasMember("static") && json["static"].IsBool())
  {
    this->IsStatic = json["static"].GetBool();
  }

  if (!json.HasMember("cell_types") || !json["cell_types"].IsObject())
  {
    std::string err = std::string(__FILE__) + ":" + std::to_string(__LINE__) +
      ": Must provide a cell_types object for object " + this->ObjectName;
    throw std::runtime_error(err);
  }
  this->CellTypes.reset(new Array());
  const auto& cellTypes = json["cell_types"];
  this->CellTypes->ProcessJSON(cellTypes, sources);
  // Also set DataSourceName/VariableName on the Array wrapper for direct data source access
  if (cellTypes.HasMember("data_source"))
    this->CellTypes->DataSourceName = cellTypes["data_source"].GetString();
  if (cellTypes.HasMember("variable"))
    this->CellTypes->VariableName = cellTypes["variable"].GetString();

  if (!json.HasMember("number_of_vertices") || !json["number_of_vertices"].IsObject())
  {
    std::string err = std::string(__FILE__) + ":" + std::to_string(__LINE__) +
      ": Must provide a number_of_vertices object for object " + this->ObjectName;
    throw std::runtime_error(err);
  }
  this->NumberOfVertices.reset(new Array());
  const auto& numVertices = json["number_of_vertices"];
  this->NumberOfVertices->ProcessJSON(numVertices, sources);
  if (numVertices.HasMember("data_source"))
    this->NumberOfVertices->DataSourceName = numVertices["data_source"].GetString();
  if (numVertices.HasMember("variable"))
    this->NumberOfVertices->VariableName = numVertices["variable"].GetString();

  if (!json.HasMember("connectivity") || !json["connectivity"].IsObject())
  {
    std::string err = std::string(__FILE__) + ":" + std::to_string(__LINE__) +
      ": Must provide a connectivity object for object " + this->ObjectName;
    throw std::runtime_error(err);
  }
  this->Connectivity.reset(new Array());
  const auto& conn = json["connectivity"];
  this->Connectivity->ProcessJSON(conn, sources);
  if (conn.HasMember("data_source"))
    this->Connectivity->DataSourceName = conn["data_source"].GetString();
  if (conn.HasMember("variable"))
    this->Connectivity->VariableName = conn["variable"].GetString();
}

namespace
{
ReadRequest MakeCellSetExplicitRequest(const std::string& dataSourceName,
                                       const std::string& variableName,
                                       const fides::metadata::MetaData& selections,
                                       bool isStatic)
{
  ReadRequest req;
  req.DataSourceName = dataSourceName;
  req.VariableName = variableName;
  req.IsVector = fides::io::IsVector::Auto;
  req.MultiBlock = selections.Has(fides::keys::READ_AS_MULTIBLOCK()) &&
    selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  req.Selection = SelectionKey::From(selections, isStatic);
  return req;
}
}

void CellSetExplicit::Read(const std::unordered_map<std::string, std::string>& paths,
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

void CellSetExplicit::CollectReadRequests(
  const std::unordered_map<std::string, std::string>& /*paths*/,
  DataSourcesType& /*sources*/,
  const fides::metadata::MetaData& selections,
  std::vector<ReadRequest>& out)
{
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, fides::io::IsVector::No);
  // Static-cache hit: nothing to read this pass; Emit re-binds the
  // per-role raw-array members.
  if (this->IsStatic && !this->ConnectivityArrays.empty() && (this->CacheKey == cacheKey))
  {
    return;
  }
  out.push_back(MakeCellSetExplicitRequest(this->Connectivity->DataSourceName,
                                           this->Connectivity->VariableName,
                                           selections,
                                           this->IsStatic));
  out.push_back(MakeCellSetExplicitRequest(this->NumberOfVertices->DataSourceName,
                                           this->NumberOfVertices->VariableName,
                                           selections,
                                           this->IsStatic));
  out.push_back(MakeCellSetExplicitRequest(
    this->CellTypes->DataSourceName, this->CellTypes->VariableName, selections, this->IsStatic));
}

void CellSetExplicit::Emit(const std::unordered_map<std::string, std::string>& /*paths*/,
                           DataSourcesType& /*sources*/,
                           const fides::metadata::MetaData& selections,
                           const ReadResultMap& results,
                           OutputBuilder& builder,
                           conduit::Node& blocks)
{
  const DataModelBase::ReadCacheKey cacheKey(selections, this->IsStatic, fides::io::IsVector::No);
  // Every step gets its own IR, so the cell set is emitted every step. For
  // static cell sets the raw arrays are reused from the per-role members;
  // otherwise pull fresh ones from `results`.
  if (!(this->IsStatic && !this->ConnectivityArrays.empty() && (this->CacheKey == cacheKey)))
  {
    auto lookup = [&](const std::string& src, const std::string& var) {
      auto req = MakeCellSetExplicitRequest(src, var, selections, this->IsStatic);
      auto it = results.find(req);
      if (it == results.end())
      {
        throw std::runtime_error("CellSetExplicit::Emit: missing read result for variable '" + var +
                                 "'.");
      }
      return it->second;
    };

    this->ConnectivityArrays =
      lookup(this->Connectivity->DataSourceName, this->Connectivity->VariableName);
    this->NumberOfVerticesArrays =
      lookup(this->NumberOfVertices->DataSourceName, this->NumberOfVertices->VariableName);
    this->CellTypesArrays = lookup(this->CellTypes->DataSourceName, this->CellTypes->VariableName);
    this->CacheKey = cacheKey;
  }

  size_t nArrays = this->ConnectivityArrays.size();
  for (size_t i = 0; i < nArrays; i++)
  {
    conduit::Node& cells = blocks.append();
    cells["type"] = "explicit";
    builder.BindBuffer(cells, "cell_types", this->CellTypesArrays[i]);
    builder.BindBuffer(cells, "number_of_vertices", this->NumberOfVerticesArrays[i]);
    builder.BindBuffer(cells, "connectivity", this->ConnectivityArrays[i]);
  }
}


namespace
{
// Parse one optional polydata role (e.g. "polys": {"offsets": {...},
// "connectivity": {...}}). When the role key is absent, leave the role
// empty; no requests are read and the role is absent from the IR. When
// the role key is present, both "offsets" and "connectivity" must be
// provided.
void ProcessPolyDataRole(CellSetPolyData::Role& role,
                         const rapidjson::Value& parent,
                         const char* roleName,
                         DataSourcesType& sources)
{
  if (!parent.HasMember(roleName))
  {
    return;
  }
  const auto& roleObj = parent[roleName];
  if (!roleObj.IsObject())
  {
    throw std::runtime_error(std::string("polydata cell_set: '") + roleName +
                             "' must be an object");
  }
  auto parseSub = [&](const char* key) {
    if (!roleObj.HasMember(key) || !roleObj[key].IsObject())
    {
      throw std::runtime_error(std::string("polydata cell_set: '") + roleName +
                               "' must provide a '" + key + "' object");
    }
    const auto& sub = roleObj[key];
    auto arr = std::make_unique<Array>();
    arr->ProcessJSON(sub, sources);
    if (sub.HasMember("data_source"))
    {
      arr->DataSourceName = sub["data_source"].GetString();
    }
    if (sub.HasMember("variable"))
    {
      arr->VariableName = sub["variable"].GetString();
    }
    return arr;
  };
  role.Offsets = parseSub("offsets");
  role.Connectivity = parseSub("connectivity");
}

ReadRequest MakeCellSetPolyDataRequest(const std::string& dataSourceName,
                                       const std::string& variableName,
                                       const fides::metadata::MetaData& selections)
{
  ReadRequest req;
  req.DataSourceName = dataSourceName;
  req.VariableName = variableName;
  req.IsVector = fides::io::IsVector::Auto;
  req.MultiBlock = selections.Has(fides::keys::READ_AS_MULTIBLOCK()) &&
    selections.Get<fides::metadata::Bool>(fides::keys::READ_AS_MULTIBLOCK()).Value;
  req.Selection = SelectionKey::From(selections);
  return req;
}
} // namespace

void CellSetPolyData::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  ProcessPolyDataRole(this->Verts, json, "verts", sources);
  ProcessPolyDataRole(this->Lines, json, "lines", sources);
  ProcessPolyDataRole(this->Polys, json, "polys", sources);
  ProcessPolyDataRole(this->Strips, json, "strips", sources);
}

void CellSetPolyData::Read(const std::unordered_map<std::string, std::string>& paths,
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

void CellSetPolyData::CollectReadRequests(
  const std::unordered_map<std::string, std::string>& /*paths*/,
  DataSourcesType& /*sources*/,
  const fides::metadata::MetaData& selections,
  std::vector<ReadRequest>& out)
{
  auto addRole = [&](const Role& role) {
    if (!role.Present())
    {
      return;
    }
    out.push_back(MakeCellSetPolyDataRequest(
      role.Offsets->DataSourceName, role.Offsets->VariableName, selections));
    out.push_back(MakeCellSetPolyDataRequest(
      role.Connectivity->DataSourceName, role.Connectivity->VariableName, selections));
  };
  addRole(this->Verts);
  addRole(this->Lines);
  addRole(this->Polys);
  addRole(this->Strips);
}

void CellSetPolyData::Emit(const std::unordered_map<std::string, std::string>& /*paths*/,
                           DataSourcesType& /*sources*/,
                           const fides::metadata::MetaData& selections,
                           const ReadResultMap& results,
                           OutputBuilder& builder,
                           conduit::Node& blocks)
{
  auto lookup = [&](const std::string& src,
                    const std::string& var) -> std::vector<fides::RawArray> {
    auto req = MakeCellSetPolyDataRequest(src, var, selections);
    auto it = results.find(req);
    if (it == results.end())
    {
      throw std::runtime_error("CellSetPolyData::Emit: missing read result for variable '" + var +
                               "'.");
    }
    return it->second;
  };

  auto materializeRole = [&](Role& role) {
    if (!role.Present())
    {
      role.OffsetsArrays.clear();
      role.ConnArrays.clear();
      return;
    }
    role.OffsetsArrays = lookup(role.Offsets->DataSourceName, role.Offsets->VariableName);
    role.ConnArrays = lookup(role.Connectivity->DataSourceName, role.Connectivity->VariableName);
  };
  materializeRole(this->Verts);
  materializeRole(this->Lines);
  materializeRole(this->Polys);
  materializeRole(this->Strips);

  // Determine partition count from whichever role is present. Empty
  // polydata (no roles populated) still produces one partition per
  // block — but we have nothing to read in that case, so the caller
  // would have to fall back to the coord-system block count. Use the
  // first role with data; if none, emit zero partitions.
  size_t nParts = 0;
  for (Role* r : { &this->Verts, &this->Lines, &this->Polys, &this->Strips })
  {
    if (!r->OffsetsArrays.empty())
    {
      nParts = r->OffsetsArrays.size();
      break;
    }
  }

  for (size_t i = 0; i < nParts; i++)
  {
    conduit::Node& cells = blocks.append();
    cells["type"] = "polydata";
    // A role is present only when both of its arrays are.
    auto emitRole = [&](const Role& role, const char* name) {
      if (!role.Present() || i >= role.OffsetsArrays.size() || i >= role.ConnArrays.size() ||
          !role.OffsetsArrays[i].IsValid() || !role.ConnArrays[i].IsValid())
      {
        return;
      }
      conduit::Node& r = cells[name];
      builder.BindBuffer(r, "offsets", role.OffsetsArrays[i]);
      builder.BindBuffer(r, "connectivity", role.ConnArrays[i]);
    };
    emitRole(this->Verts, "verts");
    emitRole(this->Lines, "lines");
    emitRole(this->Polys, "polys");
    emitRole(this->Strips, "strips");
  }
}

void CellSetPolyData::CreateCellSetWithoutCells(conduit::Node& partition)
{
  if (this->Verts.Present() || this->Lines.Present() || this->Polys.Present() ||
      this->Strips.Present())
  {
    // The blocks of the kinds listed make the cell sets (see Emit).
    return;
  }
  partition["cell_set/type"] = "polydata";
}

void CellSetStructured::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("dimensions") || !json["dimensions"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide a dimensions object.");
  }
  this->Dimensions.reset(new Value());
  const auto& dimensions = json["dimensions"];
  this->Dimensions->ProcessJSON(dimensions, sources);

  if (json.HasMember("start") && json["start"].IsObject())
  {
    this->Start.reset(new Value());
    this->Start->ProcessJSON(json["start"], sources);
  }
}

void CellSetStructured::Read(const std::unordered_map<std::string, std::string>& paths,
                             DataSourcesType& sources,
                             const fides::metadata::MetaData& selections,
                             OutputBuilder& /*builder*/,
                             conduit::Node& blocks)
{
  // Sync: dims are dereferenced inline below via GetRawArrayValueAs<>,
  // before the next EndStep() / PerformGets() flush.
  std::vector<fides::RawArray> dimensionArrays =
    this->Dimensions->Read(paths, sources, selections, fides::io::ReadMode::Sync);
  // Optional per-block extent start recorded by the writer (Sync: consumed
  // inline below).
  std::vector<fides::RawArray> startArrays;
  if (this->Start)
  {
    startArrays = this->Start->Read(paths, sources, selections, fides::io::ReadMode::Sync);
  }

  for (size_t block = 0; block < dimensionArrays.size(); ++block)
  {
    const auto& raw = dimensionArrays[block];
    int64_t dims[3] = { static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 0)),
                        static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 1)),
                        static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 2)) };
    conduit::Node& cells = blocks.append();
    cells["type"] = "structured";
    SetInt64Triple(cells["dims"], dims);
    // A variable_dimensions source carries the block's global start in
    // elements 3..5.
    if (raw.NumValues > 3)
    {
      int64_t start[3] = { static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 3)),
                           static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 4)),
                           static_cast<int64_t>(GetRawArrayValueAs<std::size_t>(raw, 5)) };
      SetInt64Triple(cells["start"], start);
    }
    else if (block < startArrays.size() && startArrays[block].NumValues >= 3)
    {
      const auto& startRaw = startArrays[block];
      int64_t start[3] = { GetRawArrayValueAs<int64_t>(startRaw, 0),
                           GetRawArrayValueAs<int64_t>(startRaw, 1),
                           GetRawArrayValueAs<int64_t>(startRaw, 2) };
      SetInt64Triple(cells["start"], start);
    }
  }
}

void CellSetXGC::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("cells") || !json["cells"].IsObject())
  {
    throw std::runtime_error("must provide a cells object for XGC CellSet.");
  }
  this->CellConnectivity.reset(new Array());
  this->CellConnectivity->ProcessJSON(json["cells"], sources);
  // Also set DataSourceName/VariableName on the Array wrapper for direct data source access
  // (Array::ProcessJSON delegates to internal ArrayImpl and does not set these on itself)
  if (json["cells"].HasMember("data_source"))
    this->CellConnectivity->DataSourceName = json["cells"]["data_source"].GetString();
  if (json["cells"].HasMember("variable"))
    this->CellConnectivity->VariableName = json["cells"]["variable"].GetString();

  bool isPeriodic = true;
  if (json.HasMember("periodic") && json["periodic"].IsBool())
  {
    isPeriodic = json["periodic"].GetBool();
  }
  this->CommonImpl->SetIsPeriodic(isPeriodic);
}

void CellSetXGC::Read(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      OutputBuilder& builder,
                      conduit::Node& blocks)
{
  if (this->NumberOfPlanes < 0)
  {
    this->NumberOfPlanes = this->CommonImpl->GetNumberOfPlanes(paths, sources);
  }

  if (selections.Has(fides::keys::fusion::PLANE_INSERTION()))
  {
    const size_t numInsertPlanes =
      selections.Get<fides::metadata::Size>(fides::keys::fusion::PLANE_INSERTION()).NumberOfItems;
    if (numInsertPlanes > 0)
    {
      throw std::runtime_error(
        "XGC PLANE_INSERTION requires field-following interpolation and is not supported yet.");
    }
  }

  fides::metadata::MetaData newSelections = selections;
  newSelections.Remove(fides::keys::BLOCK_SELECTION());

  // The per-plane triangle connectivity is static: read once, re-bound
  // into every step's IR.
  if (!this->ConnectivityRead)
  {
    const auto& ds = sources[this->CellConnectivity->DataSourceName];
    ds->OpenSource(paths, this->CellConnectivity->DataSourceName);
    auto connectivityRaw = ds->ReadVariable(
      this->CellConnectivity->VariableName, newSelections, fides::io::IsVector::No);
    if (connectivityRaw.size() != 1)
    {
      throw std::runtime_error("XGC CellConnectivity should have one Array");
    }
    if (connectivityRaw[0].Type != fides::DataType::Int32)
    {
      throw std::runtime_error("Only int arrays are supported for XGC cell connectivity.");
    }
    this->CellConnectivityArray = connectivityRaw[0];
    this->ConnectivityRead = true;
  }

  const bool isPeriodic = this->CommonImpl->GetIsPeriodic(selections);
  std::vector<XGCBlockInfo> blocksInfo;
  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    blocksInfo = this->CommonImpl->GetXGCBlockInfo(
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data,
      isPeriodic);
  }
  else
  {
    blocksInfo = this->CommonImpl->GetXGCBlockInfo(std::vector<size_t>(), isPeriodic);
  }
  if (blocksInfo.empty())
  {
    throw std::runtime_error(
      "No XGC block info returned. May want to double check block selection.");
  }

  // A block only wraps around toroidally when it is the whole torus.
  const bool localPeriodic = isPeriodic && this->CommonImpl->GetNumberOfBlocks() == 1;
  for (const auto& block : blocksInfo)
  {
    conduit::Node scalars;
    scalars["num_planes"] = static_cast<conduit::int64>(block.NumberOfPlanesOwned);
    scalars["is_periodic"] = static_cast<conduit::uint8>(localPeriodic ? 1 : 0);
    EmitCustom(builder,
               blocks.append(),
               "fides/xgc",
               scalars,
               { { "connectivity", this->CellConnectivityArray } });
  }
}

void CellSetGTC::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  if (!json.HasMember("igrid") || !json["igrid"].IsObject())
  {
    throw std::runtime_error("must provide a igrid object for GTC CellSet.");
  }
  this->IGrid.reset(new Array());
  this->IGrid->ProcessJSON(json["igrid"], sources);
  // Also set DataSourceName/VariableName on the Array wrapper for direct data source access
  if (json["igrid"].HasMember("data_source"))
    this->IGrid->DataSourceName = json["igrid"]["data_source"].GetString();
  if (json["igrid"].HasMember("variable"))
    this->IGrid->VariableName = json["igrid"]["variable"].GetString();

  if (!json.HasMember("index_shift") || !json["index_shift"].IsObject())
  {
    throw std::runtime_error("must provide a index_shift object for GTC CellSet.");
  }
  this->IndexShift.reset(new Array());
  this->IndexShift->ProcessJSON(json["index_shift"], sources);
  if (json["index_shift"].HasMember("data_source"))
    this->IndexShift->DataSourceName = json["index_shift"]["data_source"].GetString();
  if (json["index_shift"].HasMember("variable"))
    this->IndexShift->VariableName = json["index_shift"]["variable"].GetString();
}

void CellSetGTC::Read(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      OutputBuilder& builder,
                      conduit::Node& blocks)
{
  if (selections.Has(fides::keys::fusion::FUSION_PERIODIC_CELLSET()))
  {
    this->PeriodicCellSet =
      selections.Get<fides::metadata::Bool>(fides::keys::fusion::FUSION_PERIODIC_CELLSET()).Value;
  }

  if (!this->IsCached)
  {
    auto readOne = [&](const std::unique_ptr<Array>& var, const char* what) {
      const auto& ds = sources[var->DataSourceName];
      ds->OpenSource(paths, var->DataSourceName);
      auto raw = ds->ReadVariable(var->VariableName, selections);
      if (raw.size() != 1)
      {
        throw std::runtime_error(std::string(what) + " object not found for GTC CellSet.");
      }
      if (raw[0].Type != fides::DataType::Int32)
      {
        throw std::runtime_error(std::string("Only int arrays are supported for GTC ") + what +
                                 ".");
      }
      return raw[0];
    };
    this->IGridArray = readOne(this->IGrid, "igrid");
    this->IndexShiftArray = readOne(this->IndexShift, "index_shift");
    this->IsCached = true;
  }

  // The Viskores backend computes the wedge connectivity from igrid /
  // index_shift and the coordinates (see ViskoresBuilder).
  conduit::Node scalars;
  scalars["is_periodic"] = static_cast<conduit::uint8>(this->PeriodicCellSet ? 1 : 0);
  std::map<std::string, fides::Buffer> arrays = { { "igrid", this->IGridArray },
                                                  { "index_shift", this->IndexShiftArray } };
  EmitCustom(builder, blocks.append(), "fides/gtc", scalars, arrays);
}

void CellSetGX::Read(const std::unordered_map<std::string, std::string>&,
                     DataSourcesType&,
                     const fides::metadata::MetaData&,
                     OutputBuilder& builder,
                     conduit::Node& blocks)
{
  // Everything GX needs lives on the "fides/gx" coordinate system; the
  // Viskores backend synthesizes the quad cells (see ViskoresBuilder).
  EmitCustom(builder, blocks.append(), "fides/gx", conduit::Node(), {});
}
}
}
