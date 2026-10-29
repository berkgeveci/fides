//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/FidesTypes.h>
#include <fides/internal/predefined/DataModelFactory.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>
#include <fides/internal/predefined/InternalMetadataSource.h>
#include <fides/internal/predefined/PredefinedDataModel.h>
#include <fides/internal/predefined/SupportedDataModels.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
#include FIDES_RAPIDJSON(rapidjson/prettywriter.h)
#include FIDES_RAPIDJSON(rapidjson/stringbuffer.h)
// clang-format on

#include <iostream>

namespace fides
{
namespace predefined
{

namespace
{

/// \c text with JSON string escapes, to put a variable name in a template.
std::string JSONEscape(const std::string& text)
{
  std::string out;
  for (char c : text)
  {
    if (c == '"' || c == '\\')
    {
      out += '\\';
    }
    out += c;
  }
  return out;
}

/// Parse a JSON template into a value owned by \c allocator.
rapidjson::Value ParseJSON(rapidjson::Document::AllocatorType& allocator, const std::string& json)
{
  rapidjson::Document doc;
  doc.Parse(json.c_str());
  if (doc.HasParseError())
  {
    throw std::runtime_error("Internal error: a predefined data model template is not valid JSON.");
  }
  rapidjson::Value value;
  value.CopyFrom(doc, allocator);
  return value;
}


// Registration callbacks for DataModelFactory
std::shared_ptr<PredefinedDataModel> CreateUniform(std::shared_ptr<InternalMetadataSource> source)
{
  return std::shared_ptr<PredefinedDataModel>(new UniformDataModel(source));
}

std::shared_ptr<PredefinedDataModel> CreateRectilinear(
  std::shared_ptr<InternalMetadataSource> source)
{
  return std::shared_ptr<PredefinedDataModel>(new RectilinearDataModel(source));
}

std::shared_ptr<PredefinedDataModel> CreateUnstructured(
  std::shared_ptr<InternalMetadataSource> source)
{
  return std::shared_ptr<PredefinedDataModel>(new UnstructuredDataModel(source));
}

std::shared_ptr<PredefinedDataModel> CreateUnstructuredSingleType(
  std::shared_ptr<InternalMetadataSource> source)
{
  return std::shared_ptr<PredefinedDataModel>(new UnstructuredSingleTypeDataModel(source));
}

std::shared_ptr<PredefinedDataModel> CreateXGC(std::shared_ptr<InternalMetadataSource> source)
{
  return std::shared_ptr<PredefinedDataModel>(new XGCDataModel(source));
}

// registering data models with the factory
const bool uniformRegistered =
  DataModelFactory::GetInstance().RegisterDataModel(DataModelTypes::UNIFORM, CreateUniform);
const bool rectilinearRegistered =
  DataModelFactory::GetInstance().RegisterDataModel(DataModelTypes::RECTILINEAR, CreateRectilinear);
const bool unstructuredRegistered =
  DataModelFactory::GetInstance().RegisterDataModel(DataModelTypes::UNSTRUCTURED,
                                                    CreateUnstructured);
const bool unstructuredSingleRegistered =
  DataModelFactory::GetInstance().RegisterDataModel(DataModelTypes::UNSTRUCTURED_SINGLE,
                                                    CreateUnstructuredSingleType);
const bool xgcRegistered =
  DataModelFactory::GetInstance().RegisterDataModel(DataModelTypes::XGC, CreateXGC);

// some helper functions that are used by different data model classes

std::string GetOptionalVariableName(std::shared_ptr<InternalMetadataSource> source,
                                    const std::string& attrName,
                                    const std::string& defaultValue)
{
  if (!source)
  {
    return defaultValue;
  }

  auto vec = source->GetAttribute<std::string>(attrName);
  if (vec.empty())
  {
    return defaultValue;
  }
  return vec[0];
}

std::pair<bool, std::string> GetOptionalVariableName(std::shared_ptr<InternalMetadataSource> source,
                                                     const std::string& attrName)
{
  if (!source)
  {
    return std::make_pair(false, "");
  }

  auto vec = source->GetAttribute<std::string>(attrName);
  if (vec.empty())
  {
    return std::make_pair(false, "");
  }
  return std::make_pair(true, vec[0]);
}

const std::string DataModelAttrName = "Fides_Data_Model";
const std::string TimeVariableAttrName = "Fides_Time_Variable";
const std::string OriginAttrName = "Fides_Origin";
const std::string SpacingAttrName = "Fides_Spacing";
const std::string DimensionsAttrName = "Fides_Dimensions";
const std::string DimensionsVarAttrName = "Fides_Dimension_Variable";
const std::string XVarAttrName = "Fides_X_Variable";
const std::string YVarAttrName = "Fides_Y_Variable";
const std::string ZVarAttrName = "Fides_Z_Variable";
const std::string CoordinatesAttrName = "Fides_Coordinates_Variable";
const std::string ConnectivityAttrName = "Fides_Connectivity_Variable";
const std::string CellTypesAttrName = "Fides_Cell_Types_Variable";
const std::string CellTypeAttrName = "Fides_Cell_Type";
const std::string NumVertsAttrName = "Fides_Num_Vertices_Variable";

const std::string VarListAttrName = "Fides_Variable_List";
const std::string AssocListAttrName = "Fides_Variable_Associations";
const std::string VectorListAttrName = "Fides_Variable_Vectors";
const std::string VarSourcesAttrName = "Fides_Variable_Sources";
const std::string VarArrayTypesAttrName = "Fides_Variable_Array_Types";

const std::string XGCNumPlanesAttrName = "Fides_Number_Of_Planes_Variable";
const std::string XGCMeshAttrName = "Fides_XGC_Mesh_Filename";
const std::string XGC3dAttrName = "Fides_XGC_3d_Filename";
const std::string XGCDiagAttrName = "Fides_XGC_Diag_Filename";
const std::string XGCTriConnAttrName = "Fides_Triangle_Connectivity_Variable";

void createDimensionsJSON(std::shared_ptr<InternalMetadataSource> mdSource,
                          rapidjson::Document::AllocatorType& allocator,
                          rapidjson::Value& arrObj,
                          const std::string& dataSourceName)
{
  auto retVal = GetOptionalVariableName(mdSource, DimensionsVarAttrName);
  std::string dimVarName;
  if (retVal.first)
  {
    dimVarName = retVal.second;
    CreateValueVariableDimensions(
      allocator, arrObj, "variable_dimensions", dataSourceName, dimVarName);
    // The Fides_* attributes have no way to mark a variable static, so infer
    // it: a dimensions variable written in only one step of several is marked
    // static, to be read in every step.
    if (mdSource && mdSource->IsWrittenOnce(dimVarName))
    {
      arrObj["dimensions"].AddMember("static", true, allocator);
    }
  }
  else
  {
    retVal = GetOptionalVariableName(mdSource, DimensionsAttrName);
    if (!retVal.first)
    {
      throw std::runtime_error(DimensionsAttrName + " or " + DimensionsVarAttrName + " required");
    }
    CreateValueArrayVariable(allocator, arrObj, retVal.second, dataSourceName, "dimensions");
  }
}

} // end anonymous namespace

//-----------------------------------------------------------------------------
PredefinedDataModel::PredefinedDataModel(std::shared_ptr<InternalMetadataSource> source)
  : MetadataSource(source)
  , FieldsToWriteSet(false)
{
}

rapidjson::Document& PredefinedDataModel::GetDOM(bool print /* = false*/)
{
  this->Doc.SetObject();
  rapidjson::Value root(rapidjson::kObjectType);
  this->CreateDataSources(root);
  this->CreateCoordinateSystem(root);
  this->CreateCellSet(root);
  this->CreateFields(root);
  this->AddStepInformation(root);
  this->AddRootToDocument(root);

  if (print)
  {
    this->PrintJSON();
  }

  return this->Doc;
}

bool PredefinedDataModel::IsWrittenOnce(const std::string& varName) const
{
  return this->MetadataSource && this->MetadataSource->IsWrittenOnce(varName);
}

void PredefinedDataModel::CreateDataSources(rapidjson::Value& parent)
{
  rapidjson::Value allSources(rapidjson::kArrayType);
  this->CreateDataSource(allSources, this->DataSourceName, "input");
  parent.AddMember("data_sources", allSources, this->Doc.GetAllocator());
}

void PredefinedDataModel::CreateDataSource(rapidjson::Value& parent,
                                           const std::string& name,
                                           const std::string& mode,
                                           const std::string& filename /*=""*/)
{
  rapidjson::Value source(rapidjson::kObjectType);
  rapidjson::Value n = SetString(this->Doc.GetAllocator(), name);
  source.AddMember("name", n, this->Doc.GetAllocator());

  rapidjson::Value m = SetString(this->Doc.GetAllocator(), mode);
  source.AddMember("filename_mode", m, this->Doc.GetAllocator());

  if (mode == "relative")
  {
    rapidjson::Value fn = SetString(this->Doc.GetAllocator(), filename);
    source.AddMember("filename", fn, this->Doc.GetAllocator());
  }
  parent.PushBack(source, this->Doc.GetAllocator());
}

void PredefinedDataModel::AddStepInformation(rapidjson::Value& parent)
{
  rapidjson::Value stepInfo(rapidjson::kObjectType);
  auto srcName = SetString(this->Doc.GetAllocator(), this->DataSourceName);
  stepInfo.AddMember("data_source", srcName, this->Doc.GetAllocator());

  auto timeVar = GetOptionalVariableName(this->MetadataSource, TimeVariableAttrName);
  if (timeVar.first)
  {
    auto timeStr = SetString(this->Doc.GetAllocator(), timeVar.second);
    stepInfo.AddMember("variable", timeStr, this->Doc.GetAllocator());
  }
  parent.AddMember("step_information", stepInfo, this->Doc.GetAllocator());
}

void PredefinedDataModel::CreateFields(rapidjson::Value& parent)
{
  auto varList = this->MetadataSource->GetAttribute<std::string>(VarListAttrName);
  if (varList.empty())
  {
    // In this case there are no fields specified in an ADIOS attribute
    return;
  }
  rapidjson::Value fields(rapidjson::kArrayType);
  rapidjson::Value field(rapidjson::kObjectType);
  auto varListName = SetString(this->Doc.GetAllocator(), VarListAttrName);
  field.AddMember("variable_list_attribute_name", varListName, this->Doc.GetAllocator());
  auto assocListName = SetString(this->Doc.GetAllocator(), AssocListAttrName);
  field.AddMember("variable_association_attribute_name", assocListName, this->Doc.GetAllocator());
  auto vecListName = SetString(this->Doc.GetAllocator(), VectorListAttrName);
  field.AddMember("variable_vector_attribute_name", vecListName, this->Doc.GetAllocator());
  rapidjson::Value arrObj(rapidjson::kObjectType);
  CreateArrayBasic(this->Doc.GetAllocator(), arrObj, this->DataSourceName, "");
  field.AddMember("array", arrObj, this->Doc.GetAllocator());
  fields.PushBack(field, this->Doc.GetAllocator());
  parent.AddMember("fields", fields, this->Doc.GetAllocator());
}

void PredefinedDataModel::PrintJSON()
{
  rapidjson::StringBuffer buf;
  rapidjson::PrettyWriter<rapidjson::StringBuffer> writer(buf);
  this->Doc.Accept(writer);
  std::cout << buf.GetString() << std::endl;
}

//-----------------------------------------------------------------------------
UniformDataModel::UniformDataModel(std::shared_ptr<InternalMetadataSource> source)
  : PredefinedDataModel(source)
{
}

std::unordered_map<std::string, std::vector<std::string>> UniformDataModel::GetAttributes()
{
  std::unordered_map<std::string, std::vector<std::string>> attrMap;
  attrMap[DataModelAttrName] = std::vector<std::string>(1, "uniform");
  attrMap[OriginAttrName] = std::vector<std::string>(1, "origin");
  attrMap[SpacingAttrName] = std::vector<std::string>(1, "spacing");
  attrMap[DimensionsAttrName] = std::vector<std::string>(1, "dims");
  return attrMap;
}

void UniformDataModel::CreateCoordinateSystem(rapidjson::Value& parent)
{
  rapidjson::Value coordSys(rapidjson::kObjectType);
  rapidjson::Value arrObj(rapidjson::kObjectType);
  arrObj.AddMember("array_type", "uniform_point_coordinates", this->Doc.GetAllocator());
  createDimensionsJSON(
    this->MetadataSource, this->Doc.GetAllocator(), arrObj, this->DataSourceName);

  CreateValueArray(this->Doc.GetAllocator(),
                   arrObj,
                   this->MetadataSource,
                   OriginAttrName,
                   "origin",
                   this->DataSourceName);
  CreateValueArray(this->Doc.GetAllocator(),
                   arrObj,
                   this->MetadataSource,
                   SpacingAttrName,
                   "spacing",
                   this->DataSourceName);

  coordSys.AddMember("array", arrObj, this->Doc.GetAllocator());
  parent.AddMember("coordinate_system", coordSys, this->Doc.GetAllocator());
}

void UniformDataModel::CreateCellSet(rapidjson::Value& parent)
{
  rapidjson::Value cellSet(rapidjson::kObjectType);
  cellSet.AddMember("cell_set_type", "structured", this->Doc.GetAllocator());
  createDimensionsJSON(
    this->MetadataSource, this->Doc.GetAllocator(), cellSet, this->DataSourceName);
  parent.AddMember("cell_set", cellSet, this->Doc.GetAllocator());
}

void UniformDataModel::AddRootToDocument(rapidjson::Value& root)
{
  this->Doc.AddMember("uniform_grid", root, this->Doc.GetAllocator());
}

//-----------------------------------------------------------------------------
RectilinearDataModel::RectilinearDataModel(std::shared_ptr<InternalMetadataSource> source)
  : PredefinedDataModel(source)
{
}

std::unordered_map<std::string, std::vector<std::string>> RectilinearDataModel::GetAttributes()
{
  std::unordered_map<std::string, std::vector<std::string>> attrMap;
  attrMap[DataModelAttrName] = std::vector<std::string>(1, "rectilinear");
  attrMap[XVarAttrName] = std::vector<std::string>(1, "x_array");
  attrMap[YVarAttrName] = std::vector<std::string>(1, "y_array");
  attrMap[ZVarAttrName] = std::vector<std::string>(1, "z_array");
  attrMap[DimensionsAttrName] = std::vector<std::string>(1, "dims");
  return attrMap;
}

void RectilinearDataModel::CreateCoordinateSystem(rapidjson::Value& parent)
{
  rapidjson::Value coordSys(rapidjson::kObjectType);
  rapidjson::Value arrObj(rapidjson::kObjectType);
  CreateArrayCartesianProduct(
    this->Doc.GetAllocator(), arrObj, this->MetadataSource, this->DataSourceName);
  coordSys.AddMember("array", arrObj, this->Doc.GetAllocator());
  parent.AddMember("coordinate_system", coordSys, this->Doc.GetAllocator());
}

void RectilinearDataModel::CreateCellSet(rapidjson::Value& parent)
{
  rapidjson::Value cellSet(rapidjson::kObjectType);
  cellSet.AddMember("cell_set_type", "structured", this->Doc.GetAllocator());
  createDimensionsJSON(
    this->MetadataSource, this->Doc.GetAllocator(), cellSet, this->DataSourceName);
  parent.AddMember("cell_set", cellSet, this->Doc.GetAllocator());
}

void RectilinearDataModel::AddRootToDocument(rapidjson::Value& root)
{
  this->Doc.AddMember("rectilinear_grid", root, this->Doc.GetAllocator());
}

//-----------------------------------------------------------------------------
UnstructuredDataModel::UnstructuredDataModel(std::shared_ptr<InternalMetadataSource> source)
  : PredefinedDataModel(source)
{
}

std::unordered_map<std::string, std::vector<std::string>> UnstructuredDataModel::GetAttributes()
{
  std::unordered_map<std::string, std::vector<std::string>> attrMap;
  attrMap[DataModelAttrName] = std::vector<std::string>(1, "unstructured");
  attrMap[CoordinatesAttrName] = std::vector<std::string>(1, "coordinates");
  attrMap[ConnectivityAttrName] = std::vector<std::string>(1, "connectivity");
  attrMap[CellTypesAttrName] = std::vector<std::string>(1, "cell_types");
  attrMap[NumVertsAttrName] = std::vector<std::string>(1, "num_verts");
  return attrMap;
}

void UnstructuredDataModel::CreateCoordinateSystem(rapidjson::Value& parent)
{
  rapidjson::Value coordSys(rapidjson::kObjectType);
  rapidjson::Value arrObj(rapidjson::kObjectType);
  auto varName = GetOptionalVariableName(this->MetadataSource, CoordinatesAttrName, "points");
  CreateArrayBasic(
    this->Doc.GetAllocator(), arrObj, this->DataSourceName, varName, this->IsWrittenOnce(varName));
  coordSys.AddMember("array", arrObj, this->Doc.GetAllocator());
  parent.AddMember("coordinate_system", coordSys, this->Doc.GetAllocator());
}

void UnstructuredDataModel::CreateCellSet(rapidjson::Value& parent)
{
  rapidjson::Value cellSet(rapidjson::kObjectType);
  cellSet.AddMember("cell_set_type", "explicit", this->Doc.GetAllocator());

  rapidjson::Value connectivity(rapidjson::kObjectType);
  std::string connName =
    GetOptionalVariableName(this->MetadataSource, ConnectivityAttrName, "connectivity");
  CreateArrayBasic(this->Doc.GetAllocator(),
                   connectivity,
                   this->DataSourceName,
                   connName,
                   this->IsWrittenOnce(connName));
  cellSet.AddMember("connectivity", connectivity, this->Doc.GetAllocator());

  rapidjson::Value cellTypes(rapidjson::kObjectType);
  std::string ctName =
    GetOptionalVariableName(this->MetadataSource, CellTypesAttrName, "cell_types");
  CreateArrayBasic(
    this->Doc.GetAllocator(), cellTypes, this->DataSourceName, ctName, this->IsWrittenOnce(ctName));
  cellSet.AddMember("cell_types", cellTypes, this->Doc.GetAllocator());

  rapidjson::Value numVertices(rapidjson::kObjectType);
  std::string vertName =
    GetOptionalVariableName(this->MetadataSource, NumVertsAttrName, "num_verts");
  CreateArrayBasic(this->Doc.GetAllocator(),
                   numVertices,
                   this->DataSourceName,
                   vertName,
                   this->IsWrittenOnce(vertName));
  cellSet.AddMember("number_of_vertices", numVertices, this->Doc.GetAllocator());
  // The explicit cell set reads its arrays with its own static flag.
  if (this->IsWrittenOnce(connName) || this->IsWrittenOnce(ctName) || this->IsWrittenOnce(vertName))
  {
    cellSet.AddMember("static", true, this->Doc.GetAllocator());
  }

  parent.AddMember("cell_set", cellSet, this->Doc.GetAllocator());
}

void UnstructuredDataModel::AddRootToDocument(rapidjson::Value& root)
{
  this->Doc.AddMember("unstructured_grid", root, this->Doc.GetAllocator());
}

//-----------------------------------------------------------------------------
UnstructuredSingleTypeDataModel::UnstructuredSingleTypeDataModel(
  std::shared_ptr<InternalMetadataSource> source)
  : UnstructuredDataModel(source)
{
}

std::unordered_map<std::string, std::vector<std::string>>
UnstructuredSingleTypeDataModel::GetAttributes()
{
  std::unordered_map<std::string, std::vector<std::string>> attrMap;
  attrMap[DataModelAttrName] = std::vector<std::string>(1, "unstructured_single");
  attrMap[CoordinatesAttrName] = std::vector<std::string>(1, "coordinates");
  attrMap[ConnectivityAttrName] = std::vector<std::string>(1, "connectivity");
  return attrMap;
}

void UnstructuredSingleTypeDataModel::CreateCellSet(rapidjson::Value& parent)
{
  // unstructured
  rapidjson::Value cellSet(rapidjson::kObjectType);
  cellSet.AddMember("cell_set_type", "single_type", this->Doc.GetAllocator());

  std::string cellType = this->MetadataSource->GetDataModelCellType();
  rapidjson::Value ct = SetString(this->Doc.GetAllocator(), cellType);
  cellSet.AddMember("cell_type", ct, this->Doc.GetAllocator());
  auto srcName = SetString(this->Doc.GetAllocator(), this->DataSourceName);
  cellSet.AddMember("data_source", srcName, this->Doc.GetAllocator());

  auto connName =
    GetOptionalVariableName(this->MetadataSource, ConnectivityAttrName, "connectivity");
  auto conn = SetString(this->Doc.GetAllocator(), connName);
  cellSet.AddMember("variable", conn, this->Doc.GetAllocator());
  if (this->IsWrittenOnce(connName))
  {
    cellSet.AddMember("static", true, this->Doc.GetAllocator());
  }

  parent.AddMember("cell_set", cellSet, this->Doc.GetAllocator());
}

void UnstructuredSingleTypeDataModel::AddRootToDocument(rapidjson::Value& root)
{
  this->Doc.AddMember("unstructured_grid_single_cell_type", root, this->Doc.GetAllocator());
}

//-----------------------------------------------------------------------------
XGCDataModel::XGCDataModel(std::shared_ptr<InternalMetadataSource> source)
  : PredefinedDataModel(source)
{
}

std::unordered_map<std::string, std::vector<std::string>> XGCDataModel::GetAttributes()
{
  std::unordered_map<std::string, std::vector<std::string>> attrMap;
  attrMap[DataModelAttrName] = std::vector<std::string>(1, "xgc");
  return attrMap;
}

rapidjson::Document& XGCDataModel::GetDOM(bool print /* = false*/)
{
  PredefinedDataModel::GetDOM();
  if (!this->Doc.HasMember("xgc"))
  {
    throw std::runtime_error("doc doesn't have xgc member");
  }
  auto& root = this->Doc["xgc"];
  // XGC writes one ADIOS block per plane: a partition is a group of 8
  // planes plus the next group's first plane, the last one wrapping around
  // the torus to plane 0.
  auto nplanes = GetOptionalVariableName(this->MetadataSource, XGCNumPlanesAttrName, "nphi");
  root.AddMember("partitioning",
                 ParseJSON(this->Doc.GetAllocator(),
                           R"({"type": "unit_groups",
                               "count": {"source": "scalar", "data_source": "3d", "variable": ")" +
                             JSONEscape(nplanes) + R"("},
                               "group_size": 8, "overlap": 1, "wrap": true})"),
                 this->Doc.GetAllocator());

  if (print)
  {
    this->PrintJSON();
  }

  return this->Doc;
}

void XGCDataModel::CreateDataSources(rapidjson::Value& parent)
{
  rapidjson::Value allSources(rapidjson::kArrayType);
  auto meshFilename = GetOptionalVariableName(this->MetadataSource, XGCMeshAttrName, "xgc.mesh.bp");
  this->CreateDataSource(allSources, "mesh", "relative", meshFilename);
  auto dFilename = GetOptionalVariableName(this->MetadataSource, XGC3dAttrName, "xgc.3d.bp");
  this->CreateDataSource(allSources, "3d", "relative", dFilename);
  auto diagFilename =
    GetOptionalVariableName(this->MetadataSource, XGCDiagAttrName, "xgc.oneddiag.bp");
  this->CreateDataSource(allSources, "diag", "relative", diagFilename);
  this->CreateDataSource(allSources, "ff_hdp_fwd", "relative", "xgc.ff_hdp_fwd.bp");
  this->CreateDataSource(allSources, "ff_hdp_rev", "relative", "xgc.ff_hdp_rev.bp");
  parent.AddMember("data_sources", allSources, this->Doc.GetAllocator());
}

void XGCDataModel::AddStepInformation(rapidjson::Value& parent)
{
  rapidjson::Value stepInfo(rapidjson::kObjectType);
  stepInfo.AddMember("data_source", "3d", this->Doc.GetAllocator());
  parent.AddMember("step_information", stepInfo, this->Doc.GetAllocator());
}

void XGCDataModel::CreateCoordinateSystem(rapidjson::Value& parent)
{
  rapidjson::Value coordSys(rapidjson::kObjectType);
  rapidjson::Value arrObj(rapidjson::kObjectType);
  auto coords = GetOptionalVariableName(this->MetadataSource, CoordinatesAttrName, "rz");
  arrObj = ParseJSON(this->Doc.GetAllocator(),
                     R"({"array_type": "custom", "name": "fides/xgc",
                         "arrays": {"rz_values": {"array_type": "basic", "data_source": "mesh",
                                                  "variable": ")" +
                       JSONEscape(coords) + R"(", "static": true, "distribution": "shared"}},
                         "values": {"is_cylindrical": false,
                                    "delta_phi": {"source": "scalar", "data_source": "mesh",
                                                  "variable": "delta_phi", "optional": true}}})");
  coordSys.AddMember("array", arrObj, this->Doc.GetAllocator());
  parent.AddMember("coordinate_system", coordSys, this->Doc.GetAllocator());
}

void XGCDataModel::CreateCellSet(rapidjson::Value& parent)
{
  auto triConn =
    GetOptionalVariableName(this->MetadataSource, XGCTriConnAttrName, "nd_connect_list");
  rapidjson::Value cellSet = ParseJSON(this->Doc.GetAllocator(),
                                       R"({"cell_set_type": "custom", "name": "fides/xgc",
                                           "arrays": {"connectivity": {"array_type": "basic",
                                                                       "data_source": "mesh",
                                                                       "variable": ")" +
                                         JSONEscape(triConn) + R"(", "static": true,
                                             "is_vector": "false", "distribution": "shared"}},
                                           "values": {"periodic": true}})");
  parent.AddMember("cell_set", cellSet, this->Doc.GetAllocator());
}

void XGCDataModel::CreateFields(rapidjson::Value& parent)
{
  rapidjson::Value fields(rapidjson::kArrayType);
  rapidjson::Value field(rapidjson::kObjectType);
  auto varListName = SetString(this->Doc.GetAllocator(), VarListAttrName);
  field.AddMember("variable_list_attribute_name", varListName, this->Doc.GetAllocator());
  auto assocListName = SetString(this->Doc.GetAllocator(), AssocListAttrName);
  field.AddMember("variable_association_attribute_name", assocListName, this->Doc.GetAllocator());
  auto varSourcesName = SetString(this->Doc.GetAllocator(), VarSourcesAttrName);
  field.AddMember("variable_sources_attribute_name", varSourcesName, this->Doc.GetAllocator());
  auto varArrayTypesName = SetString(this->Doc.GetAllocator(), VarArrayTypesAttrName);
  field.AddMember("variable_arrays_attribute_name", varArrayTypesName, this->Doc.GetAllocator());

  rapidjson::Value arrObj(rapidjson::kObjectType);
  CreateArrayBasic(this->Doc.GetAllocator(), arrObj, "", "", false, "");
  field.AddMember("array", arrObj, this->Doc.GetAllocator());

  fields.PushBack(field, this->Doc.GetAllocator());
  parent.AddMember("fields", fields, this->Doc.GetAllocator());
}

void XGCDataModel::AddRootToDocument(rapidjson::Value& root)
{
  this->Doc.AddMember("xgc", root, this->Doc.GetAllocator());
}
}
}
