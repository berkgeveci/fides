//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/DataSetModel.h>

#include <fides/internal/CellSet.h>
#include <fides/internal/CoordinateSystem.h>
#include <fides/internal/Field.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>
#include <fides/internal/predefined/InternalMetadataSource.h>

#if FIDES_USE_VISKORES
#include <fides/xgc/XGCCommon.h>
#endif

#include <stdexcept>

namespace fides
{
namespace datamodel
{

namespace
{

const rapidjson::Value& FindAndReturnObject(const rapidjson::Value& root, const std::string& name)
{
  if (!root.HasMember(name.c_str()))
  {
    throw std::runtime_error("Missing " + name + " member.");
  }
  auto& val = root[name.c_str()];
  if (!val.IsObject())
  {
    throw std::runtime_error(name + " is expected to be an object.");
  }
  return val;
}

}

void DataSetModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
#if FIDES_USE_VISKORES
  if (root.HasMember("number_of_planes"))
  {
    auto& nPlanes = root["number_of_planes"];
    fides::datamodel::XGCCommon::ProcessNumberOfPlanes(nPlanes, sources);
  }
#endif

  if (!root.HasMember("coordinate_system"))
  {
    throw std::runtime_error("Missing coordinate_system member.");
  }
  this->ProcessCoordinateSystem(FindAndReturnObject(root, "coordinate_system"), sources);

  if (!root.HasMember("cell_set"))
  {
    throw std::runtime_error("Missing cell_set member.");
  }
  this->ProcessCellSet(FindAndReturnObject(root, "cell_set"), sources);

  if (root.HasMember("fields"))
  {
    this->ProcessFields(root["fields"], sources);
  }
}

void DataSetModel::ProcessCoordinateSystem(const rapidjson::Value& coordSys,
                                           DataSourcesType& sources)
{
  this->CoordinateSystem = std::make_shared<fides::datamodel::CoordinateSystem>();
  this->CoordinateSystem->ObjectName = "coordinate_system";

  this->CoordinateSystem->ProcessJSON(coordSys, sources);
}

void DataSetModel::ProcessCellSet(const rapidjson::Value& cellSet, DataSourcesType& sources)
{
  this->CellSet = std::make_shared<fides::datamodel::CellSet>();
  this->CellSet->ObjectName = "cell_set";

  this->CellSet->ProcessJSON(cellSet, sources);
}

std::shared_ptr<Field> DataSetModel::ProcessField(const rapidjson::Value& fieldJson,
                                                  DataSourcesType& sources)
{
  if (!fieldJson.IsObject())
  {
    throw std::runtime_error("field needs to be an object.");
  }
  auto field = std::make_shared<fides::datamodel::Field>();
  field->ProcessJSON(fieldJson, sources);
  field->ObjectName = "field";
  return field;
}

void DataSetModel::ProcessFields(const rapidjson::Value& fields, DataSourcesType& sources)
{
  this->Fields.clear();
  if (!fields.IsArray())
  {
    throw std::runtime_error("fields is not an array.");
  }
  auto fieldsArray = fields.GetArray();
  for (const auto& field : fieldsArray)
  {
    auto fieldPtr = this->ProcessField(field, sources);
    this->Fields[std::make_pair(fieldPtr->Name, fieldPtr->Association)] = fieldPtr;
  }
}

void DataSetModel::ExpandWildcardFields(
  std::shared_ptr<fides::predefined::InternalMetadataSource>& metadataSource,
  DataSourcesType& sources)
{
  auto it = this->Fields.begin();
  while (it != this->Fields.end())
  {
    auto& origField = it->second;
    // find fields to expand
    if (origField->IsWildcardField())
    {
      auto lists = origField->GetWildcardFieldLists(metadataSource);
      // need to add each name, association pair to Fields
      // as well as create the associated Field object
      auto& names = lists.Names;
      auto& associations = lists.Associations;

      for (size_t i = 0; i < names.size(); ++i)
      {
        std::string isVector = "auto";
        std::string source = "source";
        std::string arrayType = "basic";
        if (!lists.IsVector.empty() && i < lists.IsVector.size())
        {
          isVector = lists.IsVector[i];
        }
        if (!lists.Sources.empty() && i < lists.Sources.size())
        {
          source = lists.Sources[i];
        }
        if (!lists.ArrayTypes.empty() && i < lists.ArrayTypes.size())
        {
          arrayType = lists.ArrayTypes[i];
        }

        // the wildcard field uses an ArrayPlaceholder. Now we have enough info
        // to create the actual JSON for the Array object for this Field. This can
        // then be passed to Field.ProcessExpandedField which will use it to create
        // the actual array object.
        rapidjson::Document arrayObj;
        arrayObj = predefined::CreateFieldArrayDoc(names[i], source, arrayType, isVector);

        if (!arrayObj.HasMember("array"))
        {
          throw std::runtime_error("Field Array Object was not created correctly");
        }
        auto fieldPtr = std::make_shared<fides::datamodel::Field>();
        fieldPtr->ProcessExpandedField(names[i], associations[i], arrayObj, sources);
        fieldPtr->ObjectName = "field";
        this->Fields[std::make_pair(fieldPtr->Name, fieldPtr->Association)] = fieldPtr;
      }

      // remove the wildcard field now that we're done expanding it
      it = this->Fields.erase(it);
    }
    else
    {
      ++it;
    }
  }
}

}
}
