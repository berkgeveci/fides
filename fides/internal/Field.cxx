//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/Field.h>

namespace fides
{
namespace datamodel
{

void Field::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->Array.reset();
  if (json.HasMember("name") && json["name"].IsString())
  {
    this->Name = json["name"].GetString();
  }
  else if (json.HasMember("variable_list_attribute_name") &&
           json["variable_list_attribute_name"].IsString())
  {
    for (const auto& source : sources)
    {
      if (source.second->GetBackendType() != fides::io::DataSourceBackend::ADIOS)
      {
        throw std::runtime_error("Wildcard fields are only supported by the ADIOS2 backend");
      }
    }
    this->VariableAttributeName = json["variable_list_attribute_name"].GetString();
    // Name is actually needed for being able to keep track of these in the dataset reader
    this->Name = this->VariableAttributeName;
    this->WildcardField = true;
  }
  else
  {
    throw std::runtime_error(this->ObjectName + " must provide a valid name.");
  }

  if (json.HasMember("association") && json["association"].IsString())
  {
    const std::string& assoc = json["association"].GetString();
    if (assoc == "points")
    {
      this->Association = fides::FieldAssociation::Points;
    }
    else if (assoc == "cell_set")
    {
      this->Association = fides::FieldAssociation::Cells;
    }
    else if (assoc == "field_data")
    {
      this->Association = fides::FieldAssociation::WholeDataSet;
    }
    else
    {
      throw std::runtime_error(this->ObjectName + " provided unknown association: " + assoc);
    }
  }
  else if (json.HasMember("variable_association_attribute_name") &&
           json["variable_association_attribute_name"].IsString())
  {
    this->AssociationAttributeName = json["variable_association_attribute_name"].GetString();
  }
  else
  {
    throw std::runtime_error(this->ObjectName +
                             " must provide a valid association (points or cell_set).");
  }

  if (json.HasMember("variable_vector_attribute_name") &&
      json["variable_vector_attribute_name"].IsString())
  {
    this->VectorAttributeName = json["variable_vector_attribute_name"].GetString();
  }

  if (json.HasMember("variable_sources_attribute_name") &&
      json["variable_sources_attribute_name"].IsString())
  {
    this->SourcesAttributeName = json["variable_sources_attribute_name"].GetString();
  }

  if (json.HasMember("variable_arrays_attribute_name") &&
      json["variable_arrays_attribute_name"].IsString())
  {
    this->ArrayTypesAttributeName = json["variable_arrays_attribute_name"].GetString();
  }

  if (!json.HasMember("array") || !json["array"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide an array object.");
  }
  this->RefuseCustomArray(json["array"]);
  this->Array = std::make_shared<fides::datamodel::Array>();
  this->Array->ObjectName = "array";
  if (this->WildcardField)
  {
    // The fields a wildcard expands to are made from the attributes of the
    // file, which do not carry the block.
    if (json.HasMember("custom"))
    {
      throw std::runtime_error("The wildcard field '" + this->Name +
                               "' has a custom block, which wildcard fields do not support: list "
                               "the field with its custom block explicitly.");
    }
    this->Array->CreatePlaceholder(json["array"], sources);
  }
  else
  {
    this->Array->ProcessJSON(json["array"], sources);
  }
  this->ProcessCustom(json, sources);
}

void Field::RefuseCustomArray(const rapidjson::Value& array) const
{
  if (array.IsObject() && array.HasMember("array_type") && array["array_type"].IsString() &&
      std::string(array["array_type"].GetString()) == "custom")
  {
    throw std::runtime_error("field '" + this->Name +
                             "': its array cannot be \"array_type\": \"custom\": put the "
                             "field's custom data in its custom block.");
  }
}

void Field::ProcessCustom(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->Custom.reset();
  if (!json.HasMember("custom"))
  {
    return;
  }
  if (!json["custom"].IsObject())
  {
    throw std::runtime_error("field '" + this->Name + "': custom must be an object.");
  }
  this->Custom = std::make_unique<CustomObject>();
  this->Custom->ProcessJSON(json["custom"], sources, "field '" + this->Name + "' custom");
  if (this->Partitioning)
  {
    this->Custom->SetPartitioning(this->Partitioning);
  }
}

void Field::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->DataModelBase::SetPartitioning(partitioning);
  if (this->Array)
  {
    this->Array->SetPartitioning(partitioning);
  }
  if (this->Custom)
  {
    this->Custom->SetPartitioning(partitioning);
  }
}

void Field::EmitCustom(const std::unordered_map<std::string, std::string>& paths,
                       DataSourcesType& sources,
                       const fides::metadata::MetaData& selections,
                       OutputBuilder& builder,
                       conduit::Node& blocks)
{
  if (!this->Custom || blocks.number_of_children() == 0)
  {
    return;
  }
  conduit::Node custom;
  this->Custom->Read(paths, sources, selections, builder, custom);
  const auto n = custom.number_of_children();
  if (n != 1 && n != blocks.number_of_children())
  {
    throw std::runtime_error("field '" + this->Name + "': its custom block has " +
                             std::to_string(n) + " blocks for " +
                             std::to_string(blocks.number_of_children()) + " field blocks.");
  }
  for (conduit::index_t i = 0; i < blocks.number_of_children(); ++i)
  {
    if (blocks[i].has_child("values"))
    {
      MoveNodeInto(custom.child(n == 1 ? 0 : i), blocks[i]["custom"]);
    }
  }
}

void Field::ProcessExpandedField(const std::string& name,
                                 const std::string& assoc,
                                 const rapidjson::Value& json,
                                 DataSourcesType& sources)
{
  this->Name = name;
  this->WildcardField = false; // no longer a wildcard field now
  if (assoc == "points")
  {
    this->Association = fides::FieldAssociation::Points;
  }
  else if (assoc == "cell_set")
  {
    this->Association = fides::FieldAssociation::Cells;
  }
  else if (assoc == "field_data")
  {
    this->Association = fides::FieldAssociation::WholeDataSet;
  }
  else
  {
    throw std::runtime_error(this->ObjectName + " provided unknown association: " + assoc);
  }
  this->Array.reset();
  this->RefuseCustomArray(json["array"]);
  this->Array = std::make_shared<fides::datamodel::Array>();
  this->Array->ObjectName = "array";
  this->Array->ProcessJSON(json["array"], sources);
  this->ProcessCustom(json, sources);
}

void Field::Read(const std::unordered_map<std::string, std::string>& paths,
                 DataSourcesType& sources,
                 const fides::metadata::MetaData& selections,
                 OutputBuilder& builder,
                 conduit::Node& blocks)
{
  this->Array->Read(paths, sources, selections, builder, blocks);
  this->EmitCustom(paths, sources, selections, builder, blocks);
}

void Field::CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                                DataSourcesType& sources,
                                const fides::metadata::MetaData& selections,
                                std::vector<ReadRequest>& out)
{
  this->Array->CollectReadRequests(paths, sources, selections, out);
}

void Field::Emit(const std::unordered_map<std::string, std::string>& paths,
                 DataSourcesType& sources,
                 const fides::metadata::MetaData& selections,
                 const ReadResultMap& results,
                 OutputBuilder& builder,
                 conduit::Node& blocks)
{
  this->Array->Emit(paths, sources, selections, results, builder, blocks);
  this->EmitCustom(paths, sources, selections, builder, blocks);
}

Field::WildcardFieldInfo Field::GetWildcardFieldLists(
  std::shared_ptr<predefined::InternalMetadataSource> source)
{
  if (!this->WildcardField)
  {
    throw std::runtime_error("GetWildcardFieldLists() should not be called on a normal field");
  }

  if (!source)
  {
    throw std::runtime_error(
      "The wildcard field '" + this->VariableAttributeName +
      "' takes its field list from the attributes of a BP file, and this reader has no such "
      "metadata source. Open the reader on the BP file (DataModelInput::BPFile) or list the "
      "fields in the data model.");
  }

  WildcardFieldInfo fieldInfo;
  fieldInfo.Names = source->GetAttribute<std::string>(this->VariableAttributeName);
  if (fieldInfo.Names.empty())
  {
    throw std::runtime_error("Fides was not able to read std::string attribute " +
                             this->VariableAttributeName);
  }

  fieldInfo.Associations = source->GetAttribute<std::string>(this->AssociationAttributeName);
  if (fieldInfo.Associations.empty())
  {
    throw std::runtime_error("Fides was not able to read std::string attribute " +
                             this->AssociationAttributeName);
  }

  fieldInfo.IsVector = source->GetAttribute<std::string>(this->VectorAttributeName);
  fieldInfo.Sources = source->GetAttribute<std::string>(this->SourcesAttributeName);
  fieldInfo.ArrayTypes = source->GetAttribute<std::string>(this->ArrayTypesAttributeName);

  if (fieldInfo.Names.size() != fieldInfo.Associations.size())
  {
    throw std::runtime_error(
      "The arrays read for Field Names and Associations should be the same size");
  }
  if (!fieldInfo.IsVector.empty() && fieldInfo.IsVector.size() != fieldInfo.Names.size())
  {
    throw std::runtime_error("If the array read for Field's is vector is not empty, it should be"
                             " the same size as the Names array");
  }
  if (!fieldInfo.Sources.empty() && fieldInfo.Sources.size() != fieldInfo.Names.size())
  {
    throw std::runtime_error("If the arrays read for Field data sources is not empty, it should be"
                             " the same size as the Names array");
  }
  if (!fieldInfo.ArrayTypes.empty() && fieldInfo.ArrayTypes.size() != fieldInfo.Names.size())
  {
    throw std::runtime_error("If the arrays read for Field array types is not empty, it should be"
                             " the same size as the Names array");
  }
  return fieldInfo;
}

}
}
