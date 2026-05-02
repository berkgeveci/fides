//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/CellGridAttribute.h>

#include <stdexcept>

namespace fides
{
namespace datamodel
{

void CellGridAttribute::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  // Cell attributes only carry name + data_source in the schema. The structural
  // metadata (variable names, function space, basis, order, etc.) is discovered
  // from ADIOS2 attributes at read time, so we deliberately do not call the
  // base ProcessJSON which would require a "variable" field.
  if (!json.HasMember("name") || !json["name"].IsString())
  {
    throw std::runtime_error("cell_attribute requires a string 'name' member.");
  }
  this->ObjectName = json["name"].GetString();
  this->DataSourceName = this->FindDataSource(json, sources);

  // "static" is a shorthand that sets both role flags. Per-role keys
  // override individually; explicit per-role wins over the shorthand
  // when both are present.
  if (json.HasMember("static") && json["static"].IsBool() && json["static"].GetBool())
  {
    this->IsStaticValues = true;
    this->IsStaticConnectivity = true;
  }
  if (json.HasMember("static_values") && json["static_values"].IsBool())
  {
    this->IsStaticValues = json["static_values"].GetBool();
  }
  if (json.HasMember("static_connectivity") && json["static_connectivity"].IsBool())
  {
    this->IsStaticConnectivity = json["static_connectivity"].GetBool();
  }
}

}
}
