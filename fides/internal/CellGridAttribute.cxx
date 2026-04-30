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

namespace fides
{
namespace datamodel
{

void CellGridAttribute::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  // Parses common fields (name, data_source, variable_name, is_static).
  this->DataModelBase::ProcessJSON(json, sources);
}

}
}
