//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_datamodel_Field_H_
#define adis_datamodel_Field_H_

#include "DataModel.h"
#include "Array.h"

#include <vtkm/cont/Field.h>

namespace adis
{
namespace datamodel
{
struct Field : public DataModelBase
{
  virtual void ProcessJSON(const rapidjson::Value& json,
                           DataSourcesType& sources);

  std::vector<vtkm::cont::Field> Read(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources,
    const adis::metadata::MetaData& selections);

  std::string Name;
  vtkm::cont::Field::Association Association;

private:
  std::shared_ptr<adis::datamodel::Array> Array;
};

}
}

#endif