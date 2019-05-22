//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_datamodel_DataModel_H_
#define adis_datamodel_DataModel_H_

#include "DataSource.h"

#include <vtkm/cont/DynamicArrayHandle.h>

#include <rapidjson/document.h>

#include <string>
#include <unordered_map>
#include <vector>

namespace adis
{
namespace datamodel
{

using DataSourceType = adis::io::DataSource;
using DataSourcesType =
  std::unordered_map<std::string, std::shared_ptr<DataSourceType> >;

struct DataModelBase
{
  DataModelBase() = default;
  DataModelBase(const DataModelBase &other)
  {
    if(this != &other)
    {
      this->ObjectName = other.ObjectName;
      this->DataSourceName = other.DataSourceName;
      this->VariableName = other.VariableName;
      this->IsStatic = other.IsStatic;
    }
  }

  virtual void ProcessJSON(const rapidjson::Value& json,
                           DataSourcesType& sources);

  std::string ObjectName = "";
  std::string DataSourceName = "";
  std::string VariableName = "";
  bool IsStatic = false;

protected:

  std::string FindDataSource(
    const rapidjson::Value& dataModel, DataSourcesType& sources) const;

  std::vector<vtkm::cont::DynamicArrayHandle> ReadSelf(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources,
    const adis::metadata::MetaData& selections);

  std::vector<vtkm::cont::DynamicArrayHandle> Cache;
};

}
}

#endif