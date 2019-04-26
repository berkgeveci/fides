//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef _DataModel_H_
#define _DataModel_H_

#include "DataSource.h"

#include <vtkm/cont/DynamicArrayHandle.h>

#include <string>
#include <unordered_map>

namespace adios2
{
namespace datamodel
{

using DataSourceType = adios2::datamodel::DataSource;
using DataSourcesType =
  std::unordered_map<std::string, std::shared_ptr<DataSourceType> >;

struct DataModelBase
{
  DataModelBase() = default;
  DataModelBase(const DataModelBase &other)
  {
    if(this != &other)
    {
      this->DataSourceName = other.DataSourceName;
      this->VariableName = other.VariableName;
    }
  }

  // TODO: Find a way of getting rid of the template
  // type and possibly make this virtual.
  template<typename ValueType>
  void ProcessJSON(ValueType& json)
  {
    if (!json.HasMember("variable"))
    {
      throw std::runtime_error(
        this->ObjectName  + " must provide a variable.");
    }
    std::string varName = json["variable"].GetString();
    this->VariableName = varName;
  }

  std::string ObjectName = "";
  std::string DataSourceName = "";
  std::string VariableName = "";

protected:

  vtkm::cont::DynamicArrayHandle ReadSelf(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources);
};

}
}

#endif