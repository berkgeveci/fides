//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_datamodel_CoordinateSystem_H_
#define adis_datamodel_CoordinateSystem_H_

#include "Array.h"
#include "DataModel.h"
#include "MetaData.h"

#include <vtkm/cont/CoordinateSystem.h>

namespace adis
{
namespace datamodel
{
struct CoordinateSystem : public DataModelBase
{
  virtual void ProcessJSON(const rapidjson::Value& json,
                           DataSourcesType& sources);

  std::vector<vtkm::cont::CoordinateSystem> Read(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources,
    const adis::metadata::MetaData& selections);

  size_t GetNumberOfBlocks(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources);

private:
  std::shared_ptr<adis::datamodel::Array> Array;
};

}
}

#endif