//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "CoordinateSystem.h"

namespace adios2
{
namespace datamodel
{

vtkm::cont::CoordinateSystem CoordinateSystem::Read(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  using VecType = vtkm::Vec<float, 3>;
  vtkm::cont::DynamicArrayHandle array =
    this->ReadSelf(paths, sources);
  using CoordsHandleType = vtkm::cont::ArrayHandle<VecType>;
  CoordsHandleType coordsHandle = array.Cast<CoordsHandleType>();
  return vtkm::cont::CoordinateSystem("coordinates", coordsHandle);
}

}
}