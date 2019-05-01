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

std::vector<vtkm::cont::CoordinateSystem> CoordinateSystem::Read(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const std::vector<size_t>& blocksToRead)
{
  using VecType = vtkm::Vec<float, 3>;
  std::vector<vtkm::cont::DynamicArrayHandle> arrays =
    this->ReadSelf(paths, sources, blocksToRead);
  std::vector<vtkm::cont::CoordinateSystem> coordSystems;
  coordSystems.reserve(arrays.size());
  using CoordsHandleType = vtkm::cont::ArrayHandle<VecType>;
  for(auto array : arrays)
  {
    CoordsHandleType coordsHandle = array.Cast<CoordsHandleType>();
    coordSystems.push_back(
      vtkm::cont::CoordinateSystem("coordinates", coordsHandle));
  }
  return coordSystems;
}

}
}