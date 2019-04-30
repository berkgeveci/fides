//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "CellSet.h"

namespace adios2
{
namespace datamodel
{

vtkm::cont::DynamicCellSet CellSet::Read(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  vtkm::cont::DynamicArrayHandle array =
    this->ReadSelf(paths, sources);
  vtkm::cont::CellSetSingleType<> cellSet("cells");
  vtkm::cont::ArrayHandle<vtkm::Id> cellSetArray =
    array.Cast<vtkm::cont::ArrayHandle<vtkm::Id> >();
  cellSet.Fill(array.GetNumberOfValues(),
               vtkm::CELL_SHAPE_TRIANGLE,
               3,
               cellSetArray);
  return cellSet;
}

}
}