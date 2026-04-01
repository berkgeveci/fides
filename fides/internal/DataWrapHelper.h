//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef DataWrapHelper_H_
#define DataWrapHelper_H_

#include <fides/DataContainer.h>
#include <fides/FidesTypes.h>

#include <memory>
#include <utility>

#if FIDES_HAS_VISKORES
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/DataSet.h>
#endif

#if FIDES_HAS_VTK
#include "vtkPartitionedDataSet.h"
#include "vtkSmartPointer.h"
#endif

namespace fides
{

namespace internal
{

#if FIDES_HAS_VISKORES
// Wrap the vector (which is mutable) so PostRead can modify it
inline std::unique_ptr<DataContainer> Wrap(std::vector<viskores::cont::DataSet>&& vec)
{
  return std::make_unique<ConcreteDataWrapper<std::vector<viskores::cont::DataSet>>>(
    std::move(vec));
}

// viskores-specific array helpers are only visible internally
template <typename T>
auto make_ArrayHandleWithoutDataOwnership(T* data, size_t length)
{
  return viskores::cont::make_ArrayHandle(data, length, viskores::cont::StorageTagBasic{});
}

template <typename T>
auto make_ArrayHandleEasy(const std::vector<T>& vec)
{
  return viskores::cont::make_ArrayHandle(vec);
}

// Convert fides enum to viskores enum
uint8_t ConvertCellShapeToViskores(fides::CellShape shape);
#endif

#if FIDES_HAS_VTK
// VTK's PDS allows mutable access, so we can wrap the SmartPointer directly.
inline std::unique_ptr<DataContainer> Wrap(vtkPartitionedDataSet* ds)
{
  return std::make_unique<ConcreteDataWrapper<fides::VTKCollection>>(ds);
}
#endif

}
}

#endif
