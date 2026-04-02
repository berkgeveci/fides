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

/// Converts a fides::FieldAssociation to a viskores::cont::Field::Association.
viskores::cont::Field::Association FIDES_EXPORT
ConvertToViskoresFieldAssociation(fides::FieldAssociation assoc);

/// Converts a viskores::cont::Field::Association to a fides::FieldAssociation.
fides::FieldAssociation FIDES_EXPORT
ConvertFromViskoresFieldAssociation(viskores::cont::Field::Association assoc);

/// Converts a fides::CellShape to a Viskores cell shape type (UInt8).
viskores::UInt8 FIDES_EXPORT ConvertCellShapeToViskores(fides::CellShape shape);

/// Converts a Viskores cell shape type to a fides::CellShape.
fides::CellShape FIDES_EXPORT ConvertCellShapeFromViskores(viskores::UInt8 cellShapeType);

/// Association for fields, based on Viskores's association enum, but
/// also includes a value for representing field data.

/// Converts a Viskores cell shape type to the fides string.
/// Throws a runtime error for unsupported cell types.
std::string FIDES_EXPORT ConvertViskoresCellTypeToFides(viskores::UInt8 cellShapeType);

/// Converts a fides cell name to Viskores cell shape type.
/// Throws a runtime error for unsupported cell types.
viskores::UInt8 FIDES_EXPORT ConvertFidesCellTypeToViskores(const std::string& cellShapeName);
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
