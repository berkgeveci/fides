//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_internal_DataWrapHelper_H_
#define fides_viskores_internal_DataWrapHelper_H_

#include <fides/FidesTypes.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/Field.h>
#include <viskores/cont/UnknownArrayHandle.h>

#include <string>

namespace fides
{
namespace internal
{

using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;

viskores::cont::Field::Association ConvertToViskoresFieldAssociation(fides::FieldAssociation assoc);

fides::FieldAssociation ConvertFromViskoresFieldAssociation(
  viskores::cont::Field::Association assoc);

viskores::UInt8 ConvertCellShapeToViskores(fides::CellShape shape);

fides::CellShape ConvertCellShapeFromViskores(viskores::UInt8 cellShapeType);

std::string ConvertViskoresCellTypeToFides(viskores::UInt8 cellShapeType);

viskores::UInt8 ConvertFidesCellTypeToViskores(const std::string& cellShapeName);

/// Wrap a Buffer as a zero-copy Viskores array handle that shares
/// ownership of the underlying memory.
viskores::cont::UnknownArrayHandle RawArrayToUnknownArrayHandle(const fides::RawArray& raw);

}
}

#endif // fides_viskores_internal_DataWrapHelper_H_
