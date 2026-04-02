//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================
#include <fides/MetaData.h>
#include <fides/internal/DataWrapHelper.h>

#if FIDES_HAS_VISKORES
#include <viskores/cont/Field.h>
#endif

namespace fides
{
namespace metadata
{

#if FIDES_HAS_VISKORES
FieldInformation::FieldInformation(std::string name, viskores::cont::Field::Association assoc)
  : Name(name)
  , Association(fides::internal::ConvertFromViskoresFieldAssociation(assoc))
{
}
#endif

}
}
