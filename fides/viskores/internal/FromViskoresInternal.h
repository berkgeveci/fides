//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_internal_FromViskoresInternal_H_
#define fides_viskores_internal_FromViskoresInternal_H_

#include <viskores/cont/PartitionedDataSet.h>

#include <set>
#include <string>

namespace fides
{
class OutputBuilder;

namespace internal
{

/// The extraction behind fides::FromViskores with an explicit field
/// selection: \c fields == nullptr records every point / cell field, a set
/// records exactly the fields it names, so an empty set records none
/// (geometry only). The public function cannot express "none" because its
/// empty set means "all".
void ExtractViskores(const viskores::cont::PartitionedDataSet& dataSets,
                     OutputBuilder& builder,
                     const std::set<std::string>* fields,
                     const std::string& itemName);

}
}

#endif // fides_viskores_internal_FromViskoresInternal_H_
