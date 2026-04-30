//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DataSetModel_H_
#define fides_datamodel_DataSetModel_H_

#include <fides/internal/DataObjectModel.h>

namespace fides
{
namespace datamodel
{

/// \brief Top-level data model for traditional dataset-shaped data.
///
/// Holds the coordinate system, cell set, and fields parsed from a Fides
/// JSON schema and drives reading them through an \c OutputBuilder. Peer of
/// VTK's \c vtkDataSet within the \c DataObjectModel hierarchy.
struct DataSetModel : public DataObjectModel
{
};

}
}

#endif
