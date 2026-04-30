//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_CellGridAttribute_H_
#define fides_datamodel_CellGridAttribute_H_

#include <fides/internal/DataModel.h>

namespace fides
{
namespace datamodel
{

/// \brief Per-component data model for one cell attribute on a vtkCellGrid.
///
/// One \c CellGridAttribute corresponds to one entry in the schema's
/// \c cell_attributes array. The schema only carries the attribute name and
/// the data source; the structural metadata (space, components, is_shape,
/// per-cell-type function space / basis / order / DOF sharing / array
/// references) is discovered at read time from ADIOS2 attributes.
struct CellGridAttribute : public DataModelBase
{
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;
};

}
}

#endif
