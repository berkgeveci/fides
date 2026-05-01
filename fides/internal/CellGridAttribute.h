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

#include <map>
#include <string>
#include <vector>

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

  /// Per-(cell type) cache populated on the first \c CellGridModel::Read
  /// call when \c IsStatic is true and reused on subsequent calls. Each
  /// vector is the deferred RawArray vector returned by
  /// \c DataSource::ReadVariable; the underlying buffers are kept alive by
  /// the \c shared_ptr<void> inside \c RawArray and survive ADIOS2 step
  /// transitions, which is what makes per-step caching safe.
  std::map<std::string, std::vector<fides::RawArray>> CachedValues;
  std::map<std::string, std::vector<fides::RawArray>> CachedConnectivity;
  bool CacheValid = false;
};

}
}

#endif
