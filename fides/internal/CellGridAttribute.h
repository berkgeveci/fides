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
  /// call when the matching static flag is true and reused on subsequent
  /// calls. Values and connectivity have independent cache states so a
  /// schema can freeze the connectivity (which is structurally fixed by
  /// the function space) while letting the values change every step.
  /// Each vector is the deferred RawArray vector returned by
  /// \c DataSource::ReadVariable; the underlying buffers are kept alive by
  /// the \c shared_ptr<void> inside \c RawArray and survive ADIOS2 step
  /// transitions, which is what makes per-step caching safe.
  std::map<std::string, std::vector<fides::RawArray>> CachedValues;
  std::map<std::string, std::vector<fides::RawArray>> CachedConnectivity;

  /// Schema-driven role flags. Set from the JSON keys
  /// \c "static_values" / \c "static_connectivity"; the legacy
  /// \c "static" shorthand sets both.
  bool IsStaticValues = false;
  bool IsStaticConnectivity = false;

  /// Per-role cache-population state. Set once when the corresponding
  /// IsStatic flag is true and the cache has been filled.
  bool CachedValuesValid = false;
  bool CachedConnectivityValid = false;
};

}
}

#endif
