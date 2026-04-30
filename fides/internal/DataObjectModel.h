//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DataObjectModel_H_
#define fides_datamodel_DataObjectModel_H_

#include <fides/internal/DataModel.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
// clang-format on

namespace fides
{
namespace datamodel
{

/// \brief Abstract base for top-level data models read by \c DataSetReader.
///
/// A \c DataObjectModel represents the entire logical model of a dataset.
/// Concrete subclasses (e.g. \c DataSetModel for traditional dataset-shaped
/// data) own the schema-driven processing, reading, and post-processing
/// logic for one variant of the Fides data model. The naming mirrors VTK's
/// \c vtkDataObject base class. Note this is distinct from
/// \c DataModelBase, which is the per-component base class for
/// \c CoordinateSystem, \c CellSet, \c Field, etc.
struct DataObjectModel
{
  virtual ~DataObjectModel() = default;

  /// Process the model-specific portion of the Fides JSON schema. \c root
  /// is the inner object under the schema's top-level key (e.g. the value
  /// of \c "FidesDataModel"). The implementation extracts coordinate
  /// systems, cell sets, fields, etc. from that object using \c sources to
  /// resolve named data sources.
  virtual void ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources) = 0;
};

}
}

#endif
