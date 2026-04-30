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
};

}
}

#endif
