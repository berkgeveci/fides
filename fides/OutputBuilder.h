//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_OutputBuilder_H_
#define fides_OutputBuilder_H_

#include <fides/FidesTypes.h>

#include <string>

#include "fides_export.h"

namespace fides
{

/// \brief Abstract interface for building output datasets from raw data.
///
/// OutputBuilder provides a backend-neutral interface for constructing
/// datasets from raw arrays read by the Fides data model objects.
/// Concrete implementations (ViskoresBuilder, VTKBuilder) translate
/// these calls into framework-specific data structures.
///
/// All methods that create objects return opaque size_t tokens.
/// These tokens are used to reference created objects in subsequent calls.
class FIDES_EXPORT OutputBuilder
{
public:
  virtual ~OutputBuilder() = default;

  // --- Array creation (returns opaque token) ---

  /// Create an array from a RawArray buffer. Returns token.
  virtual size_t CreateArray(const RawArray& raw) = 0;

  /// Create uniform (image) coordinates. Returns token.
  virtual size_t CreateUniformCoordinates(const int dims[3],
                                          const double origin[3],
                                          const double spacing[3]) = 0;

  /// Create rectilinear (cartesian product) coordinates from three
  /// axis-aligned arrays. Returns token.
  virtual size_t CreateRectilinearCoordinates(size_t xArrayToken,
                                              size_t yArrayToken,
                                              size_t zArrayToken) = 0;

  /// Create composite (SOA Vec3) coordinates from three component arrays.
  /// Returns token.
  virtual size_t CreateCompositeCoordinates(size_t xArrayToken,
                                            size_t yArrayToken,
                                            size_t zArrayToken) = 0;

  // --- CellSet creation ---

  /// Create a structured cell set from point dimensions. Returns token.
  virtual size_t CreateStructuredCellSet(const int dims[3]) = 0;

  /// Create a single-type unstructured cell set. Returns token.
  virtual size_t CreateSingleTypeCellSet(CellShape shape,
                                         int vertsPerCell,
                                         size_t connectivityArrayToken) = 0;

  /// Create an explicit (mixed-type) unstructured cell set. Returns token.
  virtual size_t CreateExplicitCellSet(size_t cellTypesArrayToken,
                                       size_t numVertsArrayToken,
                                       size_t connectivityArrayToken) = 0;

  // --- Dataset assembly ---

  /// Create a new empty dataset. Returns token.
  virtual size_t CreateDataSet() = 0;

  /// Set the coordinate system for a dataset.
  virtual void SetCoordinateSystem(size_t dataSetToken, size_t coordToken) = 0;

  /// Set the cell set for a dataset.
  virtual void SetCellSet(size_t dataSetToken, size_t cellSetToken) = 0;

  /// Add a field to a dataset.
  virtual void AddField(size_t dataSetToken,
                        const std::string& name,
                        FieldAssociation assoc,
                        size_t arrayToken) = 0;

  /// Add a dataset as a partition to the output.
  virtual void AddPartition(size_t dataSetToken) = 0;

  // --- Query ---

  /// Get the number of values in an array identified by token.
  virtual size_t GetArrayNumberOfValues(size_t arrayToken) const = 0;

  /// Get the number of components in an array identified by token.
  virtual int GetArrayNumberOfComponents(size_t arrayToken) const = 0;

  /// Reset the builder, clearing all stored objects.
  virtual void Reset() = 0;

  /// Called after all deferred reads have completed (i.e., after DoAllReads
  /// or EndStep). Allows the builder to finalize construction of objects
  /// that require populated array data (e.g., cell sets that need ArrayCopy).
  virtual void Finalize() {}
};

} // namespace fides

#endif // fides_OutputBuilder_H_
