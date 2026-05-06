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

#include <fides/fides_export.h>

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
  /// Token value that indicates "no-op" or "handled externally".
  static constexpr size_t InvalidToken = 0;

  virtual ~OutputBuilder() = default;

  // --- Array creation (returns opaque token) ---

  /// Create an array from a RawArray buffer. Returns token.
  virtual size_t CreateArray(const RawArray& raw);

  /// Create uniform (image) coordinates. Returns token.
  virtual size_t CreateUniformCoordinates(const int64_t dims[3],
                                          const double origin[3],
                                          const double spacing[3]);

  /// Create rectilinear (cartesian product) coordinates from three
  /// axis-aligned arrays. Returns token.
  virtual size_t CreateRectilinearCoordinates(size_t xArrayToken,
                                              size_t yArrayToken,
                                              size_t zArrayToken);

  /// Create composite (SOA Vec3) coordinates from three component arrays.
  /// Returns token.
  virtual size_t CreateCompositeCoordinates(size_t xArrayToken,
                                            size_t yArrayToken,
                                            size_t zArrayToken);

  // --- CellSet creation ---

  /// Create a structured cell set from point dimensions. Returns token.
  virtual size_t CreateStructuredCellSet(const int64_t dims[3]);

  /// Create a single-type unstructured cell set. Returns token.
  virtual size_t CreateSingleTypeCellSet(CellShape shape,
                                         int vertsPerCell,
                                         size_t connectivityArrayToken);

  /// Create an explicit (mixed-type) unstructured cell set. Returns token.
  virtual size_t CreateExplicitCellSet(size_t cellTypesArrayToken,
                                       size_t numVertsArrayToken,
                                       size_t connectivityArrayToken);

  // --- Dataset assembly ---

  /// Create a new empty dataset. Returns token.
  virtual size_t CreateDataSet();

  /// Set the coordinate system for a dataset.
  virtual void SetCoordinateSystem(size_t dataSetToken, size_t coordToken);

  /// Set the cell set for a dataset.
  virtual void SetCellSet(size_t dataSetToken, size_t cellSetToken);

  /// Add a field to a dataset.
  virtual void AddField(size_t dataSetToken,
                        const std::string& name,
                        FieldAssociation assoc,
                        size_t arrayToken);

  /// Add a dataset as a partition to the output.
  virtual void AddPartition(size_t dataSetToken);

  // --- Query ---

  /// Get the number of values in an array identified by token.
  virtual size_t GetArrayNumberOfValues(size_t arrayToken) const;

  /// Get the number of components in an array identified by token.
  virtual int GetArrayNumberOfComponents(size_t arrayToken) const;

  /// Reset the builder, clearing all stored objects.
  virtual void Reset();

  /// Called after all deferred reads have completed (i.e., after DoAllReads
  /// or EndStep). Allows the builder to finalize construction of objects
  /// that require populated array data (e.g., cell sets that need ArrayCopy).
  virtual void Finalize() = 0;

protected:
  size_t NextToken = 1; // 0 is reserved as InvalidToken

  // --- Raw data storage (populated before Finalize) ---

  /// Stores the RawArray for each array token.
  std::unordered_map<size_t, fides::RawArray> StoredArrays;

  struct CoordEntry
  {
    enum class Type
    {
      Uniform,
      Rectilinear,
      Composite,
      Array
    };
    Type EntryType = Type::Array;
    // Uniform:
    int64_t Dims[3] = { 0, 0, 0 };
    double Origin[3] = { 0, 0, 0 };
    double Spacing[3] = { 1, 1, 1 };
    // Rectilinear and Composite:
    size_t XToken = 0;
    size_t YToken = 0;
    size_t ZToken = 0;
    // Array (plain array token for explicit coords):
    size_t ArrayToken = 0;
  };
  std::unordered_map<size_t, CoordEntry> StoredCoords;

  struct CellSetEntry
  {
    enum class Type
    {
      Structured,
      SingleType,
      Explicit
    };
    Type EntryType;
    // Structured:
    int64_t Dims[3] = { 0, 0, 0 };
    // SingleType:
    CellShape Shape = CellShape::Triangle;
    int VertsPerCell = 0;
    size_t ConnToken = 0;
    // Explicit:
    size_t TypesToken = 0;
    size_t NVertsToken = 0;
    size_t ConnTokenExplicit = 0;
  };
  std::unordered_map<size_t, CellSetEntry> StoredCellSets;

  // --- Deferred operations (recorded before Finalize, applied during) ---

  struct DeferredCoordSystem
  {
    size_t DataSetToken;
    size_t CoordToken;
  };
  std::vector<DeferredCoordSystem> DeferredCoordSystems;

  struct DeferredCellSet
  {
    size_t DataSetToken;
    size_t CellSetToken;
  };
  std::vector<DeferredCellSet> DeferredCellSets;

  struct DeferredField
  {
    size_t DataSetToken;
    std::string Name;
    FieldAssociation Assoc;
    size_t ArrayToken;
  };
  std::vector<DeferredField> DeferredFields;

  std::vector<size_t> DataSetTokens; // ordered list of dataset tokens
  std::vector<size_t> PartitionTokens;

  std::unordered_map<size_t, size_t> DataSetTokenMap; // token -> index in DataSetsVec

  size_t AllocToken() { return NextToken++; }
};

} // namespace fides

#endif // fides_OutputBuilder_H_
