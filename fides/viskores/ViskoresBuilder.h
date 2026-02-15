//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_ViskoresBuilder_H_
#define fides_ViskoresBuilder_H_

#include <fides/OutputBuilder.h>

#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/cont/UnknownArrayHandle.h>

#include <unordered_map>
#include <vector>

#include "fides_export.h"

namespace fides
{

/// \brief OutputBuilder implementation that produces Viskores datasets.
///
/// ViskoresBuilder converts raw arrays and builder tokens into Viskores
/// data structures (ArrayHandles, CoordinateSystems, CellSets, DataSets).
/// All DataSet assembly is deferred to Finalize() because arrays are
/// not populated until after ADIOS DoAllReads.
class FIDES_EXPORT ViskoresBuilder : public OutputBuilder
{
public:
  /// Token value that indicates "no-op" or "handled externally".
  /// XGC/GTC/GX Read methods return 0 for entries they handle in PostRead.
  static constexpr size_t InvalidToken = 0;

  // --- OutputBuilder interface ---
  size_t CreateArray(const RawArray& raw) override;
  size_t CreateUniformCoordinates(const int dims[3],
                                  const double origin[3],
                                  const double spacing[3]) override;
  size_t CreateRectilinearCoordinates(size_t xArrayToken,
                                      size_t yArrayToken,
                                      size_t zArrayToken) override;
  size_t CreateCompositeCoordinates(size_t xArrayToken,
                                    size_t yArrayToken,
                                    size_t zArrayToken) override;

  size_t CreateStructuredCellSet(const int dims[3]) override;
  size_t CreateSingleTypeCellSet(CellShape shape,
                                 int vertsPerCell,
                                 size_t connectivityArrayToken) override;
  size_t CreateExplicitCellSet(size_t cellTypesArrayToken,
                               size_t numVertsArrayToken,
                               size_t connectivityArrayToken) override;

  size_t CreateDataSet() override;
  void SetCoordinateSystem(size_t dataSetToken, size_t coordToken) override;
  void SetCellSet(size_t dataSetToken, size_t cellSetToken) override;
  void AddField(size_t dataSetToken,
                const std::string& name,
                FieldAssociation assoc,
                size_t arrayToken) override;
  void AddPartition(size_t dataSetToken) override;

  size_t GetArrayNumberOfValues(size_t arrayToken) const override;
  int GetArrayNumberOfComponents(size_t arrayToken) const override;

  void Reset() override;
  void Finalize() override;

  // --- Viskores-specific accessors ---

  /// Returns mutable reference to the internal DataSets vector.
  /// Used by PostRead hooks (XGC/GTC/GX) to modify DataSets after Finalize.
  std::vector<viskores::cont::DataSet>& GetDataSets();

  /// Assembles and returns the final PartitionedDataSet from added partitions.
  viskores::cont::PartitionedDataSet GetResult();

private:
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
    int Dims[3] = { 0, 0, 0 };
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
    int Dims[3] = { 0, 0, 0 };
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

  // --- Built during Finalize ---
  std::vector<viskores::cont::DataSet> DataSetsVec;
  std::unordered_map<size_t, size_t> DataSetTokenMap; // token -> index in DataSetsVec

  size_t AllocToken() { return NextToken++; }

  template <typename T>
  viskores::cont::UnknownArrayHandle MakeViskoresArrayHandle(const RawArray& raw);

  viskores::cont::UnknownArrayHandle MakeHandle(const RawArray& raw);
};

} // namespace fides

#endif // fides_ViskoresBuilder_H_
