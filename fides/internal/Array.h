//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_Array_H_
#define fides_datamodel_Array_H_

#include <fides/internal/DataModel.h>
#include <fides/internal/ReadPlan.h>
#include <fides/internal/Value.h>

#include <cstdint>

namespace fides
{
namespace datamodel
{

/// \brief Superclass for all specialized array implementations.
struct ArrayBase : public DataModelBase
{
  /// Reads data and appends one IR node per block to \c blocks (a list
  /// node): a bound \c values buffer for plain arrays, or a complete
  /// \c coordinate_system subtree (docs/dev/ir.md) for coordinate arrays.
  /// Buffers are bound zero-copy through \c builder.
  ///
  /// Legacy single-pass entry point that issues \c DataSource reads
  /// inline. Subclasses on the two-pass \c CollectReadRequests / \c Emit
  /// flow read through the plan; the default \c Emit falls back to \c Read.
  virtual void Read(const std::unordered_map<std::string, std::string>& paths,
                    DataSourcesType& sources,
                    const fides::metadata::MetaData& selections,
                    OutputBuilder& builder,
                    conduit::Node& blocks) = 0;

  /// Two-pass plan phase: append the \c ReadRequest entries this array
  /// needs to satisfy a subsequent \c Emit call. Default: no-op
  /// (subclass still uses legacy \c Read via the default \c Emit).
  virtual void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                                   DataSourcesType& sources,
                                   const fides::metadata::MetaData& selections,
                                   std::vector<ReadRequest>& out);

  /// Two-pass emit phase: pull \c RawArrays out of \c results and append
  /// the per-block IR nodes to \c blocks. Default: ignores \c results and
  /// delegates to legacy \c Read.
  virtual void Emit(const std::unordered_map<std::string, std::string>& paths,
                    DataSourcesType& sources,
                    const fides::metadata::MetaData& selections,
                    const ReadResultMap& results,
                    OutputBuilder& builder,
                    conduit::Node& blocks);

  /// Returns the number of blocks in the underlying variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  /// Has to be implemented by subclasses.
  virtual size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                   DataSourcesType& sources,
                                   const std::string& groupName = "") = 0;

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  /// Has to be implemented by subclasses.
  virtual std::set<std::string> GetGroupNames(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources) = 0;

  /// Returns true and fills \c blocks with block IDs whose spatial bounds
  /// intersect \c bounds when the array type has enough metadata to compute
  /// those bounds without reading field arrays. Unsupported array types return
  /// false and leave \c blocks unchanged.
  virtual bool GetBlockSelectionForSpatialBounds(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources,
    const fides::metadata::MetaData& selections,
    const fides::metadata::SpatialBounds& bounds,
    std::vector<size_t>& blocks);

  /// Returns one min/max range per selected block for this array when
  /// available. When \c BLOCK_SELECTION is present, ranges are returned in
  /// the same order as that selection. Unsupported arrays return false.
  virtual bool GetBlockMinMax(const std::unordered_map<std::string, std::string>& paths,
                              DataSourcesType& sources,
                              const fides::metadata::MetaData& selections,
                              std::vector<std::pair<double, double>>& ranges);

  virtual ~ArrayBase(){};
};

/// \brief A placeholder for setting up Wildcard Fields.
///
/// When a wildcard field is specified in a data model,
/// Fides first creates \c ArrayPlacholder object for its
/// data. When reading metadata, Fides is able to read ADIOS
/// files (or streams) and expand the wildcard fields.
/// At this point the actual Arrays to be used for the fields
/// can be created. ArrayPlaceholders should no longer exist
/// after metadata is read and thus Read and GetNumberOfBlocks
/// will throw errors if they are used.
struct ArrayPlaceholder : public ArrayBase
{
  /// Overridden to process the JSON for an array belonging
  /// to a wildcard field
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Throws error because this Array class is a placeholder for
  /// arrays belonging to wildcard fields that will eventually
  /// be expanded
  void Read(const std::unordered_map<std::string, std::string>&,
            DataSourcesType&,
            const fides::metadata::MetaData&,
            OutputBuilder&,
            conduit::Node&) override;

  /// Throws error because this Array class is a placeholder for
  /// arrays belonging to wildcard fields that will eventually
  /// be expanded
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>&,
                           DataSourcesType&,
                           const std::string& = "") override;

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&) override;

private:
  std::string ArrayType;
};

/// The names an array of the given \c array_type can write in the node of
/// one of its blocks (\c Read, \c Emit), with those a consumer may add
/// next to a buffer (\c _type_hint): what a custom type, which holds its
/// arrays next to each other, must keep free for the array. Empty for an
/// \c array_type that is not an array's. Keep it in step with the
/// functions that write the blocks.
std::vector<std::string> BlockChildNames(const std::string& arrayType);

/// \brief Data model object for array handles.
///
/// \c fides::datamodel::Array is responsible of creating
/// arrays by loading data defined by the Fides
/// data model. This class delegates its responsibilities to
/// one of the specialized \c ArrayBase subclasses it creates
/// during JSON parsing.
struct Array : public DataModelBase
{
  /// Overridden to handle Array specific items.
  /// This will create an internal ArrayBase subclass
  /// depending on the array_type value.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Sets up an ArrayPlaceholder for a wildcard field.
  /// Should be used by wildcard fields instead of
  /// ProcessJSON.
  void CreatePlaceholder(const rapidjson::Value& json, DataSourcesType& sources);

  /// Reads and appends the per-block IR nodes. Handled by the
  /// internal ArrayBase subclass.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Two-pass plan phase: forwards to the internal \c ArrayBase subclass.
  void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<ReadRequest>& out);

  /// Two-pass emit phase: forwards to the internal \c ArrayBase subclass.
  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Returns the number of blocks in the underlying variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  /// Handled by the internal ArrayBase subclass.
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "");

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&);

  /// Forwards to the internal ArrayBase subclass.
  bool HasVariable(const std::unordered_map<std::string, std::string>& paths,
                   DataSourcesType& sources,
                   const fides::metadata::MetaData& selections) override;

  bool GetBlockSelectionForSpatialBounds(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& selections,
                                         const fides::metadata::SpatialBounds& bounds,
                                         std::vector<size_t>& blocks);

  bool GetBlockMinMax(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      std::vector<std::pair<double, double>>& ranges);

  void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning) override;

  /// Whether \c ProcessJSON accepts \c "array_type": "custom". Only the
  /// array of a coordinate system is custom: a cell set has its own custom
  /// type and a field its custom block, and custom arrays do not nest.
  bool AllowCustom = false;

private:
  /// The specialized array, or a clear error for the placeholder of a
  /// wildcard field that was never expanded.
  ArrayBase& Impl() const;

  std::unique_ptr<ArrayBase> ArrayImpl = nullptr;
  // only used when this array belongs to a wildcard field
  std::unique_ptr<ArrayPlaceholder> Placeholder = nullptr;
};

/// \brief Class to read array objects.
///
/// \c ArrayBasic reads arrays with basic storage: one IR block per ADIOS
/// block. In a data model with a \c partitioning (Partitioning.h), it reads
/// per partition instead, as its \c distribution says:
///
/// - \c "partitioned": the array has one ADIOS block per unit. A partition
///   reads the blocks of its units, plus \c extra_units more, as one
///   buffer, and records them as \c values_units {start, count}.
/// - \c "shared": the whole array is read once and bound in every
///   partition.
/// - \c "auto" (the default): partitioned when the array has as many
///   blocks as there are units, shared otherwise.
struct ArrayBasic : public ArrayBase
{
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads data via DataSource and appends one \c values node per block.
  /// The heavy-lifting is handled by the \c DataModelBase \c ReadSelf() method.
  /// The paths are passed to the \c DataSources to create file paths.
  /// \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<ReadRequest>& out) override;

  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  /// Returns the number of blocks in the underlying variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "") override;

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&) override;

  bool GetBlockSelectionForSpatialBounds(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& selections,
                                         const fides::metadata::SpatialBounds& bounds,
                                         std::vector<size_t>& blocks) override;

  bool GetBlockMinMax(const std::unordered_map<std::string, std::string>& paths,
                      DataSourcesType& sources,
                      const fides::metadata::MetaData& selections,
                      std::vector<std::pair<double, double>>& ranges) override;

  /// With a partitioning, a shared array is cached whole and a partitioned
  /// one per list of units: every selected partition's units must be.
  bool HasCachedRead(const std::unordered_map<std::string, std::string>& paths,
                     DataSourcesType& sources,
                     const fides::metadata::MetaData& selections) override;

private:
  /// Build the \c ReadRequest this ArrayBasic would issue for a given
  /// selections snapshot. Shared by \c CollectReadRequests and
  /// \c Emit so a request emitted in plan phase is bit-identical
  /// to the one looked up in emit phase.
  ReadRequest MakeReadRequest(const fides::metadata::MetaData& selections) const;

  /// The partitioned or shared read of a data model with a partitioning.
  void ReadDistributed(const std::unordered_map<std::string, std::string>& paths,
                       DataSourcesType& sources,
                       const fides::metadata::MetaData& selections,
                       OutputBuilder& builder,
                       conduit::Node& blocks);

  /// Reads the blocks of \c unitSelections (one partition's units) as one
  /// array. A static array is read from the first step that holds it, as
  /// \c ReadSelf does, and kept per list of units.
  std::vector<fides::RawArray> ReadUnits(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& unitSelections);

  /// Errors when \c distribution or \c extra_units is given in a data
  /// model without a partitioning.
  void CheckNoDistribution() const;

  enum class DistributionType
  {
    Unspecified,
    Auto,
    Shared,
    Partitioned
  };

  fides::io::IsVector IsVector = fides::io::IsVector::Auto;

  /// How a partition's units are read: as \c is_vector says ("auto" by
  /// default), as a shared array is.
  fides::io::IsVector UnitsIsVector() const { return this->IsVector; }

  std::vector<std::optional<fides::metadata::SpatialBounds>> SpatialBoundsCache;
  std::optional<ReadCacheKey> SpatialBoundsCacheKey;

  DistributionType Distribution = DistributionType::Unspecified;
  int64_t ExtraUnits = 0;

  /// For a static array: the partitions' reads, per list of units.
  std::vector<std::pair<ReadCacheKey, std::vector<fides::RawArray>>> UnitsCache;
  /// For a static array with the auto distribution: whether it was found
  /// partitioned, per group. Decided once, as the steps after the first
  /// that holds it may not have it.
  std::map<std::string, bool> StaticIsPartitioned;
  /// For a static array with the partitioned distribution: the blocks of
  /// the step it was first read from, per group, which every later read is
  /// checked against.
  std::map<std::string, size_t> StaticNumberOfBlocks;
};

/// \brief Class to create uniform point coordinates.
///
/// \c ArrayUniformPointCoordinates creates uniform point coordinates.
/// It depends on a number of Value objects to obtain dimensions
/// (per block), origin and spacing. The origin of each block is computed based
/// on spacing and additional values provided by the Dimensions
/// Value object (start indices for each block).
struct ArrayUniformPointCoordinates : public ArrayBase
{
  /// Overridden to handle ArrayUniformPointCoordinates specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads dimensions, origin, spacing values and appends one \c uniform
  /// coordinate_system node per block.
  /// This class depends on a number of Value objects to obtain dimensions (per block),
  /// origin and spacing. The origin of each block is computed based on spacing and
  /// additional values provided by the Dimensions Value object (start indices for
  /// each block).
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  /// Returns the number of blocks in the underlying variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "") override;

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&) override;

  bool GetBlockSelectionForSpatialBounds(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& selections,
                                         const fides::metadata::SpatialBounds& bounds,
                                         std::vector<size_t>& blocks) override;

private:
  std::unique_ptr<Value> Dimensions = nullptr;
  std::unique_ptr<Value> Origin = nullptr;
  std::unique_ptr<Value> Spacing = nullptr;
  // Start == nullptr for files written before the writer recorded it
  std::unique_ptr<Value> Start = nullptr;
  std::vector<fides::RawArray> DimensionArrays;
  std::vector<fides::RawArray> OriginArrays;
  std::vector<fides::RawArray> SpacingArrays;
  bool DefinedFromVariableShape = true;
};

struct ArrayCartesianProduct : public ArrayBase
{
  /// Overridden to handle ArrayCartesianProduct specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads X/Y/Z arrays and appends one \c rectilinear coordinate_system
  /// node per block. This class depends on three separate (basic) array objects
  /// that form the cartesian product.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<ReadRequest>& out) override;

  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  /// Returns the number of blocks in the underlying variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  /// Uses the number of blocks in the first (x) array.
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "") override;

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>&,
                                      DataSourcesType&) override;

  bool GetBlockSelectionForSpatialBounds(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& selections,
                                         const fides::metadata::SpatialBounds& selectBounds,
                                         std::vector<size_t>& blocks) override;

protected:
  std::unique_ptr<Array> XArray = nullptr;
  std::unique_ptr<Array> YArray = nullptr;
  std::unique_ptr<Array> ZArray = nullptr;
};

struct ArrayComposite : public ArrayCartesianProduct
{
  /// Reads X/Y/Z arrays and appends one \c composite (SOA Vec3)
  /// coordinate_system node per block. This class depends on three
  /// separate (basic) array  objects that form the cartesian product.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  /// Inherits CollectReadRequests from ArrayCartesianProduct (same X/Y/Z
  /// child reads). Only Emit differs — composite vs rectilinear
  /// coords builder method.
  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks) override;
};

}
}

#endif
