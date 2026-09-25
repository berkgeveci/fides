//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_CellSet_H_
#define fides_datamodel_CellSet_H_

#include <fides/internal/Array.h>
#include <fides/internal/DataModel.h>
#include <fides/internal/Value.h>

#include <fides/internal/XGCCommon.h>

#include <cstdint>

namespace fides
{
namespace datamodel
{

/// \brief Superclass for all specific cellset implementations.
///
/// \c CellSetBase and its subclasses are internal to the \c CellSet
/// class. They handle specific cellset cases. \c CellSetBase is
/// an abstract class that establishes the API.
struct CellSetBase : public DataModelBase
{
  /// Reads data and appends one \c cell_set IR node (docs/dev/ir.md) per
  /// block to \c blocks (a list node), binding buffers through \c builder.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  ///
  /// Legacy single-pass entry point that issues \c DataSource reads
  /// inline. Subclasses on the two-pass \c CollectReadRequests / \c Emit
  /// flow read through the plan; the default \c Emit falls back to \c Read.
  virtual void Read(const std::unordered_map<std::string, std::string>& paths,
                    DataSourcesType& sources,
                    const fides::metadata::MetaData& selections,
                    OutputBuilder& builder,
                    conduit::Node& blocks) = 0;

  /// Two-pass plan phase: append the \c ReadRequest entries this cell
  /// set needs to satisfy a subsequent \c Emit call. Default:
  /// no-op (subclass still uses legacy \c Read via the default
  /// \c Emit).
  virtual void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                                   DataSourcesType& sources,
                                   const fides::metadata::MetaData& selections,
                                   std::vector<ReadRequest>& out);

  /// Two-pass emit phase: pull \c RawArrays out of \c results and append
  /// the per-block \c cell_set nodes to \c blocks. Default: ignores
  /// \c results and delegates to legacy \c Read.
  virtual void Emit(const std::unordered_map<std::string, std::string>& paths,
                    DataSourcesType& sources,
                    const fides::metadata::MetaData& selections,
                    const ReadResultMap& results,
                    OutputBuilder& builder,
                    conduit::Node& blocks);

  /// Give \c partition a cell set without cells when this kind can make
  /// one and the partition has none: a cell set with no blocks to read (a
  /// polydata schema that lists no kinds of cells) has no blocks to count.
  /// Default: nothing.
  virtual void CreateCellSetWithoutCells(conduit::Node& /*partition*/) {}

  virtual ~CellSetBase(){};
};

/// \brief Data model object for cell sets.
///
/// \c fides::datamodel::CellSet is responsible for creating
/// cell sets for each block. Note that this class
/// acts as a variant in that it will create a class of the
/// appropriate type to handle the specific cell set type
/// in use and delegate functionality to that class.
struct CellSet : public DataModelBase
{
  /// Overridden to handle CellSet specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Two-pass plan phase: forwards to the underlying CellSetBase.
  void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<ReadRequest>& out);

  /// Two-pass emit phase: forwards to the underlying CellSetBase.
  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Forwards to the underlying CellSetBase.
  void CreateCellSetWithoutCells(conduit::Node& partition);

private:
  std::unique_ptr<CellSetBase> CellSetImpl = nullptr;
};

/// \brief Class to read unstructured grids of single cell type.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetSingleType objects.
struct CellSetSingleType : public CellSetBase
{
  /// Overridden to handle CellSetSingleType specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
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

protected:
  std::pair<unsigned char, int> CellInformation;
  std::vector<fides::RawArray> ConnectivityArrays;
  std::optional<DataModelBase::ReadCacheKey> CacheKey;
};

/// \brief Class to read unstructured grids of mixed cell types.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetExplicit objects.
struct CellSetExplicit : public CellSetBase
{
  /// Overridden to handle CellSetExplicit specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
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

protected:
  std::unique_ptr<Array> CellTypes = nullptr;
  std::unique_ptr<Array> NumberOfVertices = nullptr;
  std::unique_ptr<Array> Connectivity = nullptr;
  std::vector<fides::RawArray> CellTypesArrays;
  std::vector<fides::RawArray> NumberOfVerticesArrays;
  std::vector<fides::RawArray> ConnectivityArrays;
  std::optional<DataModelBase::ReadCacheKey> CacheKey;
};

/// \brief Class to read polydata cell sets.
///
/// Polydata partitions are represented as four optional (offsets,
/// connectivity) pairs, one per vtkPolyData cell-array role (verts,
/// lines, polys, strips). Any pair may be absent if the partition has
/// no cells of that kind. Cell-type semantics are implicit per role +
/// vertex count, so no per-cell type byte is stored.
struct CellSetPolyData : public CellSetBase
{
  /// Overridden to handle CellSetPolyData specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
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

  /// A vtkPolyData partition whose schema lists no cell roles (no
  /// partition had cells in the first step written) has no blocks to
  /// count, so its partitions get their cell sets here: a polydata cell
  /// set without roles.
  void CreateCellSetWithoutCells(conduit::Node& partition) override;

  /// One vtkPolyData cell-array role. \c Offsets / \c Connectivity are
  /// non-null when the role appears in the JSON schema; the raw vectors
  /// are populated by Emit after the read plan executes. Public so
  /// helpers in CellSet.cxx can populate it during ProcessJSON.
  struct Role
  {
    std::unique_ptr<Array> Offsets;
    std::unique_ptr<Array> Connectivity;
    std::vector<fides::RawArray> OffsetsArrays;
    std::vector<fides::RawArray> ConnArrays;
    bool Present() const { return Offsets != nullptr && Connectivity != nullptr; }
  };

protected:
  Role Verts;
  Role Lines;
  Role Polys;
  Role Strips;
};

/// \brief Class to read structured grids.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetStructured objects.
struct CellSetStructured : public CellSetBase
{
  /// Overridden to handle CellSetSingleType specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

protected:
private:
  std::unique_ptr<Value> Dimensions = nullptr;
  // Global index of each block's first point (the extent start). Optional:
  // nullptr for schemas that do not record it, in which case a start is
  // only known when the dimensions come from variable_dimensions.
  std::unique_ptr<Value> Start = nullptr;
};

/// \brief Class to read XGC 2.5D cell set.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetXGC objects.
struct CellSetXGC : public CellSetBase
{
  CellSetXGC()
    : CommonImpl(new XGCCommon())
  {
  }

  /// Overridden to handle CellSetXGC specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

private:
  std::unique_ptr<Array> CellConnectivity = nullptr;
  /// Per-plane triangle connectivity (static across steps).
  fides::RawArray CellConnectivityArray;
  int64_t NumberOfPlanes = -1;
  bool ConnectivityRead = false;
  std::unique_ptr<XGCCommon> CommonImpl;
};

/// \brief Class to read GTC cell set.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetGTC objects.
struct CellSetGTC : public CellSetBase
{
  /// Overridden to handle CellSetGTC specific items.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

private:
  /// igrid / index_shift are static across steps: read once, re-bound
  /// into every step's IR.
  bool IsCached = false;
  fides::RawArray IGridArray;
  fides::RawArray IndexShiftArray;
  std::unique_ptr<Array> IGrid = nullptr;
  std::unique_ptr<Array> IndexShift = nullptr;
  bool PeriodicCellSet = true;
};

/// \brief Class to read GX cell set.
///
/// This class implements the \c CellSetBase API for reading
/// \c CellSetBoutpp objects.
struct CellSetGX : public CellSetBase
{
  CellSetGX()
    : CellSetBase()
  {
  }

  /// Overridden to handle CellSetGX specific items.
  void ProcessJSON(const rapidjson::Value&, DataSourcesType&) override {}

  /// Reads and appends one \c cell_set IR node per block.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;
};
}
}
#endif
