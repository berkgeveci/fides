//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_CoordinateSystem_H_
#define fides_datamodel_CoordinateSystem_H_

#include <fides/MetaData.h>
#include <fides/internal/Array.h>
#include <fides/internal/DataModel.h>

namespace fides
{
namespace datamodel
{

/// \brief Data model object for coordinate systems.
///
/// \c fides::datamodel::CoordinateSystem is responsible for creating
/// coordinate systems by loading data defined by the Fides
/// data model.
struct CoordinateSystem : public DataModelBase
{
  /// Overridden to handle the undelying Array. The Array
  /// object determines the actual type of the coordinate system.
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  /// Reads and appends one \c coordinate_system IR node per block.
  /// The heavy-lifting is handled by the underlying Array object.
  /// The paths are passed to the \c DataSources to create
  /// file paths. \c selections restrict the data that is loaded.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Two-pass plan phase: forwards to the underlying Array.
  void CollectReadRequests(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           std::vector<ReadRequest>& out);

  /// Two-pass emit phase: forwards to the underlying Array.
  void Emit(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            const ReadResultMap& results,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// Returns the number of blocks in the underlying Array variable inside the given group.
  /// Used by the reader to provide meta-data on blocks.
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "");

  /// Returns the groups that have the underlying Array variable.
  /// Used by the reader to provide group names
  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>& paths,
                                      DataSourcesType& sources);

  /// Derives a block selection from spatial bounds when the underlying
  /// coordinate array can compute per-block extents from metadata.
  bool GetBlockSelectionForSpatialBounds(const std::unordered_map<std::string, std::string>& paths,
                                         DataSourcesType& sources,
                                         const fides::metadata::MetaData& selections,
                                         const fides::metadata::SpatialBounds& bounds,
                                         std::vector<size_t>& blocks);

  void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning) override;

private:
  /// Turn the underlying Array's per-block nodes into coordinate_system
  /// nodes (wrapping a plain array as type "array").
  void WrapArrays(const conduit::Node& arrays, conduit::Node& blocks);

  std::shared_ptr<fides::datamodel::Array> Array;
  size_t NumberOfBlocks = 0;
};

}
}

#endif
