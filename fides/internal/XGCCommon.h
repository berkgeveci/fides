//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_XGCCommon_H_
#define fides_datamodel_XGCCommon_H_

#include <fides/internal/DataModel.h>
#include <fides/internal/Value.h>

#include <cstdint>
#include <memory>

namespace fides
{
namespace datamodel
{

/// Provides info that helps to convert from an Fides XGCBlock,
/// into ADIOS blocks for reading. Also useful for setting up the
/// Viskores ArrayHandles.
struct XGCBlockInfo
{
  size_t BlockId;
  int64_t NumberOfPlanesOwned;
  int64_t PlaneStartId;
};

/// \brief Has common functionality for XGC that can be used
/// by ArrayXGC and its subclasses, as well as CellSetXGC.
/// This class is responsible for determining the number of Fides blocks
/// for the given XGC configuration, and maps the planes to blocks.
struct XGCCommon
{
  XGCCommon();
  ~XGCCommon();

  /// processes the JSON for the number_of_planes object
  static void ProcessNumberOfPlanes(const rapidjson::Value& nPlanes, DataSourcesType& sources);

  /// Reads number of planes from data and returns it immediately
  int64_t GetNumberOfPlanes(const std::unordered_map<std::string, std::string>& paths,
                            DataSourcesType& sources);

  /// Returns the number of equal toroidal spacings in a full turn. This can
  /// exceed the number of stored planes when XGC writes a simulation wedge.
  int64_t GetNumberOfCoordinatePlanes() const;

  /// Gets the number of Fides blocks. Will throw an error if the
  /// planes have not been mapped to blocks yet.
  size_t GetNumberOfBlocks();

  /// Gets the XGCBlock info for the blocks requested by the user.
  /// If userBlocks is not provided/empty, then it is assumed that all
  /// blocks are being requested. With more than one block, every block
  /// also owns the first plane of the next one, and the last block owns
  /// plane 0 again (the plane after the last one around the torus),
  /// whether or not the data is periodic: whether to use that plane is
  /// decided by the consumer (the Viskores importer), not by the reader.
  std::vector<XGCBlockInfo> GetXGCBlockInfo(const std::vector<size_t>& userBlocks);

  /// Sets the periodicity the data model declares (cell_set "periodic").
  void SetIsPeriodic(bool periodic);

  /// Sets the data source that may provide XGC's optional delta_phi scalar.
  void SetPlaneSpacingDataSource(const std::string& dataSourceName);

  /// Returns the periodicity the data model declares. Recorded in the IR
  /// as is; the Viskores importer combines it with the plane coverage and
  /// the FUSION_PERIODIC_CELLSET option.
  bool GetIsPeriodic() const;

  /// Sets the offset, in toroidal plane spacings, used by XGC coordinates and
  /// derived toroidal coordinate fields.
  void SetPlaneOffset(double planeOffset);

  /// Returns the offset, in toroidal plane spacings, for this XGC data model.
  double GetPlaneOffset() const;

private:
  class XGCConfig;
  class XGCCommonImpl;
  std::unique_ptr<XGCCommonImpl> Impl;
  std::shared_ptr<XGCConfig> Config;
  // ProcessNumberOfPlanes runs before the XGC arrays and cell set are constructed.
  // They capture this per-model configuration while parsing on the same thread.
  static thread_local std::shared_ptr<XGCConfig> CurrentConfig;
};

}
}
#endif
