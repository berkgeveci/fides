//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_io_DataSetReader_h
#define adis_io_DataSetReader_h

#include <adis/ADISTypes.h>
#include <adis/MetaData.h>

#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/PartitionedDataSet.h>

#include <memory>
#include <string>
#include <unordered_map>

#include "adis_export.h"

namespace adis
{
namespace io
{

/// \brief General purpose reader for data described by an ADIS data model.
///
/// \c adis::io::DataSetReader reads data described by an ADIS data model
/// and creates VTK-m datasets. See the ADIS schema definition for the
/// supported data model. \c DataSetReader also supports reading meta-data.
///
class ADIS_EXPORT DataSetReader
{
public:
  /// Constructor. The \c dataModelFilename argument is the path
  /// to a json file describing the data model to be used by the reader.
  /// The optional \c params argument is a map of ADIOS engine parameters to be
  /// used for each data source.
  DataSetReader(const std::string dataModelFilename,
    const Params& params = Params());

  ~DataSetReader();

  /// Sets the parameters for a given data source. The \c source argument
  /// should match a data_sources name given in the JSON file.
  /// The \c params argument is a map of parameters and their values.
  /// Currently, only the inline engine requires this to be called, which
  //must happen before attempting to read.
  void SetDataSourceParameters(const std::string source,
    const DataSourceParams& params);

  /// Set the IO for a given \c source. This call is only required when
  /// using the inline engine and must be called before attempting to read.
  void SetDataSourceIO(const std::string source, void* io);

  /// Read and return meta-data. This includes information such as the
  /// number of blocks, available fields etc.
  adis::metadata::MetaData ReadMetaData(
    const std::unordered_map<std::string,
      std::string>& paths);

  /// Read and return heavy-data. The c paths argument is a map that provides
  /// the paths (filenames usually) corresponding to each data source.
  /// The \c selections argument provides support for reading a subset of
  /// the data by providing choices for things such as time and blocks.
  vtkm::cont::PartitionedDataSet ReadDataSet(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);

  /// When reading in streaming mode, this method has to be called before
  /// reading any meta-data or heavy data. It will also move the reader
  /// to the next step.
  void PrepareNextStep(
    const std::unordered_map<std::string, std::string>& paths);

  /// Same as \c ReadDataSet except that it works in streaming mode and
  /// needs to be preceeded by PrepareStep.
  vtkm::cont::PartitionedDataSet ReadStep(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);

private:
  class DataSetReaderImpl;
  std::unique_ptr<DataSetReaderImpl> Impl;

  vtkm::cont::PartitionedDataSet ReadDataSetInternal(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);
};

} // end namespace io
} // end namespace adis

#endif // adis_io_DataSetReader_h
