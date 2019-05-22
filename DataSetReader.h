//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_io_reader_DataSetReader_h
#define adis_io_reader_DataSetReader_h

#include "MetaData.h"

#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/MultiBlock.h>

#include <memory>
#include <string>
#include <unordered_map>

#include "adis_export.h"

namespace adis
{
namespace io
{
namespace reader
{

class ADIS_EXPORT DataSetReader
{
public:
  DataSetReader(const std::string dataModelFilename);
  virtual ~DataSetReader();

  adis::metadata::MetaData ReadMetaData(
    const std::unordered_map<std::string,
      std::string>& paths);
  vtkm::cont::MultiBlock ReadDataSet(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);
  vtkm::cont::MultiBlock ReadDataSetNextStep(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);

private:
  class DataSetReaderImpl;
  std::unique_ptr<DataSetReaderImpl> Impl;

  vtkm::cont::MultiBlock ReadDataSetInternal(
    const std::unordered_map<std::string,
      std::string>& paths,
    const adis::metadata::MetaData& selections);
};

} // end namespace reader
} // end namespace io
} // end namespace adis

#endif // adis_io_reader_DataSetReader_h

