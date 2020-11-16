//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_io_DataSetWriter_h
#define fides_io_DataSetWriter_h

#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/FieldDataManager.h>

#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/PartitionedDataSet.h>

#include <memory>
#include <string>
#include <unordered_map>

#include "fides_export.h"

namespace fides
{
namespace io
{

/// \brief General purpose writer for data described by an Fides data model.
///
/// \c fides::io::DataSetWriter writes a vtkm dataset to a file.
///

class FIDES_EXPORT DataSetWriter
{
public:
  DataSetWriter(const std::string& outputFile);
  ~DataSetWriter() = default;

  void Write(const vtkm::cont::PartitionedDataSet& dataSets, const std::string& outputMode);

private:

  class GenericWriter;
  class UniformDataSetWriter;
  class RectilinearDataSetWriter;
  class UnstructuredSingleTypeDataSetWriter;
  class UnstructuredExplicitDataSetWriter;
  std::string OutputFile;
};

} // end namespace io
} // end namespace fides

#endif // fides_io_DataSetWriter_h
