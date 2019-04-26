//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef _ADIOSDataSetReader_h
#define _ADIOSDataSetReader_h

#include <vtkm/cont/DataSet.h>

#include <memory>
#include <string>
#include <unordered_map>

#include "vtkm_xfm_export.h"

namespace vtkm
{
namespace io
{
namespace reader
{

class VTKM_XFM_EXPORT ADIOSDataSetReader
{
public:
  ADIOSDataSetReader(const std::string dataModelFilename);
  virtual ~ADIOSDataSetReader();

  vtkm::cont::DataSet ReadDataSet(
    const std::unordered_map<std::string, std::string>& paths);

private:
  class ADIOSDataSetReaderImpl;
  std::unique_ptr<ADIOSDataSetReaderImpl> Impl;
};

} // end namespace reader
} // end namespace io
} // end namespace vtkm

#endif // _ADIOSDataSetReader_h

