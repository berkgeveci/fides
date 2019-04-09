//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//  Under the terms of Contract DE-NA0003525 with NTESS,
//  the U.S. Government retains certain rights in this software.
//
//============================================================================
#ifndef vtk_m_io_reader_ADIOSDataSetReader_h
#define vtk_m_io_reader_ADIOSDataSetReader_h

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

  void ReadDataSet(const std::unordered_map<std::string, std::string>& paths);

private:
  class ADIOSDataSetReaderImpl;
  std::unique_ptr<ADIOSDataSetReaderImpl> Impl;
};

} // end namespace reader
} // end namespace io
} // end namespace vtkm

#endif // vtk_m_io_reader_ADIOSDataSetReader_h

