//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_datamodel_DataSource_H_
#define adis_datamodel_DataSource_H_

#include "MetaData.h"

#include <adios2.h>
#include <mpi.h>
#include <vector>

#include <vtkm/cont/DynamicArrayHandle.h>

namespace adis
{
namespace io
{

enum class FileNameMode
{
  Input,
  Relative
};

struct DataSource
{
  FileNameMode Mode;
  std::string FileName = "";

  DataSource() = default;
  DataSource& operator=(const DataSource& other)
  {
    if(this != &other)
    {
      this->Mode = other.Mode;
      this->FileName = other.FileName;
    }
    return *this;
  }

  DataSource(const DataSource &other)
  {
    if(this != &other)
    {
      this->Mode = other.Mode;
      this->FileName = other.FileName;
    }
  }

  void OpenSource(const std::string& fname);
  size_t GetNumberOfBlocks(const std::string& varName);
  std::vector<vtkm::cont::DynamicArrayHandle> ReadVariable(
    const std::string& varName, const adis::metadata::MetaData& selections);
  void DoAllReads();
  void BeginStep();
  void EndStep();

private:

  std::unique_ptr<adios2::ADIOS> Adios = nullptr;
  adios2::IO AdiosIO;
  adios2::Engine BpReader;
  enum class VarType
  {
    PointData,
    CellData
  };
  std::map<std::string, adios2::Params> AvailVars;
  std::map<std::string, adios2::Params> AvailAtts;
};

}
}

#endif
