//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "ADIOSDataSetReader.h"

#include <ios>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <rapidjson/document.h>
#include <rapidjson/filereadstream.h>

#include <adios2.h>
#include <mpi.h>

#include <vtkm/cont/CellSetSingleType.h>
#include <vtkm/cont/CoordinateSystem.h>
#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/DynamicArrayHandle.h>
#include <vtkm/cont/DynamicCellSet.h>
#include <vtkm/cont/ArrayHandle.h>
#include <vtkm/cont/Storage.h>

#include "DataSource.h"
#include "CellSet.h"
#include "CoordinateSystem.h"

#include <vtkm/io/writer/VTKDataSetWriter.h>

#include <iostream>

namespace vtkm
{
namespace io
{
namespace reader
{

using DataSourceType = adios2::datamodel::DataSource;
using DataSourcesType =
  std::unordered_map<std::string, std::shared_ptr<DataSourceType> >;

class ADIOSDataSetReader::ADIOSDataSetReaderImpl
{
public:
  ADIOSDataSetReaderImpl(const std::string dataModelFileName)
  {
    this->ReadJSONFile(dataModelFileName);
  }

  virtual ~ADIOSDataSetReaderImpl()
  {
    this->Cleanup();
  }

  void Cleanup()
  {
    this->DataSources.clear();
    this->CoordinateSystem.reset();
    this->CellSet.reset();
  }

  template<typename ValueType>
  void ProcessDataSources(const ValueType& dataSources)
  {
    for(auto& dataSource: dataSources)
    {
      if (!dataSource.IsObject())
      {
        throw std::runtime_error("data_sources must contain data_source objects.");
      }
      if (!dataSource.GetObject().HasMember("name"))
      {
        throw std::runtime_error("data_source objects must have name.");
      }
      std::string name = dataSource.GetObject()["name"].GetString();
      if(name.empty())
      {
        throw std::runtime_error("data_source name must be a non-empty string.");
      }
      if (!dataSource.GetObject().HasMember("filename_mode"))
      {
        throw std::runtime_error("data_source objects must have filename_mode.");
      }
      std::string filename_mode = dataSource.GetObject()["filename_mode"].GetString();
      if(filename_mode.empty())
      {
        throw std::runtime_error("data_source filename_mode must be a non-empty string.");
      }
      auto source = std::make_shared<DataSourceType>();
      if(filename_mode == "input")
      {
        source->Mode = adios2::datamodel::FileNameMode::Input;
      }
      else if(filename_mode == "relative")
      {
        source->Mode = adios2::datamodel::FileNameMode::Relative;
      }
      else
      {
        throw std::runtime_error("data_source filename_mode must be input or relative.");
      }
      this->DataSources[name] = source;
    }
  }

  template<typename ValueType>
  std::string FindDataSource(const ValueType& dataModel) const
  {
    if (!dataModel.HasMember("data_source"))
    {
      throw std::runtime_error("coordinate_system must provide a data_source.");
    }
    std::string dsname = dataModel["data_source"].GetString();
    auto iter = this->DataSources.find(dsname);
    if(iter == this->DataSources.end())
    {
      throw std::runtime_error("data_source." + dsname + " was not found.");
    }
    std::cout << "Processing data model with data_source " << dsname << " filename_mode is " << (int)iter->second->Mode << std::endl;
    return dsname;
  }

  template<typename ValueType>
  void ProcessCoordinateSystem(const ValueType& coordSys)
  {
    std::string ds = this->FindDataSource(coordSys);
    this->CoordinateSystem =
      std::make_shared<adios2::datamodel::CoordinateSystem>();
    this->CoordinateSystem->DataSourceName = ds;
    this->CoordinateSystem->ObjectName = "coordinate_system";

    this->CoordinateSystem->ProcessJSON(coordSys);
  }

  template<typename ValueType>
  void ProcessCellSet(const ValueType& cellSet)
  {
    std::string ds = this->FindDataSource(cellSet);
    this->CellSet =
      std::make_shared<adios2::datamodel::CellSet>();
    this->CellSet->DataSourceName = ds;
    this->CellSet->ObjectName = "cell_set";

    this->CellSet->ProcessJSON(cellSet);
  }

  template<typename ValueType>
  rapidjson::Value& FindAndReturnObject(const ValueType& root,
    const std::string name)
  {
    if (!root.HasMember(name.c_str()))
    {
      throw std::runtime_error("Missing " + name + " member.");
    }
    auto& val = root[name.c_str()];
    if (!val.IsObject())
    {
      throw std::runtime_error(name + " is expected to be an object.");
    }
    return val;
  }

  void ReadJSONFile(const std::string dataModelFileName)
  {
    this->Cleanup();

    // Parse the JSON metadata file
    FILE *fp = std::fopen(dataModelFileName.c_str(), "rb");
    if(!fp)
    {
      throw std::ios_base::failure("Unable to open metadata file");
    }

    std::vector<char> buffer(65536);

    rapidjson::FileReadStream is(fp, buffer.data(), buffer.size());

    rapidjson::Document document;
    document.ParseStream(is);
    std::fclose(fp);

    assert(document.IsObject());

    auto m = document.GetObject().begin();
    if(m == document.GetObject().end())
    {
      return;
    }
    if(!m->value.IsObject())
    {
      return;
    }
    const auto obj = m->value.GetObject();
    if (!obj.HasMember("data_sources"))
    {
      throw std::runtime_error("Missing data_sources member.");
    }
    this->ProcessDataSources(obj["data_sources"].GetArray());

    if (!obj.HasMember("coordinate_system"))
    {
      throw std::runtime_error("Missing coordinate_system member.");
    }
    auto& cs = this->FindAndReturnObject(obj, "coordinate_system");
    this->ProcessCoordinateSystem(cs);

    if (!obj.HasMember("cell_set"))
    {
      throw std::runtime_error("Missing cell_set member.");
    }
    auto& cells = this->FindAndReturnObject(obj, "cell_set");
    this->ProcessCellSet(cells);

  }

  vtkm::cont::CoordinateSystem ReadCoordinateSystem(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if(!this->CoordinateSystem)
    {
      throw std::runtime_error("Cannot read missing coordinate system.");
    }
    return this->CoordinateSystem->Read(paths, this->DataSources);
  }

  vtkm::cont::DynamicCellSet ReadCellSet(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if(!this->CellSet)
    {
      throw std::runtime_error("Cannot read missing cell set.");
    }
    return this->CellSet->Read(paths, this->DataSources);
  }

private:
  DataSourcesType DataSources;
  std::shared_ptr<adios2::datamodel::CoordinateSystem>
    CoordinateSystem = nullptr;
  std::shared_ptr<adios2::datamodel::CellSet> CellSet = nullptr;
};

ADIOSDataSetReader::ADIOSDataSetReader(const std::string dataModelFilename)
: Impl(new ADIOSDataSetReaderImpl(dataModelFilename))
{
}


ADIOSDataSetReader::~ADIOSDataSetReader()
{
}

vtkm::cont::DataSet ADIOSDataSetReader::ReadDataSet(
  const std::unordered_map<std::string, std::string>& paths)
{
  vtkm::cont::DataSet dataSet;
  dataSet.AddCoordinateSystem(
    this->Impl->ReadCoordinateSystem(paths));
  vtkm::cont::DynamicCellSet cellSet =
    this->Impl->ReadCellSet(paths);
  dataSet.AddCellSet(cellSet);

  vtkm::io::writer::VTKDataSetWriter writer("output.vtk");
  writer.WriteDataSet(dataSet);

  return dataSet;
}

} // end namespace reader
} // end namespace io
} // end namespace vtkm
