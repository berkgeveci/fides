//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "DataSetReader.h"

#include <ios>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <rapidjson/document.h>
#include <rapidjson/filereadstream.h>

#include <vtkm/cont/CoordinateSystem.h>
#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/DynamicCellSet.h>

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

class DataSetReader::DataSetReaderImpl
{
public:
  DataSetReaderImpl(const std::string dataModelFileName)
  {
    this->ReadJSONFile(dataModelFileName);
  }

  virtual ~DataSetReaderImpl()
  {
    this->Cleanup();
  }

  void Cleanup()
  {
    this->DataSources.clear();
    this->CoordinateSystem.reset();
    this->CellSet.reset();
  }

  template <typename ValueType>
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

  std::string FindDataSource(const rapidjson::Value& dataModel) const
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
    return dsname;
  }

  void ProcessCoordinateSystem(const rapidjson::Value& coordSys)
  {
    std::string ds = this->FindDataSource(coordSys);
    this->CoordinateSystem =
      std::make_shared<adios2::datamodel::CoordinateSystem>();
    this->CoordinateSystem->DataSourceName = ds;
    this->CoordinateSystem->ObjectName = "coordinate_system";

    this->CoordinateSystem->ProcessJSON(coordSys);
  }

  void ProcessCellSet(const rapidjson::Value& cellSet)
  {
    std::string ds = this->FindDataSource(cellSet);
    this->CellSet =
      std::make_shared<adios2::datamodel::CellSet>();
    this->CellSet->DataSourceName = ds;
    this->CellSet->ObjectName = "cell_set";

    this->CellSet->ProcessJSON(cellSet);
  }

  template <typename ValueType>
  const rapidjson::Value& FindAndReturnObject(ValueType& root,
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

  std::vector<vtkm::cont::CoordinateSystem> ReadCoordinateSystem(
    const std::unordered_map<std::string,
    std::string>& paths,
    const std::vector<size_t>& blocksToRead)
  {
    if(!this->CoordinateSystem)
    {
      throw std::runtime_error("Cannot read missing coordinate system.");
    }
    return this->CoordinateSystem->Read(
      paths, this->DataSources, blocksToRead);
  }

  std::vector<vtkm::cont::DynamicCellSet> ReadCellSet(
    const std::unordered_map<std::string,
    std::string>& paths,
    const std::vector<size_t>& blocksToRead)
  {
    if(!this->CellSet)
    {
      throw std::runtime_error("Cannot read missing cell set.");
    }
    return this->CellSet->Read(
      paths, this->DataSources, blocksToRead);
  }

  void DoAllReads()
  {
    for(auto source : this->DataSources)
    {
      source.second->DoAllReads();
    }
  }

private:
  DataSourcesType DataSources;
  std::shared_ptr<adios2::datamodel::CoordinateSystem>
    CoordinateSystem = nullptr;
  std::shared_ptr<adios2::datamodel::CellSet> CellSet = nullptr;
};

DataSetReader::DataSetReader(const std::string dataModelFilename)
: Impl(new DataSetReaderImpl(dataModelFilename))
{
}


DataSetReader::~DataSetReader()
{
}

vtkm::cont::MultiBlock DataSetReader::ReadDataSet(
  const std::unordered_map<std::string,
  std::string>& paths,
  const std::vector<size_t>& blocksToRead)
{
  std::vector<vtkm::cont::CoordinateSystem> coordSystems =
    this->Impl->ReadCoordinateSystem(paths, blocksToRead);
  size_t nPartitions = coordSystems.size();
  std::vector<vtkm::cont::DataSet> dataSets(nPartitions);
  std::vector<vtkm::cont::DynamicCellSet> cellSets =
    this->Impl->ReadCellSet(paths, blocksToRead);
  this->Impl->DoAllReads();

  for(size_t i=0; i<nPartitions; i++)
  {
    dataSets[i].AddCoordinateSystem(coordSystems[i]);
    dataSets[i].AddCellSet(cellSets[i]);
  }

  for(size_t i=0; i<nPartitions; i++)
  {
    vtkm::io::writer::VTKDataSetWriter writer(
      "output" + std::to_string(i) + ".vtk");
    writer.WriteDataSet(dataSets[i]);
  }

  return vtkm::cont::MultiBlock(dataSets);
}

} // end namespace reader
} // end namespace io
} // end namespace vtkm
