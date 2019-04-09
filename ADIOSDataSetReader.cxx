//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//  Under the terms of Contract ???? with DoE,
//  the U.S. Government retains certain rights in this software.
//
//============================================================================

#include "ADIOSDataSetReader.h"

#include <ios>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <rapidjson/document.h>
#include <rapidjson/filereadstream.h>

#include <iostream>

namespace vtkm
{
namespace io
{
namespace reader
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
};

struct DataModelBase
{
  DataModelBase() = default;
  DataModelBase(const DataModelBase &other)
  {
    if(this != &other)
    {
      this->DataSourceName = other.DataSourceName;
      this->VariableName = other.VariableName;
    }
  }

  std::string DataSourceName;
  std::string VariableName = "";
};

struct CoordinateSystem : public DataModelBase
{
};

struct CellSet : public DataModelBase
{
};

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
      DataSource source;
      if(filename_mode == "input")
      {
        source.Mode = FileNameMode::Input;
      }
      else if(filename_mode == "relative")
      {
        source.Mode = FileNameMode::Relative;
      }
      else
      {
        throw std::runtime_error("data_source filename_mode must be input or relative.");
      }
      this->DataSources[name] = source;
    }
  }

  template<typename ValueType>
  std::string FindDataSource(const ValueType& dataModel)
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
    std::cout << "Processing data model with data_source " << dsname << " filename_mode is " << (int)iter->second.Mode << std::endl;
    return dsname;
  }

  template<typename ValueType>
  void ProcessCoordinateSystem(const ValueType& coordSys)
  {
    std::string ds = this->FindDataSource(coordSys);
    this->CoordinateSystem.reset(new struct CoordinateSystem);
    this->CoordinateSystem->DataSourceName = ds;
  }

  template<typename ValueType>
  void ProcessCellSet(const ValueType& cellSet)
  {
    std::string ds = this->FindDataSource(cellSet);
    this->CellSet.reset(new struct CellSet);
    this->CellSet->DataSourceName = ds;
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

  void ReadCoordinateSystem(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if(!this->CoordinateSystem)
    {
      return;
    }
    auto itr = paths.find(this->CoordinateSystem->DataSourceName);
    if (itr == paths.end())
    {
      throw std::runtime_error("Could not find data_source with name "
        + this->CoordinateSystem->DataSourceName + " among the input paths.");
    }
    const DataSource& ds =
      this->DataSources[this->CoordinateSystem->DataSourceName];
    std::string path = itr->second + ds.FileName;
    std::cout << "Reading file " << path << std::endl;
  }

private:
  std::unordered_map<std::string, DataSource> DataSources;
  std::shared_ptr<CoordinateSystem> CoordinateSystem = nullptr;
  std::shared_ptr<CellSet> CellSet = nullptr;
};

ADIOSDataSetReader::ADIOSDataSetReader(const std::string dataModelFilename)
: Impl(new ADIOSDataSetReaderImpl(dataModelFilename))
{
}


ADIOSDataSetReader::~ADIOSDataSetReader()
{
}

void ADIOSDataSetReader::ReadDataSet(
  const std::unordered_map<std::string, std::string>& paths)
{
  this->Impl->ReadCoordinateSystem(paths);
}

} // end namespace reader
} // end namespace io
} // end namespace vtkm
