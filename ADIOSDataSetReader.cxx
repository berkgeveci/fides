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

#include <adios2.h>
#include <mpi.h>

#include <vtkm/cont/Storage.h>
#include <vtkm/cont/ArrayHandle.h>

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

  void OpenSource(const std::string& fname)
  {
    if(this->Adios)
    {
      return;
    }

    this->Adios.reset(
      new adios2::ADIOS(MPI_COMM_WORLD, adios2::DebugON));

    this->AdiosIO = this->Adios->DeclareIO("vtkADIOS2ImageRead");
    this->AdiosIO.SetEngine("bp3");
    this->BpReader = this->AdiosIO.Open(fname, adios2::Mode::Read);

    this->AvailVars =  this->AdiosIO.AvailableVariables();
    this->AvailAtts =  this->AdiosIO.AvailableAttributes();
    /************************/
    std::cout << "Number of variables=" << this->AvailVars.size() <<std::endl;
    for (const auto& item: this->AvailVars)
    {
      std::cout << "  varName=" << item.first << std::endl;
      for (const auto& foo : item.second)
      {
        std ::cout << "    " << foo.first << " " << foo.second <<std::endl;
      }
    }
    std::cout << "Number of atts=" << this->AvailAtts.size() <<std::endl;
    for (const auto& item: this->AvailAtts)
    {
      std::cout << "  attsName=" << item.first << std::endl;
      for (const auto& foo : item.second)
      {
        std ::cout << "    " << foo.first << " " << foo.second <<std::endl;
      }
    }
  }

  template <typename VariableType>
  void ReadVariable(
    const std::string& varName,
    std::vector<VariableType>& buffer,
    std::vector<size_t>& outShape)
  {
    if(!this->Adios)
    {
      throw std::runtime_error("Cannot read variable without an open file.");
    }
    auto itr = this->AvailVars.find(varName);
    if (itr == this->AvailVars.end())
    {
      throw std::runtime_error("Variable " + varName + " was not found.");
    }
    auto varADIOS2 =
        this->AdiosIO.InquireVariable<VariableType>(varName);
    auto shape = varADIOS2.Shape();
    outShape = shape;
    size_t bufSize = 1;
    for(auto n : shape)
    {
      bufSize *= n;
    }
    buffer.resize(bufSize);
    ////
    vtkm::cont::internal::Storage<
      VariableType, vtkm::cont::StorageTagBasic> storage;
    storage.Allocate(bufSize);
    VariableType* buffer2 = storage.GetArray();
    vtkm::cont::ArrayHandle<VariableType> arrayHandle(std::move(storage));
    ////
    this->BpReader.Get(varADIOS2, &buffer[0]);
    this->BpReader.PerformGets();
  }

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

using DataSourcesType =
  std::unordered_map<std::string, std::shared_ptr<DataSource> >;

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

  template<typename ValueType>
  void ProcessJSON(ValueType& json)
  {
    if (!json.HasMember("variable"))
    {
      throw std::runtime_error(
        this->ObjectName  + " must provide a variable.");
    }
    std::string varName = json["variable"].GetString();
    this->VariableName = varName;
  }

  std::string ObjectName = "";
  std::string DataSourceName = "";
  std::string VariableName = "";

protected:

  template <typename ValueType>
  void ReadSelf(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources
    )
  {
    auto itr = paths.find(this->DataSourceName);
    if (itr == paths.end())
    {
      throw std::runtime_error("Could not find data_source with name "
        + this->DataSourceName + " among the input paths.");
    }
    const auto& ds = sources[this->DataSourceName];
    std::string path = itr->second + ds->FileName;
    std::cout << "Reading file " << path << std::endl;
    ds->OpenSource(path);
    std::vector<ValueType> buffer;
    std::vector<size_t> shape;
    ds->ReadVariable<ValueType>(
      this->VariableName, buffer, shape);
    for(size_t i=0; i<3*20; i++)
      std::cout << buffer[i] << std::endl;
  }

};

struct CoordinateSystem : public DataModelBase
{
  void Read(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources
    )
  {
    this->ReadSelf<float>(paths, sources);
  }
};

struct CellSet : public DataModelBase
{
  void Read(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources
    )
  {
    this->ReadSelf<long long int>(paths, sources);
  }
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
      auto source = std::make_shared<DataSource>();
      if(filename_mode == "input")
      {
        source->Mode = FileNameMode::Input;
      }
      else if(filename_mode == "relative")
      {
        source->Mode = FileNameMode::Relative;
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
    this->CoordinateSystem = std::make_shared<reader::CoordinateSystem>();
    this->CoordinateSystem->DataSourceName = ds;
    this->CoordinateSystem->ObjectName = "coordinate_system";

    this->CoordinateSystem->ProcessJSON(coordSys);
  }

  template<typename ValueType>
  void ProcessCellSet(const ValueType& cellSet)
  {
    std::string ds = this->FindDataSource(cellSet);
    this->CellSet = std::make_shared<reader::CellSet>();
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

  void ReadCoordinateSystem(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if(!this->CoordinateSystem)
    {
      return;
    }
    this->CoordinateSystem->Read(paths, this->DataSources);
  }

  void ReadCellSet(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if(!this->CellSet)
    {
      return;
    }
    this->CellSet->Read(paths, this->DataSources);
  }

private:
  DataSourcesType DataSources;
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
  this->Impl->ReadCellSet(paths);
}

} // end namespace reader
} // end namespace io
} // end namespace vtkm
