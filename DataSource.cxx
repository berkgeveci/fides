//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "DataSource.h"

namespace adios2
{
namespace datamodel
{

void DataSource::OpenSource(const std::string& fname)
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

template <typename VariableType, typename VecType>
vtkm::cont::DynamicArrayHandle AllocateArrayHandle(
  size_t bufSize, VariableType*& buffer)
{
  vtkm::cont::internal::Storage<
    VecType, vtkm::cont::StorageTagBasic> storage;
  storage.Allocate(bufSize);
  buffer = reinterpret_cast<VariableType*>(storage.GetArray());
  return vtkm::cont::ArrayHandle<VecType>(std::move(storage));
}


template <typename VariableType>
vtkm::cont::DynamicArrayHandle ReadVariableInternal(
  adios2::IO& adiosIO,
  adios2::Engine& bpReader,
  const std::string& varName)
{

  auto varADIOS2 =
      adiosIO.InquireVariable<VariableType>(varName);
  auto shape = varADIOS2.Shape();
  std::cout << "SHAPE: " << shape.size() << std::endl;
  size_t bufSize = 1;
  for(auto n : shape)
  {
    bufSize *= n;
  }

  vtkm::cont::DynamicArrayHandle retVal;
  VariableType* buffer;

  if (shape.size() == 1)
  {
    vtkm::cont::internal::Storage<
      VariableType, vtkm::cont::StorageTagBasic> storage;
    storage.Allocate(bufSize);
    buffer = storage.GetArray();
    vtkm::cont::ArrayHandle<VariableType> arrayHandle(std::move(storage));
    retVal = arrayHandle;
  }
  else if (shape.size() == 2)
  {
    switch(shape[1])
    {
      case 1:
        retVal =
          AllocateArrayHandle<VariableType, VariableType>(
            bufSize, buffer);
        break;
      case 2:
        retVal =
          AllocateArrayHandle<VariableType, vtkm::Vec<VariableType, 2> >(
            shape[0], buffer);
        break;
      case 3:
        retVal =
          AllocateArrayHandle<VariableType, vtkm::Vec<VariableType, 3> >(
            shape[0], buffer);
        break;
      default:
        break;
    }
  }
  else
  {
  // raise exception here
  }
  ////
  // DynamicArrayHandle retVal;
  // VariableType* buffer;
  // using VecType = vtkm::Vec<VariableType, 3>;
  // vtkm::cont::internal::Storage<
  //   VecType, vtkm::cont::StorageTagBasic> storage;
  // storage.Allocate(shape[0]);
  // VariableType* buffer2 = reinterpret_cast<Variable*>(storage.GetArray());

  // DynamicArrayHandle has Cast and IsType


  // vtkm::cont::internal::Storage<
  //   VariableType, vtkm::cont::StorageTagBasic> storage;
  // storage.Allocate(bufSize);
  // VariableType* buffer = storage.GetArray();
  // vtkm::cont::ArrayHandle<VariableType> arrayHandle(std::move(storage));
  ////
  bpReader.Get(varADIOS2, buffer);

  // TODO: This should be done once for all at the end
  bpReader.PerformGets();

  return retVal;
}

vtkm::cont::DynamicArrayHandle
  DataSource::ReadVariable(const std::string& varName)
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
  const std::string& type = itr->second["Type"];

  if (type == "float")
  {
    return ReadVariableInternal<float>(
      this->AdiosIO, this->BpReader, varName);
  }
  else  // if (type == "long long int")
  {
    return ReadVariableInternal<vtkm::Id>(
      this->AdiosIO, this->BpReader, varName);
  }
}

}
}