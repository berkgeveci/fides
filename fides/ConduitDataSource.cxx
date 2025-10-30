//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/ConduitDataSource.h>
#include <fides/ConduitNodeRegistry.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/Storage.h>

#include <algorithm>
#include <numeric>

#include <iostream>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif


namespace fides
{
namespace io
{

class ConduitDataSource::InternalImpl
{
public:
  std::shared_ptr<conduit::Node> Node;
  std::string token;
};

ConduitDataSource::ConduitDataSource()
  : Internals(std::make_unique<InternalImpl>())
{
#ifdef FIDES_USE_MPI
  this->Comm = MPI_COMM_WORLD;
#endif
}

#ifdef FIDES_USE_MPI
ConduitDataSource::ConduitDataSource(MPI_Comm comm)
  : Internals(std::make_unique<InternalImpl>())
{
  this->Comm = comm;
}
#endif

ConduitDataSource::~ConduitDataSource() {}

void ConduitDataSource::SetDataSourceParameters(const DataSourceParams& params)
{
  // TODO
}

void ConduitDataSource::OpenSource(const std::unordered_map<std::string, std::string>& tokens,
                                   const std::string& dataSourceName,
                                   bool useMPI /* = true */)
{
  this->OpenSource(tokens.at(dataSourceName), useMPI);
}

void ConduitDataSource::OpenSource(const std::string& token, bool useMPI /* = true */)
{
  // This gets called by everyone, but the results should never change, so just do it once
  if (this->Internals->Node == nullptr)
  {
    std::cout << "OpenSource(token=" << token << ")" << std::endl;

    this->Internals->token = token;

    // Retrieve the conduit node from the registry and store for other methods
    this->Internals->Node = fides::io::ConduitNodeRegistry::Instance().Get(token);

    std::cout << "ConduitDataSource got the node:" << std::endl;
    this->Internals->Node->print();
    std::cout << std::endl;
  }
}

void ConduitDataSource::Close()
{
  // Probably nothing TODO?
}

void ConduitDataSource::Refresh()
{
  // Probably nothing TODO?
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetVariableDimensions(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetScalarVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetTimeArray(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::ReadVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  IsVector isit)
{
  // TODO
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::ReadMultiBlockVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

size_t ConduitDataSource::GetNumberOfBlocks(const std::string& varName)
{
  return this->GetNumberOfBlocks(varName, "");
}

size_t ConduitDataSource::GetNumberOfBlocks(const std::string& varName, const std::string& group)
{
  // TODO
  return 0;
}

std::set<std::string> ConduitDataSource::GetGroupNames(const std::string& name) const
{
  // TODO
  std::set<std::string> s;
  return std::move(s);
}

size_t ConduitDataSource::GetNumberOfSteps()
{
  // TODO
  return 0;
}

void ConduitDataSource::DoAllReads()
{
  // TODO
}

StepStatus ConduitDataSource::BeginStep()
{
  // TODO
  return StepStatus::OK;
}

size_t ConduitDataSource::CurrentStep()
{
  // TODO
  return 0;
}

void ConduitDataSource::EndStep()
{
  // TODO
}

std::vector<size_t> ConduitDataSource::GetVariableShape(std::string& varName)
{
  return this->GetVariableShape(varName, "");
}

std::vector<size_t> ConduitDataSource::GetVariableShape(std::string& varName,
                                                        const std::string& group)
{
  // TODO
  std::vector<size_t> v;
  return std::move(v);
}

}
}
