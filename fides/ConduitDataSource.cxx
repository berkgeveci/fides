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

ConduitDataSource::ConduitDataSource()
{
#ifdef FIDES_USE_MPI
  this->Comm = MPI_COMM_WORLD;
#endif
}

#ifdef FIDES_USE_MPI
ConduitDataSource::ConduitDataSource(MPI_Comm comm)
{
  this->Comm = comm;
}
#endif

ConduitDataSource::~ConduitDataSource() {}

void ConduitDataSource::SetDataSourceParameters(const DataSourceParams& params)
{
  // TODO
}

void ConduitDataSource::OpenSource(const std::unordered_map<std::string, std::string>& paths,
                                   const std::string& dataSourceName,
                                   bool useMPI /* = true */)
{
  // TODO
}

void ConduitDataSource::OpenSource(const std::string& fname, bool useMPI /* = true */)
{
  // TODO
}

void ConduitDataSource::Close()
{
  // TODO
}

void ConduitDataSource::Refresh()
{
  // TODO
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
