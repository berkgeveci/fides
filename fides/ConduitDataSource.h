//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_ConduitDataSource_H_
#define fides_datamodel_ConduitDataSource_H_

#include <fides/DataSource.h>
#include <fides/Deprecated.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>

#include <map>
#include <memory>
#include <set>
#include <vector>
#include <viskores/cont/UnknownArrayHandle.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

namespace fides
{
namespace io
{

class ConduitDataSource : public DataSource
{
public:
  ConduitDataSource();

#ifdef FIDES_USE_MPI
  ConduitDataSource(MPI_Comm comm);
#endif

  ~ConduitDataSource() override;

  DataSourceBackend GetBackendType() override { return DataSourceBackend::Conduit; }

  void SetDataSourceParameters(const DataSourceParams& params) override;

  void OpenSource(const std::unordered_map<std::string, std::string>& tokens,
                  const std::string& dataSourceName,
                  bool useMPI = true) override;

  void OpenSource(const std::string& token, bool useMPI = true) override;

  size_t GetNumberOfBlocks(const std::string& varName) override;

  size_t GetNumberOfBlocks(const std::string& varName, const std::string& group) override;

  std::set<std::string> GetGroupNames(const std::string& name) const override;

  std::vector<viskores::cont::UnknownArrayHandle> ReadVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections,
    IsVector isit = IsVector::Auto) override;

  std::vector<viskores::cont::UnknownArrayHandle> ReadMultiBlockVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  std::vector<viskores::cont::UnknownArrayHandle> GetScalarVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  std::vector<viskores::cont::UnknownArrayHandle> GetTimeArray(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  std::vector<viskores::cont::UnknownArrayHandle> GetVariableDimensions(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  size_t GetNumberOfSteps() override;

  std::vector<size_t> GetVariableShape(std::string& varName) override;

  std::vector<size_t> GetVariableShape(std::string& varName, const std::string& group) override;

  void DoAllReads() override;

  StepStatus BeginStep() override;

  size_t CurrentStep() override;

  void EndStep() override;

  void Refresh() override;

  void Close() override;

private:
#ifdef FIDES_USE_MPI
  MPI_Comm Comm;
#endif

  class InternalImpl;
  std::unique_ptr<InternalImpl> Internals;
};

}
}

#endif
