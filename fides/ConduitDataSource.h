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

namespace fides
{
namespace io
{

class ConduitDataSource : public DataSource
{
public:
  ConduitDataSource();

#if FIDES_USE_MPI
  ConduitDataSource(MPI_Comm comm);
#endif

  ~ConduitDataSource() override;

  DataSourceBackend GetBackendType() override { return DataSourceBackend::Conduit; }

  void OpenSource(const std::unordered_map<std::string, std::string>& tokens,
                  const std::string& dataSourceName,
                  bool useMPI = true) override;

  void OpenSource(const std::string& token, bool useMPI = true) override;

  // NOTE: Selections are currently ignored for data coming from Conduit
  std::vector<fides::RawArray> ReadVariable(const std::string& varName,
                                            const fides::metadata::MetaData& selections,
                                            IsVector isit = IsVector::Auto) override;

  // NOTE: Selections are currently ignored for data coming from Conduit
  std::vector<fides::RawArray> ReadMultiBlockVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  // NOTE: Selections are currently ignored for data coming from Conduit
  std::vector<fides::RawArray> GetScalarVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) override;

  std::vector<fides::RawArray> GetTimeArray(const std::string& varName,
                                            const fides::metadata::MetaData& selections) override;

  // NOTE: Selections are currently ignored for data coming from Conduit
  std::vector<fides::RawArray> GetVariableDimensions(
    const std::string& varName,
    const fides::metadata::MetaData& selections,
    fides::FieldAssociation association = fides::FieldAssociation::Points) override;

  std::vector<size_t> GetVariableShape(std::string& varName) override;

  std::vector<size_t> GetVariableShape(std::string& varName, const std::string& group) override;

private:
#if FIDES_USE_MPI
  MPI_Comm Comm;
#endif

  class InternalImpl;
  std::unique_ptr<InternalImpl> Internals;
};

}
}

#endif
