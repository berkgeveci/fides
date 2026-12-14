//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/viskores/Adapter.h>

#include <fides/DataSetWriter.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/ViskoresBuilder.h>
#include <fides/viskores/internal/FromViskoresInternal.h>

#include <conduit.hpp>

#include <stdexcept>
#include <string>

namespace fides
{

viskores::cont::PartitionedDataSet ToViskores(const OutputBuilder& builder,
                                              const metadata::MetaData& selections)
{
  ViskoresBuilder materializer(builder, selections);
  return materializer.GetResult();
}

std::vector<viskores::cont::PartitionedDataSet> ToViskoresCollection(
  const OutputBuilder& builder,
  const metadata::MetaData& selections)
{
  ViskoresBuilder materializer(builder, selections);
  return materializer.GetResultCollection();
}

namespace io
{

ViskoresDataSetWriter::ViskoresDataSetWriter(const std::string& outputFile,
                                             const std::string& outputMode)
  : Writer(new DataSetWriter(outputFile, outputMode))
{
}

#if FIDES_USE_MPI
ViskoresDataSetWriter::ViskoresDataSetWriter(const std::string& outputFile,
                                             MPI_Comm comm,
                                             const std::string& outputMode)
  : Writer(new DataSetWriter(outputFile, comm, outputMode))
{
}
#endif

ViskoresDataSetWriter::~ViskoresDataSetWriter() = default;

void ViskoresDataSetWriter::SetAdiosConfigFile(const std::string& adiosConfigPath)
{
  this->Writer->SetAdiosConfigFile(adiosConfigPath);
}

void ViskoresDataSetWriter::SetEngineParameters(
  const std::unordered_map<std::string, std::string>& params)
{
  this->Writer->SetEngineParameters(params);
}

void ViskoresDataSetWriter::SetWriteFields(const std::vector<std::string>& fieldNames)
{
  std::set<std::string> s(fieldNames.begin(), fieldNames.end());
  this->FieldsToWrite = s;
  this->WriteAll = false;
  this->Writer->SetWriteFields(s);
}

void ViskoresDataSetWriter::SetWriteAllFields(bool writeAll)
{
  this->WriteAll = writeAll;
  if (writeAll)
  {
    this->FieldsToWrite.clear();
  }
  this->Writer->SetWriteAllFields(writeAll);
}

void ViskoresDataSetWriter::BeginStep()
{
  this->Writer->BeginStep();
}

void ViskoresDataSetWriter::SetCurrentTime(double t)
{
  this->Writer->SetCurrentTime(t);
}

void ViskoresDataSetWriter::Write(const viskores::cont::PartitionedDataSet& dataSets)
{
  // With WriteAll off the set is the whole selection: empty means geometry
  // only, so nothing but the named fields is extracted. The extraction can
  // fail on one MPI rank only: report it through FailWrite, so that every
  // rank throws instead of waiting in the write's collective calls.
  fides::OutputBuilder builder;
  std::string error;
  try
  {
    fides::internal::ExtractViskores(
      dataSets, builder, this->WriteAll ? nullptr : &this->FieldsToWrite, std::string());
  }
  catch (const std::exception& e)
  {
    error = e.what();
  }
  if (!error.empty())
  {
    this->Writer->FailWrite(error);
  }
  this->Writer->Write(builder);
}

void ViskoresDataSetWriter::Write(const std::vector<std::string>& names,
                                  const std::vector<viskores::cont::PartitionedDataSet>& datasets,
                                  const conduit::Node* assembly)
{
  // As above: a failure on one rank is reported to all of them.
  fides::OutputBuilder builder;
  std::string error;
  try
  {
    if (names.size() != datasets.size())
    {
      throw std::runtime_error("ViskoresDataSetWriter::Write: names.size() (" +
                               std::to_string(names.size()) + ") and datasets.size() (" +
                               std::to_string(datasets.size()) +
                               ") must match: one name per partitioned dataset.");
    }
    for (size_t i = 0; i < datasets.size(); ++i)
    {
      fides::internal::ExtractViskores(
        datasets[i], builder, this->WriteAll ? nullptr : &this->FieldsToWrite, names[i]);
    }
    if (assembly != nullptr)
    {
      builder.SetAssembly(*assembly);
    }
  }
  catch (const std::exception& e)
  {
    error = e.what();
  }
  if (!error.empty())
  {
    this->Writer->FailWrite(error);
  }
  this->Writer->Write(builder);
}

void ViskoresDataSetWriter::EndStep()
{
  this->Writer->EndStep();
}

void ViskoresDataSetWriter::Close()
{
  this->Writer->Close();
}

bool ViskoresDataSetWriter::IsStepOpen() const
{
  return this->Writer->IsStepOpen();
}

} // namespace io
} // namespace fides
