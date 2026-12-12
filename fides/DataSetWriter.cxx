//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetWriter.h>

#include <fides/OutputBuilder.h>
#include <fides/internal/FidesWriter.h>
#include <fides/internal/WriterPartition.h>

#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace fides
{
namespace io
{

DataSetWriter::DataSetWriter(const std::string& outputFile, const std::string& outputMode)
  : Writer(new FidesWriter(outputFile, outputMode))
{
}

#if FIDES_USE_MPI
DataSetWriter::DataSetWriter(const std::string& outputFile,
                             MPI_Comm comm,
                             const std::string& outputMode)
  : Writer(new FidesWriter(outputFile, comm, outputMode))
{
}
#endif

DataSetWriter::~DataSetWriter() = default;

void DataSetWriter::SetAdiosConfigFile(const std::string& adiosConfigPath)
{
  this->Writer->SetAdiosConfigFile(adiosConfigPath);
}

void DataSetWriter::SetEngineParameters(const std::unordered_map<std::string, std::string>& params)
{
  std::map<std::string, std::string> m(params.begin(), params.end());
  this->Writer->SetEngineParameters(m);
}

void DataSetWriter::SetWriteFields(const std::set<std::string>& fieldNames)
{
  this->Writer->SetWriteFields(fieldNames);
}

void DataSetWriter::SetWriteAllFields(bool writeAll)
{
  this->Writer->SetWriteAllFields(writeAll);
}

void DataSetWriter::SetStaticCellAttributes(const std::set<std::string>& attributeNames)
{
  this->Writer->SetStaticCellAttributes(attributeNames);
}

void DataSetWriter::BeginStep()
{
  this->Writer->BeginStep();
}

void DataSetWriter::SetCurrentTime(double t)
{
  this->Writer->SetCurrentTime(t);
}

void DataSetWriter::Write(const OutputBuilder& builder)
{
  // Translating the IR can fail on one rank only; the writer turns that
  // into an error on every rank (in the same collective call that agrees on
  // the kind of write), so that none is left waiting in a collective call.
  std::vector<fides::internal::IRItem> items;
  AssemblyNode assembly;
  bool hasAssembly = false;
  std::string error;
  try
  {
    items = fides::internal::ItemsFromIR(builder);
    hasAssembly = fides::internal::AssemblyFromIR(builder, assembly);
  }
  catch (const std::exception& e)
  {
    error = e.what();
    items.clear();
  }
  const bool collection = items.size() > 1 || (items.size() == 1 && !items.front().Name.empty());

  // What this rank has, then what the step writes: a rank without
  // partitions cannot tell data sets from cell grids on its own, and the
  // three write paths make different collective calls. A rank listing the
  // named items of a collection writes a collection even when it has no
  // partitions for them. When no rank has anything, the writer gives the
  // kind fixed by the file's first step.
  using Kind = FidesWriter::WriteKind;
  Kind kind = Kind::None;
  if (collection)
  {
    kind = Kind::Collection;
  }
  else if (!items.empty() && !items.front().CellGrids.empty())
  {
    kind = Kind::CellGrid;
  }
  else if (!items.empty() && !items.front().DataSets.empty())
  {
    kind = Kind::DataSet;
  }
  kind = this->Writer->NegotiateWriteKind(kind, error);

  if (kind == Kind::CellGrid)
  {
    // A rank without data still takes part in the collective write.
    this->Writer->Write(items.empty() ? std::vector<CellGridPartitionInfo>{}
                                      : items.front().CellGrids);
    return;
  }
  if (kind != Kind::Collection)
  {
    // A rank without data still takes part in the collective write.
    this->Writer->Write(items.empty() ? std::vector<PartitionInfo>{} : items.front().DataSets);
    return;
  }

  // A collection item holds data-set or cell-grid partitions (or none, on a
  // rank without partitions for it); a collection may mix both kinds.
  std::vector<CollectionItem> collectionItems;
  collectionItems.reserve(items.size());
  for (auto& item : items)
  {
    CollectionItem ci;
    ci.Name = item.Name;
    ci.Partitions = std::move(item.DataSets);
    ci.CellGrids = std::move(item.CellGrids);
    collectionItems.push_back(std::move(ci));
  }
  this->Writer->WriteCollection(collectionItems, hasAssembly ? &assembly : nullptr);
}

void DataSetWriter::FailWrite(const std::string& localError)
{
  // The first collective call of Write, with this rank's error: it throws
  // on every rank, those in Write included.
  const std::string error = localError.empty()
    ? std::string("DataSetWriter::FailWrite: the IR could not be prepared.")
    : localError;
  this->Writer->NegotiateWriteKind(FidesWriter::WriteKind::None, error);
  // NegotiateWriteKind throws a non-empty error; this is not reached.
  throw std::runtime_error(error);
}

void DataSetWriter::EndStep()
{
  this->Writer->EndStep();
}

void DataSetWriter::Close()
{
  this->Writer->Close();
}

bool DataSetWriter::IsStepOpen() const
{
  return this->Writer->IsStepOpen();
}

std::string DataSetWriter::GenerateSchema(const OutputBuilder& builder)
{
  auto items = fides::internal::ItemsFromIR(builder);
  if (items.size() != 1 || !items.front().Name.empty() || !items.front().CellGrids.empty())
  {
    throw std::runtime_error(
      "DataSetWriter::GenerateSchema: expects a single unnamed item of data set partitions.");
  }
  return FidesWriter::GenerateSchema(items.front().DataSets);
}

} // namespace io
} // namespace fides
