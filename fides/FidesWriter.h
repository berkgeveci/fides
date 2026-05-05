//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_FidesWriter_H_
#define fides_FidesWriter_H_

#include <fides/FidesTypes.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <fides/PartitionInfo.h>

#include <memory>
#include <set>
#include <string>
#include <vector>

#include <fides/fides_export.h>

namespace fides
{

/// \brief Framework-independent writer for Fides data.
///
/// FidesWriter writes data described by PartitionInfo to ADIOS2 files.
/// It generates the Fides schema automatically from PartitionInfo metadata,
/// handles MPI coordination, and supports both single-shot and append modes.
///
/// This is the core writer that VTK and Viskores wrappers delegate to.
class FIDES_EXPORT FidesWriter
{
public:
  FidesWriter(const std::string& outputFile,
              const std::string& outputMode = "BPFile",
              const std::string& adiosConfig = "");
#if FIDES_USE_MPI
  FidesWriter(const std::string& outputFile,
              MPI_Comm comm,
              const std::string& outputMode = "BPFile",
              const std::string& adiosConfig = "");
#endif
  ~FidesWriter();

  /// Single-shot write: opens, writes, and closes.
  void Write(const std::vector<PartitionInfo>& partitions);

  /// Append-mode API.
  void BeginStep();
  void WriteStep(const std::vector<PartitionInfo>& partitions);
  void EndStep();
  void Close();

  /// Set the field filter. Only fields whose names are in this set will be written.
  void SetWriteFields(const std::set<std::string>& fields);

  /// Generate a Fides JSON schema string from PartitionInfo metadata,
  /// without writing any file. Useful for inspecting the data layout.
  static std::string GenerateSchema(const std::vector<PartitionInfo>& partitions);

private:
  struct Impl;
  std::unique_ptr<Impl> PImpl;
};

} // namespace fides

#endif // fides_FidesWriter_H_
