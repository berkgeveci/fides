//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_FidesDataSetWriter_H_
#define fides_FidesDataSetWriter_H_

#include <fides/FidesTypes.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include <fides/fides_export.h>


namespace fides
{

class FidesWriter;

namespace io
{

/// \brief Unified writer for VTK and Viskores datasets.
///
/// FidesDataSetWriter extracts data from VTK or Viskores datasets into
/// PartitionInfo and delegates writing to FidesWriter. Both Write overloads
/// are always declared; calling an overload for an absent backend throws
/// std::runtime_error.
///
/// Usage:
///   writer.BeginStep();
///   writer.Write(dataSets);
///   writer.EndStep();
///   writer.Close();
///
/// Which steps may be empty, which are refused, and what the first step
/// fixes are listed once, under "Write rules" in FidesWriter.h. Partitions
/// without points (data sets) or without cells (cell grids) are dropped.
/// A write that throws ends the current step on every MPI rank, and a write
/// refused by the checks leaves no step in the file; the next BeginStep()
/// and Close() work as usual (see FidesWriter).
class FIDES_EXPORT FidesDataSetWriter
{
public:
  FidesDataSetWriter(const std::string& outputFile, const std::string& outputMode = "BP5");
#if FIDES_USE_MPI
  FidesDataSetWriter(const std::string& outputFile,
                     MPI_Comm comm,
                     const std::string& outputMode = "BP5");
#endif
  ~FidesDataSetWriter();

  // --- configuration (must be called before BeginStep) ---

  /// Set a path to an ADIOS2 XML configuration file.
  void SetAdiosConfigFile(const std::string& adiosConfigPath);

  /// Set ADIOS2 engine parameters.
  void SetEngineParameters(const std::unordered_map<std::string, std::string>& params);

  /// Set which fields to write. An empty vector means "write no fields" (geometry only).
  /// Duplicate entries are silently deduplicated.
  void SetWriteFields(const std::vector<std::string>& fieldNames);

  /// Set whether to write all fields. When true (the default), all fields are
  /// written regardless of any previous SetWriteFields filter. When false,
  /// no fields are written (geometry only).
  void SetWriteAllFields(bool writeAll);

  /// Mark vtkCellGrid cell attributes (e.g. "shape") as static: the reader
  /// reads them once and reuses them for every later step. Only use this
  /// when the attribute and the partitions do not change between steps;
  /// the writer checks that the number of partitions stays the same. By
  /// default no attribute is static. Must be called before the first
  /// BeginStep().
  void SetStaticCellAttributes(const std::vector<std::string>& attributeNames);

  // --- write (always explicit step lifecycle) ---

  /// Open a new step. Must be called before Write().
  void BeginStep();

  /// Set the current time value for this step.
  void SetCurrentTime(double t);

  /// Write VTK datasets for the current step.
  void Write(const fides::VTKCollection& dataSets);

  /// Write Viskores datasets for the current step.
  void Write(const fides::ViskoresCollection& dataSets);

  /// Write datasets from a DataContainer (e.g., output from a reader).
  /// The container must hold a VTK or Viskores collection.
  void Write(fides::DataContainer& container);

  /// Write a multi-dataset (PDC) collection from a
  /// vtkPartitionedDataSetCollection. Each partitioned dataset becomes a
  /// named item (name from its NAME() metadata, else dataset_<i>), and the
  /// PDC's vtkDataAssembly subtrees (other than the auto-names subtree)
  /// are serialized into the schema. A partitioned dataset of vtkCellGrids
  /// becomes a cell-grid item; one partitioned dataset may not mix
  /// vtkCellGrids with other data sets. See FidesWriter::WriteCollection
  /// for the cell-grid items and the per-item disk-amplification note.
  void WriteCollection(const fides::VTKPDC& pdc);

  /// Write a multi-dataset (PDC) collection from parallel name + Viskores
  /// PartitionedDataSet vectors. Viskores carries no assembly. See
  /// FidesWriter::WriteCollection for the per-item disk-amplification
  /// note.
  void WriteCollection(const std::vector<std::string>& names,
                       const std::vector<fides::ViskoresCollection>& datasets);

  /// Close the current step.
  void EndStep();

  /// Close the writer.
  void Close();

  /// Returns true if a step is currently open.
  bool IsStepOpen() const;

private:
  std::unique_ptr<FidesWriter> Writer;
  std::set<std::string> FieldsToWrite;
  bool WriteAll = true;
};

} // namespace io
} // namespace fides

#endif // fides_FidesDataSetWriter_H_
