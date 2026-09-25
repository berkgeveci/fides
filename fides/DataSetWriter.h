//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_io_DataSetWriter_h
#define fides_io_DataSetWriter_h

#include <fides/FidesTypes.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <memory>
#include <set>
#include <string>
#include <unordered_map>

#include <fides/fides_export.h>

namespace fides
{
class FidesWriter;
class OutputBuilder;

namespace io
{

/// \brief Writes the Fides intermediate representation to ADIOS2.
///
/// DataSetWriter is the backend-agnostic counterpart of
/// DataSetReader::ReadDataSet: it consumes an OutputBuilder (see
/// fides/OutputBuilder.h and docs/dev/ir.md) and produces a BP file (or an
/// SST stream) with an embedded schema, so that any backend able to
/// express its data as the IR can write Fides files without Fides
/// depending on that backend. The on-disk layout is identical to the one
/// produced by earlier Fides releases.
///
/// Usage follows an explicit step lifecycle:
/// \code
///   fides::io::DataSetWriter writer("output.bp");
///   for (...)
///   {
///     writer.BeginStep();
///     writer.SetCurrentTime(t);
///     writer.Write(builder);
///     writer.EndStep();
///   }
///   writer.Close();
/// \endcode
///
/// A single unnamed IR item is written as one data set (or one set of cell
/// grids); named or multiple items are written as a collection with their
/// /assembly/ tree. An item holds data set or cell_grid partitions, not
/// both; cell-grid items of one collection share the (unprefixed) ADIOS2
/// attributes describing their structure, so items with the same cell
/// attribute on the same cell type must define it identically. Fusion partitions, composite coordinates, SOA fields
/// and constant cell types are not supported by the writer yet and throw.
class FIDES_EXPORT DataSetWriter
{
public:
  DataSetWriter(const std::string& outputFile, const std::string& outputMode = "BP5");
#if FIDES_USE_MPI
  DataSetWriter(const std::string& outputFile,
                MPI_Comm comm,
                const std::string& outputMode = "BP5");
#endif
  ~DataSetWriter();

  // --- configuration (before the first BeginStep) ---

  /// ADIOS2 XML config file; its IO object must be named "fides-write-io".
  void SetAdiosConfigFile(const std::string& adiosConfigPath);

  void SetEngineParameters(const std::unordered_map<std::string, std::string>& params);

  /// Restrict the written fields to \c fieldNames (default: all fields).
  void SetWriteFields(const std::set<std::string>& fieldNames);

  void SetWriteAllFields(bool writeAll);

  /// Mark cell-grid attributes (e.g. "shape") as static: the reader reads
  /// them once and reuses them for every later step. Only use this when
  /// the attributes and the partitions do not change between steps; the
  /// writer checks that the number of partitions stays the same. By
  /// default no attribute is static.
  /// Must be called before the first BeginStep().
  void SetStaticCellAttributes(const std::set<std::string>& attributeNames);

  // --- write ---

  void BeginStep();

  void SetCurrentTime(double t);

  void Write(const OutputBuilder& builder);

  void EndStep();

  void Close();

  bool IsStepOpen() const;

  /// The JSON schema the writer would embed for a single-item IR.
  static std::string GenerateSchema(const OutputBuilder& builder);

private:
  std::unique_ptr<FidesWriter> Writer;
};

} // namespace io
} // namespace fides

#endif // fides_io_DataSetWriter_h
