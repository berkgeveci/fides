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
/// depending on that backend. The on-disk layout is that of earlier Fides
/// releases, with field variables named after their association
/// ("points/<name>", "cells/<name>", "field_data/<name>"), which the
/// schema records.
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
/// attribute on the same cell type must define it identically. A data
/// set's IR is the tack layout's (geometry, cells, fields); an array
/// descriptor the file cannot hold as such (an soa geometry, a constant
/// array) is written as its values. Fusion partitions, fields other than
/// point, cell and whole-data-set data, AMR boxes and octrees are not
/// supported by the writer yet and throw.
///
/// What can be written is stated by the write rules of the writer engine
/// ("Write rules" in fides/internal/FidesWriter.h), summarized in the
/// "Writer constraints" section of docs/dev/ir.md. In short: the first step
/// fixes the structure of every data set (types, fields, element types),
/// which is the same on every partition and MPI rank; partitions without
/// points are dropped; partitions with points but no cells, without a field
/// that others have, or without cells of a polydata kind or a cell-grid
/// cell type are written with empty blocks (BP5 and SST only; other engines
/// refuse them) and read back without what they lacked. An array of zero
/// tuples is a typed zero-length leaf of the IR (see fides::Buffer): it
/// keeps its element type, and an empty field defines its field. A write
/// that breaks the rules throws on every MPI rank and leaves nothing in the
/// file.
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
  /// writer checks that the number of partitions stays the same, and that
  /// each partition keeps the cell types it had cells of in the first
  /// step. By default no attribute is static.
  /// Must be called before the first BeginStep().
  void SetStaticCellAttributes(const std::set<std::string>& attributeNames);

  // --- write ---

  void BeginStep();

  void SetCurrentTime(double t);

  /// Write \c builder as the current step. Collective with MPI: every rank
  /// calls it (or FailWrite, below), a rank without partitions with an IR
  /// that has none. The IR must follow the write rules (see "Write rules" in
  /// fides/internal/FidesWriter.h and "Writer constraints" in
  /// docs/dev/ir.md); a write that breaks them throws on every rank and
  /// leaves nothing in the file.
  void Write(const OutputBuilder& builder);

  /// Take part in the current step's write from a rank that could not
  /// prepare its IR, and throw: call it instead of Write with the reason.
  /// Producing an IR (from Viskores, VTK, or anything else) can fail on one
  /// MPI rank only, and the other ranks would then wait forever in the
  /// collective calls of Write. FailWrite makes the same first collective
  /// call as Write, so every rank throws instead: this rank with
  /// \c localError, the others with "MPI rank <r> failed: " followed by the
  /// message of the lowest rank that failed. A rank that calls Write and a
  /// rank that calls FailWrite make one and the same sequence of collective
  /// calls; a successful write makes no extra one. The step is ended, as by
  /// any refused write (see FidesWriter's write rules, rule 9), and the
  /// writer stays usable. Without MPI it throws \c localError.
  ///
  /// Every IR producer that writes through DataSetWriter under MPI must
  /// catch its own failures and report them here (the Viskores writer,
  /// fides::io::ViskoresDataSetWriter, and VTK's IO/Fides writer do):
  /// \code
  ///   fides::OutputBuilder builder;
  ///   std::string error;
  ///   try { /* fill builder */ }
  ///   catch (const std::exception& e) { error = e.what(); }
  ///   if (!error.empty())
  ///   {
  ///     writer.FailWrite(error); // throws on every rank
  ///   }
  ///   writer.Write(builder);
  /// \endcode
  [[noreturn]] void FailWrite(const std::string& localError);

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
