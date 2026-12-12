//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_Adapter_h
#define fides_viskores_Adapter_h

#include <fides/FidesTypes.h>
#include <fides/MetaData.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include <fides/fides_viskores_export.h>

#include <viskores/cont/PartitionedDataSet.h>

namespace conduit
{
class Node;
}

namespace fides
{

class OutputBuilder;

namespace io
{
class DataSetWriter;
}

/// \brief Materialize a viskores::cont::PartitionedDataSet from the Fides
/// intermediate representation (docs/dev/ir.md).
///
/// Every partition of the first item becomes one viskores::cont::DataSet.
/// Bulk arrays are wrapped zero-copy and keep their IR buffers alive, so
/// the result outlives \c builder. \c selections carries the options for
/// the "fides/xgc", "fides/gtc" and "fides/gx" partition types
/// (fides::keys::fusion::*): this is where every fusion transformation
/// happens (extrusion, plane insertion, periodicity, Fourier synthesis,
/// field-following interpolation, the R / Phi / Psi fields). The reader
/// ignores these keys; other keys in \c selections are ignored here.
FIDES_VISKORES_EXPORT viskores::cont::PartitionedDataSet ToViskores(
  const OutputBuilder& builder,
  const metadata::MetaData& selections = metadata::MetaData());

/// \brief Materialize one viskores::cont::PartitionedDataSet per IR item
/// (the multi-dataset / `datasets[]` schema shape). Item names are
/// available from the IR (`/items/[i]/name`).
FIDES_VISKORES_EXPORT std::vector<viskores::cont::PartitionedDataSet> ToViskoresCollection(
  const OutputBuilder& builder,
  const metadata::MetaData& selections = metadata::MetaData());

/// \brief Record a viskores::cont::PartitionedDataSet into the IR as one
/// item (named when \c itemName is non-empty). Basic-storage arrays are
/// bound zero-copy and their Viskores handles are kept alive by
/// \c builder; other storages are copied into a flat buffer. Only the
/// fields in \c fieldsToWrite are emitted when the set is non-empty; an
/// empty set means every field.
///
/// Point, cell and whole-dataset fields are recorded; fields with any
/// other association are skipped, and so, with a warning on std::cerr, are
/// fields of an unsupported component type. A field without values (the
/// cell field of a partition without cells) is recorded as a typed
/// zero-length leaf. Partitions without points are skipped (the writer
/// would drop them); a partition with points but no cells is recorded, and
/// a single-type cell set without cells then has typed empty connectivity
/// and no \c shape or \c verts_per_cell. A structured cell set's global point
/// index start becomes \c cell_set/start, and a uniform coordinate
/// system's origin is recorded as the origin of the whole grid (the
/// block's own origin minus start * spacing), which is what ToViskores
/// expects back. Uniform and rectilinear coordinates are kept implicit
/// only under structured cells: with an unstructured cell set the points
/// are materialized as an "array" coordinate system, which is what the
/// file format can store.
FIDES_VISKORES_EXPORT void FromViskores(const viskores::cont::PartitionedDataSet& dataSets,
                                        OutputBuilder& builder,
                                        const std::set<std::string>& fieldsToWrite = {},
                                        const std::string& itemName = std::string());

/// \brief Record several named partitioned datasets as the items of a
/// collection IR. \c names and \c datasets must have the same size.
FIDES_VISKORES_EXPORT void FromViskoresCollection(
  const std::vector<std::string>& names,
  const std::vector<viskores::cont::PartitionedDataSet>& datasets,
  OutputBuilder& builder,
  const std::set<std::string>& fieldsToWrite = {});

namespace io
{

/// \brief Convenience writer for Viskores data: FromViskores followed by
/// fides::io::DataSetWriter::Write. Same step lifecycle and wire format
/// as DataSetWriter.
class FIDES_VISKORES_EXPORT ViskoresDataSetWriter
{
public:
  ViskoresDataSetWriter(const std::string& outputFile, const std::string& outputMode = "BP5");
#if FIDES_USE_MPI
  ViskoresDataSetWriter(const std::string& outputFile,
                        MPI_Comm comm,
                        const std::string& outputMode = "BP5");
#endif
  ~ViskoresDataSetWriter();

  // --- configuration (must be called before BeginStep) ---

  /// Set a path to an ADIOS2 XML configuration file.
  void SetAdiosConfigFile(const std::string& adiosConfigPath);

  /// Set ADIOS2 engine parameters.
  void SetEngineParameters(const std::unordered_map<std::string, std::string>& params);

  /// Set which fields to write. An empty vector means "write no fields"
  /// (geometry only). Duplicate entries are silently deduplicated.
  void SetWriteFields(const std::vector<std::string>& fieldNames);

  /// Set whether to write all fields. When true (the default), all fields
  /// are written regardless of any previous SetWriteFields filter. When
  /// false, no fields are written (geometry only).
  void SetWriteAllFields(bool writeAll);

  // --- write (always explicit step lifecycle) ---

  /// Open a new step. Must be called before Write().
  void BeginStep();

  /// Set the current time value for this step.
  void SetCurrentTime(double t);

  /// Write one partitioned dataset for the current step. Collective with
  /// MPI, like DataSetWriter::Write: a failure to extract the data on one
  /// rank throws on every rank (DataSetWriter::FailWrite).
  void Write(const viskores::cont::PartitionedDataSet& dataSets);

  /// Write a named collection for the current step (one `datasets[]`
  /// entry per input). Viskores has no assembly concept; an optional
  /// \c assembly tree in the IR's /assembly/ layout ({name, children[],
  /// datasets[]}, see docs/dev/ir.md) is attached verbatim when given.
  /// Collective with MPI; a failure on one rank throws on every rank.
  void Write(const std::vector<std::string>& names,
             const std::vector<viskores::cont::PartitionedDataSet>& datasets,
             const conduit::Node* assembly = nullptr);

  /// Close the current step.
  void EndStep();

  /// Close the writer.
  void Close();

  /// Returns true if a step is currently open.
  bool IsStepOpen() const;

private:
  std::unique_ptr<DataSetWriter> Writer;
  std::set<std::string> FieldsToWrite;
  bool WriteAll = true;
};

} // namespace io
} // namespace fides

#endif // fides_viskores_Adapter_h
