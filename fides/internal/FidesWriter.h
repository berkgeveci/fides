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

#include <fides/internal/PartitionInfo.h>

#include <map>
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
/// handles MPI coordination, and supports multi-step append mode.
///
/// Usage:
///   writer.BeginStep();
///   writer.Write(partitions);
///   writer.EndStep();
///   writer.Close();
///
/// This is the core writer that VTK and Viskores wrappers delegate to.
///
/// \section fides_writer_rules Write rules
///
/// A \e target is what gets an entry in the schema: the partitioned dataset
/// of a Write(), or each item of a WriteCollection(). The schema is an
/// ADIOS2 attribute, written once, with the first step, so the first step
/// fixes what every later step can hold.
///
/// 1. A target may have no data on any rank in any step after the first;
///    the writer then puts none of its variables in that step, and it reads
///    back with no partitions. Individual ranks may always be empty. With
///    engines other than BP5 and SST, a step in which the writer would put
///    no variable at all (no target has data and no time is set) is refused:
///    ADIOS2 cannot read such a BP4 step back. Use BP5. (A cell grid with
///    static attributes cannot be empty either, see rule 8.)
/// 2. A collection item without data on any rank in the first step is left
///    out of the schema, and refused if it gets data in a later step. The
///    assembly of WriteCollection loses its references to such items (rank
///    0 names them on std::cerr); its nodes are kept. What is left of the
///    assembly in the first step (it is not written later) must pass the
///    reader's checks: a node name, when given, is a valid vtkDataAssembly
///    node name other than fides::kAutoNamesAssemblySubtree, and a node
///    lists items of the collection, each at most once. Every rank passes
///    the same assembly, or none.
/// 3. A data set partition has data when it has at least one point, a cell
///    grid partition when it has cells. Partitions without data are dropped.
///    A single-type, explicit or polydata partition with points but no
///    cells is written, with an empty block of each of its cell variables
///    and cell fields, so that the blocks of every variable pair with the
///    partitions; it reads back with its points and no cells. So is a
///    polydata partition without cells of a kind (verts, lines, polys,
///    strips) that other partitions have: it puts an empty block of that
///    kind's variables. Only the BP5 and SST engines read empty blocks
///    back, so with other engines such a partition is refused. Use BP5.
///    (The writer has only been checked with BP4, BP5 and SST, so every
///    other engine is treated like BP4 here and in rule 1.)
///    Polydata cells without vertices do not read back: the writer puts
///    their offsets and an empty block of their connectivity, but the
///    reader takes a kind whose connectivity is empty in a partition for
///    absent, so the partition reads back without the cells of that kind,
///    and with the values its cell fields have for them.
///    A cell grid partition may lack cell types that other partitions have
///    (not register them, or register them without cells): it puts an empty
///    block of each variable of such a cell type, and reads back without
///    the cell type either way. With engines other than BP5 and SST, every
///    partition must therefore have cells of every cell type. A cell type
///    with cells must have data in every role.
/// 4. A first step in which no target has data is refused.
/// 5. The kind of the file (data sets, cell grid, collection) is fixed by
///    the first step; a step without data takes the file's write path. So
///    is the kind of each collection item in the schema (data sets or cell
///    grid), on all MPI ranks: an item holds one kind on every rank that
///    has data for it, and keeps it in every later step.
/// 6. The names and order of collection items are fixed by the first step.
///    An item name may be any non-empty string without a '/' (the reader
///    accepts any non-empty name): an item's variables are named
///    "<item>/<variable>", and some variables have a '/' themselves, so with
///    a '/' in item names two items could write one variable.
///    A data-set field is written to the variable "points/<name>",
///    "cells/<name>" or, for a whole-dataset field, "field_data/<name>"
///    (under "<item>/" in a collection), so fields of different associations
///    may share a name, and a field may be named like a variable the writer
///    defines itself ("dims", "coordinates", "start", "time", ...). Two
///    fields of one association in a partition may not share a name. The
///    reader finds the groups of a file by variables with a prefix
///    ("<group>/coordinates"); it does not take a variable under "points/",
///    "cells/" or "field_data/" for one when the file has the variable
///    without the prefix too, so such a field ("points/coordinates") does
///    not make the file one of groups. Cell-grid arrays are written to variables
///    named after them, so in a step with a time (SetCurrentTime) a cell
///    grid may not have an array written to the variable "time" (an array
///    "time" without a group), which holds the step's time.
/// 7. The structure of a target is fixed by its first step, and is the same
///    on every rank and in every partition; the writer checks all of it, and
///    refuses a step that differs. For a cell grid (each cell-grid
///    collection item has its own), it is the cell types, attributes,
///    function spaces, array names and element types: the union of those of
///    all its partitions on all ranks in its first step. Partitions may have
///    different cell types (rule 3), but where two have the same cell type
///    or cell attribute they must define it the same way, and all must use
///    the same shape attribute. A later step may leave out cell types, but
///    cannot add a cell type, attribute or variable, or change one. In a
///    collection, the
///    ADIOS2 attributes that describe a cell grid's structure are written
///    once for the file and are not prefixed by the item name (only its
///    variables are), so cell-grid items that have the same cell attribute
///    on the same cell type must define it identically, and an item may not
///    have a cell attribute and cell type for which another item defines a
///    key it lacks: the reader would read that key for both items. Every
///    rank defines the variables of every cell-grid item in the first step,
///    so a rank without data for it then can write it later. For a data set
///    (each data-set collection item has its own), it is:
///    - the coordinate and cell types;
///    - for cells of a single type, the cell shape and the number of
///      vertices per cell, which the schema names: partitions without cells
///      take no part in it, but some partition must have cells in the data
///      set's first step;
///    - for polydata, the kinds of cells (verts, lines, polys, strips) that
///      some partition on some rank has in the first step, which the schema
///      lists; a later step with cells of another kind is refused;
///    - the element types of the coordinate and cell arrays: those of the
///      lowest rank with such arrays in the first step (int64 for a
///      connectivity that no rank has then). The x, y and z coordinates of
///      a rectilinear grid share one; the cell types and vertex counts of
///      explicit cells are always uint8 and int32 (uniform coordinates have
///      no arrays);
///    - the fields: the point, cell and whole-dataset fields that the field
///      filter (SetWriteFields) lets through, of all its partitions on all
///      ranks in its first step. A field is a name and an association (see
///      rule 6), and has one element type and number of components on every
///      partition and rank, in every step. A later step cannot add a field
///      or change one. An empty array (the cell field of a partition without
///      cells) defines its field too. A whole-dataset field is written as
///      field data: one block per partition, of any length (a local ADIOS2
///      variable). Cell-grid attribute fields have no place in a data set
///      and are not written.
///    Every rank defines the variables of a data set in its first step, a
///    rank without data for it then included, so such a rank can write data
///    for it later. In each step, a field on no partition is not written,
///    and reads back as absent; a partition with points (with cells, for a
///    cell field; any partition, for a whole-dataset field) without a field
///    that other partitions have puts an empty block of it, and reads back
///    without it. Only the BP5 and SST engines read empty blocks back, so
///    with other engines a field must be on every such partition or on
///    none. Use BP5.
/// 8. The number of partitions may change between steps, except for a cell
///    grid (or a cell-grid collection item, each on its own) with any static
///    attribute (SetStaticCellAttributes): the reader reads static
///    attributes once and reuses them by block index, so every rank must
///    keep the number of partitions it had in the first step, a rank
///    without data then included. The reader reuses them for each cell type
///    too, so each partition must also keep the cell types it had cells of
///    in the first step, neither gaining nor losing one (rule 3 lets them
///    differ between partitions, not between steps here). Such a cell grid
///    can therefore not be empty in a later step either, whether all or only
///    some of its attributes are static. Every rank gives the same names to
///    SetStaticCellAttributes.
/// 9. A refused write throws on every MPI rank, with the message of the
///    lowest rank that failed (the other ranks prefix it with
///    "MPI rank <r> failed: "). It leaves nothing in the file, and the
///    writer stays usable: the step is ended, and later steps can be
///    written (see below).
/// 10. Without MPI, or without a communicator, the same rules apply.
/// 11. The time of a step (SetCurrentTime) is set on every rank, or on none.
///     The ranks are expected to set the same value; this is not checked.
///     Set a time in every step of a file, or in none: this is not checked
///     either, and a file with times in some steps only has fewer times
///     than steps, and a schema that names the time variable only when the
///     first step has one.
/// 12. A step takes one write. A second write in a step is refused (it
///     would put a second set of blocks to the variables of the first), and
///     ends the step, which keeps what the first write put.
/// 13. The arrays of a data set partition are put as they are, so the
///     writer refuses, as any other write it refuses, an array or a field
///     with values (NumValues > 0) but no buffer, explicit coordinates
///     that do not have 3 components, a point or cell field with values
///     that does not have one per point (or per cell) of its partition (a
///     whole-dataset field may have any number of values), a single-type
///     cell shape the schema has no name for, single-type connectivity that
///     is not a whole number of cells (a multiple of the vertices per cell),
///     explicit cells with not as many vertex counts as cell types,
///     explicit coordinates under structured cells whose number of points
///     is not Dims[0] * Dims[1] * Dims[2], and uniform or rectilinear
///     coordinates with cells that are not structured (give the points of
///     such a partition as explicit coordinates; the Viskores extraction
///     does).
///
/// Every write checks these rules before it defines or puts anything, and
/// agrees on them among the MPI ranks. Every write therefore makes
/// collective MPI calls, refused or not: all ranks of the communicator must
/// call it, a rank without partitions included.
///
/// When a write (or ThrowIfAnyRankFailed / NegotiateWriteKind) throws, the
/// writer ends the current step itself, on every MPI rank: IsStepOpen()
/// returns false, EndStep() does nothing, and BeginStep() and Close() work
/// as usual. A write refused by the checks above leaves nothing in the
/// file, so its step is dropped (the file's steps are those written, and a
/// refused first step does not fix the schema). ADIOS2 cannot drop a step
/// once data has been put to it, so the step of a second write (rule 12)
/// is kept as the first write left it, and so is a step that fails after
/// the checks (on an ADIOS2 error, say), with whatever was put before the
/// failure. When that step
/// is the file's first, the schema was not written with it, so the file
/// cannot be continued: every later BeginStep() and write throws, on every
/// MPI rank, while Close() and the destructor still work. When the ADIOS2
/// engine cannot begin the step on some rank, the write throws on every
/// rank before anything is put, but the ranks' engines no longer agree on
/// the step, so the file cannot be continued either, and Close() and the
/// destructor do not close the engine (a collective close could wait
/// forever); ADIOS2 releases it, and the steps written before stay.
class FIDES_EXPORT FidesWriter
{
public:
  FidesWriter(const std::string& outputFile, const std::string& outputMode = "BP5");
#if FIDES_USE_MPI
  FidesWriter(const std::string& outputFile, MPI_Comm comm, const std::string& outputMode = "BP5");
#endif
  ~FidesWriter();

  /// Open a new step. Must be called before Write(), and not while a step
  /// is open. The engine's step is opened by the first write of the step
  /// that passes its checks, so a step without a write is not a step of the
  /// file.
  void BeginStep();

  /// What a rank is about to write in a step.
  enum class WriteKind
  {
    None,      ///< nothing: the rank has no partitions
    DataSet,   ///< Write(std::vector<PartitionInfo>)
    CellGrid,  ///< Write(std::vector<CellGridPartitionInfo>)
    Collection ///< WriteCollection
  };

  /// Agree with the other MPI ranks on what the current step writes
  /// (collective). The three write paths make different collective calls,
  /// so a rank that has nothing to write cannot pick one on its own: it
  /// gets the kind the other ranks write and must call the matching
  /// overload with no partitions. When no rank writes anything, it returns
  /// the kind fixed by the file's first step (None before it), so that a
  /// step without data takes the file's write path. Throws, on every rank,
  /// when ranks with data disagree, or when some ranks write a collection
  /// and others carry no items. A non-empty \c localError is reported as by
  /// ThrowIfAnyRankFailed, in the same collective call.
  /// Without MPI, or without a communicator, this rank is the only one and
  /// no collective call is made: it returns \c local, or the kind fixed by
  /// the file's first step when \c local is None, and throws a non-empty
  /// \c localError.
  WriteKind NegotiateWriteKind(WriteKind local, const std::string& localError = std::string());

  /// Throw on every MPI rank when any rank passes a non-empty
  /// \c localError (collective; without MPI, throws \c localError when it
  /// is not empty). Code that prepares partitions for a write can fail on
  /// one rank only; it reports the failure here, so that the other ranks
  /// throw too instead of waiting in a collective call. The lowest rank
  /// that failed throws its own message, and the others throw
  /// "MPI rank <r> failed: " followed by that message.
  void ThrowIfAnyRankFailed(const std::string& localError);

  /// Write partition data for the current step.
  /// BeginStep() must have been called first.
  void Write(const std::vector<PartitionInfo>& partitions);

  /// Write cellgrid partition data for the current step. A FidesWriter
  /// is single-kind: once one of the two Write overloads has been
  /// called, the other will throw to keep the schema consistent across
  /// steps. WriteCollection (below) further extends this to a third
  /// "collection" mode that cannot be mixed with either Write overload.
  ///
  /// The file describes the union of the structures (cell types, cell
  /// attributes, function spaces, array names and element types) of all
  /// partitions, on all MPI ranks, of the first step written. Partitions
  /// may differ in the cell types they have cells of, but where two have
  /// the same cell type or cell attribute they must define it the same way
  /// (rule 7). Each partition with cells becomes one block of every
  /// cell-grid variable, an empty one for the variables of a cell type it
  /// has no cells of, which only the BP5 and SST engines read back (rule
  /// 3). Partitions without cells are skipped. Under MPI this call is
  /// collective, and a rank without partitions must still call it. See
  /// "Write rules" above.
  void Write(const std::vector<CellGridPartitionInfo>& partitions);

  /// Write a multi-dataset (PDC) collection for the current step. Each
  /// item's partitions are written under the item name as an ADIOS2
  /// variable group prefix, and a single datasets[] schema (with the
  /// optional assembly tree) is emitted. \c assembly may be null. The
  /// collection path is single-kind: it cannot be mixed with either of
  /// the Write overloads on the same engine.
  ///
  /// An item holds data-set partitions or cell-grid partitions (see
  /// CollectionItem), and a collection may mix both kinds of items. A
  /// cell-grid item is written as Write(std::vector<CellGridPartitionInfo>)
  /// writes a cell grid, with its variables under the item name; the
  /// ADIOS2 attributes describing the structure of the cell-grid items are
  /// shared by all of them, and each item's schema entry lists its own cell
  /// types. Items with the same cell attribute on the same cell type must
  /// therefore define it identically (rule 7). Under MPI this call is
  /// collective, and a rank without partitions must still call it, with
  /// the same item names.
  ///
  /// File-size note: write-side array deduplication is not implemented.
  /// Each item's coordinates and cells are serialized to their own
  /// per-item ADIOS2 variables, so two items that share an identical
  /// mesh in memory still produce two copies on disk. If the items in
  /// a collection naturally share a mesh, expressing them as a single
  /// item carrying multiple fields will avoid the duplication; the
  /// PDC-of-mesh shape is intended for items whose coordinates and
  /// cells differ.
  void WriteCollection(const std::vector<CollectionItem>& items,
                       const AssemblyNode* assembly = nullptr);

  /// Close the current step. Must be called after Write() and before the next
  /// BeginStep() or Close(). Does nothing when a failed write already ended
  /// the step, and leaves no step in the file when nothing was written in
  /// it (to write a step without data, call a write with no partitions).
  void EndStep();

  /// Close the engine. EndStep() must have been called before Close() if a
  /// step is still open. The destructor closes the engine too, committing
  /// a step left open after a successful write; it never throws.
  void Close();

  /// Returns true if a step is currently open (BeginStep has been called but
  /// EndStep has not yet been called).
  bool IsStepOpen() const;

  /// Set a path to an ADIOS2 XML configuration file.
  /// Must be called before the first BeginStep().
  void SetAdiosConfigFile(const std::string& configFile);

  /// Set ADIOS2 engine parameters.
  /// Must be called before the first BeginStep().
  void SetEngineParameters(const std::map<std::string, std::string>& params);

  /// Set the current time value. If called before Write(), the time is written
  /// as a step-scoped ADIOS2 scalar variable named "time". A data-set field
  /// may be named "time" (its variable is "points/time" or "cells/time"); a
  /// cell-grid array written to the variable "time" is refused (see rule 6).
  /// With MPI, every rank must set the time of a step, or none (rule 11).
  void SetCurrentTime(double t);

  /// Set the field filter. Only fields whose names are in this set will be
  /// written. An empty set means "write no fields" (geometry only).
  /// Must be called before the first BeginStep().
  void SetWriteFields(const std::set<std::string>& fields);

  /// Set whether to write all fields. When true (the default), all fields are
  /// written regardless of any previous SetWriteFields filter. When false,
  /// no fields are written (geometry only).
  /// Must be called before the first BeginStep().
  void SetWriteAllFields(bool writeAll);

  /// Mark cell-grid attributes as static in the schema: the reader reads
  /// them once and reuses them for every later step. Only correct when the
  /// attributes and the partitions do not change between steps; the writer
  /// throws when the number of partitions changes. By default no attribute
  /// is static. Must be called before the first BeginStep().
  void SetStaticCellAttributes(const std::set<std::string>& attributeNames);

  /// Generate a Fides JSON schema string from PartitionInfo metadata,
  /// without writing any file. Useful for inspecting the data layout. The
  /// schema lists the fields of all partitions; throws when two partitions
  /// define a field differently.
  static std::string GenerateSchema(const std::vector<PartitionInfo>& partitions);

private:
  struct Impl;
  std::unique_ptr<Impl> PImpl;
};

} // namespace fides

#endif // fides_FidesWriter_H_
