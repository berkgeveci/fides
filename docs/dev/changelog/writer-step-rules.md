## State and enforce the writer's step rules

`FidesWriter` (and `FidesDataSetWriter`) now follow one set of rules about
steps without data, stated under "Write rules" in `FidesWriter.h`, and check
them all at the top of each write, before anything is defined or put. A
*target* is the partitioned dataset of `Write`, or an item of
`WriteCollection`.

- A target may have no data on any MPI rank in a step after the first. The
  writer then puts none of its variables in that step, and the reader returns
  it with no partitions, by streaming and by random access. Before, such a
  step failed in various ways depending on the write path (for example "All
  ranks must have the same CoordType and CellType", or a cell-grid step of
  an empty rank sent down the data-set path). With engines other than BP5
  and SST, a step that would hold no variable at all is refused (ADIOS2
  cannot read such a BP4 step back; a step with a time value or another
  item's data is fine).
- A cell grid with any static attribute keeps, on every rank, the partition
  count of its first step: the reader reuses static attributes by block
  index. It therefore cannot be empty in a later step either.
- A partition has data when it has a point (data sets) or a cell (cell
  grids); partitions without data are dropped.
- A first step without data is refused, since the schema is written from it.
  A collection item without data in the first step is left out of the schema
  and refused if it gets data later; the assembly's references to it are
  dropped (with a note on `std::cerr`), since the reader refuses an assembly
  that names an item missing from the schema. The rest of the assembly must
  pass the reader's other checks (valid node names other than the reader's
  own `__fides_auto_names`, and items of the collection, each at most once
  per node); before, such an assembly was written and the file could not be
  read.
- The first step fixes the kind of the file, the names and order of the
  collection items, and their structure (coordinate and cell types of a data
  set and the shape of the cells of a single-type cell set, the structure of
  a cell grid). A later step without data on any rank follows the file's
  write path.
- A rank without data for a data set (or a data-set collection item) in its
  first step is refused when it has data for it in a later step. Each rank
  defines the variables of its own fields, coordinates and cells in the
  first step, so such data used to be left out of the file without an error
  (the rank's fields, and coordinates or cell arrays of an element type
  other than the default).
- The time of a step (`SetCurrentTime`) must be set on every MPI rank or on
  none; a step with a time on some ranks only is refused.
- A collection item name must not be empty, nor have a `/` (the reader
  accepts any non-empty name; an item's variables are `<item>/<variable>`,
  so with a `/` in item names two items could write one variable). Two
  fields of one association with one name in a partition are refused, and
  so is, in a step with a time, a cell grid with an array written to the
  variable `time` (an array `time` without a group). Such writes used to
  fail in ADIOS2 after the step had started, or to write a file the reader
  refuses.
- A refused write throws on every MPI rank, with the message of the lowest
  rank that failed. This includes failures that only one rank can see, such
  as a VTK or Viskores extraction error, which used to leave the other ranks
  waiting in a collective call. `FidesWriter::ThrowIfAnyRankFailed` reports
  such a failure, and `FidesWriter::NegotiateWriteKind` takes one too.
- The same rules apply without MPI; no check depends on an MPI build any
  more.
- The MPI ranks agree on a write with reductions (`MPI_Allreduce`), so what
  a rank sends and receives for it does not grow with the number of ranks.

Not checked, and not changed here: for data sets, the writer does not compare
the fields or the element types of the coordinate and cell arrays between
partitions, ranks or steps. Each rank defines its variables from its first
partition with data in the first step, and what differs from it (a field it
does not have or that appears later, an array of another element type,
polydata cells of a kind no rank had in the first step) may be left out of
the file without an error. Cell grids are not affected.
