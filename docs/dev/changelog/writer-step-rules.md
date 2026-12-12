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
  read. Every rank must pass the same assembly, or none: the file kept
  that of one rank, which one depending on the engine (with BP5 an assembly
  passed on rank 0 only was lost).
- The first step fixes the kind of the file, the names and order of the
  collection items, and their structure (coordinate and cell types of a data
  set and the shape of the cells of a single-type cell set, the structure of
  a cell grid; for the kinds of polydata cells, the element types of the
  arrays and the fields of a data set, see `writer-data-set-layout.md` and
  `writer-data-set-fields.md`). A later step without data on any rank
  follows the file's write path.
- Every rank defines the variables of a data set (or a data-set collection
  item) in its first step, a rank without data for it then included, with
  the element types and fields agreed among the ranks; such a rank can
  write data for it in a later step. Before, each rank defined the
  variables of its own fields, coordinates and cells in the first step, so
  such data was left out of the file without an error (the rank's fields,
  and coordinates or cell arrays of an element type other than the
  default).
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
- A step takes one write. A second `Write` or `WriteCollection` in a step
  is refused; it used to put a second set of blocks to the variables of the
  first, which the reader cannot pair with the partitions.
- The arrays of a data set partition are checked with the rest: an array or
  a field with values but no data buffer, explicit coordinates that do not
  have 3 components, a field with values that does not have one per point
  (or cell) of its partition, and a single-type cell shape the schema has
  no name for are refused before anything is written. Before, an array
  without a buffer was left out of the file without an error or failed in
  ADIOS2 after the step had started, a field was put with as many values as
  the partition has points or cells whatever its length, and an unknown
  cell shape through `Write` left a step without a schema in the file.
- A collection of uniform, rectilinear or structured items written with an
  engine that defers puts to the end of the step (BP4) got the dimensions,
  origins and spacings of its last item for all of them. Each item now gets
  its own.
- A refused write throws on every MPI rank, with the message of the lowest
  rank that failed. This includes failures that only one rank can see, such
  as a VTK or Viskores extraction error, which used to leave the other ranks
  waiting in a collective call. `FidesWriter::ThrowIfAnyRankFailed` reports
  such a failure, and `FidesWriter::NegotiateWriteKind` takes one too.
- The same rules apply without MPI; no check depends on an MPI build any
  more.
- The MPI ranks agree on the checks of a write with reductions
  (`MPI_Allreduce`), so what a rank sends and receives for them does not
  grow with the number of ranks. This is the planning of a write only:
  laying out the blocks of a data set still reduces vectors with an entry
  per rank, as before, and a collection's first step gathers the schema
  text of its items.
- The ranks must pass the same assembly to `WriteCollection`, or none, and
  give the same names to `SetStaticCellAttributes`; both are compared by a
  hash and refused when they differ. Each rank writes the schema with its
  own, and which rank's the file kept depended on the engine.
- Uniform or rectilinear coordinates with cells that are not structured
  (single-type, explicit or polydata) are refused before anything is
  written. The file has no variables for such cells: they used to be left
  out of the file without an error. The Viskores extraction now writes the
  points of such a data set (image data run through `Tetrahedralize`, say)
  as explicit coordinates, so it is written with its cells.
- Steps without data, partitions without cells and the other cases that
  need empty blocks are written with the BP5 and SST engines only. BP4
  cannot read them back; the other engines (Inline among them) have not
  been checked, and are refused like BP4.
