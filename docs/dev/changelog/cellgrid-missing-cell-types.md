## Write cell grids whose partitions lack some cell types

The cell-grid write path (`FidesWriter::Write` of `CellGridPartitionInfo`,
cell-grid collection items, and the `FidesDataSetWriter` wrappers) now accepts
partitions that do not all have cells of every cell type, e.g. a mesh of
hexahedra and tetrahedra of which one rank holds only tetrahedra. Before, the
partitions of a cell grid, or of a cell-grid collection item, had to have the
same cell types, on all MPI ranks. A partition may leave a cell type out, or
register it without cells.

- The structure written to the file is the union over all partitions and MPI
  ranks of the first step written. Where two partitions have the same cell
  type or cell attribute, they must still define it the same way, and all
  partitions must use the same shape attribute; the error names the two
  partitions, or the two MPI ranks, that differ, and is the same on every
  rank.
- Every partition still writes one block of every variable, so a partition
  without cells of a cell type writes empty blocks of that type's variables.
  Only the BP5 and SST engines read empty blocks back, so with any other
  engine (BP4) such a write is refused, with a message saying to use BP5. The
  check uses the engine that was opened, so it also applies when an ADIOS2 XML
  file picks the engine. Writes in which every partition has cells of every
  cell type work with BP4 as before.
- A partition with cells of a cell type must have data in every role of that
  type. A partition without cells of any cell type is skipped, as before.
- A later step may leave out cell types of the first step written, but cannot
  add cell types, cell attributes or variables.
- With a static attribute (`SetStaticCellAttributes`), each partition must
  keep the cell types it had cells of in the first step written, neither
  gaining nor losing one: the reader reuses the static arrays of the first
  step for each partition and cell type, so a partition that gained a cell
  type would read back without its cells. Such a step is refused, naming the
  partition and its cell types in both steps.
- A cell type registered without cells must be defined as the partitions with
  cells of it define it (every cell attribute and array name); the error for
  partitions that differ says when one of them has no cells of the cell type.
- In the first step, the MPI ranks compare a hash of their structures in the
  reduction a write already made. When all ranks with data have the same
  structure, a write makes no collective call more than before; when they
  differ, every rank sends its structure to the others (for a collection, in
  the exchange of schema bodies it already made), and with an engine other
  than BP5 or SST the ranks agree once more on whether a rank needs empty
  blocks.

On the read side, a cell type whose variables have an empty block in a
partition is left out of that partition, with its per-cell-type attribute
information (this was already so for files of other writers). A cell type
registered without cells and one not registered at all are written the same
way, so both read back as not registered.

Error messages of the cell-grid structure checks changed: a structure that
differs between MPI ranks is now reported with the same message on every rank
(`... differs between MPI rank <a> and rank <b>: ...`), without the
`MPI rank <r> failed: ` prefix on the other ranks.

The reader also no longer throws (`Unknown backend in DataContainer`) when a
file with several groups is read with a data model of one data set and without
`GROUP_SELECTION`, which reads every group as an item of a collection.
