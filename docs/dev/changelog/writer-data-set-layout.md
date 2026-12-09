## Write unstructured partitions with points but no cells

The data-set write path (`FidesWriter::Write` of `PartitionInfo`, data-set
collection items, and the `FidesDataSetWriter` wrappers) now writes the
cell layout of every partition, so that the blocks of each variable pair
with the partitions on read.

- **Partitions with points but no cells** (a Viskores `CellSetSingleType`
  or `CellSetExplicit`, or a `PartitionInfo` of those cell types, without
  cells) are now written, with an empty block of each cell variable and
  cell field, and read back with their points and no cells. Before, they
  were refused (`PartitionInfo`), or failed in the Viskores extraction
  (single-type). Only the BP5 and SST engines read empty blocks back, so
  with other engines such a write is refused, on every MPI rank, with a
  message saying to use BP5.
- A single-type cell set names its cell shape in the schema. Single-type
  partitions without cells take no part in it, but some partition must
  have cells in the first step written; otherwise the write is refused.
- The element type of the connectivity is that of the lowest MPI rank with
  cells in the first step. Before, each rank took it from its first
  partition, and one without cells took `int64`, so connectivity of another
  element type was left out of the file without an error.
- A Viskores cell field without values (that of a partition without cells)
  is no longer dropped with a "skipping field" message.
