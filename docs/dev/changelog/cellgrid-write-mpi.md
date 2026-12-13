## Make cell-grid writes MPI-safe, and opt in to static cell attributes

The cell-grid write path (`FidesWriter::Write` with `CellGridPartitionInfo`,
or `FidesDataSetWriter::Write` with a `vtkPartitionedDataSet` of
`vtkCellGrid`s) now:

- checks that all partitions share one structure (cell types, cell attributes,
  function spaces, array names and element types), across partitions, MPI
  ranks and steps, and fails on every rank together when they do not. Cell
  types and attributes are compared by name, not in the order the grid lists
  them, so a grid and its copy (which can list them differently) match;
- skips partitions without data, and rejects a partition that has no cells of
  one of its registered cell types. Each variable is written as one block per
  partition and ADIOS2 cannot read empty blocks back;
- defines the attributes and variables on every MPI rank from the agreed
  structure. A rank without partitions (including rank 0) no longer drops the
  schema, and a rank that only gets data in a later step can write it;
- applies `SetWriteFields` to cell attributes (the shape attribute is always
  written);
- throws when a Put targets a variable that was not defined with the array's
  element type, instead of silently leaving the variable a block short.

Cell attributes are no longer marked `"static": true` by default, since the
writer cannot know that the shape does not change between steps. The old
default made a deforming mesh, or a changing number of partitions, read back
with the first step's shape. Use the new
`FidesWriter::SetStaticCellAttributes` /
`FidesDataSetWriter::SetStaticCellAttributes` to opt in when the attributes
and partitions are fixed; the writer then checks that the number of partitions
does not change.

`FidesWriter::NegotiateWriteKind` lets MPI ranks agree on which write path a
step takes. `FidesDataSetWriter::Write` uses it, so a rank without partitions
follows the cell-grid path when the other ranks write cell grids.

Also fixed in `WriteCollection`:

- the collection schema is built from what the ranks agreed on, so an item
  without data on the rank that defines the schema is no longer left out;
- collection writes now store the `time` variable their schema refers to.

Collections whose items are `vtkCellGrid`s are covered in
`cellgrid-collection-write.md`.
