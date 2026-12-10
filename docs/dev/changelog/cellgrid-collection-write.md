## Write cell grids inside collections

`FidesWriter::WriteCollection` (and `FidesDataSetWriter::WriteCollection` for a
`vtkPartitionedDataSetCollection`) now accepts items made of `vtkCellGrid`
partitions, through the new `CollectionItem::CellGrids` member. Before, a
collection holding a cell grid was refused. An item holds either data-set
partitions or cell-grid partitions, and a collection can mix both kinds of
items.

A cell-grid item is written as a single cell grid is (see
`cellgrid-write-mpi.md`): its partitions, on all MPI ranks, share one
structure, and every rank defines its variables, so a rank without data for it
in the first step can write it later. Its variables are written under the item
name (`<item>/<group>/<array>`). The ADIOS2 attributes that describe a cell
grid's structure (`cell_types`, `<cell type>/shape`, `<attribute>/...` and
`<attribute>/<cell type>/...`) stay file-scope and unprefixed, as the reader
expects them, and are shared by all cell-grid items; the file's `cell_types`
lists the cell types of all of them, and each item's `cell_grid` schema entry
lists its own as a `cell_types` filter. Two cell-grid items that have the same
cell attribute on the same cell type must therefore define it identically
(function space, basis, order, DOF sharing, array names, offset, blanked), and
an item may not lack a key another item defines for a cell attribute and cell
type it also has. The writer refuses such a collection in its first step,
naming the two items and the key.

The step rules of `writer-step-rules.md` apply to cell-grid items as to
data-set items, item by item:

- an item holds one kind on all ranks, and keeps the kind it had in the first
  step written (the schema names each item a data set or a cell grid); a rank
  that passes both data-set and cell-grid partitions for one item is refused;
- a cell-grid item keeps the structure of its first step; ranks that disagree
  on it in the first step are refused on every rank with the same message,
  which names the lowest rank with data and the lowest rank that differs;
- a cell-grid item without data on any rank in the first step is left out of
  the schema (and of the assembly), and one without data in a later step puts
  nothing and reads back with no partitions, unless it has a static attribute
  (`SetStaticCellAttributes`), in which case every rank must keep the number
  of partitions it had for the item in the first step (a rank without data
  then included), as for a single cell grid.

These checks add a few entries per item to the reduction a collection write
already makes, and the first step's structure travels in the exchange of
schema bodies the write already made; a write makes no collective call more
than before, refused or not.

On the read side, `ReadMetaData` now reports the number of blocks of a
cell-grid item of a collection (it reported none), and a cell-grid file in
which a variable has a different number of blocks than the others is refused
with an error naming the variable. Blocks are paired with partitions by
position, so such a file used to read with arrays on the wrong partitions.
