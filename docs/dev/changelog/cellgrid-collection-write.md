## Write cell grids inside collections

`FidesWriter::WriteCollection` (and `FidesDataSetWriter::WriteCollection` for a
`vtkPartitionedDataSetCollection`) now accepts items made of `vtkCellGrid`
partitions, through the new `CollectionItem::CellGrids` member. Before, a
collection holding a cell grid was refused. An item holds either data-set
partitions or cell-grid partitions, and a collection can mix both kinds of
items.

A cell-grid item is written as a single cell grid is (see
`cellgrid-write-mpi.md`): its partitions, on all MPI ranks, share one
structure (the union of theirs, see `cellgrid-missing-cell-types.md`), and
every rank defines its variables, so a rank without data for it in the first
step can write it later. Its variables are written under the item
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
  which names the two ranks that differ;
- a cell-grid item without data on any rank in the first step is left out of
  the schema (and of the assembly), and one without data in a later step puts
  nothing and reads back with no partitions, unless it has a static attribute
  (`SetStaticCellAttributes`), in which case every rank must keep the number
  of partitions it had for the item in the first step (a rank without data
  then included), as for a single cell grid;
- as for a single cell grid, every rank must give the same names to
  `SetStaticCellAttributes` when the collection has a cell-grid item on any
  rank; otherwise the write is refused on every rank (a collection of data-set
  items only is not concerned).

These checks add a few entries per item to the reduction a collection write
already makes, and the first step's structure travels in the exchange of
schema bodies the write already made; a write makes no collective call more
than before, refused or not.

On the read side, `ReadMetaData` now reports the number of blocks of a
cell-grid item of a collection (it reported none), and a cell-grid file in
which a variable has a different number of blocks than the others is refused
with an error naming the variable. Blocks are paired with partitions by
position, so such a file used to read with arrays on the wrong partitions.

An array that a `vtkCellGrid` shares between cell types is now written under
each cell type that uses it: the role of a cell attribute on cell type `T`
names the variable `<item>/T/<array>` (`T/<array>` outside a collection) even
when `vtkCellGrid` places the array in the group of another cell type.
`vtkUnstructuredGridToCellGrid`, which ParaView's "Convert To Cell Grid" runs,
gives a grid with several cell types one array per cell- or point-data field,
shared by its cell types and placed in the group of just one of them, and which
one depends on hash order; a grid with one cell type has the array in that
type's group. The variable names, which the shared attributes
`<attribute>/<cell type>/<role>` hold, therefore differed between such grids,
and a collection with a hexahedra-only item next to an item with hexahedra and
tetrahedra (or a tetrahedra-only one, depending on hash order) was refused
because the items defined `<attribute>/<cell type>/values` differently. Now
they agree, and the names no longer depend on hash order.

This is a trade-off: a shared array is written, and read back, once per cell
type that uses it, and the grid read back holds a copy of it in each of those
cell types' groups instead of one shared array. For a converted grid, every
cell- and point-data field therefore takes as many times its size, in the file
and in memory after reading, as the grid has cell types: twice for a mesh of
hexahedra and tetrahedra, four times with wedges and pyramids too. This also
holds for a cell grid written outside a collection, whose partitions may now
lack cell types and must then name their arrays alike. Arrays outside the cell-type groups, such as the points, are
still written once. An array keeps its group when another array already has
its name in the cell type's group. The partitions of one cell grid, or of one
cell-grid item, need not have the same cell types (see
`cellgrid-missing-cell-types.md`).
