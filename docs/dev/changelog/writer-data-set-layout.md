## Write unstructured partitions whose cells differ, or that have none

The data-set write path (`FidesWriter::Write` of `PartitionInfo`, data-set
collection items, and the `FidesDataSetWriter` wrappers) now writes the
cell layout of every partition, so that the blocks of each variable pair
with the partitions on read.

- **VTK:** a `vtkUnstructuredGrid` is now always written with the explicit
  layout (`cell_types`, `num_verts`, `connectivity`; data model
  `unstructured`), even when all its cells have one shape. Before, a
  partition whose cells all had one shape was written as single-type, with
  that shape in the schema, so a partition of tets next to one of hexes was
  refused, and so were tets in one step and hexes in the next, or tets next
  to a partition of mixed cells. These are now written, and read back as
  written. `VTK_VOXEL` and `VTK_PIXEL` cells are still written as
  `VTK_HEXAHEDRON` and `VTK_QUAD`. Files of grids whose cells have one shape
  are somewhat larger, since they store a type and a vertex count per cell.
- **Partitions with points but no cells** (a `vtkUnstructuredGrid`, a
  Viskores `CellSetSingleType` or `CellSetExplicit`, or a `PartitionInfo` of
  those cell types, without cells) are now written, with an empty block of
  each cell variable and cell field, and read back with their points and no
  cells. Before, they were refused (`PartitionInfo`, and VTK, which took
  such a grid for a single-type one without connectivity), or failed in the
  Viskores extraction (single-type). Only the BP5 and SST engines read
  empty blocks back, so with other engines such a write is refused, on
  every MPI rank, with a message saying to use BP5.
- **`vtkPolyData`:** a partition without cells of some kind (verts, lines,
  polys, strips) that other partitions have, or without any cells, put no
  block of those variables (or of its cell fields), so the blocks no longer
  lined up with the partitions and a partition read back another's cells or
  cell fields; the schema also listed only the kinds of the first partition
  on the lowest MPI rank, and cells of other kinds were left out of the
  file. The schema now lists the kinds of all partitions on all ranks in
  the first step written, and every partition writes a block of every kind
  in it, empty when it has none (BP5 and SST only; refused on other
  engines). A later step with cells of a kind the schema does not list is
  refused, instead of being left out of the file. Partitions that all have
  the same kinds of cells still work with BP4. On the read side, a
  `vtkPolyData` data set whose schema lists no kinds of cells (no
  partition had cells in the first step) reads back as `vtkPolyData`
  partitions with their points. A partition with cells of a kind that have
  no vertices put no block of that kind's connectivity; it now puts an
  empty one (BP5 and SST only), which keeps the blocks of the other
  partitions in place. Such cells still do not read back: the reader takes
  a kind whose connectivity is empty in a partition for absent, so the
  partition reads back without them, and with the values its cell fields
  have for them.
- A single-type cell set names its cell shape in the schema. Single-type
  partitions without cells take no part in it, but some partition must
  have cells in the first step written; otherwise the write is refused.
- The element types of the coordinates and of the connectivity (and of the
  `vtkPolyData` offsets) are those of the lowest MPI rank with such arrays
  in the first step (`int64` for a connectivity that no rank has then), and
  every rank defines the variables with them, a rank without data included.
  Every partition, on every rank and in every step, must have them: a write
  with another one is refused on every rank, before anything is written.
  The x, y and z coordinates of a rectilinear grid share one element type,
  and the cell types and vertex counts of explicit cells must be `uint8`
  and `int32` (VTK and Viskores give these). With VTK this concerns
  `vtkCellArray`, which stores its offsets and connectivity as 32-bit or
  64-bit integers, each cell array choosing for itself: unstructured grids
  or polydata whose cell arrays do not have the same storage in every
  partition, on every rank and in every step are refused (convert them to
  one storage first, with `vtkCellArray::ConvertTo64BitStorage`, say).
  Before, each rank took the
  element types from its first partition, and one without data took
  `double` coordinates and `int64` connectivity; an array of another
  element type was left out of the file without an error, so the blocks of
  the next partitions shifted onto the earlier ones on read, and cell types
  or vertex counts of another element type were written as the bytes of
  their values.
- A Viskores cell field without values (that of a partition without cells)
  is no longer dropped with a "skipping field" message.
