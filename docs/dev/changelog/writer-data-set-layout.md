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
  those cell types, without cells) are now written, with an empty block of each cell variable and
  cell field, and read back with their points and no cells. Before, they
  were refused (`PartitionInfo`, and VTK, which took such a grid for a
  single-type one without connectivity), or failed in the Viskores
  extraction (single-type). Only the BP5 and SST engines read empty blocks back, so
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
