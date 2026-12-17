## The tack layout: geometry, cells and fields

A schema body with `geometry`, `cells` and `fields` now describes a data set
the way Tack does: the geometry is an `H1` field (its values at order 1 are the
points), `cells` is a list of entries (a structured grid, VTK's mixed cells,
or blocks of one shape each), and every field lives in a space (`H1`, `L2`,
`points`, `cells`) with an order, a basis and units. It describes regular and
finite-element data alike. See `docs/dev/tack-layout.md`.

The schema holds what stays the same from run to run. What changes is in the
data, and the schema points to it with `{"attribute": "path"}`: a block list,
an order, a field's description, a list of variable names. The attributes may
be ADIOS2 attributes (flattened, path-named) or paths in a Conduit node, and
they are read with the data, so they may change from step to step.

Wherever an array is expected, the schema (or the data) may give a variable,
one variable per cell entry, a `{block}` template, or an array descriptor
(`soa`, `constant`, `counting`, `uniform`, `cartesian`, `view`, `strided`,
`permutation`, `concatenate`) that the IR keeps as a descriptor.
`fides::IsArrayDescriptor` and `fides::MaterializeArray` (`Data.materialize`
in Python) let a consumer compute a descriptor's values. A `uniform`
descriptor takes a `start`, so a partition's points follow from the whole
grid's origin.

Named sets (`sets`) give points by id, or cells and faces per cell entry by the
cell's index in its entry, a face by its cell and local face, in VTK's or CGNS's
face numbering, as boundary conditions are kept.

Cells and points may carry ghost marks and global ids: a cell entry's
`ghosts` and `global_ids` are its cells', the geometry's its points'.

A part marked `"static": true` (the geometry, a cell entry, a field, a set) is
read once and kept, so a stream may write its mesh in the first step only.

Named bases: a solver's nodes defined once in `bases` (often a small file the
solver ships) and named by a space's `nodes`, read once, with an identity a
space may check. A pointer may name the data source its attributes are in
(`{"attribute": "path", "data_source": "name"}`).

An `L2` field's values and an `H1` dof table's rows are checked against the
cells' shapes and orders.

Block-structured AMR: a cell entry of `boxes` (cell indices, `hi` inclusive, a
level each, `ghost_layers`) and a `hierarchy` with the refinement ratios. A
field's values are every box's end to end, one array a block, with offsets the
IR computes from the boxes; components may be blocked a box at a time
(AMReX's). The item's `hierarchy` has every block's boxes.

Octree forests: a structured grid of roots `refined` into octrees, every node
stored in pre-order as its tree, level and Morton key, with cell data one
value a node and an optional `hidden` mask.

Cells of one kind and any size (`poly_vertex`, `polyline`, `polygon`,
`triangle_strip`, with offsets), so vtkPolyData is an entry of each kind; and
whole-data-set fields (`whole_dataset`, VTK's field data).

The IR of such a body has `geometry`, `cells` and `fields` with `space`
instead of `coordinate_system`, `cell_set` and `association`. VTK's reader,
`fides::ToViskores` and the writer do not read it yet.
