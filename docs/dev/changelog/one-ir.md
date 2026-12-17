## One IR for every data model

The regular data model (`coordinate_system`, `cell_set`, `fields`) now gives
its data sets in the tack layout's IR, so every data set's partition is a
`geometry`, a list of `cells` entries and `fields` in spaces (`ir.md`, "Data
sets"; `tack-layout.md`, "The IR"). Uniform, rectilinear and composite
coordinates are the `uniform`, `cartesian` and `soa` descriptors (a uniform
origin is the partition's own); structured cells a structured entry,
single-type cells an entry of one shape, explicit cells a `mixed` entry with
offsets instead of counts, polydata an entry for each kind (`poly_vertex`,
`polyline`, `polygon`, `triangle_strip`); point data `H1` of order 1, cell
data `L2` of order 0, field data `whole_dataset`; `vtkGhostType` the points'
and cells' `ghosts`.

`fides::ToViskores`, `fides::FromViskores` and `fides::io::DataSetWriter`
read and write this IR; the files written are unchanged. The fusion types and
cell grids keep their own IR. This changes the IR (not released yet): code
reading `coordinate_system`, `cell_set` or a field's `association` of a data
set must read the new keys.
