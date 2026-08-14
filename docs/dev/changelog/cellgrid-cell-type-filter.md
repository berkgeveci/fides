## Filter a cell_grid to specific cell types

Fides `cell_grid` schemas now accept an optional `cell_types` array in the
`cell_grid` body. When present, only the listed cell types are built and
associated with the dataset (assuming, of course, the cell types are actually
present in the source's global `cell_types`). When the "cell_types" array is
absent, all cell types are built (as before).

Combined with a multi-dataset (`datasets[]`) schema, this lets a single source
that contains several cell types be read into, for example, a
`vtkPartitionedDataSetCollection` with one single-type cell grid per item.
