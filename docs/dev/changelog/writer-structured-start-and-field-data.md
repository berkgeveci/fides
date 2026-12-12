## The writer keeps structured extents, writes whole-dataset fields, and checks more sizes

### Block start of rectilinear and curvilinear grids

The writer put the global index of each block's first point (the `start`
of a structured cell set) only for uniform grids. It now writes it for
structured cells over rectilinear and over explicit (`array`) points too,
in a variable `start` (`<item>/start` in a collection) that the schema
names as `cell_set.start`, so multi-block rectilinear and curvilinear grids
read back with their extents. Every MPI rank defines `start` with the other
variables of the data set, a rank without data included, as it does for
`dims`. Readers that predate it ignore `cell_set.start`, and files written
without it read as before: every block starts at zero.

### Whole-dataset fields

Fields with the association `whole_dataset` were dropped by the writer.
They are now written as field data: the schema lists them with the
association `field_data`, and each is written to the variable
`field_data/<name>` (`<item>/field_data/<name>` in a collection), next to
`points/<name>` and `cells/<name>`, with one block per partition of any
length and number of components. They follow the rules of point and cell
fields: a field has one element type and number of components on every
partition, MPI rank and step; the field filter (`SetWriteFields`) applies;
a partition without a whole-dataset field that other partitions have puts
an empty block of it (BP5 and SST only; with other engines such a write is
refused) and reads back without it; and a later step cannot add one.
`cellgrid` fields still have no place in a data set and are not written.

The reader does not take a variable under `field_data/` for the data set of
a group when the file has the same variable without the prefix, as it
already did for `points/` and `cells/`, so a whole-dataset field named
`coordinates` does not make `GetGroupNames` report a group `field_data`.

### More sizes checked before writing

The writer refuses, before it writes anything and on every MPI rank, two
more partitions whose arrays do not match their mesh: single-type
connectivity whose length is not a multiple of the vertices per cell, and
explicit (`array`) points under structured cells whose number is not
`dims[0] * dims[1] * dims[2]`. Both used to be written, and read back as a
partition whose cells or points did not match its arrays.
