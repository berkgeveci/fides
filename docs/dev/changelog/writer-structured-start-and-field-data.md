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
