## Added mechanism to select blocks by coordinate range

ADIOS lets you select which blocks you wish to read. We want Fides
to be able to select which blocks are useful and load only those.
This change adds a means to define a coordinate range and load
only those blocks that intersect that range.
Uniform, rectilinear, and explicit coordinate datasets are supported
when their coordinate metadata or coordinate arrays expose per-block
bounds without reading field arrays.
Rectilinear coordinates use ADIOS block min/max metadata when available
before falling back to coordinate-array reads.
