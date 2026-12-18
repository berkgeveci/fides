## XGC Example

There are two examples for XGC in this directory.
`xgc.cxx` which reads all data from files and `xgc-sst.cxx`
which reads the mesh and some data from file, while reading the 3d data using SST.

XGC data is read only by the Viskores importer (`fides::ToViskores`). The data model
describes it with Fides's generic custom types and partitioning (see "Custom types and
partitioning" in `docs/dev/ir.md`): Fides reads the arrays, and the importer builds the
mesh. VTK and ParaView refuse these data models. `xgc-reader.json` is a complete example.

### JSON details

#### Partitioning
XGC writes one ADIOS block per toroidal plane. A `partitioning` of type `unit_groups`
groups the planes into partitions:

```json
"partitioning": {
  "type": "unit_groups",
  "count": { "source": "scalar", "data_source": "3d", "variable": "nphi" },
  "group_size": 2,
  "overlap": 1,
  "wrap": true
}
```

`count` is the number of planes. There are `count / group_size` partitions (at least one),
and a partition has one more plane when `group_size` does not divide the number of planes.
With `"overlap": 1` each partition also holds the first plane of the next one, and with
`"wrap": true` the last partition holds plane 0 again. For example, with 4 planes and a
`group_size` of 2, partition 0 holds planes 0, 1 and 2, and partition 1 holds planes 2, 3
and 0. A single partition holds every plane. The Viskores importer drops the last plane 0
again when the data is not periodic.

#### Coordinate System
A custom coordinate system named `fides/xgc`, with the RZ plane as the array `rz_values`
(`"distribution": "shared"`: every partition uses the same plane) and the value
`is_cylindrical`. The optional value `delta_phi` (the toroidal spacing, from
`xgc.mesh.bp`) sets the planes of a full turn: a stored simulation wedge is left open and
is not stretched or closed as though its stored planes covered a full turn. For the `Psi`
field (`ADD_PSI_FIELD`), add the one-plane array `psi_values` and the value `psi_x`.

#### Cell Set
A custom cell set named `fides/xgc`, with the triangles of one plane (`nd_connect_list`)
as the array `connectivity` and the value `periodic`. The importer connects each triangle
vertex to the same vertex index on the adjacent physical plane. The XGC `nextnode` array is
a nearest-node field-line map, not mesh connectivity.

The importer uses the compact Viskores `CellSetExtrude` representation for periodic,
non-periodic, and multi-partition XGC data. This requires a Viskores implementation
with correct partition offsets and non-periodic reverse connectivity.

#### Fields
Fields are plain `basic` arrays. A variable with one ADIOS block per plane is split among
the partitions (give it `"is_vector": "false"`: a 1 x N plane otherwise reads as one
tuple of N components in the IR, though the Viskores importer takes an XGC point field for
one value per mesh point either way); any other (data for a single plane, such as `psi` or `pot0`) is
shared by all of them, and the importer repeats a one-plane point field for every plane.

The perturbed potential `dpot` is stored on the real toroidal planes. To put it on the
field-following mesh, provide the XGC half-plane projection files as data sources, read
one more plane per partition, and attach the mapping tables in a custom block:

```json
{
  "name": "dpot", "association": "points",
  "array": { "array_type": "basic", "data_source": "3d", "variable": "dpot", "is_vector": "false",
             "extra_units": 1 },
  "custom": {
    "name": "fides/xgc_field_following",
    "arrays": {
      "forward_indices": { "array_type": "basic", "data_source": "ff_hdp_fwd", "variable": "eindex", "static": true, "is_vector": "false", "distribution": "shared" },
      "forward_weights": { "array_type": "basic", "data_source": "ff_hdp_fwd", "variable": "value", "static": true, "is_vector": "false", "distribution": "shared" },
      "reverse_indices": { "array_type": "basic", "data_source": "ff_hdp_rev", "variable": "eindex", "static": true, "is_vector": "false", "distribution": "shared" },
      "reverse_weights": { "array_type": "basic", "data_source": "ff_hdp_rev", "variable": "value", "static": true, "is_vector": "false", "distribution": "shared" }
    }
  }
}
```

The two sources normally refer to `xgc.ff_hdp_fwd.bp` and `xgc.ff_hdp_rev.bp`. The importer
applies their one-based `eindex` and `value` arrays to the bounding real planes, averages the
two projections, places the result at the half-plane location, and rotates the mesh by half
a plane. The predefined XGC model configures this mapping automatically for `dpot` using the
standard filenames.

#### Plane insertion
Plane insertion remains unsupported. The field-following projection described above maps
existing `dpot` samples to half planes; it does not synthesize additional toroidal planes.
Requesting `PLANE_INSERTION` therefore still produces an error from `fides::ToViskores`.
