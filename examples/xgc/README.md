## XGC Example

There are two examples for XGC in this directory.
`xgc.cxx` which reads all data from files and `xgc-sst.cxx`
which reads the mesh and some data from file, while reading the 3d data using SST.

### JSON details
This section describes any details needed in the JSON that are unique to running with XGC.

#### Coordinate System
For `array_type`, use `xgc_coordinates`.

#### Cell Set
`cells` should describe the array for the connectivity of the triangles (nd_connect_list).
Fides connects each triangle vertex to the same vertex index on the adjacent physical plane.
The XGC `nextnode` array is a nearest-node field-line map, not mesh connectivity. Existing
JSON models may still contain `plane_connectivity`, but Fides ignores it.

Fides uses the compact Viskores `CellSetExtrude` representation for periodic,
non-periodic, and multi-block XGC data. This requires a Viskores implementation
with correct partition offsets and non-periodic reverse connectivity.

#### Fields
Some fields just save data for a single plane that is duplicated for all planes,
whereas some fields save data for each plane.
For these fields, the `array_type` should be set to `xgc_field`.

The perturbed potential `dpot` is stored on the real toroidal planes. To put it on the
field-following mesh, provide the XGC half-plane projection files as data sources and add
the following object to the `xgc_field` array:

```json
"field_following": {
  "forward_data_source": "ff_hdp_fwd",
  "reverse_data_source": "ff_hdp_rev"
}
```

The two sources normally refer to `xgc.ff_hdp_fwd.bp` and `xgc.ff_hdp_rev.bp`. Fides applies
their one-based `eindex` and `value` arrays to the bounding real planes, averages the two
projections, and places the result at the half-plane location. The predefined XGC model
configures this mapping automatically for `dpot` using the standard filenames.
When `xgc.mesh.bp` provides `delta_phi`, Fides also uses it for the toroidal coordinate
spacing. A stored simulation wedge is therefore left open and is not stretched or closed
as though its stored planes covered a full turn.

#### Plane insertion
Plane insertion remains unsupported. The field-following projection described above maps
existing `dpot` samples to half planes; it does not synthesize additional toroidal planes.
Requesting `PLANE_INSERTION` therefore still produces an error.

#### Number of Planes
Number of planes is needed by the cell set, coordinate system, and fields for XGC, 
so you will need to create a `number_of_planes` object in the JSON file.
Here is an example of how to specify the `number_of_planes`:

```
"number_of_planes": [
  {
    "source": "scalar",
    "data_source": "3d",
    "variable": "nphi",
    "planes_per_block": 4
  }
```

The source must be set to scalar. In this case, the data is stored in the nphi variable in the
data source named 3d.
There is an optional `planes_per_block` that can be set as well.
This determines how Fides handles blocks of XGC data.
The default value in Fides is 8 planes per block.
It is possible that each block has more than the set number of planes per block, if it does not
evenly divide the total number of planes.
In addition, each block has access to the first plane of the following block.
For example, with 4 planes and 2 planes per block, block 0 has access to planes 0, 1, and 2, 
while block 1 has access to planes 2, 3, and 0.
