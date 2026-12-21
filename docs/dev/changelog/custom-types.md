## Custom types and partitioning replace the fusion data model types

Fides no longer has XGC, GTC or GX specific schema types. You describe these
models, and any other data that only one consumer understands, with two
generic features (`docs/dev/ir.md`, "Custom types and partitioning"):

- **Custom types.** `"array_type": "custom"` (coordinate system),
  `"cell_set_type": "custom"` (cell set) and a field's `"custom"` block name a
  namespaced type, such as `fides/xgc`, and list arrays and values that Fides
  passes into the IR unchanged. Arrays and values can be `"optional"`.
- **Partitioning.** A top-level `"partitioning"` of type `"unit_groups"`
  groups units (the ADIOS blocks of partitioned arrays, such as XGC planes)
  into partitions, with an `overlap` and a `wrap`. Basic arrays get a
  `distribution` (`"auto"`, `"shared"`, `"partitioned"`) and `extra_units`.
  The IR records each partition's `units` and each partitioned array's
  `values_units`.

**Existing XGC, GTC and GX JSON data models stop loading.** The array types
`xgc_coordinates`, `xgc_field`, `gtc_coordinates`, `gtc_field` and
`gx_coordinates`, the cell set types `xgc`, `gtc` and `gx` and the top-level
`number_of_planes` were removed; a data model that uses them fails when the
reader is built, with a message that points to the replacement. To convert
one:

- `number_of_planes` becomes a top-level `"partitioning"`: `{"type":
  "unit_groups", "count": <the old number_of_planes value object>,
  "group_size": <planes per partition>, "overlap": 1, "wrap": true}` for XGC.
- An `xgc_coordinates` array becomes `{"array_type": "custom", "name":
  "fides/xgc", "arrays": {"rz_values": <the old array as a basic array,
  "distribution": "shared">}, "values": {"is_cylindrical": ...}}`; the
  `xgc` cell set becomes `{"cell_set_type": "custom", "name": "fides/xgc",
  "arrays": {"connectivity": <the old cells array>}}`.
- `xgc_field` and `gtc_field` arrays become `basic` arrays; a partitioned
  data model splits those with a block per plane among the partitions
  (give them `"is_vector": "false"`: a 1 x N plane otherwise reads as one
  tuple in the IR; the Viskores importer reads an XGC point field as one
  value per mesh point either way).
  XGC's field-following `dpot` gets `"extra_units": 1` and a
  `fides/xgc_field_following` custom block with the mapping tables.
- GTC's `gtc_coordinates` and `gtc` cell set become `fides/gtc` custom types
  (arrays `x_values`, `y_values`, `z_values`; `igrid`, `index_shift`, and
  the values `num_planes`, `num_pts_per_plane`, which were fields, marked
  `"static": true` when they are written only in the first step), with the
  partitioning `{"type": "unit_groups", "count": {"source":
  "number_of_blocks", "data_source": ..., "variable": "x", "static": true},
  "group_size": "all"}` so that data written as several ADIOS blocks still
  reads as one mesh, and `"is_vector": "false"` on the 2-D arrays and
  fields. `BLOCK_SELECTION` `{0}` then selects the whole mesh and other ids
  are refused (they used to be ignored). GX's `gx_coordinates` and `gx`
  cell set become `fides/gx` custom types.

`tests/test-xgc.json`, `tests/test-gtc.json`, `tests/test-gx.json` and
`examples/xgc/xgc-reader.json` are complete examples of the new form, and
`docs/dev/ir.md` lists the arrays and values of each fusion type. Data
models made from file attributes need no change: the predefined XGC model
generates the new form, and the `Fides_Variable_Array_Types` attribute value
`xgc_field` is still accepted.

The fusion types (`fides/xgc`, `fides/xgc_field_following`, `fides/gtc`,
`fides/gx`) are read only by the Viskores importer, `fides::ToViskores`.
Some inputs that it used to find by field name are now explicit values:
GTC's `num_planes` and `num_pts_per_plane` are cell set values, and XGC's
`Psi` field uses the coordinate system's `psi_values` array and `psi_x`
value; the predefined XGC model has neither, so `ADD_PSI_FIELD` is refused
for it, with an error naming what is missing (`ADD_PSI_FIELD` is for XGC
only: GTC ignores it). XGC's mesh rotation for field-following data (half a plane) applies
when the data model declares a field-following field, as before, whether or
not that field is selected or in the step: the importer reads it from the
item's `custom_types`.

`fides::IsFusionType` is now `fides::IsCustomType` (any type containing a
`/`), and `DataSetReader::GetCustomTypes()` lists the custom types of a data
model before anything is read, so that consumers which do not handle them can
refuse the data model. VTK does.

Rules of the new features (`docs/dev/ir.md`):

- `"optional": true` covers only an array or value whose variable the source
  does not hold in the step the read is for (the selected step by random
  access, the current one step by step; any step for a static one, which
  step by step is kept from the first step that holds it on); any other
  failure to read it is an error, and a non-optional entry that cannot be
  read is always one.
- A `"static": true` array of a partitioned data model is read from the
  first step that holds it, whatever step is selected; with `"auto"`, it is
  partitioned when that step has a block per unit.
- A partitioning's `count` read from the data is read in the selected step
  and in the group read (`GROUP_SELECTION`, or each group of a file read as
  one item per group), so groups with different unit counts read right.
- A `BLOCK_SELECTION` id that is not a unit group is refused. A custom
  type's values are the same in every partition, and with a partitioning
  `BLOCK_SELECTION` does not apply to them.
- The Viskores importer refuses custom types it does not know, naming them,
  and a coordinate system and cell set of different types when either is a
  fusion type (`fides/xgc` coordinates with a `fides/gtc` cell set, or with a
  built-in one), naming both.
- Custom types and a partitioning may be used in the items of a
  `datasets[]` collection: each item reads its count, arrays and values
  under its name, and `BLOCK_SELECTION` or the item's entry in
  `DATASET_BLOCK_SELECTION` selects its unit groups. A `partitioning` next
  to `datasets[]`, which no item would use, is refused.
- A custom block on a wildcard field is refused when the reader is built.
- The Viskores importer checks the fusion arrays and values it reads (sizes
  of XGC point fields, connectivity and `psi_values`; GX sample counts,
  `nfp_values` and amplitude types; numeric values such as `periodic` and
  `is_cylindrical`, which a quoted JSON `"true"` used to turn into false)
  and refuses what does not fit, instead of reading out of bounds or
  passing Viskores a field of the wrong size.
- An unknown key in a `partitioning` or in a custom type (next to `name`,
  `arrays` and `values`) is refused when the data model is parsed: a
  misspelt `overlap` or `arrays` would otherwise silently do nothing.
- `ReadMetaData` without a group name, for a partitioned data model whose
  count is only in ADIOS groups, gives `NUMBER_OF_BLOCKS` 0 as it does for
  an ordinary model, instead of failing for the missing count.
- An empty `BLOCK_SELECTION` (or an empty entry of `DATASET_BLOCK_SELECTION`)
  gives the item no partitions, with or without a partitioning, as it does
  for built-in types; it is not taken for a missing array.
- A partitioned array honours `is_vector` as a shared one does, with the
  same default (`"auto"`): a partition of N x 3 blocks reads as N tuples of
  3 components with `"true"`, `"auto"` or without `is_vector`, instead of
  3N scalars. Units that are 1 x N slabs, such as XGC planes, need
  `"is_vector": "false"` to be scalars in the IR; the fixtures and the
  predefined XGC model (for every `xgc_field` variable) say so, and the
  Viskores importer reads an XGC point field as one value per mesh point
  whatever components the IR gives it. `DataSource::ReadMultiBlockVariable` has an overload that takes
  an `IsVector` (the ADIOS2 and Conduit sources implement it; the default
  implementation keeps the other overload's components, or makes scalars).
- With `"wrap": true`, an `overlap` that would make a unit group hold a unit
  twice, and `extra_units` that would make an array read past the group's
  first unit again, are refused with an error naming the largest allowed
  value (they used to read repeated units). `extra_units` on a
  `"distribution": "shared"` array is refused; on an `auto` array that turns
  out shared it is ignored.
- Every partition's `units` also records `overlap` (int64; 0 with a single
  group) and `wrap` (uint8), so a consumer can check how the groups fit
  together instead of assuming it. The Viskores importer refuses XGC data
  in several partitions unless the overlap is 1 and wrap is set (each
  partition holds the next one's first plane, and the last plane 0 again);
  it used to build overlapping or disconnected partitions.
- A `partitioning` is refused, when the reader is built, unless the
  coordinate system and the cell set are custom types (built-in ones read
  `BLOCK_SELECTION` as ADIOS block ids, so their points and cells would not
  come from the selected unit groups), and in a cell grid, also in the items
  of a `datasets[]` collection.
- Every item of the IR records the custom types its data model declares as
  `items/[i]/custom_types` (a list of strings, present only when there are
  some), including those of fields that were not selected or not read.
- A partitioning's `count` may be `{"source": "number_of_blocks",
  "data_source": ..., "variable": ..., "static": ...}`, the number of ADIOS
  blocks of a variable in the step read, and `"group_size": "all"` puts
  every unit in a single group. Together they read data written as several
  blocks as one partition, as GTC data was read before custom types.
