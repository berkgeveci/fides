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

The array types `xgc_coordinates`, `xgc_field`, `gtc_coordinates`,
`gtc_field` and `gx_coordinates`, the cell set types `xgc`, `gtc` and `gx` and
the top-level `number_of_planes` were removed; data models that use them fail
with a message that points to the replacement. `tests/test-xgc.json`,
`tests/test-gtc.json`, `tests/test-gx.json` and `examples/xgc/xgc-reader.json`
show the new form. The predefined XGC model generates it, and the
`Fides_Variable_Array_Types` attribute value `xgc_field` is still accepted.

The fusion types (`fides/xgc`, `fides/xgc_field_following`, `fides/gtc`,
`fides/gx`) are read only by the Viskores importer, `fides::ToViskores`.
Some inputs that it used to find by field name are now explicit values:
GTC's `num_planes` and `num_pts_per_plane` are cell set values, and XGC's
`Psi` field uses the coordinate system's `psi_values` array and `psi_x`
value. XGC's mesh rotation for field-following data now applies when the
partition has a field-following field.

`fides::IsFusionType` is now `fides::IsCustomType` (any type containing a
`/`), and `DataSetReader::GetCustomTypes()` lists the custom types of a data
model before anything is read, so that consumers which do not handle them can
refuse the data model. VTK does.
