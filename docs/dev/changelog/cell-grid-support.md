## Reading vtkCellGrid data

Fides can now read `vtkCellGrid` datasets — the discontinuous-Galerkin /
higher-order finite-element data model from VTK. A new top-level data
model, selected by the `cell_grid` key in the JSON, sits alongside the
traditional dataset model and produces `vtkCellGrid` partitions instead
of coordinate-system / cell-set / field datasets. It works with both the
ADIOS2 and Conduit backends, supports multiple blocks, and streams over
BP5 steps.

### A minimal schema

```json
{
  "cell_grid": {
    "data_sources": [
      { "name": "source", "filename_mode": "input" }
    ],
    "cell_attributes": [
      { "name": "shape",   "data_source": "source", "static": true },
      { "name": "scalar0", "data_source": "source" }
    ]
  }
}
```

The `data_sources` block is the same as in the traditional model. What is
strikingly different is `cell_attributes`: each entry carries only an
attribute **name**, the **data source** to read it from, and an optional
caching policy (described below). There is no coordinate system, no cell
set, no field list, and no variable-to-structure mapping anywhere in the
schema.

### Why so little lives in the schema

If you are used to the traditional dataset model, this will look
incomplete. In that model the schema does real interpretive work: it
tells Fides which variable holds the coordinates, which holds the
connectivity, what cell shape to assume, and whether each field is
point- or cell-associated. That information is required because a generic
simulation file is just a bag of named arrays — the mapping from those
arrays to a VTK/Viskores dataset is ambiguous, and only the user knows
what it should be.

A `vtkCellGrid` is the opposite situation. Its structure is intrinsic to
the finite-element discretization: the set of cell types, and for each
attribute the function space, basis, polynomial order, degree-of-freedom
sharing, and the value/connectivity arrays that realize it. The producer
(VTK's cell-grid writer, or the reference converter) knows all of this
authoritatively and writes it next to the data as data-source metadata —
ADIOS2 attributes, or the equivalent Conduit node paths. There is no
interpretation freedom left for a user to express. So rather than make
you restate that structure in JSON — where it would be verbose,
error-prone, and able to silently drift out of agreement with the file —
Fides discovers it from the data source at read time.

Concretely, for each attribute named in the schema the reader pulls the
following from the source itself:

- **Global:** `cell_types` (the list of cell-type names) and, per cell
  type, `<cellType>/shape` (the VTK shape, e.g. `vtkDGHex`).
- **Per attribute:** `<name>/space`, `<name>/components`, and
  `<name>/is_shape` (whether this attribute is the geometry/shape).
- **Per (attribute, cell type):** `<name>/<cellType>/function_space`,
  `/basis`, `/order`, `/dof_sharing`, and the `/values` and
  `/connectivity` entries. The latter two are variable-name strings
  (e.g. `coordinates/dg points`) that the reader splits on the first
  `/` into the cell-grid attribute group and the array within it.

This keeps the file self-describing and self-consistent: the same source
that holds the arrays also holds the structure that gives them meaning,
so there is exactly one source of truth. It also means the schema's
`cell_attributes` array is essentially just a **selection list** — you
name the attributes you want surfaced; everything about how to assemble
them comes from the data.

### Caching static attributes across steps

The one piece of policy the schema does carry — because it cannot be
derived from the data — is whether an attribute's arrays change between
steps. Geometry and topology are typically fixed while field values vary,
so re-reading them every step is wasteful.

- `"static": true` caches both the values and the connectivity for an
  attribute and reuses them on later reads.
- `"static_values": true` / `"static_connectivity": true` control the two
  independently, so you can freeze the connectivity (fixed by the
  function space) while the values change each step. An explicit per-role
  key overrides the `static` shorthand.

The geometry/shape attribute is the usual candidate to mark `static`.
