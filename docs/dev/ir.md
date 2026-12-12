# The Fides intermediate representation (IR)

Status: contract. This document is the authoritative description of the
node layout that `fides::OutputBuilder` (`fides/OutputBuilder.h`) holds.
Producers (the reader's data-model layer, backend extractors on the write
side) and consumers (backend builders, the writer) code against it.
Changing a key here is an API change and needs a changelog entry.

## Principles

1. A user who understands the JSON data model understands the IR.
   `cell_set/type: "single_type"` means the same thing in both.
2. The reader's output and the writer's input are structurally
   identical: a tree of partitions with concrete buffers, not a graph of
   token references.
3. Every array is bound zero-copy. The IR never copies bulk data.
4. Anything master's ADIOS2 wire format can express is representable, so
   a file written by Fides round-trips through the IR byte-identically.

## The API between Fides and its consumers

The IR is a Conduit tree, but the API between Fides and the code that
produces or consumes it (VTK's IO/Fides module, the Viskores adapter,
the writer) is the tree **plus** Fides's
data-management and decoding API. Conduit records where external memory
is, not who owns it, so ownership travels next to the tree in
`fides::OutputBuilder`. Producers and consumers always depend on Fides
for it, and read the tree's leaves through Fides's decoding helpers
rather than through Conduit's pointer accessors, so that every consumer
interprets a leaf the same way.

### Buffers

Bulk data is carried as `fides::Buffer` (`fides/FidesTypes.h`):

```cpp
struct Buffer {
  std::shared_ptr<void> Data;      // lifetime handle
  size_t NumValues;                // tuples
  int NumComponents;               // 1 = scalar
  DataType Type;
  MemorySpace Space;               // Host today
};
```

`OutputBuilder::BindBuffer(parent, key, buffer)` stores the pointer in the
node with `conduit::Node::set_external` and parks `buffer.Data` in a
pointer-keyed lifetime table on the builder. When `NumComponents != 1` a
sibling `<key>_num_components` (int32) is written; the Conduit node itself
holds `NumValues * NumComponents` elements.

`fides::BufferFromNode(builder, parent, key)` is the inverse: it reads a
leaf with the layout it declares and recovers its owner.

### Ownership

These rules are the data-management contract. They hold for every
producer and consumer.

1. **The owner of a leaf is keyed by the address of its first element**
   (`conduit::Node::element_ptr(0)`), which the builder's lifetime table
   maps to the `shared_ptr` that keeps the memory alive.
   `OutputBuilder::LookupBufferLifetime` returns it; `BufferFromNode`
   puts it in the `Buffer` it returns.
2. **Every bulk leaf of an IR produced by the reader has an owner.** So
   does every leaf bound with `BindBuffer`. For data read from an
   in-memory Conduit source the owner is the handle the node was
   registered with (`ExternalDataRegistry::Register`): a node registered
   by raw pointer is not kept alive by it and must outlive the data read
   from it.
3. **A leaf without an owner is borrowed.** That is a leaf the Conduit node
   owns (`node.set(...)`) or a bare `set_external`. `BufferFromNode`
   returns a non-owning view of it, valid only as long as the node and
   whatever the node points into.
4. **A buffer recovered from the IR may outlive the builder and pins only
   its own memory.** A consumer that wraps IR memory in its own arrays
   captures the `Buffer`'s handle in them (a Viskores `ArrayHandle`
   deleter, a VTK free-function table), so that dropping the builder frees
   every buffer no array still uses, and keeping one array keeps exactly
   its buffer.
5. **IR buffers are read-only views.** Writing through them can corrupt
   ADIOS2 engine memory, a user's Conduit node, or a buffer the reader
   reuses for static data.
6. **Producers keep their memory alive through the owner they bind.** A
   backend extractor binds its arrays with an owner that holds the
   backend's array (a `vtkSmartPointer`, a Viskores `ArrayHandle`), so the
   IR may outlive the backend object it was extracted from.

Binding the same raw pointer twice is idempotent when both `Buffer`s share
a control block. Sub-views made with the `shared_ptr` aliasing constructor
are fine. Two independent owners of one allocation are a programmer error.

### Decoding

Consumers read leaves through `fides/IRDecode.h` and `BufferFromNode`, not
through `conduit::Node::data_ptr()` or the `as_*_ptr()` accessors:

- `BufferFromNode` for bulk leaves, `RequireBuffer` when the leaf is
  mandatory, `FlatBufferFromNode` for connectivity and offsets (which a
  reader may return as `[cells, vertices per cell]` tuples).
- `ReadInt64Triple` / `ReadFloat64Triple` for `dims`, `start`, `origin`
  and `spacing`; `ReadCellSetStart` for `cell_set/start`.
- `RequireChild` for mandatory children; `IsFusionType` for the
  `fides/...` types.

They accept any Conduit layout and report errors with the Conduit path of
the offending node (`items/[0]/partitions/[1]/coordinate_system`):

- A leaf may start at a dtype offset into a larger allocation (the leaves
  of a compacted Conduit tree share one allocation and are told apart by
  their offsets). The view starts at the leaf's first element and stays
  zero-copy.
- A strided or byte-swapped leaf (for example every other element of a
  larger array, bound with `set_external`) is not a contiguous array. A
  `Buffer` then owns a compacted copy, and the triple readers read the
  values in place of the pointer. This is the only place where reading
  the IR copies.

Consumers may attach their own optional sibling metadata next to a bound
buffer using the suffix `_type_hint` (for example `values_type_hint:
"vtkIdType"`, written and read only by VTK's IO/Fides module). Producers other
than the one that defined a hint must ignore it.

## Top-level shape

```
/items/[i]/name                       optional string; required when /assembly/ is present
/items/[i]/partitions/[j]/coordinate_system/...
                          cell_set/...
                          fields/[k]/...
                          cell_grid/...       (alternative to the three above)
/assembly/                            optional, see "Assembly"
```

Items are positional. One item is a `vtkPartitionedDataSet` /
`viskores::cont::PartitionedDataSet`; several items are a
`vtkPartitionedDataSetCollection`. A partition carries exactly one of
`{coordinate_system + cell_set + fields}` or `cell_grid`. Mixing the two
kinds inside one item is rejected by consumers.

The reader emits one item per entry of a `datasets[]` schema (named), one
item per selected group, or a single unnamed item for a plain schema.

## Coordinate systems (`coordinate_system/type`)

| type | children |
|---|---|
| `uniform` | `dims: int64[3]`, `origin: float64[3]`, `spacing: float64[3]`. `origin` is the **global** origin; the per-block offset lives in `cell_set/start`. |
| `rectilinear` | `x_values`, `y_values`, `z_values` (1-D buffers, per axis) |
| `composite` | `x_values`, `y_values`, `z_values` (SOA point components, equal length) |
| `array` | `values` (interleaved points, `values_num_components: 3`) |
| `fides/xgc` | `rz_values` (flat interleaved R,Z of one plane, shared by every block), `num_planes_owned` (planes this block holds, see below), `num_stored_planes` (planes in the file), `num_total_planes` (planes in a full turn; more than stored for a wedge), `num_blocks`, `plane_start_id` (int64), `is_cylindrical` (uint8), `plane_offset` (float64, 0 or 0.5 for field-following meshes) |
| `fides/gtc` | `x_values`, `y_values`, `z_values` |
| `fides/gx` | `xm_values`, `xn_values`, `nfp_values`, `rmnc_values`, `zmns_values`, `lmns_values`, `phi_values`, `num_theta`, `num_zeta` (int64), `full_torus`, `theta_zero_mid`, `zeta_zero_mid` (uint8), `surface_min_idx`, `surface_max_idx` (int64, -1 = default) |

## Cell sets (`cell_set/type`)

Every cell set may carry `start: int64[3]`, the global index of this
partition's first point along each axis. Structured consumers use it for
extents (VTK `SetExtent`, Viskores `SetGlobalPointIndexStart`); with a
`uniform` coordinate system it is also what offsets the local origin. The
writer stores it for every structured partition (uniform, rectilinear and
curvilinear), so extents survive a write.

| type | children |
|---|---|
| `structured` | `dims: int64[3]` (point dimensions), optional `start` |
| `single_type` | `shape` (string, see below), `verts_per_cell` (int32), `connectivity` |
| `explicit` | `cell_types` (uint8 buffer, or the constant form below), `number_of_vertices` (int32 buffer), `connectivity` |
| `polydata` | up to four children `verts`, `lines`, `polys`, `strips`, each `{offsets, connectivity}` in vtkCellArray layout; a child is absent when that role is empty |
| `fides/xgc` | `connectivity` (int32 triangles of one plane), `num_planes` (int64, the coordinate system's `num_planes_owned`), `periodic` (uint8, as the data model declares it) |
| `fides/gtc` | `igrid`, `index_shift` |
| `fides/gx` | no children; the backend reads `num_theta`/`num_zeta`/`nfp` from the coordinate system |

The fusion types (`fides/xgc`, `fides/gtc`, `fides/gx`) are consumed only
by the Viskores importer (`fides::ToViskores`), and the IR carries their
data as the file has it, with no decision made: the extrusion, plane
insertion, periodicity, Fourier synthesis, field-following interpolation
and the derived `R` / `Phi` / `Psi` fields all happen in the importer,
driven by its `fides::keys::fusion` options. The IR does not depend on
those options. An XGC block holds its planes as the reader decomposed
them: with `num_blocks > 1` every block also holds the first plane of the
next one, and the last block holds plane 0 again. The importer keeps that
last plane only when the data is periodic (the `FUSION_PERIODIC_CELLSET`
option, or by default `periodic` with `num_stored_planes ==
num_total_planes`), and only a single block's cells wrap around the torus.

`shape` uses the Fides cell-shape strings accepted by
`ConvertStringToCellShape` (`vertex`, `line`, `triangle`, `quad`,
`tetrahedron`, `hexahedron`, `wedge`, `pyramid`, ...).

Constant explicit cell types: an `explicit` cell set may replace the
`cell_types` buffer with `cell_types/constant: uint8(1)` plus
`cell_types/value: uint8`, meaning every cell has that type. Consumers must
accept both forms.

## Fields

```
fields/[k]/name: string
fields/[k]/association: "points" | "cells" | "whole_dataset" | "cellgrid"
fields/[k]/values            (bound buffer; values_num_components when > 1)
```

`fides::FieldAssociationFromString` also accepts the schema spelling
`cell_set` for `cells`. Producers emit only the canonical spellings.

SOA fields (`fields/[k]/components/[c]/values`) are reserved for a later
additive change; consumers may reject them today.

XGC fields carry raw inputs; the Viskores adapter (`fides::ToViskores`) completes them:

- `xgc_2d: uint8(1)`: `values` hold one plane and are repeated for every
  plane of the block.
- `xgc_field_following: uint8(1)`: `values` hold the block's planes plus one
  bounding plane, and `xgc_mapping/{forward_indices, forward_weights,
  reverse_indices, reverse_weights}` (int32 1-based indices, float64
  weights, `mapping_width` entries per mesh point) are the field-line
  mapping tables. The interpolation onto the mesh points is a consumer-side
  computation.

## Cell grids (`cell_grid`)

vtkCellGrid partitions replace the three regular children with:

```
cell_grid/cell_types/[i]/cell_type_name: string      e.g. "vtkDGHex"
cell_grid/cell_types/[i]/shape_name: string          e.g. "hexahedron"
cell_grid/attributes/[j]/name: string
cell_grid/attributes/[j]/space: string
cell_grid/attributes/[j]/components: int32
cell_grid/attributes/[j]/is_shape: uint8
cell_grid/attributes/[j]/per_cell_type/[k]/cell_type_name: string
cell_grid/attributes/[j]/per_cell_type/[k]/function_space: string
cell_grid/attributes/[j]/per_cell_type/[k]/basis: string
cell_grid/attributes/[j]/per_cell_type/[k]/order: int32
cell_grid/attributes/[j]/per_cell_type/[k]/dof_sharing: string   (may be empty)
cell_grid/attributes/[j]/per_cell_type/[k]/offset: int64          (optional, default 0)
cell_grid/attributes/[j]/per_cell_type/[k]/blanked: uint8         (optional, default 0)
cell_grid/attributes/[j]/per_cell_type/[k]/roles/<role>/group: string
cell_grid/attributes/[j]/per_cell_type/[k]/roles/<role>/array_name: string
cell_grid/attributes/[j]/per_cell_type/[k]/roles/<role>/data      (bound buffer)
```

`<role>` is an arbitrary vtkCellAttribute role name; the canonical ones are
`values` and `connectivity`. `offset` and `blanked` feed the vtkDGCell
source specification and are meaningful on the shape attribute. The reader
emits both for every attribute (0 / false unless the file says otherwise);
consumers default them to 0 / false when absent.

## Assembly

```
/assembly/name: string
/assembly/children/[c]/name: string
/assembly/children/[c]/children/...        (recursive)
/assembly/children/[c]/datasets/[d]: string   item names (/items/[i]/name)
```

The tree is copied verbatim from the schema's `assembly` key. The reader
never injects generated nodes into it; a backend that wants a flat
"by name" hierarchy synthesizes it at materialization time (VTK does so
under the reserved name `__fides_auto_names`, which is therefore invalid
as a user node name and is skipped by the writer).

## Writer constraints

`fides::io::DataSetWriter` accepts any IR a reader can produce for the
regular data-set and cell-grid shapes, with these limits:

- Every partition of one item must share the same coordinate-system type
  and cell-set type (one ADIOS variable set per item).
- Partitions must be non-empty. Producers skip empty partitions
  (`fides::FromViskores` and VTK's `vtkFidesWriter` do).
- Array sizes must agree with the mesh, and the writer checks them before
  touching ADIOS: a point (cell) field has exactly one tuple per point
  (cell) of its partition, `array` coordinates under structured cells have
  `dims[0] * dims[1] * dims[2]` points, `single_type` connectivity is a
  whole number of cells, and `cell_types` and `number_of_vertices` have
  the same length. With MPI, a partition that fails these checks on one
  rank makes the write throw on every rank.
- `uniform` and `rectilinear` coordinates are written only with
  `structured` cells. Unstructured cells need their points as an `array`
  coordinate system (`fides::FromViskores` materializes them).
- `whole_dataset` fields are written as field data (schema association
  `field_data`) to the variable `field_data/<name>`: one block per
  partition, of any length and number of components. They follow the rules
  of point and cell fields (one element type and component count
  everywhere, the field filter, no new field after the first step); a
  partition without one that others have gets an empty block (BP5 and SST
  only) and reads back without it. `cellgrid` fields have no place in a
  data-set partition and are not written.
- Every partition of an item must carry the same written fields, with the
  same type and number of components. Blocks are matched to partitions by
  position on read, so a partition without a field would shift the ones
  after it; the writer rejects that. With MPI the same holds across ranks
  (fields, and the element types of the coordinate and connectivity
  arrays): ranks that disagree get an exception on every rank.
- With MPI every rank must write the same kind of data in a step (data
  sets, cell grids or a collection). A rank without partitions passes an
  item with no partitions (or no item) and follows the others; for a
  collection every rank lists the same named items.
- Field names need not be unique across associations: fields of different
  associations may share a name, and a field may be named like a variable
  of the mesh (`coordinates`, `connectivity`, `dims`, `start`, ...) or
  `time`. Every field is written to a variable prefixed by its association
  (`points/<name>`, `cells/<name>`, `field_data/<name>`, under `<item>/` in
  a collection); the schema records it, so reading is unaffected. The same
  (name, association) twice in one partition is rejected.
- Polydata partitions may have different cell kinds (`verts`, `lines`,
  `polys`, `strips`), across partitions and across MPI ranks. A kind is
  written when any partition has cells of it; partitions without it get an
  empty role in the file (offsets `[0]`, no connectivity) so that blocks
  stay aligned, and read back without it. Within a kind the offsets, and
  the connectivity, must have one element type. Every kind must be present
  in some partition at the first step: variables are defined then.
- The `dims` / `origin` / `spacing` / `start` triples, like buffers, may be
  strided, offset or in the other byte order.
- `structured` cells keep each block's `cell_set/start` (the global index
  of its first point; zeros when absent) over every coordinate type.
  `uniform` coordinates write it with the coordinate system, as before;
  over `rectilinear` and `array` coordinates it is written to the variable
  `start` (`<item>/start` in a collection), which the schema names as
  `cell_set.start`. Readers that predate it ignore it, and files written
  without it read as before (every block starts at zero).
- Explicit `cell_types` and `number_of_vertices` may be any integer type.
  The file stores them as uint8 and int32, so other types are converted
  (copied), and values that do not fit are rejected.
- Item names must be unique within a collection.
- An item holds data set or cell-grid partitions, not both. All cell-grid
  partitions of an item, on every MPI rank and in every step, share one
  structure (cell types, attributes, function spaces, array names, element
  types). A partition without data in any role is skipped; one with data in
  some roles but not others (no cells of one of its cell types) is
  rejected, since ADIOS2 cannot read empty blocks back.
- Cell-grid items of a collection share the file-scope (unprefixed) ADIOS2
  attributes that describe their structure; only their variables carry the
  item name, and each item's schema entry lists its cell types. Items with
  the same attribute on the same cell type must define it identically.
- Cell attributes are dynamic unless the writer is told otherwise
  (`DataSetWriter::SetStaticCellAttributes`); static attributes require the
  partition count to stay the same between steps.
- `composite` coordinates, the `cell_types/{constant, value}` form and
  the fusion types are not written today and throw.

## Reserved for later additive work

- SOA fields (`fields/[k]/components/[c]/values`).
- `composite` coordinates on the write side.
- Per-partition ghost/blanking metadata.

Consumers should ignore unknown children rather than fail, so that
additive extensions do not break older backends.

## Example: uniform grid, one block, two fields

```yaml
items:
  - partitions:
      - coordinate_system:
          type: "uniform"
          dims: [10, 10, 10]
          origin: [0.0, 0.0, 0.0]
          spacing: [1.0, 1.0, 1.0]
        cell_set:
          type: "structured"
          dims: [10, 10, 10]
          start: [0, 0, 0]
        fields:
          - name: "temperature"
            association: "points"
            values: <external float32[1000]>
          - name: "velocity"
            association: "cells"
            values: <external float64[2187]>
            values_num_components: 3
```
