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

#### Typed zero-length leaves

An array of zero tuples is not the same as no array: the connectivity of a
single-type cell set without cells, the cell field of a partition without
cells, an empty block of a file. Its element type and component count still
matter (the writer defines a variable and a field from them, and the MPI
ranks agree on them), so the IR keeps it as a **typed zero-length leaf**: a
Conduit array of zero elements of the leaf's dtype, with the
`<key>_num_components` sibling when the component count is not 1.

A `Buffer` is in one of three states:

| state | how it is made | `HasType()` | `IsValid()` | in the IR |
|---|---|---|---|---|
| absent | `Buffer{}` | false | false | no leaf |
| typed empty | `Buffer(nullptr, 0, components, type)` (any Buffer built with a type and no values) | true | false | typed zero-length leaf |
| valid | data and `NumValues > 0` | true | true | external leaf |

`IsTypedEmpty()` is `HasType() && NumValues == 0`.

- `BindBuffer` of a typed empty buffer replaces whatever the key held with
  a typed zero-length leaf. The leaf owns its (empty) storage and takes no
  entry in the lifetime table, so empty leaves never collide on an address
  (null or otherwise); a data pointer the buffer had is dropped.
  `BindBuffer` of an absent buffer, or of one with values but no data, does
  nothing.
- `BufferFromNode` (and `RequireBuffer`, `FlatBufferFromNode`) of a typed
  zero-length leaf returns a typed empty `Buffer`: no data pointer,
  `NumValues == 0`, and the leaf's type and component count. An absent key,
  or a node with no value (Conduit's empty dtype), returns an absent
  `Buffer`. Leaves the node owns (`node.set(std::vector<double>{})`) are
  typed zero-length leaves too.

Consumers decide per leaf what an empty one means; `IsValid()` still means
"has values", so code that needs values keeps checking it, and code that
needs to tell "empty" from "absent" checks `HasType()`.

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
  mandatory (it errors when the leaf is absent, and returns a typed empty
  `Buffer` for a typed zero-length leaf), `FlatBufferFromNode` for
  connectivity and offsets (which a reader may return as `[cells, vertices
  per cell]` tuples). All three tell absent and typed empty leaves apart
  (see "Typed zero-length leaves").
- `ReadInt64Triple` / `ReadFloat64Triple` for `dims`, `start`, `origin`
  and `spacing`; `ReadCellSetStart` for `cell_set/start`.
- `RequireChild` for mandatory children; `IsCustomType` for custom types
  (see "Custom types and partitioning").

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
/items/[i]/custom_types/[t]           optional list of strings, see "Custom types and partitioning"
/items/[i]/partitions/[j]/coordinate_system/...
                          cell_set/...
                          fields/[k]/...
                          cell_grid/...       (alternative to the three above)
                          units/...           (with a partitioning, see "Custom types and partitioning")
/assembly/                            optional, see "Assembly"
```

Items are positional. One item is a `vtkPartitionedDataSet` /
`viskores::cont::PartitionedDataSet`; several items are a
`vtkPartitionedDataSetCollection`. A partition carries exactly one of
`{coordinate_system + cell_set + fields}` or `cell_grid`. Mixing the two
kinds inside one item is rejected by consumers.

The reader emits one item per entry of a `datasets[]` schema (named), one
item per selected group, or a single unnamed item for a plain schema.

The partitions of an item are the blocks read for it, in the order of the
block selection: all blocks, those of `BLOCK_SELECTION`, or those of the
item's entry in `DATASET_BLOCK_SELECTION`. An empty selection reads no
blocks and leaves the item without partitions. A `DATASET_BLOCK_SELECTION`
entry whose name is not that of an item (or group) read from is refused.
`SPATIAL_SELECTION` (`fides::metadata::SpatialBounds`) keeps, of those
blocks, the ones whose coordinates intersect an axis-aligned box. It applies
to `uniform`, `rectilinear` and `array` coordinates, whose per-block bounds
the reader takes from metadata or from the coordinate arrays (never from
fields); for other coordinate systems and for cell grids it is ignored. It
only chooses blocks: the partitions read are whole, not clipped.

A `ReadDataSet` that throws returns no IR. The reader still completes the
deferred reads queued before the error, into buffers it keeps alive until
then, and stays usable. In streaming mode the step stays open, so the read
can be retried on it, or `PrepareNextStep` called to move on.

### Empty blocks

A file may hold blocks without elements (BP5 and SST store them; the
writer puts them for partitions without cells, without a field, or without
cells of a cell type, see "Writer constraints"). The reader reads an empty
block as a typed zero-length leaf, so a partition keeps the children of its
siblings. What each one means:

- **Points without cells**: a `single_type` cell set keeps `shape` and
  `verts_per_cell` (from the schema) and has a typed empty `connectivity`;
  an `explicit` one has typed empty `cell_types`, `number_of_vertices` and
  `connectivity`. Consumers build a cell set with no cells.
- **No points**: the coordinate system has typed empty values (a partition
  of the Fides writer always has points; other files may not).
- **Fields**: an empty block of a field reads back as **absent**: the
  writer puts one for a partition without a field that other partitions
  have, so the partition has no such field. The one exception is a cell
  field on a partition without cells, which is kept as a typed empty field
  (its one value per cell), so the partition reads back with the fields it
  was written with, and writing that IR again gives the same blocks. A
  field that no partition of a step has values of (for instance a cell
  field when no partition has cells) has no variable in that step and
  reads back as absent on every partition.
- **Polydata**: a kind whose connectivity block is empty is absent from the
  partition (the writer puts offsets `[0]` and empty connectivity for a
  partition without cells of a kind), so polydata cells without vertices do
  not read back.
- **Cell grids**: a cell type with an empty block in any role is left out
  of the partition with its attribute entries (a cell type registered
  without cells is written the same way).

## Coordinate systems (`coordinate_system/type`)

| type | children |
|---|---|
| `uniform` | `dims: int64[3]`, `origin: float64[3]`, `spacing: float64[3]`. `origin` is the **global** origin; the per-block offset lives in `cell_set/start`. |
| `rectilinear` | `x_values`, `y_values`, `z_values` (1-D buffers, per axis) |
| `composite` | `x_values`, `y_values`, `z_values` (SOA point components, equal length) |
| `array` | `values` (interleaved points, `values_num_components: 3`) |

A type containing a `/` (such as `fides/xgc`) is a custom type: see "Custom
types and partitioning".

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

A type containing a `/` is a custom type, as for coordinate systems.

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

A field read in a data model with a partitioning may carry `values_units:
{start, count}`, the units its values hold, and a field with a custom block
in the schema carries it as `custom/` (see below).

## Custom types and partitioning

Data that only one consumer understands (the XGC, GTC and GX fusion models,
which only the Viskores importer reads) is described with two generic
schema features, so that Fides itself knows nothing about it.

**Custom types.** A coordinate system (`"array_type": "custom"`), a cell
set (`"cell_set_type": "custom"`) or a field (a `"custom"` block next to its
`array`; a wildcard field cannot have one) names a type and lists named
arrays and values:

```json
"coordinate_system": { "array": {
  "array_type": "custom",
  "name": "fides/xgc",
  "arrays": { "rz_values": { "array_type": "basic", "data_source": "mesh",
                             "variable": "rz", "static": true } },
  "values": { "is_cylindrical": false,
              "delta_phi": { "source": "scalar", "data_source": "mesh",
                             "variable": "delta_phi", "optional": true } } } }
```

The reader passes them into the IR unchanged: each partition gets a node
whose `type` is the name, with every array bound under its key (and its
`<key>_num_components` / `<key>_units` siblings) and every value under its
key. A field's custom node is `fields/[k]/custom/`, with its `type`. The
node is one namespace, so the parser refuses a name that would overwrite
another child: `type` as an array or value name, a name used twice (by two
arrays, two values, or an array and a value), a name that an array writes,
and a name that is not a single path element (empty, `..`, or with a `/`).
What an array writes depends on its kind: a basic array `<key>`,
`<key>_num_components`, `<key>_units` and (for consumers) `<key>_type_hint`;
a uniform one `<key>_type`, `<key>_dims`, `<key>_origin`, `<key>_spacing`
and `<key>_start`; a cartesian product or composite one `<key>_type` and,
for each of `<key>_x_values`, `<key>_y_values` and `<key>_z_values`, the
buffer with its `_num_components` and `_type_hint`. An
array with one block is bound in every partition. Values are JSON
constants (a boolean becomes uint8, an integer int64, a number float64, a
string a string) or value objects read from the data (int64 or float64; an
array when there are several), read in the selected step, or, marked
`"static": true`, in the first step that holds them. They are read once per
read and are the same in every partition: with a partitioning,
`BLOCK_SELECTION` selects unit groups and does not apply to them. Arrays and values marked `"optional": true`
are left out when the source does not hold their variable in the step the
read is for: the selected step by random access (whatever step the engine
is at), the current step when reading step by step, and any step for a
static one. Read step by step, a static one is there from the first step
that holds it on: the later steps keep the value read in that step. Any
other failure to read them is an error, as it is for the
other entries. An array or value that is not optional and cannot be
read is an error, never left out. Names are namespaced (`fides/xgc`);
built-in types never contain a `/`, which is what `fides::IsCustomType`
tests. Only the array of a coordinate system can be `"array_type":
"custom"`: the parser refuses it for a field's array (a field's custom data
goes in its `custom` block) and for the arrays inside a custom type, a
cartesian product or a cell set.

A consumer that does not know a custom type must refuse it with an error
naming the type, never ignore it. `DataSetReader::GetCustomTypes()` lists
the custom types of a schema before anything is read, so a consumer can
refuse the data model up front: VTK's IO/Fides refuses every custom type.
The one exception is the predefined XGC model: the field-following type of
its `dpot` comes from the file's field attributes, and is listed once
`ReadMetaData` has read them (its `fides/xgc` is listed from the start).
In a `datasets[]` collection, it lists the custom types of every item. The
writer does not write custom types.

Every item read records the custom types of its data model as
`items/[i]/custom_types`, a list of strings (sorted, each once): the names
`GetCustomTypes()` lists for that item's data model at the time of the read
(its coordinate system, cell set and every field's custom block, including
fields that were not selected or are not in the step, and for the
predefined XGC model the field-following type once `ReadMetaData` has read
the field attributes). So a consumer that has only the IR knows which custom
types the data model declares, whether or not a partition carries them. An
item without custom types has no `custom_types`.

**Partitioning.** By default a partition is an ADIOS block. A data model
may instead group units, the ADIOS blocks of its partitioned arrays (one
per plane for XGC), into partitions:

```json
"partitioning": { "type": "unit_groups",
                  "count": { "source": "scalar", "data_source": "3d", "variable": "nphi" },
                  "group_size": 2, "overlap": 1, "wrap": true }
```

A partitioning needs a custom coordinate system and a custom cell set
(their arrays are read per unit group); the reader refuses it with any
other coordinate system or cell set, whose arrays would read
`BLOCK_SELECTION` as ADIOS block ids, and in a cell grid. Fields may be
basic arrays. `SPATIAL_SELECTION` does not apply to custom coordinates, so
it reads every unit group of a partitioned data model.

With `count` units (an integer, a value object, or `{"source":
"number_of_blocks", "data_source": ..., "variable": ..., "static": ...}`,
the number of ADIOS blocks of a variable; read once per `ReadDataSet`, in
the selected step and in the group read, see `GROUP_SELECTION`, or with
`"static": true` in the first step that holds it) there are
`count / group_size` groups, at least one (`"group_size": "all"` makes a
single group, and refuses an overlap);
the first `count % groups` hold one more unit. With more than one group,
each also holds the first `overlap` units of the next, and with `wrap` the
last group's overlap continues at unit 0 (without it, the overlap is cut
at the end). A single group holds every unit and no overlap. With
`wrap`, a group holds each unit once: an overlap that would make the
largest group hold more units than there are is refused, naming the
largest overlap allowed (`group_size` must be at least 1 or `"all"`, `overlap` and
`extra_units` at least 0).
`BLOCK_SELECTION` (or the item's entry in `DATASET_BLOCK_SELECTION`)
selects groups, and `NUMBER_OF_BLOCKS` counts them (`ReadMetaData` has no
step: it counts those of the first step that holds the count, in the group
it is asked for); selecting a group that does not exist is refused, as
selecting a block a variable does not have is. Every partition records its
group:

```
units/start, units/count     the partition's units
units/total                  the number of units
units/partitions             the number of groups
units/overlap                int64: the units each group holds of the next
                             (0 with a single group)
units/wrap                   uint8: 1 when the last group's overlap
                             continues at unit 0
```

A consumer that relies on a particular overlap or wrap must check
`units/overlap` and `units/wrap` and refuse other values, rather than
assume them (the XGC importer does, see "The fusion types").

The items of a `datasets[]` collection (or the groups of a file read as
one item each) may have custom types and a partitioning, the same or their
own; a collection's partitioning goes in each item that uses it, and one
next to `datasets[]` is refused. Each item reads its count, like its arrays and values, under its name
(`GROUP_SELECTION`), so items may have different numbers of units. Block
selection applies per item: the item's entry in `DATASET_BLOCK_SELECTION`,
or else `BLOCK_SELECTION`, selects its unit groups; an item without either
reads all of them, and a group an item does not have is refused, naming the
item. `ReadMetaData(paths, name)` gives `NUMBER_OF_BLOCKS` of item `name`.

A basic array of such a data model has a `distribution`: `partitioned` (one
ADIOS block per unit; a partition reads the blocks of its units, plus
`extra_units` more, as one buffer, and records `values_units: {start,
count}`), `shared` (read whole once and bound in every partition; it
cannot have `extra_units`) or `auto`
(the default: partitioned when the array has as many blocks in the
selected step as there are units; an `auto` array that turns out shared
ignores its `extra_units`). With `wrap`, a partition's units and its extra
units may end with the partition's first unit again, closing the ring (a
single group of a periodic model ends with unit 0 again), but no further:
larger `extra_units` are refused. Without `wrap`, the extra units, like the
overlap, are cut at the last unit. A partitioned array has the components
its `is_vector` gives a block, as a shared array has (`"auto"`, the
default: a 2-D block is tuples of its last dimension). Units that are slabs
of a global array, such as XGC's 1 x N planes, need `"is_vector":
"false"` to read as scalars (the Viskores importer takes a `fides/xgc`
point field for one value per mesh point whatever its components). The blocks of a partition's units must agree on the
number of components. Partitioned arrays need block selection, which the ADIOS2 inline
engine does not offer. A `"static": true` array, partitioned or shared, is
read from the first step that holds it, whatever step is selected, as
without a partitioning (with `auto`, whether it is partitioned is decided
at its first read, from the blocks of that first step). A partitioned or shared array whose variable is not in
the selected step is absent from every partition, as an array of a data
model without a partitioning is.

### The fusion types

These are read only by the Viskores importer (`fides::ToViskores`), which
does every transformation (extrusion, plane insertion, periodicity, Fourier
synthesis, field-following interpolation, the `R` / `Phi` / `Psi` fields),
driven by its `fides::keys::fusion` options. The reader ignores those
options, and the IR does not depend on them. The importer refuses every
other custom type, of a coordinate system, a cell set or a field's custom
block, a `fides/xgc_field_following` field outside a `fides/xgc`
partition, and a partition whose coordinate system and cell set do not have
the same fusion type (each is completed from the other, so `fides/xgc`
coordinates need a `fides/xgc` cell set and the reverse, and a fusion type
is never paired with a built-in one). `tests/test-xgc*.json`, `tests/test-gtc.json` and
`tests/test-gx.json` are complete data models.

GTC data may be written as several ADIOS blocks, which make one partition:
its data model groups every block of its arrays into a single partition,

```json
"partitioning": { "type": "unit_groups",
                  "count": { "source": "number_of_blocks", "data_source": "source",
                             "variable": "x", "static": true },
                  "group_size": "all" }
```

so that its `auto` arrays read the blocks of every unit as one buffer
(data written as one block reads the same way). Its arrays and point fields
are read as scalars (`"is_vector": "false"`; the importer flattens the
coordinates anyway), and `BLOCK_SELECTION` `{0}` selects the whole mesh
(other ids are refused). The importer refuses coordinates that are not
`num_planes` x `num_pts_per_plane` points (x, y and z of the same length
and type), a point field of another size, an `igrid` that is not at least
two increasing 1-based point ids within a plane, and an `index_shift`
without a shift in [0, contour size - 1] for each contour.

| type | where | arrays | values |
|---|---|---|---|
| `fides/xgc` | coordinate system | `rz_values` (interleaved R, Z of one plane), optional `psi_values` (one plane, for `Psi`) | `is_cylindrical`; optional `delta_phi` (the toroidal spacing; a full turn has more planes than stored for a wedge), `psi_x` (for `Psi`) |
| `fides/xgc` | cell set | `connectivity` (triangles of one plane) | `periodic` (as the data model declares it; default true) |
| `fides/xgc_field_following` | field | `forward_indices`, `reverse_indices` (int32, 1-based), `forward_weights`, `reverse_weights` (float64), `mapping_width` entries per mesh point | |
| `fides/gtc` | coordinate system | `x_values`, `y_values`, `z_values` (every plane) | |
| `fides/gtc` | cell set | `igrid`, `index_shift` | `num_planes`, `num_pts_per_plane` |
| `fides/gx` | coordinate system | `xm_values`, `xn_values`, `nfp_values`, `rmnc_values`, `zmns_values`, `lmns_values`, `phi_values` | `num_theta`, `num_zeta` (default 10), `surface_min_index`, `surface_max_index` (default all), `full_torus` (default true), `theta_zero_mid`, `zeta_zero_mid` (default false) |
| `fides/gx` | cell set | | |

XGC needs a partitioning with one unit per plane (`units` on every
partition). With several partitions, each must also hold the next one's
first plane and the last one plane 0 again (`"overlap": 1, "wrap": true`):
the importer refuses several partitions whose `units/overlap` is not 1 or
whose `units/wrap` is 0, and takes an IR without them (built by hand) to be
so. The partitions may hold different numbers of planes (the remainder of
`count / group_size`). The data is periodic when the
`FUSION_PERIODIC_CELLSET` option says so, or by default when `periodic` is
set and the stored planes cover the whole torus; the last partition keeps
plane 0 only then, and only a single partition's cells wrap around the
torus. A point field without `values_units` holds one plane and is repeated
for every plane. A `fides/xgc_field_following` field holds its partition's
planes plus the next one (`extra_units: 1`) and is interpolated along the
field lines. The mesh is rotated by half a plane when the item's
`custom_types` lists `fides/xgc_field_following`, whether or not such a
field was selected or is in the step, so the points do not depend on the
fields read; an IR without `custom_types` (built by hand) is rotated when
the partition has such a field. GTC data is periodic unless the option
says otherwise.

The importer reads the values of these types as numbers: a flag or number
(`is_cylindrical`, `periodic`, `delta_phi`, `psi_x`, the GX values, and the
`units`) must be a numeric leaf of one element, and anything else, such as
the string a quoted JSON `"true"` gives, is refused. It also refuses, with
an error naming the array, XGC `connectivity` that is not triangles of a
plane's points, an XGC point field that is neither one plane nor a plane
per unit (with `values_units`, at least the partition's planes; without,
the partition's planes), `psi_values` that is not one plane (for `Psi`),
GX `num_theta` or `num_zeta` below 2, a GX `nfp_values` that is not
positive, and GX amplitudes (`rmnc_values`, `zmns_values`, `lmns_values`)
that are not float64.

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
regular data-set and cell-grid shapes. It hands the partitions to the
writer engine, whose "Write rules" (rules 1 to 13 of the comment on
`fides::FidesWriter` in `fides/internal/FidesWriter.h`) are the
authoritative statement of what can be written; this section summarizes
them and adds what is specific to the IR.

The first step fixes the file:

- The schema is written with the first step, so the first step fixes the
  kind of the file (data sets, cell grids or a collection), the names and
  order of collection items, and the structure of each data set or cell
  grid: coordinate and cell types, the single-type cell shape (taken from
  the partitions with cells; some partition must have cells in the first
  step), the polydata kinds, the element types of the coordinate and cell
  arrays, and the fields. A later step cannot add or change any of it, and
  a step that differs is refused. A first step in which nothing has data is
  refused; later steps, and single ranks, may be empty (rules 1, 2, 4, 5,
  7).
- The structure is the same on every partition and every MPI rank: every
  partition of an item has the same coordinate-system and cell-set type,
  and a field has one element type and component count everywhere.
- The fields of a data set are the point, cell and whole-dataset fields
  that the field filter (`SetWriteFields`) lets through, of all its
  partitions on all ranks in the first step. An empty array (a typed
  zero-length leaf, such as the cell field of a partition without cells)
  defines its field too.

Partitions without data, fields or cells (rule 3, rule 7):

- A data-set partition has data when it has at least one point; one
  without points is dropped (a partition with no `coordinate_system`, or
  one whose coordinates hold no points, is passed through as such and
  dropped). A partition with a `cell_set` or fields but no
  `coordinate_system` is refused: it is taken for a producer that left its
  coordinates out. A cell-grid partition has data when it has cells.
- A `single_type`, `explicit` or `polydata` partition with points but no
  cells is written with an empty block of each of its cell variables and
  cell fields, and reads back with its points and no cells. In the IR its
  connectivity (and cell types and vertex counts) are typed zero-length
  leaves or absent; a `single_type` cell set without cells may leave out
  `shape` and `verts_per_cell`.
- A polydata partition without cells of a kind that other partitions have
  puts an empty block of that kind's variables; a kind child with fewer
  than two offsets is taken for an absent kind. Polydata cells without
  vertices do not read back (see "Empty blocks").
- A partition with points (with cells, for a cell field; any partition,
  for a whole-dataset field) without a field that other partitions have
  puts an empty block of it, and reads back without it. A field on no
  partition of a step is not written in that step and reads back as
  absent.
- A cell-grid partition may lack cell types that other partitions have, or
  register them without cells: it puts an empty block of each variable of
  such a cell type, and reads back without the cell type. A cell type with
  cells must have data in every role.
- Only the BP5 and SST engines read empty blocks back. With other engines
  (BP4) a write that needs one is refused: every partition must then have
  cells, every field and every cell type, or the field must be on none.

Variables and names (rule 6):

- A data-set field is written to the variable `points/<name>`,
  `cells/<name>` or `field_data/<name>` (under `<item>/` in a collection),
  so fields of different associations may share a name, and a field may be
  named like a variable of the mesh (`coordinates`, `connectivity`, `dims`,
  `start`, ...) or `time`. The schema records the variable, so reading is
  unaffected. The same (name, association) twice in one partition is
  rejected. Cell-grid arrays are written to variables named after them, so
  in a step with a time a cell-grid array may not be written to the
  variable `time`.
- `whole_dataset` fields are written as field data (schema association
  `field_data`): one block per partition, of any length and number of
  components. `cellgrid` fields have no place in a data-set partition and
  are not written.
- Item names are unique within a collection, non-empty, and contain no
  `/`.

Arrays (rule 13): the arrays of a partition are put as they are, so the
writer refuses an array with values but no data, explicit coordinates
without 3 components, a point (cell) field with values that does not have
one tuple per point (cell), a single-type cell shape the schema has no
name for, single-type connectivity that is not a whole number of cells,
explicit cells with not as many vertex counts as cell types, `array`
coordinates under `structured` cells with other than `dims[0] * dims[1] *
dims[2]` points, and `uniform` or `rectilinear` coordinates with cells that
are not `structured` (`fides::FromViskores` materializes such points as an
`array` coordinate system).

MPI (rules 9 to 12): every write is collective. Every rank calls
`DataSetWriter::Write` in a step, a rank without partitions with an item
that has none (for a collection every rank lists the same named items), or
`DataSetWriter::FailWrite` when it could not prepare its IR. A refused
write throws on every rank, with the message of the lowest rank that
failed, leaves nothing in the file, and ends the step; the writer stays
usable. Every IR producer that writes under MPI must report its own
failures through `FailWrite` (see `fides/DataSetWriter.h`), so that no rank
waits forever in a collective call. The time of a step is set on every
rank or on none, and a step takes one write.

Also:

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
- An item holds data set or cell-grid partitions, not both.
- Cell-grid items of a collection share the file-scope (unprefixed) ADIOS2
  attributes that describe their structure; only their variables carry the
  item name, and each item's schema entry lists its cell types. Items with
  the same attribute on the same cell type must define it identically.
- Cell attributes are dynamic unless the writer is told otherwise
  (`DataSetWriter::SetStaticCellAttributes`); static attributes require
  every rank to keep its partition count between steps, and every partition
  the cell types it had cells of in the first step (rule 8).
- `composite` coordinates, the `cell_types/{constant, value}` form, SOA
  fields and custom types are not written today and throw. A partition
  with points but no `cell_set` is refused.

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
