# The Fides intermediate representation (IR)

Status: contract. This document is the authoritative description of the
node layout that `fides::OutputBuilder` (`fides/OutputBuilder.h`) holds.
Producers (the reader's data-model layer, backend extractors on the write
side) and consumers (backend builders, the writer) code against it.
Changing a key here is an API change and needs a changelog entry.

## Principles

1. One IR for every data model: a data set is the tack layout's
   (`tack-layout.md`, "The IR"): a geometry, cell entries and fields in
   spaces, whichever schema described it. The regular schema's
   `coordinate_system` / `cell_set` / `fields` are read into that shape.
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

That API is its own library, `fides_ir` (`ir/` in the repository;
`fides::fides_ir`, CMake package `FidesIR`), which depends on Conduit only:
`fides/OutputBuilder.h`, `fides/IRTypes.h` (`Buffer`, `DataType`, cell
shapes, field associations) and `fides/IRDecode.h`. A producer or consumer
that neither reads nor writes files links `fides_ir` alone, without ADIOS2,
MPI or the rest of Fides; `fides_core` links it publicly, so code linking
Fides has it too. It builds as part of Fides, or on its own with
`cmake -S ir`.

### Buffers

Bulk data is carried as `fides::Buffer` (`fides/IRTypes.h`):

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
   does every leaf bound with `BindBuffer`, and every leaf of a tree
   adopted with an owner (`OutputBuilder::SetExternal(tree, owner)`). For
   data read from an
   in-memory Conduit source the owner is the handle the node was
   registered with (`ExternalDataRegistry::Register`): a node registered
   by raw pointer is not kept alive by it and must outlive the data read
   from it.
3. **A leaf without an owner is borrowed.** That is a leaf the Conduit node
   owns (`node.set(...)`), a bare `set_external`, or a leaf of a tree
   adopted without an owner. `BufferFromNode` returns a non-owning view of
   it, valid only as long as the node and whatever the node points into.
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

**Python.** The `fides_ir` package (`ir/python/`; `fides_ir.IR`,
`fides_ir.Data`) applies the same rules through the same API. It needs
Conduit and numpy only; Fides' bindings (`python/`) use it, and `fides.IR`
and `fides.Data` are its types:

| C++ | Python |
|---|---|
| `BufferFromNode(builder, parent, key)` | `data.array(path)`, `ir.array(path)` (`materialize(path)` computes a descriptor, as `MaterializeArray`): a read-only numpy array over the `Buffer`, shaped `(n,)` or `(n, components)`, whose `base` holds the `Buffer`'s owner and nothing else (rule 4). A strided or byte-swapped leaf comes back as a compacted copy. So does a leaf without an owner (rule 3): a view of it would have to keep the whole tree alive, and bound back into the same IR it would keep the IR alive forever. |
| `OutputBuilder` with `AddItem`, `AddPartition`, `BindBuffer`, `SetAssembly` | `fides_ir.IR` with `add_item`, `add_partition`, `bind`, `set_assembly`. `bind` uses the numpy array as the owner (rule 6), so the caller need not keep it; an array that is not contiguous or not in the machine's byte order is bound as a contiguous copy. |
| `SetExternal(tree)` without an owner | `fides.Writer.write(node)` with a plain `conduit.Node`: its `set_external` leaves are borrowed (rule 3). The writer keeps the node, not the arrays it references, until `end_step`. |

`data.node` is a Conduit view of the whole read and keeps all of it alive.
The children and numpy arrays Conduit's Python API fetches from it carry no
owner (Conduit sets no `base`) and are valid only while the node is. The
nodes `fides_ir.IR` hands out are such children of the IR's tree, valid while
the `IR` is.

Extension modules exchange the IR as a `PyCapsule` named
`fides.OutputBuilder`, whose pointer is a heap-allocated
`std::shared_ptr<fides::OutputBuilder>` that the capsule deletes.
`fides_ir.Data.from_capsule(c)` wraps one without copying, and
`Data.capsule()` / `IR.capsule()` produce one. The receiver copies the
`shared_ptr`, so ownership is shared, not transferred. C++ code makes and
takes them with `fides/OutputBuilderCapsule.h` (header-only, installed with
`fides_ir`): `OutputBuilderToCapsule`, `OutputBuilderFromCapsule`, and
`OutputBuilderFromPython`, which also takes an `IR` or a `Data`. Fides' own
module hands its reads to `fides_ir` this way. Both sides must link the same
`libfides_ir`.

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
  and `spacing`.
- `IsArrayDescriptor` / `MaterializeArray` for slots that may hold an array
  descriptor (a uniform or cartesian geometry, a constant array).
- `RequireChild` for mandatory children; `IsFusionType` for the
  `fides/...` types.

They accept any Conduit layout and report errors with the Conduit path of
the offending node (`items/[0]/partitions/[1]/geometry`):

- A leaf may start at a dtype offset into a larger allocation (the leaves
  of a compacted Conduit tree, such as one adopted with
  `OutputBuilder::SetExternal`, share one allocation and are told apart by
  their offsets). The view starts at the leaf's first element and stays
  zero-copy.
- A strided or byte-swapped leaf (for example a numpy slice such as
  `a[::2]` set with `set_external`) is not a contiguous array. A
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
/items/[i]/partitions/[j]/geometry/...
                          cells/[b]/...
                          fields/[k]/...
                          sets/[k]/...        optional
                          cell_grid/...       (alternative to the above)
                          coordinate_system/..., cell_set/...  (the fusion types only)
/items/[i]/hierarchy/...              AMR, see tack-layout.md
/assembly/                            optional, see "Assembly"
```

Items are positional. One item is a `vtkPartitionedDataSet` /
`viskores::cont::PartitionedDataSet`; several items are a
`vtkPartitionedDataSetCollection`. A partition carries a data set
(`geometry`, `cells`, `fields`), a `cell_grid`, or a fusion type's
`coordinate_system` and `cell_set` (below). Mixing data sets and cell grids
inside one item is rejected by consumers.

Every data model gives data sets in one shape, the tack layout's, described
in `tack-layout.md` ("The IR"). How the regular schema's parts are read
into it is under "Data sets" below.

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

- **Points without cells**: an entry of one shape keeps its `shape` (from
  the schema) and has a typed empty `connectivity`; a `mixed` one has typed
  empty `cell_types` and `connectivity` and `offsets` `[0]`. Consumers build
  cells with no cells. An entry without cells may leave out its `shape`.
- **No points**: the geometry has typed empty values (a partition of the
  Fides writer always has points; other files may not).
- **Fields**: an empty block of a field reads back as **absent**: the
  writer puts one for a partition without a field that other partitions
  have, so the partition has no such field. The one exception is a cell
  field on a partition without cells, which is kept as a typed empty field
  (its one value per cell), so the partition reads back with the fields it
  was written with, and writing that IR again gives the same blocks. A
  field that no partition of a step has values of (for instance a cell
  field when no partition has cells) has no variable in that step and
  reads back as absent on every partition.
- **Polydata**: a kind whose connectivity block is empty has no entry in
  the partition (the writer puts offsets `[0]` and empty connectivity for a
  partition without cells of a kind), so polydata cells without vertices do
  not read back.
- **Cell grids**: a cell type with an empty block in any role is left out
  of the partition with its attribute entries (a cell type registered
  without cells is written the same way).

## Data sets

A data set's partition is the tack layout's (`tack-layout.md`, "The IR"):
`geometry` (an `H1` field: its values the points, or an array descriptor),
`cells` (a list of entries) and `fields` (each in a space). The regular
schema's parts are read into it, every array bound as before (nothing
copied but explicit cells' offsets):

| regular schema | IR |
|---|---|
| `uniform_point_coordinates` | `geometry/values`: a `uniform` descriptor (`dims`, `origin`, `spacing`); `origin` is the partition's: the whole grid's moved by the block's `start` |
| `rectilinear` coordinates | a `cartesian` descriptor over the three axis arrays (`axes/[a]/values`) |
| `composite` coordinates | an `soa` descriptor over the three component arrays (`components/[c]/values`) |
| `array` coordinates | `geometry/values`, the points |
| `structured` cells | an entry `{shape, structured: {dims, start}}`: dims the points per axis, start the block's first point in the whole grid; `shape` `hexahedron`, `quad`, `line` or `vertex` by how many axes have cells |
| `single_type` cells | an entry `{shape, connectivity}`, the connectivity a row of corners per cell |
| `explicit` cells | an entry `{shape: "mixed", cell_types, offsets, connectivity}`: offsets (one more than the cells) made from the file's counts; constant cell types a `constant` descriptor |
| `polydata` cells | an entry for each kind with cells, in VTK's order: `poly_vertex`, `polyline`, `polygon`, `triangle_strip`, each `{shape, offsets, connectivity}` |
| point fields | `space: {family: H1, order: 1}`, `values` |
| cell fields | `space: {family: L2, order: 0}`, `cell_blocks/[b]/values` (one array over polydata's entries is a view per entry) |
| whole-dataset fields (`field_data`) | `space: {family: whole_dataset}`, `values` of any length |
| `vtkGhostType` | the points' `geometry/ghosts` or each entry's `cells/[b]/ghosts` |

`shape` uses the Fides cell-shape strings accepted by
`ConvertStringToCellShape` (`vertex`, `line`, `triangle`, `quad`,
`tetrahedron`, `hexahedron`, `wedge`, `pyramid`), `mixed`, and polydata's
four kinds.

## Fusion types (`coordinate_system`, `cell_set`)

The fusion data models keep a shape of their own, consumed only by the
Viskores importer: `coordinate_system/type` and `cell_set/type` are
`fides/xgc`, `fides/gtc` or `fides/gx`, and fields carry `association`.

| `coordinate_system/type` | children |
|---|---|
| `fides/xgc` | `rz_values` (flat interleaved R,Z of one plane, shared by every block), `num_planes_owned` (planes this block holds, see below), `num_stored_planes` (planes in the file), `num_total_planes` (planes in a full turn; more than stored for a wedge), `num_blocks`, `plane_start_id` (int64), `is_cylindrical` (uint8), `plane_offset` (float64, 0 or 0.5 for field-following meshes) |
| `fides/gtc` | `x_values`, `y_values`, `z_values` |
| `fides/gx` | `xm_values`, `xn_values`, `nfp_values`, `rmnc_values`, `zmns_values`, `lmns_values`, `phi_values`, `num_theta`, `num_zeta` (int64), `full_torus`, `theta_zero_mid`, `zeta_zero_mid` (uint8), `surface_min_idx`, `surface_max_idx` (int64, -1 = default) |

| `cell_set/type` | children |
|---|---|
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
regular data-set and cell-grid shapes. It hands the partitions to the
writer engine, whose "Write rules" (rules 1 to 13 of the comment on
`fides::FidesWriter` in `fides/internal/FidesWriter.h`) are the
authoritative statement of what can be written; this section summarizes
them and adds what is specific to the IR.

The first step fixes the file:

- The schema is written with the first step, so the first step fixes the
  kind of the file (data sets, cell grids or a collection), the names and
  order of collection items, and the structure of each data set or cell
  grid: the kinds of geometry and cells, the shape of cells of one shape
  (taken from the partitions with cells; some partition must have cells in
  the first step), the polydata kinds, the element types of the coordinate and cell
  arrays, and the fields. A later step cannot add or change any of it, and
  a step that differs is refused. A first step in which nothing has data is
  refused; later steps, and single ranks, may be empty (rules 1, 2, 4, 5,
  7).
- The structure is the same on every partition and every MPI rank: every
  partition of an item has the same kind of geometry and cells,
  and a field has one element type and component count everywhere.
- The fields of a data set are the point, cell and whole-dataset fields
  that the field filter (`SetWriteFields`) lets through, of all its
  partitions on all ranks in the first step. An empty array (a typed
  zero-length leaf, such as the cell field of a partition without cells)
  defines its field too.

Partitions without data, fields or cells (rule 3, rule 7):

- A data-set partition has data when it has at least one point; one
  without points is dropped (a partition with no `geometry`, or one whose
  geometry holds no points, is passed through as such and dropped). A
  partition with cells or fields but no `geometry` is refused: it is taken
  for a producer that left its points out. A cell-grid partition has data
  when it has cells.
- A partition of cells of one shape, mixed cells or polydata with points
  but no cells is written with an empty block of each of its cell variables
  and cell fields, and reads back with its points and no cells. In the IR
  its connectivity (and cell types) are typed zero-length leaves or absent;
  an entry of one shape without cells may leave out its `shape`.
- A polydata partition without cells of a kind that other partitions have
  puts an empty block of that kind's variables; an entry with fewer than
  two offsets is taken for an absent kind. Polydata cells without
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
mixed cells with not as many offsets (less one) as cell types, stored
points under `structured` cells with other than `dims[0] * dims[1] *
dims[2]` points, and a `uniform` or `cartesian` geometry with cells that
are not `structured` (`fides::FromViskores` stores such points).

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
- `structured` cells keep each block's `structured/start` (the global index
  of its first point; zeros when absent) over every kind of geometry. A
  `uniform` geometry writes it with the coordinate system, as before (the
  file holds the whole grid's origin: the partition's moved back by the
  start); over `cartesian` and stored points it is written to the variable
  `start` (`<item>/start` in a collection), which the schema names as
  `cell_set.start`. Readers that predate it ignore it, and files written
  without it read as before (every block starts at zero).
- Mixed `cell_types` and `offsets` may be any integer type. The file stores
  the cell types as uint8 and each cell's count of points (from the offsets)
  as int32, so other types are converted (copied), and values that do not
  fit are rejected. Several cell entries are written as one explicit cell
  set (their cell types and counts made); ghosts are written as
  `vtkGhostType` fields.
- An item holds data set or cell-grid partitions, not both.
- Cell-grid items of a collection share the file-scope (unprefixed) ADIOS2
  attributes that describe their structure; only their variables carry the
  item name, and each item's schema entry lists its cell types. Items with
  the same attribute on the same cell type must define it identically.
- Cell attributes are dynamic unless the writer is told otherwise
  (`DataSetWriter::SetStaticCellAttributes`); static attributes require
  every rank to keep its partition count between steps, and every partition
  the cell types it had cells of in the first step (rule 8).
- An `soa` geometry, fields other than point, cell and whole-dataset data
  (spaces of higher order), AMR boxes, octrees and the fusion types are not
  written today and throw. A partition with points but no `cells` is
  refused.

## Reserved for later additive work

- `soa` geometry on the write side.
- Higher-order fields, AMR and octrees on the write side.

Consumers should ignore unknown children rather than fail, so that
additive extensions do not break older backends.

## Example: uniform grid, one block, two fields

```yaml
items:
  - partitions:
      - geometry:
          space: {family: "H1", order: 1}
          values:
            kind: "uniform"
            dtype: "float64"
            num_tuples: 1000
            num_components: 3
            dims: [10, 10, 10]
            origin: [0.0, 0.0, 0.0]
            spacing: [1.0, 1.0, 1.0]
        cells:
          - shape: "hexahedron"
            structured: {dims: [10, 10, 10], start: [0, 0, 0]}
        fields:
          - name: "temperature"
            space: {family: "H1", order: 1}
            values: <external float32[1000]>
          - name: "velocity"
            space: {family: "L2", order: 0}
            cell_blocks:
              - values: <external float64[2187]>
                values_num_components: 3
```
