# The tack layout

A data set described by its **geometry**, its **cells** and its **fields**,
as Tack describes one: the geometry is an `H1` field (its values at order 1
are the points), cells are a list of entries (a grid, VTK's mixed cells, or
blocks of one shape each), and every field lives in a space (`H1`, `L2`, ...)
rather than on "points" or "cells". It describes regular and finite-element
data alike, and is meant to replace the regular data model and the
finite-element prototype; it is implemented on its own, in
`fides/internal/tack_layout/` (`TackLayoutModel`), so it can.

The rule behind it: **the schema holds what is the same from run to run; the
data holds what changes.** The schema always says what a data set has
(`geometry`, `cells`, `fields`); where what one of them *is* lives in the
data, it points there with `{"attribute": "path"}`. Nothing is looked up in
the data unless the schema points to it, and a missing attribute is an error
that names its path.

## The schema

A body is recognised by its members: one with `geometry`, `cells` and
`fields` is a tack layout (there is no keyword for it), as one with
`coordinate_system` is the regular model. It may be the schema's body or a
`datasets[]` entry's (`data_set`).

```json
{
  "grid": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "step_information": {"data_source": "source"},
    "geometry": {
      "space": {"family": "H1", "order": 1},
      "units": "m",
      "values": {"kind": "uniform", "dims": "dims", "origin": "origin",
                 "spacing": "spacing", "start": "start"}
    },
    "cells": [{"shape": "hexahedron", "structured": {"dims": "dims", "start": "start"}}],
    "fields": [
      {"name": "density", "space": {"family": "H1", "order": 1}, "units": "kg/m^3",
       "values": "density"},
      {"name": "pressure", "space": {"family": "L2", "order": 0}, "units": "Pa",
       "values": "pressure"}
    ]
  }
}
```

Each part reads from the first data source the schema lists, unless it names
one (`data_source` on the geometry, a field, a cell entry or a `{blocks,
each}` object).

### Slots

Wherever an array is expected, the slot holds one of:

| the slot holds | meaning |
|---|---|
| a string | one array, a variable's name: over all points, or over all cells in cell order |
| a string with `{block}` or `{index}` | a template: each cell entry's own array, by its name or position; a variable that is not there gives that entry no values |
| a list | one entry per cell entry, in order (`""` for an entry without values) |
| an object with `kind` | an array descriptor (below) |
| `{"attribute": "path"}` | a pointer: what the slot holds is in the data |

One array over several cell entries (one value per cell) is split into a view
per entry, without a copy.

### Pointers

`{"attribute": "path"}` may stand for any value or subtree: a slot, a space's
order, the block list, every cell entry, every field. Fides reads the
attributes at and under `path` from the part's data source when the data is
read (so they may change from step to step) and puts them in its place; what
they hold may point further into the data.

- **ADIOS2**: flattened, path-named attributes. A string is a string, a
  string array a list of strings, numbers are numbers; `a/0/name`,
  `a/1/name`, ... are a list of objects (children named `0`, `1`, ...).
- **Conduit**: the same paths in the data source's node; a list may also be
  a Conduit list.

`fides/...` is a convention for the paths, not a rule.

A pointer may name the data source its attributes are in:
`{"attribute": "path", "data_source": "name"}`. As the whole `geometry`,
`cells`, `fields`, `sets` or `bases`, that data source is also where what it
loads is read from, unless an entry names its own (a bases list in a bases
file reads its nodes from that file).

### Geometry

```json
"geometry": {"space": {"family": "H1", "order": 2}, "values": "nodes",
             "num_points": "n_points", "dof_table": ["hex_dofs", "wedge_dofs"]}
```

An `H1` field without a name. Its space defaults to `H1` of order 1, whose
values are the points. Above order 1 its first `num_points` values are the
points (a number or a variable), and a dof table per cell entry (a row per
cell; a flat array is regrouped) numbers each cell's values.

The points' `ghosts` (VTK's `vtkGhostType` marks) and `global_ids` are the
geometry's, one per point: one array over the points, or a descriptor. Above
order 1 they need `num_points`. A cell entry's `ghosts` and `global_ids` are
its cells'.

### Cells

`cells` is a list of entries, each one kind of cells:

```json
{"shape": "hexahedron", "connectivity": "hex_rows"}
{"shape": "mixed", "cell_types": "types", "offsets": "offsets", "connectivity": "conn"}
{"shape": "hexahedron", "structured": {"dims": "dims", "start": "start"}}
```

- One shape: `connectivity` is a row of corners per cell (a flat array is
  regrouped).
- `mixed`: VTK's cells, with `offsets` (one more than the cells) rather than
  counts.
- `poly_vertex`, `polyline`, `polygon`, `triangle_strip`: cells of one kind
  and any size, `offsets` and a flat `connectivity` (vtkCellArray's layout).
  vtkPolyData is an entry of each kind it has, in VTK's order (vertices,
  lines, polygons, strips), so its cell data, one array over all of them,
  splits into one view per entry. Constant cell types are a descriptor (`{"kind": "constant",
  "value": [10]}`).
- `structured`: a grid's cells, implicit; `dims` are its points per axis and
  `start` the index of its first point in the whole grid (numbers or
  variables).
- Each may have a `name`, `ghosts` and `global_ids` (one per cell).

How much the schema says comes in three levels:

1. **The entries**, when they never change: as above.
2. **A block list in the data, and templates**:
   ```json
   "cells": {"blocks": {"attribute": "fides/blocks"},
             "each": {"connectivity": "{block}/connectivity", "ghosts": "{block}/ghosts"}}
   ```
   `fides/blocks` lists this run's blocks (`fides/blocks/0/name`,
   `fides/blocks/0/shape`, ...); `each` adds the slots every block has, by
   template. A block may give a slot itself. A template's missing `ghosts` or
   `global_ids` variable leaves that block without them.
3. **The entries in the data**: `"cells": {"attribute": "fides/cells"}`, each
   entry with its own name, shape and variable names.

### Block-structured AMR

```json
"geometry": {"values": {"kind": "uniform", "dims": "domain_dims", "origin": "origin",
                        "spacing": "dx0"}},
"cells": [{"shape": "hexahedron", "ghost_layers": 0,
           "boxes": {"lo": "box_lo", "hi": "box_hi", "level": "box_level"}}],
"hierarchy": {"kind": "amr", "ratios": "ratios"},
"fields": [{"name": "density", "space": {"family": "L2", "order": 0}, "values": "density"},
           {"name": "velocity", "space": {"family": "L2", "order": 0}, "components": 3,
            "component_layout": "blocked", "values": "velocity"}]
```

Each writing rank writes each variable as one block holding all its boxes (AMReX's
`MultiFab` on a rank, Tack's box set): a partition is a block, many boxes.

- The geometry is level 0's domain, a uniform lattice; a box's position follows
  from it, its level and its `lo`.
- `cells` is one entry with `boxes`: `lo` and `hi` are cell indices, `hi`
  inclusive (AMReX's and VTK's convention), three a box (a 2D box's missing axis
  is `lo 0, hi -1`), and `level` one a box (0 when not given). The shape is
  `hexahedron` or `quad`. `ghost_layers` (a number or a variable) grows every box.
- `hierarchy: {kind: amr, ratios}`: a ratio refines each level into the next, one
  a pair of levels (or three, a variable of three components).
- A field is point data (`H1` of order 1, `points`) or cell data (`L2` of order 0,
  `cells`): every box's values end to end in box order, one array a block. Its
  `offsets` (each box's first tuple, and the end) are computed from the boxes, by
  the field's space, the ghost layers and nothing else. Components are
  interleaved, or `component_layout: blocked` with `components`: a box's
  components one after another, AMReX's layout.
- The item has `hierarchy`: `kind`, `ratios`, and every block's boxes
  (`boxes/lo`, `hi`, `level`, `block`), whatever blocks are selected; the box
  lists are small, and read whole.

Not yet: a variable a level, ghost layers a box, face-centred fields, a box's own
geometry, sets.

### Octree forests

```json
"geometry": {"values": {"kind": "uniform", "dims": "root_dims", "origin": "origin",
                        "spacing": "root_spacing"}},
"cells": [{"shape": "hexahedron", "structured": {"dims": "root_dims"},
           "refined": {"kind": "octree", "tree": "tree", "level": "level", "key": "key"},
           "hidden": "mask"}],
"fields": [{"name": "density", "space": {"family": "L2", "order": 0}, "values": "density"}]
```

A structured grid of root cells, each the root of an octree (branching by 2
along each axis; `quad` roots for 2D forests). A node is its `tree` (its root
cell, x fastest), its `level` (0 at the root) and its `key` (its Morton key at
that level, the integer coordinates in the tree interleaved, x lowest). Every
node is stored, refined ones included, in pre-order, and nothing derived is:
positions, children and neighbours are made by the reader. The entry's cells
are the nodes, so a field is cell data (`L2` of order 0, `cells`) with one
value a node; `hidden` (one a node, nonzero) hides a node. A partition is a
writer's block of whole trees.

Not yet: values on leaves only, a refinement bitstream (HyperTreeGrid's), a
block's bounds, ghost nodes, a branching factor of 3, higher order on leaves,
sets.

### Fields and spaces

```json
{"name": "u", "units": "m/s",
 "space": {"family": "L2", "basis": "gauss_lobatto", "order": {"attribute": "fides/fields/u/order"}},
 "values": "{block}/u"}
```

- `space/family`: `H1` (point data at order 1, shared values above it),
  `L2` (cell data at order 0, a cell's own values above it), `points` and
  `cells` (values that are not functions: ids, flags, material numbers), and
  `whole_dataset` (VTK's field data: one array of any length, the data set's).
  `constant` is `L2` of order 0.
- `space/order`: a number, `"per_cell"` (then `orders`, an order per cell,
  as a slot), or a pointer.
- `space/basis`, `space/node_order`, and `space/nodes/<shape>/<order>` (a
  nodal basis's reference coordinates) are passed on as they are. `nodes`
  may instead name a basis (below).
- `H1` and `points` values are one array on the points (`values`); `L2` and
  `cells` values are per cell entry. `H1` may have a `dof_table` per entry.
- Counts are checked against the space, per cell entry of one shape: an `L2`
  field above order 0 has as many values as its cells' orders need (Q_p on
  lines, quadrilaterals and hexahedra, P_p on triangles and tetrahedra, their
  product on wedges; an order per cell summed), and a dof table's rows are as
  wide as its order's nodes. Pyramids, whose count depends on the basis (18 at
  order 2 in Tack and VTK, Bergot's 14 in a nodal basis), and `mixed` entries
  are not checked.
- `fields` may be a pointer to the fields in the data: a list of entries, or
  an object keyed by field name (`fides/fields/u/space/family`, ...).

A FIELDS selection chooses fields by name; `ReadMetaData` reports `H1` and
`points` fields as point fields and the others as cell fields.

### Named bases

A solver's nodes do not change during a run, nor between runs of one build:
they can be defined once, apart from the fields, often in a small file the
solver ships, and named.

```json
"bases": [{"name": "gl", "data_source": "bases", "identity": "solver 1.0, Gauss-Legendre",
           "nodes": {"hexahedron": {"2": "hex_gl_2"}, "wedge": {"2": "wedge_gl_2"}}}],
"fields": [{"name": "u", "values": "{block}/u",
            "space": {"family": "L2", "order": 2, "basis": "nodal", "nodes": "gl",
                      "nodes_identity": "solver 1.0, Gauss-Legendre"}}]
```

`bases` is a list of bases (or an object of them by name, or a pointer: with
ADIOS2, `bases/0/name`, `bases/0/nodes/hexahedron/2`, ... as attributes of
the bases file, `{"attribute": "bases", "data_source": "bases"}` in the
schema). Each has a `name`, `nodes` (`{shape: {order: array}}`), an optional
`identity` (a string, often a pointer) and its own `data_source`. A space
names one with `nodes: "<name>"`, and may check its `nodes_identity`.

Bases are static: resolved on the first read whose spaces name one, their
nodes read then and kept, so later reads touch neither (a one-step bases file
beside a stream of many steps). The IR has the nodes as if the space gave them
itself, plus `space/nodes_name` and `space/nodes_identity`.

### Sets

Named parts of the mesh: a boundary condition's faces, a material's cells, a
probe's points.

```json
"sets": [
  {"name": "corners", "on": "points", "ids": "corner_ids"},
  {"name": "wall", "on": "faces", "side_order": "cgns",
   "cells": "{block}/wall_cells", "sides": "{block}/wall_sides"}
]
```

- `on: "points"`: the points' ids (`ids`).
- `on: "cells"` and `on: "faces"`: members per cell entry, by the cell's index in
  its entry (`cells`, a slot per entry: a list, a template, ...), and for a face
  set each member's local face (`sides`, one per member), as Exodus and CGNS
  boundary conditions give them: a face named by a cell and its face needs no face
  numbering of its own. An entry without members has none (a template's missing
  variable, or `""` in a list).
- `side_order`: how local faces are numbered, `"vtk"` (the default, Tack's) or
  `"cgns"` (CGNS's face numbers less one), which the consumer maps.
- `sets` may be an object keyed by set name, or a pointer to the sets in the data.

Fides checks the vocabulary and that a face set has a side per member; a member's
range (a cell of its entry, a face of its shape) is the consumer's to check.

### Partitions

The partitions are the variables' blocks: every variable has one block per
partition, or one block for all of them (a whole grid's origin and spacing,
say), which every partition shares and which is read whatever blocks are
selected. A data set whose arrays are all computed from numbers has one
partition. `BLOCK_SELECTION` selects partitions.

### Static parts

`"static": true` on the geometry, a cell entry (or on `cells` given as
`{blocks, each}`, for every entry), a field or a set says it does not change
during the run: its variables are read on the first read that needs them,
copied, and the copies serve every later read, so a later step need not have
them (a mesh written in a stream's first step only). The copies are kept by
data source, variable and block selection: a read selecting other blocks
reads those once too. A variable that a part without `static` also reads is
read every time. Pointers are still resolved on every read; ADIOS2 keeps a
file's attributes for all its steps. `static` is a value like any other, so it
may be a pointer itself.

### Collections

A schema's `datasets` lists named datasets, each with its own body (a tack
layout, or any other model's), and an optional `assembly` groups them by name.
Where the list changes between runs (particle species, say), it is described in
the data, in the same levels as `cells`:

```json
"datasets": [
  {"name": "mesh", "data_set": {"geometry": ..., "cells": ..., "fields": ...}},
  {"name": "species", "names": {"attribute": "fides/species"},
   "each": {"data_set": {
     "geometry": {"values": "{dataset}/position", "static": true},
     "cells": [],
     "fields": [{"name": "weight", "space": {"family": "points"},
                 "values": "{dataset}/weight"}]}}}
],
"assembly": {"name": "run", "children": [{"name": "domain", "datasets": ["mesh"]},
                                         {"name": "particles", "datasets": ["species"]}]}
```

- A group, `{name, names, each}`: `names` lists its datasets (in the schema,
  or a pointer into the data), and `each` is each one's entry, `{dataset}` in
  its strings standing for the dataset's name. Fixed entries and groups stand
  side by side; a group's datasets take its place in the list. A group's
  `name` is optional and names no dataset: in the assembly it stands for all
  of its datasets.
- `datasets: {"attribute": "fides/datasets"}`: the entries themselves are in
  the data (`fides/datasets/0/name`, `fides/datasets/0/data_set/geometry/...`;
  with ADIOS2 as flattened attributes). The assembly's names are then checked
  when the data is read.

Groups and entries in the data are resolved on every read (and by
`ReadMetaData` and the dataset names), so they may change from step to step. A
dataset that stays keeps its model, and so what its model keeps (static
parts); an entry from the data keeps it while its description is unchanged.
`GetSchemaAssembly` gives the assembly as the schema has it (a group's name as
a leaf); the IR's has the group's datasets. An empty list (`cells` of a
dataset without cells) is an empty node in the data.

## Array descriptors

Wherever a slot expects an array, it may hold a descriptor: an object with a
`kind`, whose values are computed or are other arrays' values rearranged, as
Tack's implicit arrays are. Descriptors parse the same way in the schema and
in the data.

| kind | keys | value `k` |
|---|---|---|
| `soa` | `components`: scalar arrays | a tuple of `components[i][k]` |
| `constant` | `value`, `size`, `dtype` | `value` (one tuple) |
| `counting` | `start` (0), `step` (1), `size`, `dtype` | `start + k * step` |
| `uniform` | `dims`, `origin` (0), `spacing` (1), `direction` (identity), `start` (0) | the image's point `k`, the first axis fastest |
| `cartesian` | `axes`: three scalar arrays | `(x[i], y[j], z[l])`, the first axis fastest |
| `view` | `base`, `start`, `size` | `base[start + k]` |
| `strided` | `base`, `stride`, `offset` (0), `size` | `base[offset + k * stride]` |
| `permutation` | `base`, `ids` | `base[ids[k]]` |
| `concatenate` | `parts` | from the part holding `k` |

- `components`, `axes` and `parts` are a list of variable names, or of slots
  (a list, or an object whose children `0`, `1`, ... are slots); `base` and
  `ids` are slots. So descriptors nest; every chain ends in variables.
- A numeric key holds numbers, the same in every partition and step, or a
  string naming a variable, read per partition and step.
- `uniform`'s `start` is the index of the partition's first point in the
  whole grid: the partition's origin is `origin + start * spacing` (along
  `direction`'s axes), so `origin` stays the whole grid's.
- `size` may be left out where the slot fixes the count (values on the points
  or one per cell, ghosts, global ids, orders). A view or strided array
  without one runs to the end of its base.
- `dtype` names the element type of a `constant`'s or `counting`'s literal
  numbers (`float64` by default).
- A slot that regroups its values (the geometry into 3-tuples, connectivity
  into rows) regroups a scalar descriptor's values the same way.

The IR keeps descriptors as descriptors: `fides::IsArrayDescriptor` tells one
from an array, and `fides::MaterializeArray` (`IRDecode.h`; `Data.materialize`
in Python) computes its values for a consumer that does not handle the kind.

## The IR (a partition)

Every data model's data sets have this shape: the regular schema
(`coordinate_system`, `cell_set`, `fields`) is read into it too (`ir.md`,
"Data sets"), so a consumer reads one IR. The fusion types and cell grids
keep their own.

```
geometry/space/family                    "H1"
geometry/space/order                     int32 (absent when not given)
geometry/units                           optional
geometry/values                          an array or a descriptor
geometry/num_points                      int64, above order 1 when given
geometry/ghosts, global_ids              optional, one per point
geometry/cell_blocks/[b]/dof_table       optional, (cells, n)
cells/[b]/name                           optional
cells/[b]/shape                          a cell shape name, or "mixed"
cells/[b]/connectivity                   one shape: (cells, corners); mixed: flat
cells/[b]/cell_types, offsets            mixed; offsets for poly_vertex, polyline, polygon, triangle_strip
cells/[b]/structured/dims                int64[3], points per axis
cells/[b]/structured/start               int64[3]
cells/[b]/ghosts, global_ids             optional, one per cell
cells/0/boxes/lo, hi, level              AMR: the partition's boxes, (boxes, 3) and (boxes)
cells/0/ghost_layers                     AMR
cells/0/refined/kind, tree, level, key   octrees: "octree", one of each a node
cells/0/hidden                           octrees, optional, one a node
fields/[k]/name
fields/[k]/units                         optional
fields/[k]/space/family                  H1 | L2 | points | cells
fields/[k]/space/order                   int32, or "per_cell"; absent when not given
fields/[k]/space/basis, node_order       when given
fields/[k]/space/nodes/<shape>/<order>   when given
fields/[k]/space/nodes_name, nodes_identity  a named basis's
fields/[k]/values                        H1, points and whole_dataset
fields/[k]/cell_blocks/[b]/values        L2 and cells; a block without values has none
fields/[k](/cell_blocks/0)/offsets       AMR: each box's first tuple, and the end
fields/[k](/cell_blocks/0)/components, component_layout  AMR, blocked components
fields/[k]/cell_blocks/[b]/orders        an order per cell
fields/[k]/cell_blocks/[b]/dof_table     H1
sets/[k]/name, on                         points | cells | faces
sets/[k]/side_order                       when given
sets/[k]/ids                              a point set's
sets/[k]/cell_blocks/[b]/cells, sides     a cell or face set's, per cells entry
```

and on the item, for AMR:

```
hierarchy/kind                           "amr"
hierarchy/ratios                         int64, one a pair of levels (or 3: ratios_num_components)
hierarchy/boxes/lo, hi                   int64 (boxes, 3), every block's
hierarchy/boxes/level, block             int64, a box's level and the block it is in
```

`cell_blocks` has one entry per `cells` entry, in order. Arrays are the
producer's memory where the data source allows (Conduit, ADIOS2's inline
engine), and multi-component arrays carry `<key>_num_components` as
everywhere in the IR (`ir.md`). A field has no `association`: its space says
where its values are.

## Not done

- Consumers: Tack's reader (`tack.interop.fides`), `fides::ToViskores` and
  the writer read this IR (the last two its point and cell data, without
  higher orders, AMR or octrees); VTK's reader does not yet.
- AMR's and octrees' open points (above).
- Datasets described in ADIOS2 attributes cannot hold an empty list (an
  attribute has a value): a dataset without cells has no way to say so yet.
