## Fides reads and writes a backend-agnostic intermediate representation

Fides no longer produces or consumes VTK or Viskores objects in its core.
Both directions of the library now go through one public, backend-agnostic
intermediate representation (IR): a `conduit::Node` tree held by
`fides::OutputBuilder` (`fides/OutputBuilder.h`) whose layout is the
contract documented in `docs/dev/ir.md`. Bulk arrays are bound zero-copy
as `fides::Buffer` and recovered with `fides::BufferFromNode`.

Reading:

```cpp
fides::io::DataSetReader reader("model.json");
auto ir = reader.ReadDataSet(paths, selections);   // std::shared_ptr<fides::OutputBuilder>
```

`ReadDataSet` returns the IR for every schema: plain data sets, `datasets[]`
collections (one named item per data set plus the `/assembly/` tree, also
available before any read through `DataSetReader::GetSchemaAssembly()`),
`cell_grid` schemas and the XGC / GTC / GX fusion models, whose raw inputs
are recorded with the `fides/xgc`, `fides/gtc` and `fides/gx` coordinate
system and cell set types.

Writing:

```cpp
fides::io::DataSetWriter writer("output.bp");
writer.BeginStep();
writer.SetCurrentTime(t);
writer.Write(ir);          // any fides::OutputBuilder
writer.EndStep();
writer.Close();
```

The wire format and the embedded schema are those of earlier versions, so
files written by earlier Fides versions read back identically. Files
written now name their field variables after the field's association
(`points/<name>`, `cells/<name>`, `field_data/<name>`, see below); the
schema records those names, and earlier readers follow it. One exception:
an earlier reader finds the groups of a file by the prefixes of its
coordinates variable, so it takes a file with a field named like that
variable (`points/coordinates`) for a file of groups. Files with empty
blocks (see below) are written with BP5 or SST only.

Backends consume the IR outside the core:

- Viskores: the optional adapter library built with `FIDES_USE_VISKORES`
  installs `fides/viskores/Adapter.h` with `fides::ToViskores(ir,
  selections)`, `fides::ToViskoresCollection`, `fides::FromViskores(pds,
  builder)`, `fides::FromViskoresCollection` and the convenience
  `fides::io::ViskoresDataSetWriter`. The fusion post-processing (XGC
  extrusion, field-following interpolation, GTC plane insertion, GX Fourier
  synthesis, periodicity and the optional `R` / `Phi` / `Psi` fields) runs
  inside `ToViskores`, driven by the same `fides::keys::fusion` keys as
  before, which are now its options: pass them to `ToViskores`.
  `ReadDataSet` ignores them, and the IR it produces is the same with or
  without them.
- VTK: VTK's `IO/Fides` module materializes `vtkPartitionedDataSet` /
  `vtkPartitionedDataSetCollection` / `vtkCellGrid` from the IR and emits
  the IR for `vtkFidesWriter` itself, and links Fides as an external
  package. Fides has no VTK dependency any more.

In-memory Conduit sources register their node directly:

```cpp
std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
```

Removed, with their replacement:

- `fides::DataContainer`, `ConcreteDataWrapper`, `GetDataAs`,
  `GetAsViskoresPDS`, `GetAsViskoresCollection`, `GetAsVTKPDS`,
  `GetAsVTKPDC`, `GetAsConduit`, `Wrap`, `WrapExternal`: use the IR and
  `fides::ToViskores` / `ToViskoresCollection`.
- `fides::DataSetType` and `ReadDataSet(..., DataSetType)`: `ReadDataSet`
  returns the IR.
- `fides::io::FidesDataSetWriter` (`fides/FidesDataSetWriter.h`): use
  `fides::io::DataSetWriter` with an IR, or `fides::io::ViskoresDataSetWriter`
  for Viskores data. The Viskores-only `fides::io::DataSetWriter` /
  `DataSetAppendWriter` that were deprecated in 2.1 are gone as well; the
  append use case is the explicit step lifecycle above.
- `fides::FidesWriter` and `fides/PartitionInfo.h`: internal now.
- `HasVTKSupport`, `HasViskoresSupport`, `HasConduitSupport`: check
  `FIDES_USE_VISKORES` in `fides/FidesOptions.h`; Conduit is always present.
- `FIDES_USE_VTK` and the `VTK` component of `find_package(Fides)`.
- `fides::io::ExternalDataRegistry::Register` takes a `conduit::Node*` or a
  `std::shared_ptr<conduit::Node>` instead of a `DataContainer`.

Public headers that Fides 1.3.0 installed and that are gone are still
installed at their old paths as stubs holding a single `#error` that names
the replacement, so that including one fails with that message instead of
"file not found" or a stale copy left in the prefix by an older install.
`fides/xgc/XGCCommon.h` is such a stub (the XGC plane bookkeeping is internal
now; read XGC data with `DataSetReader` and build its geometry with
`fides::ToViskores`), next to the stubs installed for the data model headers
that moved to `fides/internal/` (`fides/Array.h`, `fides/CellSet.h`,
`fides/CoordinateSystem.h`, `fides/DataModel.h`, `fides/Field.h`,
`fides/Value.h`, `fides/predefined/*.h`).

The library is split in two CMake targets. `fides::fides_core` holds the
reader, the writer and the IR and depends on ADIOS2, Conduit and RapidJSON
only; `fides::fides_viskores` (built with `FIDES_USE_VISKORES`, on by
default) holds the adapter and links Viskores. `fides::fides` remains as
an umbrella that links both, so existing `target_link_libraries(...
fides::fides)` lines keep working; backend-agnostic consumers link
`fides::fides_core`. The adapter's symbols use `FIDES_VISKORES_EXPORT`
from `fides/fides_viskores_export.h`; the core keeps `FIDES_EXPORT` from
`fides/fides_export.h`.

The writer checks the IR against its write rules before it writes anything
(`docs/dev/ir.md`, "Writer constraints"; the rules themselves are in
`fides/internal/FidesWriter.h`): array lengths must match the partition's
points and cells, uniform / rectilinear coordinates must come with
structured cells, and the structure of a data set (types, fields, element
types) is the same on every partition and rank and fixed by the first
step. A malformed IR is an exception on every MPI rank, not a corrupt file.
What the rules allow is written: partitions without points are dropped,
partitions with points but no cells, without some field, without cells of
some polydata kind or of some cell-grid cell type are written with empty
blocks (BP5 and SST; other engines refuse them) and read back without what
they lacked.

The IR carries arrays of zero tuples as typed zero-length leaves
(`Buffer::HasType()`, `Buffer::IsTypedEmpty()`), told apart from absent
arrays, so the element type and component count of an empty array (the
connectivity of a cell set without cells, the cell field of a partition
without cells, an empty block of a file) survive the reader, the adapters
and the writer. `fides::io::DataSetWriter::FailWrite` lets an IR producer
report a failure on one MPI rank so that every rank throws instead of
waiting in the write's collective calls; `fides::io::ViskoresDataSetWriter`
uses it, and other producers (VTK's IO/Fides) must.

Python bindings (`-DFIDES_ENABLE_PYTHON=ON`, needs pybind11 and a Conduit
built with Python support for the same interpreter) expose the same two
classes with the IR carried as `conduit.Node` objects:

```python
import fides
reader = fides.Reader("model.json")
reader.set_data_source_path("source", "data.bp")
meta = reader.read_metadata()                       # dict
data = reader.read({"step_selection": 2})           # fides.Data
node = data.node                                    # zero-copy conduit.Node view
values = data.array("items/0/partitions/0/fields/0/values")  # one array, owns its memory

ir = fides.IR()                                     # fides::OutputBuilder
p = ir.add_partition(ir.add_item())
...                                                 # structure with Conduit's API
ir.bind(p["fields"].append(), "values", values)     # BindBuffer: the IR keeps the array

writer = fides.Writer("out.bp")
writer.begin_step()
writer.write(ir)                                    # or a Data, or any conduit.Node in the IR layout
writer.end_step()
writer.close()
```

Ownership follows the C++ rules of `docs/dev/ir.md`. `data.array(path)` is
`BufferFromNode`: a read-only numpy array whose base keeps that one array's
memory alive. `fides.IR` is `OutputBuilder` (`add_item`, `add_partition`,
`bind`, `set_assembly`), whose `bind` keeps the bound array alive.
`data.node` shares ownership of the whole read, so it may outlive the
`Data` and the `Reader`; `data.copy()` returns an independent deep copy.
`Reader.set_data_source_node(source, node)` serves a `conduit` data source
from an in-memory node, which the reader and the data read from it keep
alive; calling it again serves the next read from the new node. Constructors accept an `mpi4py` communicator when
mpi4py was available at configure time. The package installs under
`<prefix>/python-modules/fides`.

`fides::OutputBuilder::SetExternal(tree, lifetime)` adopts an IR tree built
outside the builder without copying it; the Python writer uses it for
`conduit.Node` input. Any Conduit layout is accepted (node-owned leaves,
compacted trees, strided numpy views; the last are copied when read).

Two additions to what is written, both ignored by earlier readers:

- Structured cell sets over rectilinear or explicit points record each
  block's global start in a `start` variable, referenced from the schema as
  `cell_set.start` (uniform grids already did through their coordinate
  system). Multi-block rectilinear and curvilinear grids keep their extents.
- Whole-dataset fields (`fields/[k]/association: "whole_dataset"`) are
  written as `field_data` fields instead of being dropped.

The writer also accepts what used to fail or corrupt the file: a point and
a cell field of the same name (or a field named like a mesh variable) go to
distinct variables, explicit `cell_types` / `number_of_vertices` of any
integer type are converted, and collections are written correctly with
engines that defer their puts (BP4). With MPI, ranks agree on the kind of
data a step writes, so a rank without partitions works for cell grids as
well; the fields of a step are those of all ranks (a rank without a field
puts an empty block of it), and ranks that disagree on the element type or
component count of a field or an array get an exception instead of an
unreadable file. Polydata partitions may carry different cell
kinds (across partitions and ranks): a kind that the first partition lacked
used to be left out of the schema and lost.

`fides/IRDecode.h` exports the helpers every consumer of the IR uses to read
its leaves: `RequireChild`, `ReadInt64Triple`, `ReadFloat64Triple`,
`ReadCellSetStart`, `RequireBuffer`, `FlatBufferFromNode` and
`IsFusionType`. They read any Conduit layout (strided, offset, byte-swapped)
and report errors with the Conduit path of the offending node. Consumers
(the writer, the Viskores adapter, VTK's IO/Fides) use them instead of
private copies. `docs/dev/ir.md` now states the ownership contract that
`OutputBuilder` and `BufferFromNode` implement.

`fides::FromViskores` records a structured cell set's global point index
start and whole-dataset fields accordingly, keeps float64 rectilinear axes
rectilinear, and shares (rather than copies) any array whose values already
sit in one flat buffer.

`ReadDataSet` no longer requires a preceding `ReadMetaData` for data models
whose field list comes from attributes of the file.

Conduit is a required dependency: it is the substrate of the IR.
`find_package(Conduit REQUIRED)` runs unconditionally, `conduit::conduit`
is a `PUBLIC` link dependency of `fides`, and `FIDES_USE_CONDUIT` stays
defined (always on) for downstream configure checks. `fides::Buffer`
replaces `RawArray`, which remains an alias.
