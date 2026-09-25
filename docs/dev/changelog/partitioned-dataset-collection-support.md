## Support for PartitionedDataSetCollection (PDC) read and write

Fides can now read and write *collections* of datasets in a single ADIOS2
file. Each collection holds one or more named items, each item is itself
a partitioned dataset (the unit Fides has always supported), and an
optional assembly tree expresses logical groupings over the items. On
the VTK side a collection materializes as a
`vtkPartitionedDataSetCollection` carrying a `vtkDataAssembly`; on the
Viskores side it is a `std::vector<viskores::cont::PartitionedDataSet>`,
one entry per item.

### Schema

A collection is described by a JSON data model with a top-level
`datasets` array. Each entry has a `name` (which doubles as the ADIOS2
variable group prefix for the item's variables) and a `data_set` body
of the exact shape previously used at the top level of a single-dataset
schema:

```json
{
  "Fides_Generated": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "datasets": [
      {
        "name": "fluid",
        "data_set": {
          "coordinate_system": { "...": "..." },
          "cell_set":          { "...": "..." },
          "fields": [ { "name": "temperature", "...": "..." } ]
        }
      },
      {
        "name": "vapor",
        "data_set": {
          "coordinate_system": { "...": "..." },
          "cell_set":          { "...": "..." },
          "fields": [ { "name": "density", "...": "..." } ]
        }
      }
    ]
  }
}
```

Variable references inside each `data_set` body stay bare (e.g.
`"variable": "dims"`); the reader resolves them against the item's
group prefix (`fluid/dims`, `vapor/dims`).

An optional top-level `assembly` tree adds named subtrees over the
items. Leaf nodes reference items by name:

```json
"assembly": {
  "name": "root",
  "children": [
    { "name": "by_role", "children": [
        { "name": "carrier", "datasets": ["fluid"] },
        { "name": "tracer",  "datasets": ["vapor"] } ] }
  ]
}
```

`step_information` remains a top-level key.

### Selecting which items to read

A new metadata key `fides::keys::DATASET_SELECTION()` filters which
items are materialized:

```cpp
fides::metadata::MetaData selections;
selections.Set(fides::keys::DATASET_SELECTION(),
               fides::metadata::Vector<fides::metadata::String>{
                 fides::metadata::String("fluid") });

auto ir = reader.ReadDataSet(paths, selections);
```

`DATASET_SELECTION` applies to both code paths: when a `datasets[]`
schema is in use it picks items from the schema; when the file has
multiple ADIOS2 variable groups but no `datasets[]` schema it picks
groups by name. The legacy `GROUP_SELECTION` key continues to select a
single group for the single-dataset path.

`DataSetReader` exposes the available item names directly:

```cpp
std::vector<std::string> names = reader.GetDataSetNames(paths);
```

For schemas with a `datasets[]` array this returns the schema-declared
item names in declaration order; `paths` is ignored. For single-dataset
schemas read against a `.bp` containing multiple ADIOS2 variable groups
this opens the step source and returns the discovered groups in
name-sorted order. The returned names are exactly the keys consumed by
`DATASET_SELECTION`, so the same selection API works in both cases. With
an empty `paths` and a single-dataset schema the result is empty (the
source can't be opened) — pass real `paths` to enumerate.

### Reading a collection

The reader returns one IR item per selected data set, in schema order,
each carrying its name (`/items/[i]/name`), and the schema's `assembly`
tree verbatim under `/assembly/` (also available before any read through
`DataSetReader::GetSchemaAssembly()`). With the Viskores adapter:

```cpp
std::vector<viskores::cont::PartitionedDataSet> datasets =
  fides::ToViskoresCollection(*ir, selections);
```

VTK's `vtkFidesReader` materializes a `vtkPartitionedDataSetCollection`
whose item names populate a `vtkDataAssembly` under a synthesized
`__fides_auto_names` subtree; any `assembly` subtrees declared in the
schema become its siblings, with leaf nodes resolved to the correct
dataset slots.

### Writing a collection

An IR with several items (or one named item) is written as a collection
by `fides::io::DataSetWriter`; `OutputBuilder::SetAssembly` attaches the
assembly tree:

```cpp
fides::OutputBuilder builder;
conduit::Node& fluid = builder.AddItem();
fluid["name"] = "fluid";
// ... AddPartition / BindBuffer ...
builder.SetAssembly(assemblyTree);

fides::io::DataSetWriter writer(fileName, "BPFile");
writer.BeginStep();
writer.Write(builder);
writer.EndStep();
writer.Close();
```

For Viskores, `fides::io::ViskoresDataSetWriter` accepts parallel name and
dataset vectors plus an optional assembly node; Viskores itself has no
assembly concept:

```cpp
std::vector<std::string> names = { "fluid", "vapor" };
std::vector<viskores::cont::PartitionedDataSet> datasets = { fluidPDS, vaporPDS };
writer.Write(names, datasets);
```

On the ADIOS2 side, each item's variables are written under its item
name as a variable group prefix (`fluid/temperature`, `vapor/density`,
etc.), and a single `datasets[]` schema with the assembly tree is
emitted once on the first write of the run as the `fides/schema`
attribute.

### Per-item storage layout, and a file-size note

Each collection item gets its own set of group-prefixed ADIOS2
variables for its coordinates, cells, and fields. Write-side
deduplication of shared arrays is not implemented in this revision:
if two items happen to share an identical mesh in memory, the writer
serializes both copies to disk under their respective item prefixes.

Where you control the producer, the natural way to avoid this is to
express the shared-mesh case as a single item carrying multiple
fields rather than several items each with their own copy of the
mesh. The PDC-of-mesh shape is intended for items whose coordinates
and cells genuinely differ.

### Compatibility

Single-dataset schemas continue to work unchanged, both for reading
and writing. Output produced by the writer for a single-dataset
input is byte-identical to what previous versions of Fides emitted.
Multi-group ADIOS2 files written without a `datasets[]` schema (for
example, files produced by other tools) are now read as a collection
by default, with one item per ADIOS2 variable group.
