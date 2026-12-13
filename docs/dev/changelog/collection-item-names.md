## Collection item names are plain labels

The reader refused a `datasets[]` entry whose name was not a valid
`vtkDataAssembly` node name, and Fides's version of that rule reserves every
name starting with `da`. A collection written with names such as `damage`,
`a b` or `1a`, or with the name `FidesDataSetWriter` gives an unnamed item
(`dataset_0`, `dataset_1`, ...), could be written but not read back ("Schema
'datasets' entry name 'dataset_0' is not a valid vtkDataAssembly node
name").

A dataset (collection item) name may now be any non-empty string in the
schema, and any non-empty string without a `/` in
`FidesWriter::WriteCollection` (an item's variables are named
`<item>/<variable>`, and some variables have a `/` themselves, so with a `/`
in item names two items could write one variable); names must still be
unique.
The VTK reader keeps each item's exact name in the collection's `NAME`
metadata and makes a legal node name for it in the `__fides_auto_names`
subtree of the assembly (dropping the characters a node name cannot have,
and prefixing `_` to a name VTK reserves), without logging a VTK error; two
items may get the same node name there. Selecting items with
`DATASET_SELECTION` and referencing them from a schema assembly use the
exact names. Assembly node names keep their rules.
