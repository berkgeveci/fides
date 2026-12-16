## Collections described in the data

A schema's `datasets` may describe datasets whose list changes between runs.
A group, `{"name": ..., "names": ..., "each": ...}`, takes its dataset names
from the schema or from the data (`{"attribute": path}`), and makes each one's
entry from `each`, with `{dataset}` in its strings standing for the name;
fixed entries and groups stand side by side, and a group's name in the
assembly stands for its datasets. `datasets` may also point to the entries
themselves in the data (`{"attribute": "fides/datasets"}`, flattened ADIOS2
attributes or a Conduit subtree). Both are resolved when the data is read, so
they may change from step to step; a dataset that stays keeps its model.
