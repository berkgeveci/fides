## Read data sets and cell grids that have no data in a step

A writer leaves out every variable of a data set or cell grid, or of an item
of a collection, that has no data in a step, and may write fields at a
different cadence than the mesh. The reader now handles both, step by step
and when selecting a step with `STEP_SELECTION`:

- A target without static arrays has data in a step when one of its
  variables has blocks in it. Otherwise it is read with no partitions in that
  step. Before, a cell grid threw ("cell_grid file has no readable variable
  blocks ...").
- A target with static arrays keeps them: static declares that an array does
  not change between steps, so the target is read in every step in which its
  static arrays can be read (by random access, from the first step that holds
  them; step by step, from the first step that holds them on). Its other
  arrays (fields, cell attributes) are present only in the steps that have
  blocks for them. For example, a static mesh written once with a field
  written in steps 0 and 2 is read in steps 1 and 3 without the field.

A data set needs its coordinates: when they are not static and not in a step,
the data set has no partitions in that step, even if its cell set is static
(a mesh with fixed topology and moving points). Before, such a step was read
as partitions with cells but no points.

A file has no marker for a target being empty in a step, so a step without a
target's non-static arrays could mean either that the target is empty or that
these arrays were not written in that step. Static arrays settle it: the
reader keeps them. The Fides writer's step rules (a later change) refuse a
step in which a target with static arrays is empty.

Read step by step, a static cell-grid role read before the first step that
holds it is no longer cached as empty, so the cell grid is read from that
step on.

This is tested with BP5 files only: ADIOS2 2.13 crashes when opening a BP4
file that has a step without any variables.

`ReadMetaData` now reports `NUMBER_OF_STEPS` for a cell-grid schema without
`step_information` (the writer's cell-grid schema has none unless the file has
time values), taking the steps of the cell grid's data source. Before, the
number of steps was missing, so a random-access reader could not tell how many
steps to offer.
