## Agree on data-set fields across partitions, MPI ranks and steps

The data-set write path of `FidesWriter` (`Write` of `PartitionInfo`, and
data-set collection items; so also `FidesDataSetWriter`, for VTK and
Viskores data) no longer writes a field's values to the wrong partition, or
leaves a field out of the file without an error.

Each field is written to one ADIOS2 variable with one block per partition,
and the reader pairs the blocks with the partitions by position. The writer
used to define the field variables and the schema from each rank's first
partition in the first step, and to put no block for a partition without a
field. So a partition without a field shifted the values of the next
partitions onto it; a rank without data in the first step defined no field
variables; a field missing from that first partition, or added in a later
step, was left out of the file; and a field with another element type or
number of components on another partition failed after the step had
started, or was left out.

The writer now:

- merges, in the first step of a data set (or collection item), the written
  fields of all its partitions on all MPI ranks, and defines the variables
  and the schema from them on every rank, including the ranks without data.
  A field is a name and an association; an empty array (the cell field of a
  partition without cells) defines its field too. Each collection item has
  its own fields;
- refuses a field with a different element type or number of components on
  two partitions or ranks;
- refuses, in a later step, a field that was not in the first step, or that
  changed since;
- writes, in every step, an empty block of a field for each partition with
  points (with cells, for a cell field) without it, so that a field on only
  some partitions reads back on those and not on the others. Only the BP5
  and SST engines read empty blocks back; with other engines such a step is
  refused, with a message saying to use BP5. A field on no partition in a
  step is not written, and reads back as absent in that step, as before.

These refusals are thrown on every MPI rank together, before anything is
written to the step. In the first step of a partitioned dataset, when the
ranks with data have different fields, every rank sends its fields to every
other (one more exchange, in that step only); when they have the same ones,
only the ranks without data get them, from the lowest rank with data, and
not at all when every rank has data. A collection sends them with the
schema, which it exchanges in its first step anyway. Later steps make no
more MPI calls than before.
