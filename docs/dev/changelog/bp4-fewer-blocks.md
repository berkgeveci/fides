## Read BP4 files step by step when a target has fewer partitions

Reading a BP4 file step by step no longer aborts the process when a data set
or cell grid stored in local arrays (one block per partition, as cell grids
are written) has fewer partitions in a step than in an earlier one: for
example 2 partitions then 1, or 2, none, then 1. Each step is now read with
the partitions it holds.

The abort came from ADIOS2: at every step the reader asked it for the full
information of every variable, which includes a min/max. For a local array,
BP4 computes that min/max from the block the reader had selected in an
earlier step, and fails when the step has fewer blocks; the failure happens
where ADIOS2 cannot report it, so the process terminated. The reader now asks
only for the names and types of the variables. BP5 files and random access
were not affected.
