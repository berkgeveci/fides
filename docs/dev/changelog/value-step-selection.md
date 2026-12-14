## Read scalar values at the selected step

A value read from the data with `"source": "scalar"` ignored `STEP_SELECTION`:
a random-access read returned the value of the first step that holds the
variable, whatever step was selected. Scalar values are used for a custom
type's `values` and for a partitioning's `count`, so a count that changes
between steps gave the wrong number of partitions by random access (and the
read failed on the blocks it then selected).

A scalar value is now read at the selected step, as arrays are (see the
changelog entry on random-access step selection): a variable that is not in
the selected step reads as no value there. Step by step, nothing changes.

A value marked `"static": true` with `"source": "scalar"` or `"source":
"array_variable"` is now read from the first step that holds it, whatever
step is selected, and kept for later steps, as `"variable_dimensions"` values
and arrays already were. Before, `"static"` was ignored for these sources: a
static `"array_variable"` value written only once (such as a uniform grid's
spacing) was missing from the other steps by random access, and a static
scalar or `"array_variable"` value was missing from them step by step.

A partitioning's `count` is read in the step of the read it belongs to. With
`"distribution": "auto"`, a partitioned array that is not static counts its
blocks in the selected step too. `NUMBER_OF_BLOCKS` from `ReadMetaData`,
which has no step, counts the groups of the first step that holds the count.
