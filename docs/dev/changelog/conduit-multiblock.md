# Read Conduit variables with more than one block

A Conduit data source can now provide a variable as several blocks, the way an
ADIOS2 variable has one block per writer rank. Put the blocks under
`variables/<name>/blocks` (or the schema's `blocks_path`), each with its own
`data` and `shape` and optionally a `start`, and keep `dtype` at the variable
level. Each block becomes one partition of the output, and block selections
are honored, so a single process can hand several blocks to Fides in one
Conduit node, for example when forwarding ADIOS2 blocks from M writers to N
readers. An empty `blocks` list is a variable with no blocks on this rank and
reads as nothing. Without a declared `dtype`, all blocks must store the same
type. Variables without `blocks` are read as a single block, as before.

`shape` and `start` are used in the order they are stored, which for
structured data (anything read through `variable_dimensions`) must be
fastest-varying first: x, y, z. This is the reverse of an ADIOS2 block's
`Count` and `Start`, so a producer that copies ADIOS2 block metadata into a
Conduit node must reverse both for such variables, while leaving tuple shapes
such as `{n, 3}` for points as they are. `shape` and `start` may now have any
integer dtype; they no longer have to be `int64`.
