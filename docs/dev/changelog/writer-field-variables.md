## The writer puts each field in a variable named after its association

`FidesWriter` (and `FidesDataSetWriter`, for VTK and Viskores data) put a
data-set field in an ADIOS2 variable named after the field alone, next to
the variables the writer defines itself (`dims`, `coordinates`,
`connectivity`, ...) and the step's time (`time`). A field named like one of
them, or a point field and a cell field with one name, could not be written,
and were refused.

A point field `density` is now written to the variable `points/density`, a
cell field to `cells/density` (`<item>/points/density` in a collection). The
schema names the variable in the field's `array`; the field's name, and what
the reader returns, are unchanged. So a field may be named `dims`,
`coordinates`, `connectivity` or `time` (also with `SetCurrentTime`), and a
point field and a cell field may share a name. This changes the layout of
the files the writer writes; files written before, whose schema names the
unprefixed variables, still read. Cell-grid arrays keep their variable
names.

What still cannot be written, and is refused before anything is written:
two fields of one association with one name in a partition (one variable);
and, in a step with a time, a cell-grid array written to the variable
`time`.

The reader finds the groups of a file by variables with a prefix, such as
`<group>/coordinates`. It no longer takes a variable under `points/` or
`cells/` for the data set of a group when the file has the same variable
without a prefix, so a field named `coordinates` (written to
`points/coordinates` next to the writer's `coordinates`) does not make
`GetGroupNames` report a group `points`, and `vtkFidesReader` reads the
data set. A file whose groups are named `points` or `cells`, without
variables outside the groups, reads as before.
