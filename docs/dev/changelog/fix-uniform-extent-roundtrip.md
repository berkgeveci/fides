## Preserve structured extent start for uniform grids

The VTK writer now records the lower corner of a uniform grid's structured
extent, and the reader restores it. Previously only the point dimensions,
origin, and spacing were written, so a `vtkImageData` whose extent did not
begin at `(0, 0, 0)` (e.g. a `vtkRTAnalyticSource` with extent `[-10, 10]`
on each axis) was read back in with its extent reset to begin at zero. That
shifted the grid by `-start * spacing` in world space, moving its lower
corner to where its center had been.

The writer now emits an additional per-partition `start` variable alongside
`dims`, `origin`, and `spacing`, and the uniform coordinate system in the
generated data model references it. The field is optional on read for backwards
compatibility, so files written before this change (with no `start` variable)
will continue to be read back in with the extent beginning at zero.
