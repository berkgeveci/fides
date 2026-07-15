## Faithful integer widths through the Conduit path

Fides now reads Conduit numeric buffers at their actual width instead of
forcing every buffer to 64-bit. A 32-bit Conduit array (for example, cell
connectivity) is read as 32-bit, so you no longer need to widen your data to
`int64`/`float64` before handing a Conduit node to Fides.

The per-variable `dtype` entry is now optional for Conduit data sources. When
you supply it, it still requests a specific output type, which may differ from
the stored buffer (for example, ask for `float` output from a `float64`
buffer). When you omit it, Fides uses the Conduit array's own type -- a Conduit
node is self-describing, so you no longer need to supply a redundant type
string just to read your data.

When building VTK arrays, Fides now uses VTK's canonical fixed-width types
(`vtkTypeInt32`, `vtkTypeInt64`, ...) rather than the platform C++ types. On
LP64 platforms a 64-bit integer array now reports `VTK_LONG_LONG` instead of
`VTK_LONG`, which VTK's downstream consumers -- including cell-grid rendering
-- expect. Previously a 64-bit connectivity array could crash cell-grid
rendering, because the renderer left the non-canonical `VTK_LONG` array
un-narrowed before uploading it to the GPU.
