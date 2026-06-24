## Fix use-after-free for VTK arrays that share a buffer

When two fields reference the same ADIOS variable, the read plan
deduplicates the read so both fields share a single buffer. The VTK
backend wraps each field in its own zero-copy `vtkDataArray`, so the
two arrays alias one block of memory. Fides previously tracked these
buffers in a map keyed by pointer, so the second array's registration
overwrote the first. Destroying either array then released the shared
buffer while the other array was still using it, leaving a dangling
pointer.

Fides now keeps one reference per wrapping array, so a buffer shared by
several VTK arrays (including the separate components of struct-of-arrays
coordinates) stays alive until the last array that uses it is destroyed.
