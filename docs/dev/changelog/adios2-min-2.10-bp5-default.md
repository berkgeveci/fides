## Require ADIOS2 2.10 and write BP5 by default

Fides now requires ADIOS2 2.10.0 or later, the first release that always
builds the BP5 engine. Configuring against an older ADIOS2 fails in CMake,
and the installed Fides package config requests the same minimum version.

`FidesWriter` and `FidesDataSetWriter` now default to the `BP5` engine instead
of `BPFile`. `BPFile` already wrote BP5 when ADIOS2 had BP5 enabled, so files
are unchanged for most users; the default now names the engine explicitly.
Pass `"BP4"` (or any other engine name) as `outputMode` to choose a different
engine, or use `SetAdiosConfigFile`, which overrides `outputMode`.

Reading is unchanged: the reader still opens files with the `BPFile` engine,
which detects BP3, BP4, and BP5 files.
