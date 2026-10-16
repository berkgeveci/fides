## TODO

- Do not allow empty `.json` files to pass the schema validator.
- Incorporate the schema validation work done by Zhe Wang. - Caitlin: Partially done as validation tests, but planning to add a validation step in Fides directly
- Allow loading both files and strings in `DataSetReader`. - Caitlin: In progress

## Left over from the review of the Conduit IR work

Confirmed, low impact.

Viskores adapter (`fides/viskores/`):

- A point field named `coords` replaces the coordinate system in `ToViskores`.
- `ToViskores` does not validate field sizes against the mesh, or that
  `array` coordinates have three components.
- XGC 2D fields are added to the data set twice (once as read, once
  expanded), which makes Viskores print a size warning per field per step.
- GTC wedge connectivity and the XGC field-following index checks are
  recomputed on every `ToViskores`; they used to be cached.
- One cell-grid item makes `ToViskores` / `ToViskoresCollection` throw for
  the whole collection, even when only the other items are wanted.
- GTC plane insertion silently skips non-float point fields and leaves them
  with the wrong size; it used to throw.
- The fusion selection keys are split between `ReadDataSet`
  (`FUSION_PERIODIC_CELLSET`, the XGC `PLANE_INSERTION` check) and
  `ToViskores` (GTC `PLANE_INSERTION`, `ADD_R/PHI/PSI`); passing the
  selections to only one of the two silently changes the result.
- Zero-copy handles from `ToViskores` are writable and write into ADIOS /
  Conduit memory or the reader's static cache.

Installed CMake package (`cmake/Config.cmake.in`):

- `find_dependency(MPI COMPONENTS C)` fails for a consumer that only enables
  CXX when Fides was built with MPI.
- `find_dependency(Viskores)` runs whenever Fides was built with Viskores,
  even for a consumer that only links `fides::fides_core`.
- The sibling-wheel hints set `ADIOS2_DIR` / `Conduit_DIR` even when the
  consumer pointed at them through `*_ROOT` or `CMAKE_PREFIX_PATH`.
- `FIDES_USE_MPI` leaks into the consumer's scope.

Reader and writer edge cases:

- `PLANE_SELECTION` (Python `plane_selection`) is accepted but no reader uses
  it; XGC blocks are selected with `BLOCK_SELECTION`.
- An out-of-range `STEP_SELECTION` is accepted silently.
- `BeginStep()` after `Close()` succeeds; `EndStep()` without `BeginStep()`
  surfaces a raw ADIOS error.
- `composite` coordinates, SOA fields and the constant `cell_types` form
  are readable but not writable.

Python bindings:

- MPI is initialized on import of an MPI-enabled build even for serial use,
  with no thread level requested.
- `Reader` and `Writer` are not context managers.
- Arrays fetched from `Data.node` with Conduit's API are writable and write
  into the reader's buffers (`Data.array` returns read-only arrays).

Build and packaging:

- `MPI_DEFS` is used by `python/CMakeLists.txt` and `tests/CMakeLists.txt` but
  never defined.
- `tests/tests.viskores.cmake` adds the include directory
  `${CMAKE_SOURCE_DIR}/internal`, which does not exist.

Tests:

- Nothing in ctest exercises the Python bindings with an MPI communicator.
- `ToViskores` paths without a test: constant `cell_types`, SOA
  `components`, the `polydata` / `cell_grid` / wrong-dtype error paths,
  GTC plane insertion with float64 coordinates.

Documentation:

- `CLAUDE.md` lists GEM, GTX and GX among the predefined data models; only
  uniform, rectilinear, unstructured, unstructured_single and xgc are
  registered.
