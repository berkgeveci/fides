## Conduit is now a required dependency

Fides now requires Conduit to configure and build. Previously Conduit was an
optional dependency enabled with `FIDES_USE_CONDUIT`, guarding the
`ConduitDataSource` backend and the Conduit-related public API.

Conduit is the substrate of the Fides intermediate representation that the
reader and writer are being migrated to, so it can no longer be optional.

Changes:

- `find_package(Conduit REQUIRED)` runs unconditionally; `Conduit_ROOT` or
  `Conduit_DIR` may be used to hint its location.
- `conduit::conduit` is now a `PUBLIC` link dependency of Fides (of the
  `fides_core` target since the library was split) and `FidesConfig.cmake`
  calls `find_dependency(Conduit)` unconditionally.
- `ConduitDataSource` is always compiled. The `"conduit"` data source type is
  always accepted by `MakeDataSource`.
- `FIDES_USE_CONDUIT` is kept as a CMake variable (always `ON`) and as a
  preprocessor macro (always `1`) so that downstream code written against the
  optional-Conduit era keeps configuring and compiling. It will be removed in
  a future release. `HasConduitSupport()` is gone, together with
  `HasVTKSupport()` and `HasViskoresSupport()` (see the intermediate
  representation entry): Conduit is always present.
- The `Conduit` component of `find_package(Fides COMPONENTS ...)` is always
  found.
