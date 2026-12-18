## fides_ir: the intermediate representation as its own library

The IR's API is now a library of its own, `fides_ir` (`fides::fides_ir`,
CMake package `FidesIR`, sources in `ir/`), which depends on Conduit only:
`fides/OutputBuilder.h`, `fides/IRDecode.h`, and `fides/IRTypes.h`, which
holds what `fides/FidesTypes.h` had of the IR's vocabulary (`Buffer`,
`DataType`, `MemorySpace`, `CellShape`, `FieldAssociation`, their
conversions, and `kAutoNamesAssemblySubtree`). Any code can build or read an
IR with it, without ADIOS2, MPI or the rest of Fides.

`fides_core` links `fides_ir` publicly and `FidesTypes.h` includes
`IRTypes.h`, so code that links Fides and includes its headers compiles as
before. `FidesConfig.cmake` finds `FidesIR` itself (in the build tree, or
installed next to Fides). `ir/` also builds on its own (`cmake -S ir`), for
packaging the IR separately. `FieldAssociationToString` and
`FieldAssociationFromString` moved from `OutputBuilder.h` to `IRTypes.h`.

In Python, the IR is the `fides_ir` package (`fides_ir.IR`, `fides_ir.Data`),
which needs Conduit and numpy only; `fides.IR` and `fides.Data` are its types,
and `fides.Reader.read()` returns a `fides_ir.Data`. `IR.materialize(path)`
joins `Data.materialize(path)`. Extension modules exchange IRs as
`"fides.OutputBuilder"` capsules as before; `fides/OutputBuilderCapsule.h`
(header-only, installed with `fides_ir`) makes and takes them in C++.

`FIDES_USE_EXTERNAL_FIDES_IR` builds Fides on an installed `fides_ir`
(`FidesIR_DIR`, the same version) instead of `ir/`.
`packaging/` builds the wheels with scikit-build-core (prototype):
`fides-ir-libs` and `fides-ir`, `fides-io-libs` and `fides-io`, on the
`llnl-conduit` and `adios2` wheels, the Python ones for the stable ABI; see
`packaging/README.md`.
