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
