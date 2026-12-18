[![Documentation Status](https://readthedocs.org/projects/fides/badge/?version=latest)](https://fides.readthedocs.io/en/latest/?badge=latest)

## Fides: Adaptable Data Interfaces and Services

Fides is a library for adding metadata to ADIOS2 files (or in-memory Conduit nodes) so they can be read into visualization data structures such as Viskores and VTK. Fides reads the data into a backend-agnostic intermediate representation (a Conduit node tree, see `docs/dev/ir.md`) that backends materialize; a Viskores adapter ships with Fides and VTK consumes the representation in its `IO/Fides` module.

The metadata required to visualize a dataset is often different than the metadata required in other contexts, so despite the fact we want our simulation data to be "self-describing", this statement has different meanings in different contexts, and hence it is almost impossible to realize in practice.

To use Fides, you must first create a `.json` file which describes how the variables in the file map to coordinate systems, cell sets and fields.

## Documentation

Documentation is hosted at [Read The Docs](https://fides.readthedocs.io/en/latest/?badge=latest).

## Dependencies

Fides depends on ADIOS2 and Conduit, and optionally on Viskores:

- ADIOS2 v2.10.2 or later is required.
- Conduit 0.9.6 or later is required.
- The Viskores adapter (`-DFIDES_USE_VISKORES=ON`, the default; library `fides::fides_viskores`) requires Viskores 1.0 or later. The core library `fides::fides_core` never depends on it.
- The intermediate representation is its own library, `fides::fides_ir` (`ir/`, CMake package `FidesIR`), which depends on Conduit only. Code that builds or reads an IR without reading or writing files can link it alone, or build it on its own with `cmake -S ir`.
- The Python bindings (`-DFIDES_ENABLE_PYTHON=ON`) require [nanobind](https://nanobind.readthedocs.io) and a Conduit built with Python support for the same interpreter (`import fides` hands out `conduit.Node` objects). With Python 3.12 or later they are built for the stable ABI (one `abi3` module for every later Python).

## Testing

`Fides` uses `git lfs` to manage its datasets.
This must be initialized after cloning.

```
fides$ git lfs install
fides$ git lfs pull
```

The tests are managed by `ctest`, so in the build directory just run

```
build_fides$ ctest -V
```
