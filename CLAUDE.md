# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Fides is a C++ library that bridges simulation data (in the form of ADIOS2 `.bp` files or in-memory Conduit nodes) and specific backend representations, such as Viskores (VTK-m visualization framework) or VTK. It adds metadata to input data via JSON data models so they can be read and visualized by Viskores or VTK. Users create `.json` files describing how to map variables to Viskores or VTK dataset structures (coordinate systems, cell sets, fields).

**Dependencies:** ADIOS2 (>= 2.10.2), Conduit (>= 0.9.6), RapidJSON (bundled by default), Optional: Viskores (>= 1.0) for the Viskores adapter

## Build Commands

```bash
# Configure (from a build directory)
cmake -S /path/to/fides -B build

# Build
cmake --build build

# Run all tests (requires git lfs data first)
git lfs install --local && git lfs pull
cd build && ctest -V

# Run a single test
cd build && ctest -R test-basic -V

# Key CMake options
cmake -DFIDES_ENABLE_TESTING=ON       # default ON
cmake -DFIDES_ENABLE_EXAMPLES=ON      # default ON
cmake -DFIDES_ENABLE_SANITIZER=ON -DFIDES_SANITIZER=address  # ASan
cmake -DFIDES_ENABLE_SANITIZER=ON -DFIDES_SANITIZER=undefined  # UBSan
cmake -DFIDES_ENABLE_COVERAGE=ON      # code coverage
cmake -DFIDES_USE_EXTERNAL_RAPIDJSON=ON  # use system RapidJSON
cmake -DFIDES_ENABLE_PYTHON=ON -DPython_EXECUTABLE=...  # Python bindings: nanobind (found via python -m nanobind), a Python-enabled Conduit; abi3 with Python >= 3.12
```

## Code Formatting

- Uses clang-format with Mozilla-based style, 100-column limit, Allman braces, C++17 standard
- Config in `.clang-format` at repo root
- CI enforces formatting via Kitware Robot checks; format violations block merge

## Architecture

### Core Data Flow

`DataSetReader` is the main entry point for reading. It takes a JSON data model (file, string, or BP file with attributes), opens ADIOS2 or Conduit data sources, and produces the Fides intermediate representation (IR): a backend-agnostic `conduit::Node` held by `fides::OutputBuilder` (`fides/OutputBuilder.h`, contract in `docs/dev/ir.md`). `DataSetReader::ReadDataSet` returns that IR as `std::shared_ptr<fides::OutputBuilder>`. Writing is symmetric: `fides::io::DataSetWriter` (`fides/DataSetWriter.h`) writes an IR to ADIOS2 with an embedded schema. Backends live outside the core: the optional `fides/viskores/Adapter.h` (built with `FIDES_USE_VISKORES`) provides `fides::ToViskores` / `fides::FromViskores` and `fides::io::ViskoresDataSetWriter`, and VTK's `IO/Fides` module materializes the IR itself. Fides has no VTK dependency.

To consume in-memory Conduit nodes, users will typically wrap their Conduit node and register it with Fides as follows:

```cpp
conduit::Node node;
std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
```

Then the returned token can be used similar to a `.bp` file path when reading the data:

```cpp
const std::unordered_map<std::string, std::string> tokens{ { "source", token } };
auto metaData = reader.ReadMetaData(tokens);
auto ir = reader.ReadDataSet(tokens, metaData);
```

### MPI Usage

Fides does not use MPI unless requested to do so by an application. Requesting
Fides to use MPI involves the following:

1. Building Fides with MPI enabled (`-DFIDES_USE_MPI=ON`)
2. Choosing the mpi-enabled constructor when instantiating a reader or writer

Applications are responsible for initializing and finalizing MPI.

### Code organization

Many Fides classes do not need to be seen or used by consuming applications or libraries. These classes are kept private using the following rules:

1. they live somewhere within the `fides/internal/` directory
2. they are never installed
3. they are passed to `target_include_directories()` as `PRIVATE`

### Data Model Layer (`fides/`)

The JSON data model is parsed into a hierarchy of C++ objects that each know how to read their portion of data from ADIOS2:

- **`DataModel`** (`DataModelBase`) — base class; parses JSON, manages data source references and variable names
- **`Array`** — reads raw arrays from the data source into `Buffer`s recorded on the IR
- **`CoordinateSystem`** — maps ADIOS2 variables to IR coordinate systems (uniform, rectilinear, explicit/unstructured)
- **`CellSet`** — maps to IR cell sets (structured, unstructured with connectivity, polydata, fusion-specific)
- **`Field`** — maps ADIOS2 variables to IR fields (point/cell association)
- **`Value`** — handles scalar values and dimensions
- **`DataSource`** — wraps ADIOS2 IO/Engine; handles opening files, reading variables, streaming

### Predefined Data Models (`fides/internal/predefined/`)

For common simulation codes, Fides can auto-generate data models from ADIOS2 file attributes instead of requiring a separate JSON file:

- `DataModelFactory` — creates predefined models based on attribute strings
- `SupportedDataModels` — registry of known models (uniform, rectilinear, unstructured, XGC, GEM, GTX, GX)
- `PredefinedDataModel` — base for all predefined models
- `InternalMetadataSource` — reads Fides-specific attributes from ADIOS2 files

### Fusion models (XGC, GTC, GX)

The data model layer records the raw inputs of the XGC, GTC and GX fusion models on the IR (`fides/xgc`, `fides/gtc`, `fides/gx` coordinate-system and cell-set types; plane bookkeeping in `fides/internal/XGCCommon.*`). The geometry completion (extrusion, plane insertion, Fourier synthesis, field-following interpolation) is a Viskores-side computation in `fides/viskores/ViskoresBuilder.cxx` and `fides/viskores/internal/`.

### Library layout

- `fides_ir` (`fides::fides_ir`, `ir/`, CMake package `FidesIR`): the IR itself (`OutputBuilder.h`, `IRTypes.h` with `Buffer`, `IRDecode.h`); depends on Conduit only and builds on its own with `cmake -S ir`. `test-ir-builder` and `test-ir-decode` link it alone.
- `fides_core` (`fides::fides_core`): everything under `fides/` except `fides/viskores/`; links `fides_ir` publicly; depends on ADIOS2, Conduit, RapidJSON only. Gate: `nm libfides_core.dylib | grep viskores` is empty.
- `fides_viskores` (`fides::fides_viskores`, `FIDES_USE_VISKORES=ON`): `fides/viskores/Adapter.h` and its internals.
- `fides` (`fides::fides`): INTERFACE umbrella linking both.
- `ir/python/` (`FIDES_ENABLE_PYTHON`, or `FIDES_IR_ENABLE_PYTHON` for `cmake -S ir`): nanobind module `fides_ir._fides_ir` (abi3 with Python >= 3.12) + package `fides_ir` (`IR`, `Data`), on `fides_ir` only; the IR crosses modules as a `"fides.OutputBuilder"` capsule (`fides/OutputBuilderCapsule.h`). Test: `tests/python/test_fides_ir.py` (`ctest -R test-python-ir`), which fails if `fides` gets imported.
- `python/` (`FIDES_ENABLE_PYTHON`): nanobind module `fides._fides` (abi3 with Python >= 3.12) + package `fides` (`Reader`, `Writer`, `InputType`, `StepStatus`, and `IR`/`Data` re-exported from `fides_ir`); the IR is exchanged as `conduit.Node` via Conduit's Python C API (`conduit_python.hpp`). Test: `tests/python/test_fides.py` (`ctest -R test-python`), env needs `PYTHONPATH=<build>/python:<conduit>/python-modules`. Local setup: venv `~/Work/uv-venvs/3.13`, Conduit at `/usr/local/scratch/installs/conduit/develop` was built against that interpreter.

### Key Types (`FidesTypes.h`, which includes `IRTypes.h`)

- `Params` — maps data source names to engine parameter maps
- `DataSourceParams` — key-value parameter map for a single data source
- `StepStatus` — streaming step status (OK, NotReady, EndOfStream)
- `Buffer` (`IRTypes.h`) - zero-copy array view (`Data`, `NumValues`, `NumComponents`, `Type`, `Space`) used by the IR

## Git Workflow

- Main branch: `master`
- Topic branches for all changes, branched from `origin/master`
- Run `Utilities/SetupForDevelopment.sh` to configure remotes and Git aliases
- Merge requests go to GitLab (`gitlab.kitware.com/vtk/fides`)
- Add changelog entries (a new `.md` file in `docs/dev/changelog/`) for new features or significant API changes
- Commit messages: imperative mood, subject ≤78 chars, body wrapped at 80 chars

## Test Structure

Tests are standalone executables (not a unit test framework like Google Test). Each test takes command-line arguments (typically a JSON config path and/or data directory). Test data is managed via Git LFS in `tests/data/`. JSON data model files for tests live alongside test sources in `tests/`.
