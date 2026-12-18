# Fides wheels (prototype, macOS)

`build_wheels.py` builds five wheels on top of the `conduit-libs`, `conduit`,
`adios2` and `adios2-mpi` wheels:

| wheel | in site-packages | what | depends on |
|---|---|---|---|
| `fides-ir-libs` | `fides_ir_libs/` | `libfides_ir`, its headers and CMake package `FidesIR` (SDK) | `conduit-libs` |
| `fides-ir` | `fides_ir/` | the `fides_ir` Python package (`IR`, `Data`) | `fides-ir-libs`, `conduit`, `numpy` |
| `fides-io-libs` | `fides_io_libs/` | `libfides_core`, its headers and CMake package `Fides` (SDK) | `fides-ir-libs`, `conduit-libs`, `adios2` |
| `fides-io` | `fides/` | the `fides` Python package (`Reader`, `Writer`) | `fides-io-libs`, `fides-ir`, `conduit`, `adios2`, `numpy` |
| `fides-io-mpi` | `fides_io_libs/mpi/<abi>/`, `fides/_<abi>/` | one MPI build of `libfides_core` and of the Python module per MPI ABI | `fides-io`, `adios2-mpi`, `mpi4py` |

All pins between them are exact. `fides-ir` and `fides-ir-libs` need neither
ADIOS2 nor MPI: `pip install fides-ir` gets Conduit, numpy and the IR only.
There is no MPI build of the IR, and every MPI build of `libfides_core` links
the one `libfides_ir`.

The `-libs` wheels are install prefixes inside a package, as `conduit-libs`
is, so C++ projects build against them:

```bash
cmake -DFidesIR_DIR=$(python -m fides_ir_libs --cmake-dir) ...
cmake -DFides_DIR=$(python -m fides_io_libs --cmake-dir) ...
cmake -DFides_DIR=$(python -m fides_io_libs --cmake-dir --mpi openmpi) ...
```

`FidesIRConfig.cmake` and `FidesConfig.cmake` find their sibling dependency
wheels in site-packages themselves (`conduit_libs/`, `adios2/`,
`fides_ir_libs/`); explicit `*_DIR` settings still win. A C++ Python
extension that takes IRs from `fides_ir` uses `fides/OutputBuilderCapsule.h`
from `fides-ir-libs`.

## Building

```bash
uv venv --python 3.13 buildenv
uv pip install --python buildenv/bin/python \
    conduit_libs-*.whl conduit-*.whl adios2-*.whl numpy pybind11
python scripts/wheels/build_wheels.py --build-dir /path/to/build --python buildenv/bin/python \
    --mpi mpich=/path/to/buildenv-mpich/bin/python \
    --mpi openmpi=/path/to/buildenv-openmpi/bin/python
```

The stages build on each other as a user's installation would: `ir` builds
`ir/` on its own (`cmake -S ir`, with `FIDES_IR_ENABLE_PYTHON`) and installs
the two `fides-ir` wheels into the build python; `io` builds Fides on them
(`FIDES_USE_EXTERNAL_FIDES_IR`) and installs the two `fides-io` wheels; `mpi`
builds one Fides per `--mpi ABI=PYTHON`, whose venv has that MPI wheel
(`mpich`, `openmpi`), `mpi4py`, `numpy`, `pybind11` and the `conduit-libs`,
`conduit`, `adios2` and `adios2-mpi` wheels, and installs the serial Fides
wheels into it first. `--stages ir,io` runs a subset; the wheels land in
`<build-dir>/dist`.

After each install the script gives every binary the install id
`@rpath/<name>`, its dependencies by `@rpath/<name>`, and one
`@loader_path`-relative RPATH per directory holding them (in the wheel being
built or in a sibling dependency wheel), and checks, as the loader would, that
each resolves. MPI's libraries stay unresolved by design: mpi4py (or the
program) loads them. The wheels are packed directly (METADATA, WHEEL, RECORD).

## Testing

```bash
# the IR alone: fails if anything imports fides
python -I tests/python/test_fides_ir.py
# the bindings
python -I tests/python/test_fides.py tests
# two ranks, with the venv's mpiexec: picks the MPI build mpi4py loaded
mpiexec -n 2 python -I scripts/wheels/test_mpi.py tests
# C++ consumers
cmake -S tests/install_test -B c -DFides_DIR=$(python -m fides_io_libs --cmake-dir)
```

Verified on macOS arm64 (Python 3.13, `conduit-libs` 0.9.8, `adios2`
2.12.1.9002): each wheel installed by resolution into a fresh venv; the
`fides_ir` and binding tests; `tests/install_test` against `fides-io-libs`
(serial and the openmpi build); a FidesIR-only C++ consumer and a pybind11
module taking IRs from `fides_ir`; `test_mpi.py` on two ranks under the
`mpich` and `openmpi` wheels.

## Not done yet

* Linux (auditwheel, `$ORIGIN`, manylinux_2_28) and Windows.
* abi3 Python modules (the Conduit and ADIOS2 wheels are abi3; these are cpXY).
* The VTK wheel on top of these (`build_vtk_wheel.py` on the `python-bindings`
  branch builds one on the earlier single `fides-io` wheel).
* The Conduit wheels themselves come from a Conduit branch
  (`worktree-wheels-prototype`); nothing named `conduit-libs` is on PyPI.
