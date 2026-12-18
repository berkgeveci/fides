# Fides wheels (prototype, macOS and Linux)

`build_wheels.py` builds five wheels on top of the `conduit-libs`, `conduit`,
`adios2` and `adios2-mpi` wheels (on Linux, `fides-io-mpi` is not built yet,
see below):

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

## Linux

The Linux wheels are `manylinux_2_28` (glibc 2.28: RHEL 8 and later, Ubuntu
20.04 and later), built in `quay.io/pypa/manylinux_2_28_x86_64` with
`manylinux_build.sh`, on the official `adios2` wheel from PyPI (2.13.0.3000,
which ships its headers and CMake package) and the Linux `conduit-libs` and
`conduit` wheels from the Conduit wheel branch (`worktree-wheels-prototype`):

```bash
docker run --rm -u $(id -u):$(id -g) -v $WORK:/work -v $FIDES:/src -e PYVER=cp313-cp313 \
    quay.io/pypa/manylinux_2_28_x86_64 bash /src/scripts/wheels/manylinux_build.sh
```

with the Conduit wheels in `$WORK/wheelhouse`. On Linux each binary gets one
`$ORIGIN`-relative RPATH per directory holding its dependencies, and
`auditwheel repair` (the dependency wheels' libraries excluded) must accept
each wheel as `manylinux_2_28` and graft nothing.

`test_clean.sh` tests the wheels in a clean distro container as a user would
install them (`pip install --find-links`), with the distro's Python and
compiler: the `fides_ir` and binding tests, and the C++ consumers
`ir_consumer/` (`fides_ir` alone) and `tests/install_test`.

| distro | Python | compiler | result |
|---|---|---|---|
| Ubuntu 24.04 (glibc 2.39) | 3.12 | GCC 13 | all pass |
| AlmaLinux 8 (glibc 2.28) | 3.12 | GCC 8.5 | all pass |
| manylinux_2_28 (glibc 2.28) | 3.13 | GCC 14 | all pass |

`fides-io-mpi` is macOS only so far: the `adios2-mpi` wheel on PyPI is a
single MPICH-ABI build that replaces `adios2` in the same `adios2/`
directory, unlike the prototype's per-ABI add-on.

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

* Windows; Linux `fides-io-mpi`; aarch64.
* abi3 Python modules (the Conduit and ADIOS2 wheels are abi3; these are cpXY).
* The VTK wheel on top of these (`build_vtk_wheel.py` on the `python-bindings`
  branch builds one on the earlier single `fides-io` wheel).
* The Conduit wheels themselves come from a Conduit branch
  (`worktree-wheels-prototype`); nothing named `conduit-libs` is on PyPI.
* The macOS wheels still build on the prototype `adios2` 2.12.1.9002 wheels;
  the official 2.13 wheels now cover macOS too.
