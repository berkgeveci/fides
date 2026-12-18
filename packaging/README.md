# Fides wheels (prototype)

Four wheels:

| wheel | in site-packages | what | depends on |
|---|---|---|---|
| `fides-ir-libs` | `fides_ir_libs/` | `libfides_ir` (the intermediate representation: `OutputBuilder`, `Buffer`, `IRDecode`), headers, CMake package `FidesIR`. One `py3-none` wheel per platform. | `llnl-conduit-libs` |
| `fides-ir` | `fides_ir/` | the `fides_ir` Python package (`IR`, `Data`), stable ABI: one `cp312-abi3` wheel per platform, Python 3.12 and later | `fides-ir-libs`, `llnl-conduit`, `numpy` |
| `fides-io-libs` | `fides_io_libs/` | `libfides_core` (data models, ADIOS2 and Conduit data sources, reader, writer), headers, CMake package `Fides`. One `py3-none` wheel per platform. | `fides-ir-libs`, `llnl-conduit-libs`, `adios2` |
| `fides-io` | `fides/` | the `fides` Python package (`Reader`, `Writer`), `cp312-abi3` | `fides-io-libs`, `fides-ir`, `llnl-conduit`, `adios2`, `numpy` |

(`fides` on PyPI is an unrelated project.) Pins: the Fides wheels pin each
other and Conduit exactly (Conduit's libraries have no ABI version);
`adios2>=2.13,<2.14` (its libraries' names carry the minor version). No MPI,
no Viskores adapter. Linux `manylinux_2_28` x86_64 and aarch64; macOS 11.0+
for `fides-ir*` and 15.0+ for `fides-io*` (the `adios2` wheels' minimum).

C++ projects build against the `-libs` wheels:

```bash
cmake -DFidesIR_DIR=$(python -m fides_ir_libs --cmake-dir) ...
cmake -DFides_DIR=$(python -m fides_io_libs --cmake-dir) ...
```

## Building

Each wheel is a [scikit-build-core](https://scikit-build-core.readthedocs.io)
project here, built from the repository: `fides-ir*` from `ir/` (which builds
on its own), `fides-io*` from the top level on an installed `fides_ir`
(`FIDES_USE_EXTERNAL_FIDES_IR`). They build in that order, each on the wheels
before it; `cmake/FidesWheelBuild.cmake` finds the dependency wheels' CMake
packages in the build environment, puts the Python packages at the wheel's
root and gives every binary loader-relative RPATHs to its sibling packages.
The Python modules are [nanobind](https://nanobind.readthedocs.io) modules
built for the stable ABI.

The Linux wheels come from [cibuildwheel](https://cibuildwheel.pypa.io) in
`.github/workflows/wheels.yml` (`manylinux_2_28` x86_64 and aarch64);
`auditwheel` repairs each with the dependency wheels' libraries excluded, so
it grafts nothing. The macOS wheels are built on a Mac with
`build_macos.sh OUTDIR [VERSION_SUFFIX]`, which does what cibuildwheel would
(build, `delocate`, `abi3audit`, tests). Neither needs Fides' test data.

## Tests

* `tests/check_libs.py PACKAGE LIBRARY`: a `-libs` wheel's layout, and that
  its library exports C++ symbols only (nothing third-party).
* `../tests/python/test_fides_ir.py`: `fides_ir` alone.
* `tests/test_fides_io.py`: an IR built with `fides_ir`, written to ADIOS2 by
  `fides.Writer`, read back by `fides.Reader`.
* `tests/ir_consumer/` and `../tests/install_test/`: C++ programs built
  against `fides-ir-libs` and `fides-io-libs`.

## Publishing

As for the Conduit wheels: run the workflow by hand with `version-suffix`
(a pre-release such as `.dev1`, given to every wheel), `publish` (`testpypi`
or `pypi`) and `macos-release` (the tag of a release of this repository
holding the macOS wheels). The publish jobs run after the Linux wheels passed,
in dependency order, each in its project's GitHub environment, since PyPI
takes only one pending trusted publisher per repository, workflow and
environment:

| project | TestPyPI | PyPI |
|---|---|---|
| `fides-ir-libs` | `testpypi-ir-libs` | `pypi-ir-libs` |
| `fides-ir` | `testpypi-ir` | `pypi-ir` |
| `fides-io-libs` | `testpypi-io-libs` | `pypi-io-libs` |
| `fides-io` | `testpypi-io` | `pypi-io` |

```bash
packaging/build_macos.sh /tmp/fides-macos .dev1
gh release create wheels-1.3.0.dev1 --prerelease --title "Fides wheels 1.3.0.dev1" \
    /tmp/fides-macos/wheelhouse/*.whl
gh workflow run wheels.yml --ref python-wheels -f version-suffix=.dev1 \
    -f publish=testpypi -f macos-release=wheels-1.3.0.dev1
```

The Conduit wheels are on TestPyPI only for now: the Fides wheels pin
`llnl-conduit==0.9.10.dev1`, and build against TestPyPI. Installing them from
TestPyPI needs PyPI as well, for adios2 and numpy:

```bash
pip install --index-url https://test.pypi.org/simple/ \
    --extra-index-url https://pypi.org/simple/ fides-io==1.3.0.dev1
```
