## Python bindings: nanobind and the stable ABI

The `fides` and `fides_ir` Python modules are now built with
[nanobind](https://nanobind.readthedocs.io) instead of pybind11, which cannot
build limited-API modules. With Python 3.12 or later they are built for the
stable ABI (`_fides.abi3.so`, `_fides_ir.abi3.so`): one build serves every
later Python, so a wheel per platform is enough. The Python API is unchanged.
Building them needs nanobind (`pip install nanobind`; CMake finds it through
`python -m nanobind`) instead of pybind11; `Python_EXECUTABLE` selects the
interpreter (`Python3_EXECUTABLE` is still accepted).
