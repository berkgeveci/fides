"""C++ library, headers and CMake package of the Fides intermediate representation (libfides_ir).

This package is a relocatable install prefix (lib/, include/, lib/cmake/).
C++ projects build against it:

    cmake -DFidesIR_DIR=$(python -m fides_ir_libs --cmake-dir) ...

and the CMake package finds the dependency wheels next to it in
site-packages by itself.
"""
import os

_root = os.path.dirname(os.path.abspath(__file__))


def root_dir():
    """The install prefix."""
    return _root


def lib_dir():
    return os.path.join(_root, "lib")


def include_dir():
    return os.path.join(_root, "include")


def cmake_dir():
    """The directory holding FidesIRConfig.cmake (use as FidesIR_DIR)."""
    return os.path.join(_root, "lib", "cmake", "fides_ir")
