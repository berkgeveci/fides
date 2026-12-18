"""C++ library, headers and CMake package of Fides (libfides_core).

This package is a relocatable install prefix (lib/, include/, lib/cmake/).
C++ projects build against it:

    cmake -DFides_DIR=$(python -m fides_io_libs --cmake-dir) ...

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
    """The directory holding FidesConfig.cmake (use as Fides_DIR)."""
    return os.path.join(_root, "lib", "cmake", "fides")
