# Python bindings for fides::io::DataSetReader / DataSetWriter. The IR crosses
# the language boundary as conduit.Node objects (Conduit's own Python module),
# so Conduit must have been built with Python support against the same
# interpreter.

find_package(Python3 3.8 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)

if(NOT CONDUIT_PYTHON_ENABLED)
  message(FATAL_ERROR
    "FIDES_ENABLE_PYTHON requires a Conduit built with Python support "
    "(CONDUIT_PYTHON_ENABLED is not set by ${Conduit_DIR}).")
endif()

# conduit_python.hpp (Conduit's Python C API) ships next to the conduit Python
# module, and newer Conduits also install it with the regular headers. Look in
# both places, then fall back to asking the interpreter where the conduit
# package is (the case when Conduit was pip installed).
set(_conduit_python_header_dirs
  "${CONDUIT_INSTALL_PREFIX}/${CONDUIT_PYTHON_MODULE_DIR}/conduit"
  ${CONDUIT_INCLUDE_DIRS})
execute_process(
  COMMAND ${Python3_EXECUTABLE} -c "import conduit, os; print(os.path.dirname(conduit.__file__))"
  OUTPUT_VARIABLE _conduit_py_pkg_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE
  RESULT_VARIABLE _conduit_py_pkg_result
  ERROR_QUIET)
if(_conduit_py_pkg_result EQUAL 0)
  list(APPEND _conduit_python_header_dirs "${_conduit_py_pkg_dir}")
endif()
set(_conduit_python_dir "")
foreach(_dir IN LISTS _conduit_python_header_dirs)
  if(EXISTS "${_dir}/conduit_python.hpp")
    set(_conduit_python_dir "${_dir}")
    break()
  endif()
endforeach()
if(NOT _conduit_python_dir)
  message(FATAL_ERROR
    "Could not find conduit_python.hpp; looked in: ${_conduit_python_header_dirs}")
endif()
message(STATUS "Fides Python: conduit_python.hpp found in ${_conduit_python_dir}")
set(FIDES_CONDUIT_PYTHON_DIR "${_conduit_python_dir}" CACHE INTERNAL
  "Directory holding conduit_python.hpp")

# Where `import conduit` resolves from, for running the bindings out of the
# build tree (tests): the directory holding the conduit package the configuring
# interpreter imports, else Conduit's install-tree module directory.
if(_conduit_py_pkg_result EQUAL 0)
  get_filename_component(_conduit_pythonpath "${_conduit_py_pkg_dir}" DIRECTORY)
else()
  set(_conduit_pythonpath "${CONDUIT_INSTALL_PREFIX}/${CONDUIT_PYTHON_MODULE_DIR}")
endif()
set(FIDES_CONDUIT_PYTHONPATH "${_conduit_pythonpath}" CACHE INTERNAL
  "PYTHONPATH entry that makes the conduit Python package importable")

pybind11_add_module(_fides fides_python.cxx)
target_link_libraries(_fides PRIVATE fides_core ${MPI_LIBS})
target_include_directories(_fides PRIVATE "${_conduit_python_dir}")
# The Fides version (version.txt / git describe), not project()'s placeholder.
target_compile_definitions(_fides PRIVATE ${MPI_DEFS}
  FIDES_PY_VERSION="${Fides_VERSION_MAJOR}.${Fides_VERSION_MINOR}.${Fides_VERSION_PATCH}")
set(FIDES_PYTHON_MODULE_DIR "python-modules" CACHE STRING
  "Install directory for the fides Python package (relative to the prefix, or absolute)")
set(FIDES_PYTHON_MPI_VARIANT "" CACHE STRING
  "Install the compiled module to fides/_<variant>/ (one MPI build per MPI ABI; fides/__init__.py picks one)")
mark_as_advanced(FIDES_PYTHON_MPI_VARIANT)

# The installed module lives in ${FIDES_PYTHON_MODULE_DIR}/fides (or a
# _<variant> subpackage of it) and must find
# <prefix>/${FIDES_INSTALL_LIB_DIR}/libfides_core plus the ADIOS2 / Conduit
# libraries (the latter via CMAKE_INSTALL_RPATH / the link path, see
# fides/CMakeLists.txt).
set(_fides_py_pkg_subdir "fides")
if(FIDES_PYTHON_MPI_VARIANT)
  set(_fides_py_pkg_subdir "fides/_${FIDES_PYTHON_MPI_VARIANT}")
endif()
set(_fides_py_dir "${FIDES_PYTHON_MODULE_DIR}/${_fides_py_pkg_subdir}")
if(NOT IS_ABSOLUTE "${_fides_py_dir}")
  set(_fides_py_dir "${CMAKE_INSTALL_PREFIX}/${_fides_py_dir}")
endif()
file(RELATIVE_PATH _fides_py_to_lib
  "${_fides_py_dir}"
  "${CMAKE_INSTALL_PREFIX}/${FIDES_INSTALL_LIB_DIR}")
if(NOT _fides_py_to_lib)
  set(_fides_py_to_lib ".")
endif()
if(APPLE)
  set(_fides_py_rpath "@loader_path/${_fides_py_to_lib}")
else()
  set(_fides_py_rpath "$ORIGIN/${_fides_py_to_lib}")
endif()
set_target_properties(_fides PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fides"
  INSTALL_RPATH "${_fides_py_rpath};${CMAKE_INSTALL_RPATH}")

if(FIDES_USE_MPI)
  # Optional: accept mpi4py communicators in the constructors.
  execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import mpi4py; print(mpi4py.get_include())"
    OUTPUT_VARIABLE _mpi4py_include
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE _mpi4py_result
    ERROR_QUIET)
  if(_mpi4py_result EQUAL 0 AND EXISTS "${_mpi4py_include}/mpi4py/mpi4py.h")
    message(STATUS "Fides Python: mpi4py found at ${_mpi4py_include}")
    target_include_directories(_fides PRIVATE "${_mpi4py_include}")
    target_compile_definitions(_fides PRIVATE FIDES_HAS_MPI4PY=1)
  else()
    message(STATUS "Fides Python: mpi4py not found; constructors take no communicator")
  endif()
endif()

# Make `import fides` work from the build tree.
configure_file(fides/__init__.py "${CMAKE_CURRENT_BINARY_DIR}/fides/__init__.py" COPYONLY)

install(TARGETS _fides DESTINATION "${FIDES_PYTHON_MODULE_DIR}/${_fides_py_pkg_subdir}")
install(FILES fides/__init__.py DESTINATION "${FIDES_PYTHON_MODULE_DIR}/fides")
