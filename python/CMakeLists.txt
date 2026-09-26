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

# conduit_python.hpp ships next to the conduit Python module.
set(_conduit_python_dir "${CONDUIT_INSTALL_PREFIX}/${CONDUIT_PYTHON_MODULE_DIR}")
if(NOT EXISTS "${_conduit_python_dir}/conduit/conduit_python.hpp")
  message(FATAL_ERROR
    "Could not find conduit_python.hpp under ${_conduit_python_dir}/conduit.")
endif()
set(FIDES_CONDUIT_PYTHON_DIR "${_conduit_python_dir}" CACHE INTERNAL
  "Directory holding Conduit's Python modules")

pybind11_add_module(_fides fides_python.cxx)
target_link_libraries(_fides PRIVATE fides_core ${MPI_LIBS})
target_include_directories(_fides PRIVATE "${_conduit_python_dir}/conduit")
target_compile_definitions(_fides PRIVATE ${MPI_DEFS}
  FIDES_PY_VERSION="${PROJECT_VERSION}")
set(FIDES_PYTHON_MODULE_DIR "python-modules" CACHE STRING
  "Install directory for the fides Python package, relative to the prefix")

# The installed module lives in <prefix>/${FIDES_PYTHON_MODULE_DIR}/fides and
# must find <prefix>/lib/libfides_core plus the ADIOS2 / Conduit libraries.
file(RELATIVE_PATH _fides_py_to_lib
  "${CMAKE_INSTALL_PREFIX}/${FIDES_PYTHON_MODULE_DIR}/fides"
  "${CMAKE_INSTALL_PREFIX}/lib")
if(APPLE)
  set(_fides_py_rpath "@loader_path/${_fides_py_to_lib}")
else()
  set(_fides_py_rpath "$ORIGIN/${_fides_py_to_lib}")
endif()
set_target_properties(_fides PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fides"
  INSTALL_RPATH "${_fides_py_rpath}"
  INSTALL_RPATH_USE_LINK_PATH TRUE)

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

install(TARGETS _fides DESTINATION "${FIDES_PYTHON_MODULE_DIR}/fides")
install(FILES fides/__init__.py DESTINATION "${FIDES_PYTHON_MODULE_DIR}/fides")
