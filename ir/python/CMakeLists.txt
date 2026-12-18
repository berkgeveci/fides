# The fides_ir Python package: fides_ir.IR and fides_ir.Data over fides_ir
# (no ADIOS2, MPI or the rest of Fides). Built with Fides' Python bindings
# (FIDES_ENABLE_PYTHON), which use it, or on its own (FIDES_IR_ENABLE_PYTHON).
# The IR crosses the language boundary as conduit.Node objects, so Conduit
# must have been built with Python support against the same interpreter.

include(${FIDES_IR_SOURCE_DIR}/../cmake/FidesNanobind.cmake)
fides_find_python_nanobind()

include(${FIDES_IR_SOURCE_DIR}/../cmake/FidesConduitPython.cmake)
fides_find_conduit_python()

# abi3 with Python 3.12 or later (cmake/FidesNanobind.cmake)
nanobind_add_module(_fides_ir STABLE_ABI fides_ir_python.cxx fides_ir_python_common.h)
target_link_libraries(_fides_ir PRIVATE fides_ir)
target_include_directories(_fides_ir PRIVATE "${FIDES_CONDUIT_PYTHON_DIR}")
target_compile_definitions(_fides_ir PRIVATE
  FIDES_PY_VERSION="${Fides_VERSION_MAJOR}.${Fides_VERSION_MINOR}.${Fides_VERSION_PATCH}")

set(FIDES_PYTHON_MODULE_DIR "python-modules" CACHE STRING
  "Install directory for the Python packages (relative to the prefix, or absolute)")

# The installed module, in ${FIDES_PYTHON_MODULE_DIR}/fides_ir, finds
# <prefix>/${FIDES_INSTALL_LIB_DIR}/libfides_ir, and Conduit through
# CMAKE_INSTALL_RPATH / the link path.
set(_fides_ir_py_dir "${FIDES_PYTHON_MODULE_DIR}/fides_ir")
if(NOT IS_ABSOLUTE "${_fides_ir_py_dir}")
  set(_fides_ir_py_dir "${CMAKE_INSTALL_PREFIX}/${_fides_ir_py_dir}")
endif()
file(RELATIVE_PATH _fides_ir_py_to_lib
  "${_fides_ir_py_dir}"
  "${CMAKE_INSTALL_PREFIX}/${FIDES_INSTALL_LIB_DIR}")
if(NOT _fides_ir_py_to_lib)
  set(_fides_ir_py_to_lib ".")
endif()
if(APPLE)
  set(_fides_ir_py_rpath "@loader_path/${_fides_ir_py_to_lib}")
else()
  set(_fides_ir_py_rpath "$ORIGIN/${_fides_ir_py_to_lib}")
endif()

# In the build tree the package sits next to fides' (build/python), so that
# one PYTHONPATH entry finds both.
set_target_properties(_fides_ir PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python/fides_ir"
  INSTALL_RPATH "${_fides_ir_py_rpath};${CMAKE_INSTALL_RPATH}")
configure_file(fides_ir/__init__.py "${CMAKE_BINARY_DIR}/python/fides_ir/__init__.py" COPYONLY)

install(TARGETS _fides_ir DESTINATION "${FIDES_PYTHON_MODULE_DIR}/fides_ir")
install(FILES fides_ir/__init__.py DESTINATION "${FIDES_PYTHON_MODULE_DIR}/fides_ir")
