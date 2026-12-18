# fides_find_conduit_python(): what the Fides Python modules need of
# Conduit's Python support. Sets, in the cache, FIDES_CONDUIT_PYTHON_DIR (the
# directory holding conduit_python.hpp, Conduit's Python C API) and
# FIDES_CONDUIT_PYTHONPATH (the PYTHONPATH entry that makes `import conduit`
# work from the build tree). Needs Python3_EXECUTABLE (set by
# fides_find_python_nanobind) and a found Conduit.
include_guard(GLOBAL)

macro(fides_find_conduit_python)
  # A Conduit install built with Python support has conduit_python.hpp; so
  # does an installed conduit Python package (the llnl-conduit wheel, whose
  # libraries are the llnl-conduit-libs wheel's, built without Python).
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
      "The Fides Python modules need Conduit's Python support (conduit_python.hpp): "
      "a Conduit built with Python, or an importable conduit package. Looked in: "
      "${_conduit_python_header_dirs}")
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
endmacro()
