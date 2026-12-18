# fides_find_python_nanobind(): Python and nanobind for the Fides Python
# modules (fides_ir, fides). They are built with nanobind_add_module(...
# STABLE_ABI): limited-API (abi3) modules with Python 3.12 or later, regular
# ones with an older Python. Takes Python_EXECUTABLE, or the historical
# Python3_EXECUTABLE; finds nanobind through `python -m nanobind` unless
# nanobind_DIR is given. Sets Python3_EXECUTABLE to the Python found, for
# the code that still uses that name.
include_guard(GLOBAL)

macro(fides_find_python_nanobind)
  if(NOT Python_EXECUTABLE AND Python3_EXECUTABLE)
    set(Python_EXECUTABLE "${Python3_EXECUTABLE}" CACHE FILEPATH "Python interpreter")
  endif()
  find_package(Python 3.9 REQUIRED
               COMPONENTS Interpreter Development.Module
               OPTIONAL_COMPONENTS Development.SABIModule)
  set(Python3_EXECUTABLE "${Python_EXECUTABLE}")
  if(NOT nanobind_DIR)
    execute_process(
      COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
      OUTPUT_VARIABLE _fides_nanobind_dir
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE _fides_nanobind_result
      ERROR_QUIET)
    if(_fides_nanobind_result EQUAL 0)
      set(nanobind_DIR "${_fides_nanobind_dir}")
    endif()
  endif()
  find_package(nanobind CONFIG REQUIRED)
endmacro()
