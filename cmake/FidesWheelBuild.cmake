# Building a wheel with scikit-build-core (packaging/, SKBUILD is set):
#
# - The CMake packages of the dependency wheels installed in the build
#   environment (llnl-conduit-libs, fides-ir-libs, adios2) are found where
#   those wheels put them, without importing them.
# - The Python packages install at the root of the wheel; the libraries,
#   headers and CMake package at the install prefix below it
#   (<site-packages>/<package>_libs).
# - Libraries and modules get loader-relative RPATHs to their own package and
#   to the sibling packages of the dependency wheels: libraries live in
#   <site-packages>/<pkg>/lib, modules in <site-packages>/<pkg>. Entries that
#   do not exist for a given binary are harmless.
include_guard(GLOBAL)

if(SKBUILD)
  function(_fides_wheel_package_dir var package subdir)
    if(${var})
      return()
    endif()
    execute_process(
      COMMAND "${Python_EXECUTABLE}" -c
        "import importlib.util as u, os, sys; s = u.find_spec(sys.argv[1]); print(os.path.join(s.submodule_search_locations[0], sys.argv[2]) if s else '')"
        "${package}" "${subdir}"
      OUTPUT_VARIABLE _dir
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET)
    if(_dir AND EXISTS "${_dir}")
      set(${var} "${_dir}" CACHE PATH "${package} in the wheel build environment")
      message(STATUS "Wheel build: ${var} = ${_dir}")
    endif()
  endfunction()
  _fides_wheel_package_dir(Conduit_DIR conduit_libs lib/cmake/conduit)
  _fides_wheel_package_dir(FidesIR_DIR fides_ir_libs lib/cmake/fides_ir)
  _fides_wheel_package_dir(ADIOS2_DIR adios2 cmake/adios2)

  set(FIDES_PYTHON_MODULE_DIR "${SKBUILD_PLATLIB_DIR}" CACHE STRING
    "Install directory for the Python packages: the wheel's root" FORCE)

  if(APPLE)
    set(_o "@loader_path")
  else()
    set(_o "$ORIGIN")
  endif()
  set(_rpath "${_o}")
  foreach(_d conduit_libs/lib fides_ir_libs/lib fides_io_libs/lib adios2)
    list(APPEND _rpath "${_o}/../../${_d}" "${_o}/../${_d}")
  endforeach()
  set(CMAKE_INSTALL_RPATH "${_rpath}")
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH OFF)
  set(CMAKE_MACOSX_RPATH ON)
  unset(_o)
  unset(_rpath)
endif()
