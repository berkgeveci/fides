# ============================================================================
# fides_ir: the Fides intermediate representation (docs/dev/ir.md).
#
# fides::OutputBuilder, fides::Buffer and the IR's vocabulary (IRTypes.h), and
# the helpers every consumer reads the IR with (IRDecode.h). Depends on
# Conduit only, so that any code can build or read an IR without the rest of
# Fides: no ADIOS2, MPI or JSON.
#
# Built as part of Fides (fides_core links it), or on its own:
#   cmake -S ir -B build-ir -DConduit_DIR=...
# which installs fides::fides_ir and its FidesIRConfig.cmake only.
# ============================================================================

cmake_minimum_required(VERSION 3.21)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  # On its own: the version is Fides' (the repository's version.txt / git).
  project(FidesIR LANGUAGES CXX)
  set(CMAKE_CXX_STANDARD 17)
  list(INSERT CMAKE_MODULE_PATH 0 "${CMAKE_CURRENT_SOURCE_DIR}/../cmake")
  include(${CMAKE_CURRENT_SOURCE_DIR}/../Utilities/Git/Git.cmake)
  include(FidesDetermineVersion)
  file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/../version.txt version_txt)
  extract_version_components("${version_txt}" "Fides")
  determine_version(${CMAKE_CURRENT_SOURCE_DIR}/.. ${GIT_EXECUTABLE} "Fides")

  # Wheel builds (scikit-build-core, packaging/): dependency wheels, layout, RPATHs
  include(FidesWheelBuild)

  find_package(Conduit REQUIRED)

  option(BUILD_SHARED_LIBS "Build fides_ir as a shared library" ON)
  option(FIDES_IR_ENABLE_PYTHON
    "Build the fides_ir Python package (needs nanobind and a Python-enabled Conduit)" OFF)
  if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
  endif()
endif()

set(FIDES_IR_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
set(FIDES_IR_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}")

# Install layout. Inside Fides these are Fides' own (FIDES_INSTALL_*), so the
# headers land next to Fides' in include/fides.
if(NOT DEFINED FIDES_INSTALL_INCLUDE_DIR)
  set(FIDES_INSTALL_INCLUDE_DIR "include/fides")
endif()
if(NOT DEFINED FIDES_INSTALL_LIB_DIR)
  set(FIDES_INSTALL_LIB_DIR "lib")
endif()
if(NOT DEFINED FIDES_IR_INSTALL_CMAKE_DIR)
  set(FIDES_IR_INSTALL_CMAKE_DIR "lib/cmake/fides_ir")
endif()
if(NOT DEFINED FIDES_IR_EXPORT_NAME)
  set(FIDES_IR_EXPORT_NAME "FidesIRTargets")
endif()

add_subdirectory(fides)

# Inside Fides, the fides_ir Python package comes with Fides' bindings, which
# use it.
if(DEFINED FIDES_ENABLE_PYTHON)
  set(FIDES_IR_ENABLE_PYTHON ${FIDES_ENABLE_PYTHON})
endif()
if(FIDES_IR_ENABLE_PYTHON)
  add_subdirectory(python)
endif()

include(CMakePackageConfigHelpers)
configure_package_config_file(${CMAKE_CURRENT_SOURCE_DIR}/cmake/FidesIRConfig.cmake.in
  "${FIDES_IR_BINARY_DIR}/FidesIRConfig.cmake"
  INSTALL_DESTINATION ${FIDES_IR_INSTALL_CMAKE_DIR}
  NO_SET_AND_CHECK_MACRO
)
write_basic_package_version_file("${FIDES_IR_BINARY_DIR}/FidesIRConfigVersion.cmake"
  VERSION "${Fides_VERSION_MAJOR}.${Fides_VERSION_MINOR}.${Fides_VERSION_PATCH}"
  COMPATIBILITY SameMinorVersion
)
install(FILES
    "${FIDES_IR_BINARY_DIR}/FidesIRConfig.cmake"
    "${FIDES_IR_BINARY_DIR}/FidesIRConfigVersion.cmake"
  DESTINATION ${FIDES_IR_INSTALL_CMAKE_DIR}
)
