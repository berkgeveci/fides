cmake_minimum_required(VERSION 3.21)
project(FIDES LANGUAGES C CXX VERSION 0.1)

# Fides uses C++17 language features
set(CMAKE_CXX_STANDARD 17)

list(INSERT CMAKE_MODULE_PATH 0 "${PROJECT_SOURCE_DIR}/cmake")

# Wheel builds (scikit-build-core, packaging/): dependency wheels, layout, RPATHs
include(FidesWheelBuild)

# Determine Fides version
include(Utilities/Git/Git.cmake)
include(FidesDetermineVersion)

# Load hardcoded version in case this is not a Git repository
file(STRINGS version.txt version_txt)
extract_version_components("${version_txt}" "Fides")
# Get the version from git if we can
determine_version(${PROJECT_SOURCE_DIR} ${GIT_EXECUTABLE} "Fides")

# Add options for performing sanitization
include(cmake/FidesSanitize.cmake)

# Add options for performing code coverage tests
include(cmake/FidesCoverage.cmake)

include(FidesModule)

find_package(ADIOS2 2.10.2 REQUIRED)

option(FIDES_USE_VISKORES "Build the Viskores adapter (fides/viskores/Adapter.h)" ON)

# Conduit is a required dependency: it is the substrate of the Fides
# intermediate representation. FIDES_USE_CONDUIT is kept (always ON) so that
# downstream projects checking it keep configuring.
set(FIDES_USE_CONDUIT ON)

if(FIDES_USE_VISKORES)
  find_package(Viskores 1.0 REQUIRED)
  if(Viskores_ENABLE_CUDA)
    enable_language(CUDA)
  endif()
endif()

message(STATUS "Looking for Conduit (Hint: Conduit_ROOT = ${Conduit_ROOT})")
find_package(Conduit REQUIRED)

option(BUILD_SHARED_LIBS "Build fides with shared libraries" ON)

option(FIDES_ENABLE_TESTING "Enable Fides Testing" ON)
option(FIDES_ENABLE_EXAMPLES "Build Fides Examples" ON)

# Name of an MPI "variant" install (mpich, openmpi, ...): the fides-io-mpi
# wheel carries one Fides MPI build per MPI ABI next to the serial build. Only
# affects the installed config (dependency hints); the install dirs are set
# through FIDES_INSTALL_*_DIR and FIDES_PYTHON_MPI_VARIANT.
set(FIDES_INSTALL_MPI_VARIANT "" CACHE STRING
  "MPI variant name for side-by-side MPI installs")
mark_as_advanced(FIDES_INSTALL_MPI_VARIANT)

set(FIDES_USE_MPI FALSE)
if(ADIOS2_HAVE_MPI)
  set(FIDES_USE_MPI TRUE)

  # Fides explicitly includes <mpi.h> so we need to find it ourselves
  find_package(MPI REQUIRED COMPONENTS C)

  # Link against the modern C target instead of the deprecated CXX target
  set(MPI_LIBS MPI::MPI_C)
endif()

option(FIDES_USE_EXTERNAL_RAPIDJSON "Use external RapidJSON" OFF)
mark_as_advanced(FIDES_USE_EXTERNAL_RAPIDJSON)
if (FIDES_USE_EXTERNAL_RAPIDJSON)
  find_package(RapidJSON REQUIRED)
endif()

if (NOT DEFINED FIDES_INSTALL_INCLUDE_DIR)
  set(FIDES_INSTALL_INCLUDE_DIR "include/fides")
endif()

# Where libraries and the CMake package go, relative to the install prefix.
# Relocatable layouts (e.g. the fides-io wheel) put the libraries next to the
# python module and the CMake package under cmake/fides.
if (NOT DEFINED FIDES_INSTALL_LIB_DIR)
  set(FIDES_INSTALL_LIB_DIR "lib")
endif()

if (NOT DEFINED FIDES_INSTALL_CMAKE_DIR)
  set(FIDES_INSTALL_CMAKE_DIR "lib/cmake/fides")
endif()

if (NOT DEFINED FIDES_EXPORT_NAME)
  set(FIDES_EXPORT_NAME "FidesTargets")
endif()

# Tell CMake to keep external library paths (eg Conduit) in the RPATH upon
# install, unless the configuring project decided otherwise (relocatable
# builds pass their own loader-relative CMAKE_INSTALL_RPATH and turn this off).
# Set here so that every target (fides/, python/) picks up the same default.
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()

option(FIDES_ENABLE_PYTHON "Build the Python bindings (needs nanobind and a Python-enabled Conduit)" OFF)

# fides_ir: the intermediate representation, on Conduit only (ir/). Its
# CMake package installs next to Fides' unless told otherwise. With
# FIDES_ENABLE_PYTHON it also builds the fides_ir Python package.
#
# FIDES_USE_EXTERNAL_FIDES_IR builds Fides on an installed fides_ir instead
# (find_package(FidesIR), the same version), which then provides the fides_ir
# Python package too: so the fides-io wheels build on the fides-ir ones.
option(FIDES_USE_EXTERNAL_FIDES_IR "Build on an installed fides_ir (FidesIR_DIR) instead of ir/" OFF)
mark_as_advanced(FIDES_USE_EXTERNAL_FIDES_IR)
if (NOT DEFINED FIDES_IR_INSTALL_CMAKE_DIR)
  set(FIDES_IR_INSTALL_CMAKE_DIR "lib/cmake/fides_ir")
endif()
if (FIDES_USE_EXTERNAL_FIDES_IR)
  find_package(FidesIR "${Fides_VERSION_MAJOR}.${Fides_VERSION_MINOR}.${Fides_VERSION_PATCH}"
    EXACT REQUIRED)
  set(FIDES_IR_CONFIG_DIR "${FidesIR_DIR}")
else()
  add_subdirectory(ir)
  set(FIDES_IR_CONFIG_DIR "${FIDES_BINARY_DIR}/ir")
endif()

add_subdirectory(fides)

# add third party
add_subdirectory(thirdparty/rapidjson)

if (FIDES_ENABLE_PYTHON)
  add_subdirectory(python)
endif()

if (FIDES_ENABLE_TESTING)
  enable_testing()
  include(CTest)
  add_subdirectory(tests)
endif()

set(FIDES_COVERAGE_ENABLED OFF)
if (FIDES_ENABLE_COVERAGE)
  set(FIDES_COVERAGE_ENABLED ON)
endif()

configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/CTestCustom.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/CTestCustom.cmake"
  )

if (FIDES_ENABLE_EXAMPLES)
  add_subdirectory(examples)
endif()

option(FIDES_BUILD_DOCS "Build Fides User Guide locally" OFF)
if (FIDES_BUILD_DOCS)
  add_subdirectory(docs)
endif()
