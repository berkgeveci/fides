cmake_minimum_required(VERSION 3.21)
project(FIDES LANGUAGES C CXX VERSION 0.1)

# Fides uses C++17 language features
set(CMAKE_CXX_STANDARD 17)

list(INSERT CMAKE_MODULE_PATH 0 "${PROJECT_SOURCE_DIR}/cmake")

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

find_package(ADIOS2 REQUIRED)

if (ADIOS2_VERSION VERSION_GREATER_EQUAL "2.8.0")
  set(ADIOS_DEFS FIDES_ADIOS_HAS_RANDOM_ACCESS)
endif()

option(FIDES_USE_VISKORES "Build with Viskores support" ON)
option(FIDES_USE_VTK "Build with VTK support" OFF)

if(NOT FIDES_USE_VISKORES AND NOT FIDES_USE_VTK)
  message(FATAL_ERROR "At least one of FIDES_USE_VISKORES or FIDES_USE_VTK must be enabled.")
endif()

if(FIDES_USE_VISKORES)
  find_package(Viskores 1.0 REQUIRED)
  if(Viskores_ENABLE_CUDA)
    enable_language(CUDA)
  endif()
endif()

if(FIDES_USE_VTK)
  find_package(VTK REQUIRED COMPONENTS CommonCore CommonDataModel)
endif()

# If we were given a place to look for Conduit, require that it be found
if (FIDES_CONDUIT_DIR)
  message(STATUS "Looking for Conduit using FIDES_CONDUIT_DIR = ${FIDES_CONDUIT_DIR}")

  # set(Conduit_FIND_QUIETLY True)
  find_package( Conduit REQUIRED
                NO_DEFAULT_PATH
                PATHS ${FIDES_CONDUIT_DIR})

  set(FIDES_CONDUIT_FOUND TRUE)
  set(FIDES_CONDUIT_INCLUDE_DIRS ${FIDES_CONDUIT_DIR}/include/conduit)
  set(FIDES_HAS_CONDUIT TRUE CACHE BOOL "")
  set(CONDUIT_DEFS FIDES_USE_CONDUIT=1)
else()
  message(STATUS "Conduit support is OFF")
endif()

option(BUILD_SHARED_LIBS "Build fides with shared libraries" ON)

option(FIDES_ENABLE_TESTING "Enable Fides Testing" ON)
option(FIDES_ENABLE_EXAMPLES "Build Fides Examples" ON)

if(ADIOS2_HAVE_MPI)
  set(FIDES_USE_MPI TRUE)
  set(MPI_DEFS FIDES_USE_MPI)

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

if (NOT DEFINED FIDES_EXPORT_NAME)
  set(FIDES_EXPORT_NAME "FidesTargets")
endif()

add_subdirectory(fides)

# add third party
add_subdirectory(thirdparty/rapidjson)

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
