set(TEST_DEP_LIBS "")

if(FIDES_USE_VISKORES)
  list(APPEND TEST_DEP_LIBS viskores::cont viskores::filter_clean_grid)
endif()

list(APPEND TEST_DEP_LIBS conduit::conduit)

# Helper: give a test its own output directory under the build tree. The test
# itself is responsible for cleaning up files from prior runs (via
# std::filesystem::remove_all) so that .bp output persists between runs and
# can be inspected manually (e.g. opened in ParaView).
function(fides_test_workdir test_name)
  set(_wd ${CMAKE_CURRENT_BINARY_DIR}/${test_name}-output)
  file(MAKE_DIRECTORY ${_wd})
  set_tests_properties(${test_name} PROPERTIES WORKING_DIRECTORY ${_wd})
endfunction()

if(FIDES_USE_VISKORES)
  include(tests.viskores.cmake)
endif()

# Backend agnostic tests: everything below reads and writes the IR only.

function(fides_add_ir_test test_name)
  # fides_add_ir_test(<name> [ARGS <args>...] [WORKDIR])
  cmake_parse_arguments(_ir "WORKDIR" "" "ARGS" ${ARGN})
  add_executable(${test_name} ${test_name}.cxx)
  target_compile_definitions(${test_name} PRIVATE ${MPI_DEFS})
  target_link_libraries(${test_name} PRIVATE fides adios2::adios2 conduit::conduit ${MPI_LIBS})
  add_test(NAME ${test_name} COMMAND ${test_name} ${_ir_ARGS})
  if(_ir_WORKDIR)
    fides_test_workdir(${test_name})
  endif()
endfunction()

# Multi-dataset (datasets[]) schemas: read, write and round-trip through
# the IR, with the assembly tree preserved.
fides_add_ir_test(test-pdc-roundtrip WORKDIR)
fides_add_ir_test(test-pdc-write-roundtrip WORKDIR)
fides_add_ir_test(test-pdc-collection-read ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data)
fides_add_ir_test(test-pdc-polydata-write WORKDIR)

# cell_grid schemas (vtkCellGrid / DG finite elements) at the IR level.
fides_add_ir_test(test-cellgrid-read
  ARGS
    ${CMAKE_CURRENT_SOURCE_DIR}/test-cellgrid.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/test-cellgrid-static-conn.json
    ${CMAKE_CURRENT_SOURCE_DIR}/test-cellgrid-static-roles.json)
fides_add_ir_test(test-cellgrid-ghostspec
  ARGS ${CMAKE_CURRENT_SOURCE_DIR}/test-cellgrid-ghostspec.json)
fides_add_ir_test(test-cellgrid-write WORKDIR)
fides_add_ir_test(test-cellgrid-pdc-write WORKDIR)
# Cell grids whose partitions lack cell types that other partitions have,
# also streamed over SST.
fides_add_ir_test(test-cellgrid-missing-types WORKDIR)
if(ADIOS2_HAVE_SST)
  add_test(NAME test-cellgrid-missing-types-sst
    COMMAND test-cellgrid-missing-types sst
  )
  set_tests_properties(test-cellgrid-missing-types-sst PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-cellgrid-missing-types-sst)
endif()
fides_add_ir_test(test-conduit-cellgrid
  ARGS ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid.json)
fides_add_ir_test(test-conduit-cellgrid-pdc
  ARGS ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid-pdc.json)
# Conduit variables with more than one block (one partition each), through
# the data source API, a cell_grid and an unstructured_grid model.
fides_add_ir_test(test-conduit-multiblock
  ARGS ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid.json)
target_link_libraries(test-conduit-multiblock PRIVATE fides_rapidjson)

# Reads of partitions with empty blocks (written with the raw ADIOS2 API),
# in the IR and, with Viskores, through fides::ToViskores.
fides_add_ir_test(test-empty-blocks WORKDIR)
if(FIDES_USE_VISKORES)
  target_link_libraries(test-empty-blocks PRIVATE ${TEST_DEP_LIBS})
endif()

# Reads of steps in which a data set, a cell grid or a collection item has
# no data or only some of its variables (written with the raw ADIOS2 API).
fides_add_ir_test(test-empty-steps WORKDIR)

# Random-access reads of variables that are not in every step.
fides_add_ir_test(test-random-access-steps WORKDIR)

# Per-item block selections (DATASET_BLOCK_SELECTION) of a collection, and
# of the groups of a file read with a data model of one data set.
fides_add_ir_test(test-pdc-item-blocks WORKDIR)

# Writer engine semantics driven from hand-built IRs.
fides_add_ir_test(test-ir-write WORKDIR)
fides_add_ir_test(test-ir-aliasing WORKDIR)
if(FIDES_USE_MPI)
  add_executable(test-ir-write-mpi test-ir-write-mpi.cxx)
  target_link_libraries(test-ir-write-mpi PRIVATE fides adios2::adios2 conduit::conduit ${MPI_LIBS})
  add_test(NAME test-ir-write-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-ir-write-mpi>
  )
  fides_test_workdir(test-ir-write-mpi)
  # A rank that takes the wrong collective path makes this test hang
  # rather than fail: bound it.
  set_tests_properties(test-ir-write-mpi PROPERTIES TIMEOUT 300)

  add_executable(test-cellgrid-write-mpi test-cellgrid-write-mpi.cxx)
  target_link_libraries(test-cellgrid-write-mpi PRIVATE fides adios2::adios2 conduit::conduit
    ${MPI_LIBS})
  add_test(NAME test-cellgrid-write-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-cellgrid-write-mpi>
  )
  fides_test_workdir(test-cellgrid-write-mpi)
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-cellgrid-write-mpi PROPERTIES TIMEOUT 120)
endif()

# Fields that differ between partitions, ranks and steps (FidesWriter.h,
# rule 7), serially here and on 2 and 3 ranks.
fides_add_ir_test(test-write-fields WORKDIR)
if(FIDES_USE_MPI)
  foreach(np 2 3)
    add_test(NAME test-write-fields-mpi-${np}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
        ${MPIEXEC_NUMPROC_FLAG} ${np} $<TARGET_FILE:test-write-fields>
    )
    # A collective mismatch shows up as a hang, not a failure.
    set_tests_properties(test-write-fields-mpi-${np} PROPERTIES TIMEOUT 300)
    fides_test_workdir(test-write-fields-mpi-${np})
  endforeach()
endif()

# Unstructured and polydata partitions whose cells differ, or that have
# points but no cells, serially, on 3 ranks and over SST.
fides_add_ir_test(test-ugrid-layout WORKDIR)
if(ADIOS2_HAVE_SST)
  add_test(NAME test-ugrid-layout-sst
    COMMAND test-ugrid-layout sst
  )
  set_tests_properties(test-ugrid-layout-sst PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-ugrid-layout-sst)
endif()
if(FIDES_USE_MPI)
  add_test(NAME test-ugrid-layout-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-ugrid-layout>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-ugrid-layout-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-ugrid-layout-mpi)
endif()

# The writer's step rules (fides/internal/FidesWriter.h), without a
# communicator here and on 3 ranks below.
fides_add_ir_test(test-write-step-rules WORKDIR)
if(FIDES_USE_VISKORES)
  # Reads some files back through fides::ToViskores too.
  target_link_libraries(test-write-step-rules PRIVATE ${TEST_DEP_LIBS})
endif()
if(FIDES_USE_MPI)
  add_test(NAME test-write-step-rules-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-write-step-rules>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-write-step-rules-mpi PROPERTIES TIMEOUT 300)
  fides_test_workdir(test-write-step-rules-mpi)
endif()

# A refused write leaves the writer usable and no step in the file, also
# when DataSetWriter's front end fails on one rank.
fides_add_ir_test(test-write-step-error WORKDIR)
if(FIDES_USE_MPI)
  add_test(NAME test-write-step-error-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-write-step-error>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-write-step-error-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-write-step-error-mpi)
endif()

add_executable(test-partition-info test-partition-info.cxx)
target_compile_definitions(test-partition-info PRIVATE ${MPI_DEFS})
target_link_libraries(test-partition-info PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-partition-info
  COMMAND test-partition-info)

# IR decoding helpers (fides/IRDecode.h) shared by every consumer of the IR.
add_executable(test-ir-decode test-ir-decode.cxx)
target_link_libraries(test-ir-decode PRIVATE fides conduit::conduit ${MPI_LIBS})
add_test(NAME test-ir-decode COMMAND test-ir-decode)

# Custom types and partitioning on the IR alone, from the XGC and GTC files.
add_executable(test-custom-types test-custom-types.cxx)
target_compile_definitions(test-custom-types PRIVATE ${MPI_DEFS})
target_link_libraries(test-custom-types PRIVATE fides conduit::conduit ${MPI_LIBS})
add_test(NAME test-custom-types COMMAND test-custom-types ${CMAKE_CURRENT_SOURCE_DIR}/data)

# Partitioning over several steps (static partitioned arrays, random access
# and step by step) on BP files the test writes, and GetCustomTypes, GX and
# the writer's refusal on the test data.
fides_add_ir_test(test-custom-partitioning ARGS ${CMAKE_CURRENT_SOURCE_DIR}/data WORKDIR)
if(ADIOS2_HAVE_SST)
  add_test(NAME test-custom-partitioning-sst
    COMMAND test-custom-partitioning ${CMAKE_CURRENT_SOURCE_DIR}/data sst)
  set_tests_properties(test-custom-partitioning-sst PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-custom-partitioning-sst)
endif()
if(FIDES_USE_MPI)
  add_test(NAME test-custom-partitioning-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:test-custom-partitioning>
      ${CMAKE_CURRENT_SOURCE_DIR}/data mpi)
  set_tests_properties(test-custom-partitioning-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-custom-partitioning-mpi)
endif()

# Public IR container (fides::OutputBuilder) in isolation; no backend needed.
add_executable(test-ir-builder test-ir-builder.cxx)
target_compile_definitions(test-ir-builder PRIVATE ${MPI_DEFS})
target_link_libraries(test-ir-builder PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-ir-builder
  COMMAND test-ir-builder)

# IR contract: read the standard fixtures via ReadDataSet and assert the
# node layout from docs/dev/ir.md. Backend-free.
add_executable(test-ir-read test-ir-read.cxx)
target_compile_definitions(test-ir-read PRIVATE ${MPI_DEFS})
target_link_libraries(test-ir-read PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-ir-read
  COMMAND test-ir-read ${CMAKE_CURRENT_SOURCE_DIR})

# IR writer: hand-built IR -> DataSetWriter -> BP -> ReadDataSet. Backend-free.
add_executable(test-ir-writer-roundtrip test-ir-writer-roundtrip.cxx)
target_compile_definitions(test-ir-writer-roundtrip PRIVATE ${MPI_DEFS})
target_link_libraries(test-ir-writer-roundtrip PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-ir-writer-roundtrip
  COMMAND test-ir-writer-roundtrip)
fides_test_workdir(test-ir-writer-roundtrip)

add_executable(test-fides-writer-features test-fides-writer-features.cxx)
target_compile_definitions(test-fides-writer-features PRIVATE ${MPI_DEFS})
target_link_libraries(test-fides-writer-features PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-fides-writer-features
  COMMAND test-fides-writer-features)

add_executable(test-multiblock-read test-multiblock-read.cxx)
target_compile_definitions(test-multiblock-read PRIVATE ${MPI_DEFS})
target_link_libraries(test-multiblock-read PRIVATE fides fides_rapidjson adios2::adios2 ${MPI_LIBS})
add_test(NAME test-multiblock-read
  COMMAND test-multiblock-read)
fides_test_workdir(test-multiblock-read)

# Blocks selected by coordinate range (SPATIAL_SELECTION), checked in the IR.
fides_add_ir_test(test-coordinate-range-selection
  ARGS
    ${CMAKE_CURRENT_SOURCE_DIR}/uniform-8-blocks.json
    ${CMAKE_CURRENT_SOURCE_DIR}/uniform-8-blocks-array-dimensions.json
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-8-blocks.json
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-8-blocks-no-minmax.json
    ${CMAKE_CURRENT_SOURCE_DIR}/explicit-8-blocks.json)

# A reader stays usable after a read fails with deferred Gets queued.
fides_add_ir_test(test-read-error-recovery WORKDIR)

add_executable(test-array-block-min-max test-array-block-min-max.cxx)
target_compile_definitions(test-array-block-min-max PRIVATE ${MPI_DEFS})
target_link_libraries(test-array-block-min-max PRIVATE fides fides_rapidjson adios2::adios2 ${MPI_LIBS})
if(FIDES_USE_VISKORES)
  target_link_libraries(test-array-block-min-max PRIVATE viskores::cont)
endif()
add_test(NAME test-array-block-min-max
  COMMAND test-array-block-min-max
    ${CMAKE_CURRENT_SOURCE_DIR}/uniform-8-blocks.json
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-8-blocks.json
    ${CMAKE_CURRENT_SOURCE_DIR}/explicit-8-blocks.json)

add_executable(validate-schema validate-schema.cxx)
target_link_libraries(validate-schema PRIVATE fides_rapidjson)
add_test(NAME validate-vtk-uns-grid-2
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json)
add_test(NAME validate-vtk-uns-grid-3
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-3.json)
add_test(NAME validate-vtk-uns-grid-sep
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-sep.json)
add_test(NAME validate-cartesian
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/cartesian.json)
add_test(NAME validate-rectilinear
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear.json)
add_test(NAME validate-uniform-8-blocks
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/uniform-8-blocks.json)
add_test(NAME validate-uniform-8-blocks-array-dimensions
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/uniform-8-blocks-array-dimensions.json)
add_test(NAME validate-rectilinear-8-blocks
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-8-blocks.json)
add_test(NAME validate-rectilinear-8-blocks-no-minmax
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-8-blocks-no-minmax.json)
add_test(NAME validate-explicit-8-blocks
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/explicit-8-blocks.json)
add_test(NAME validate-structured
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/structured.json)
add_test(NAME validate-inline-dim-values
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-inline-dim-values.json)
add_test(NAME validate-structured-cell-association
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-structured-cell-association.json)
add_test(NAME validate-inline
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-inline.json)
add_test(NAME validate-xgc
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc.json)
add_test(NAME validate-xgc-multiblock
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc-multiblock.json)
add_test(NAME validate-xgc-psi-points
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc-psi-points.json)
add_test(NAME validate-gtc
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-gtc.json)
add_test(NAME validate-gx
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-gx.json)
add_test(NAME validate-gx-min-only
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-gx-min-only.json)
add_test(NAME validate-xgc-reader-example
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${PROJECT_SOURCE_DIR}/examples/xgc/xgc-reader.json)
# Data models the reader refuses (or whose keys it ignores, such as
# "optional" outside a custom object) must not validate either.
file(GLOB fides_invalid_schemas ${CMAKE_CURRENT_SOURCE_DIR}/schema-invalid/*.json)
foreach(invalid IN LISTS fides_invalid_schemas)
  get_filename_component(invalid_name ${invalid} NAME_WE)
  add_test(NAME validate-invalid-${invalid_name}
    COMMAND validate-schema
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
    ${invalid}
    --invalid)
endforeach()

add_executable(test-deprecated test-deprecated.cxx)
target_link_libraries(test-deprecated PRIVATE fides ${MPI_LIBS})
add_test(NAME test-deprecated
  COMMAND test-deprecated)

add_executable(test-pdc-schema test-pdc-schema.cxx)
target_link_libraries(test-pdc-schema PRIVATE fides ${MPI_LIBS})
add_test(NAME test-pdc-schema
  COMMAND test-pdc-schema)

# To test a Fides installation, we will build a tiny consumer project against
# an installed version of Fides. The test cmake script will install fides
# (whatever the current build configuration is), then configure, build and run
# the tiny consumer project.

# To run the test, we need to tell the linker where to find any possible
# dep libs at runtime. To add a new optional dependency to this search path,
# simply append the NAME of its root directory variable (e.g., NewPackage_ROOT)
# to the OPTIONAL_DEP_VARIABLES list below.
set(OPTIONAL_DEP_VARIABLES
  ADIOS2_ROOT
  Viskores_ROOT
  Conduit_ROOT
)
set(CLEAN_ROOM_LIB_DIRS "")
set(CLEAN_ROOM_PROGRAM_ARGS "${CMAKE_CURRENT_SOURCE_DIR}/structured.json")

foreach(DEP_VAR_NAME IN LISTS OPTIONAL_DEP_VARIABLES)
  # Check if the variable contains a value (the package ROOT was provided)
  if(${DEP_VAR_NAME})
    set(ROOT_DIR "${${DEP_VAR_NAME}}")
    # Blindly add both lib and lib64 to cover different distro standards
    list(APPEND CLEAN_ROOM_LIB_DIRS "${ROOT_DIR}/lib" "${ROOT_DIR}/lib64")
  endif()
endforeach()

# Clean up any potential duplicates if multiple deps share the same ROOT (like /usr/local)
if(CLEAN_ROOM_LIB_DIRS)
  list(REMOVE_DUPLICATES CLEAN_ROOM_LIB_DIRS)
endif()

# Convert the CMake list to a colon-separated string for Linux
string(REPLACE ";" ":" CLEAN_ROOM_CONFIGURED_LD_PATH "${CLEAN_ROOM_LIB_DIRS}")

# Now configure the test script with values from the current build
# configuration, the built-up library path, and program args
configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/FidesInstallTest.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/FidesInstallTest.cmake
  @ONLY
)

# Finally we can add the test
add_test(NAME test-fides-install
  COMMAND ${CMAKE_COMMAND}
    -P ${CMAKE_CURRENT_BINARY_DIR}/FidesInstallTest.cmake
)

# We need to create the directory at test time, not configure time, in
# order to run in gitlab ci (gitlab does not preserve empty directories
# in the artifact upload/download/extract process)
add_test(NAME setup-conduit-data-dir
  COMMAND ${CMAKE_COMMAND} -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/data/conduit")
set_tests_properties(setup-conduit-data-dir PROPERTIES FIXTURES_SETUP CREATEDIRS)

add_executable(test-adios-to-conduit test-adios-to-conduit.cxx)
target_link_libraries(test-adios-to-conduit PRIVATE fides ${TEST_DEP_LIBS})
# This test includes <adios2.h>, and with it <mpi.h>, without first
# including a Fides header that would skip the MPI C++ bindings, so skip
# them on the target instead, as the user guide describes.
if(FIDES_USE_MPI)
  target_compile_definitions(test-adios-to-conduit PRIVATE
    OMPI_SKIP_MPICXX=1
    MPICH_SKIP_MPICXX=1
    MPI_NO_CPPBIND=1
    _MPICC_H=1
  )
endif()

# Convert cartesian.bp to a Conduit node stored on disk as yaml
add_test(NAME cartesian-to-conduit
  COMMAND test-adios-to-conduit
    ${CMAKE_CURRENT_SOURCE_DIR}/data/cartesian.bp
    ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/cartesian-conduit.yaml)

# Convert structured.bp to a Conduit node stored on disk as yaml
add_test(NAME structured-to-conduit
  COMMAND test-adios-to-conduit
    ${CMAKE_CURRENT_SOURCE_DIR}/data/structured.bp
    ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/structured-conduit.yaml)

# Convert rectilinear.bp to a Conduit node stored on disk as yaml
add_test(NAME rectilinear-to-conduit
  COMMAND test-adios-to-conduit
    ${CMAKE_CURRENT_SOURCE_DIR}/data/rectilinear.bp
    ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/rectilinear-conduit.yaml)

set_tests_properties(cartesian-to-conduit PROPERTIES FIXTURES_REQUIRED CREATEDIRS)
set_tests_properties(structured-to-conduit PROPERTIES FIXTURES_REQUIRED CREATEDIRS)
set_tests_properties(rectilinear-to-conduit PROPERTIES FIXTURES_REQUIRED CREATEDIRS)

if (FIDES_USE_VISKORES)
  set_tests_properties(cartesian-to-conduit PROPERTIES FIXTURES_SETUP CONVERT)
  set_tests_properties(structured-to-conduit PROPERTIES FIXTURES_SETUP CONVERT)
  set_tests_properties(rectilinear-to-conduit PROPERTIES FIXTURES_SETUP CONVERT)

  add_executable(test-conduit-cartesian test-conduit-cartesian.cxx)
  target_link_libraries(test-conduit-cartesian PRIVATE fides ${TEST_DEP_LIBS})
  add_test(NAME test-conduit-cartesian
    COMMAND test-conduit-cartesian
      ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/cartesian-conduit.yaml
      ${CMAKE_CURRENT_SOURCE_DIR}/cartesian-conduit.json)

  add_executable(test-conduit-structured test-conduit-structured.cxx)
  target_link_libraries(test-conduit-structured PRIVATE fides ${TEST_DEP_LIBS})
  add_test(NAME test-conduit-structured
    COMMAND test-conduit-structured
      ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/structured-conduit.yaml
      ${CMAKE_CURRENT_SOURCE_DIR}/structured-conduit.json)

  add_executable(test-conduit-rectilinear test-conduit-rectilinear.cxx)
  target_link_libraries(test-conduit-rectilinear PRIVATE fides ${TEST_DEP_LIBS})
  add_test(NAME test-conduit-rectilinear
    COMMAND test-conduit-rectilinear
      ${CMAKE_CURRENT_BINARY_DIR}/data/conduit/rectilinear-conduit.yaml
      ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear-conduit.json)

  set_tests_properties(test-conduit-cartesian PROPERTIES FIXTURES_REQUIRED CONVERT)
  set_tests_properties(test-conduit-structured PROPERTIES FIXTURES_REQUIRED CONVERT)
  set_tests_properties(test-conduit-rectilinear PROPERTIES FIXTURES_REQUIRED CONVERT)
endif()

if(FIDES_USE_MPI)
  add_executable(test-mpi-type-validation test-mpi-type-validation.cxx)
  target_link_libraries(test-mpi-type-validation PRIVATE fides adios2::adios2 ${MPI_LIBS})
  add_test(NAME test-mpi-type-validation
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-mpi-type-validation>
  )
  fides_test_workdir(test-mpi-type-validation)
endif()

fides_sanitizer_apply_env(ALL_IN_DIRECTORY)
