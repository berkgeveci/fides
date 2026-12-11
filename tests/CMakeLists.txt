set(TEST_DEP_LIBS "")

if(FIDES_USE_VISKORES)
  list(APPEND TEST_DEP_LIBS viskores::cont viskores::filter_clean_grid)
endif()

if(FIDES_USE_VTK)
  # Append whichever VTK targets the tests actually need to verify data
  list(APPEND TEST_DEP_LIBS VTK::CommonCore VTK::CommonDataModel)
endif()

if(FIDES_USE_CONDUIT)
  list(APPEND TEST_DEP_LIBS conduit::conduit)
endif()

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

if(FIDES_USE_VTK)
  include(tests.vtk.cmake)
endif()

# Backend agnostic tests

add_executable(test-partition-info test-partition-info.cxx)
target_compile_definitions(test-partition-info PRIVATE ${MPI_DEFS})
target_link_libraries(test-partition-info PRIVATE fides adios2::adios2 ${MPI_LIBS})
add_test(NAME test-partition-info
  COMMAND test-partition-info)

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
  VTK_ROOT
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

if(FIDES_USE_CONDUIT)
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

  if(FIDES_USE_VTK)
    # cellgrid only produces VTK output (no Viskores backend); test it
    # against an in-memory Conduit Node built right inside the test, so
    # no fixture or conversion step is required.
    add_executable(test-conduit-cellgrid test-conduit-cellgrid.cxx)
    target_link_libraries(test-conduit-cellgrid PRIVATE fides
      VTK::CommonCore VTK::CommonDataModel
      VTK::FiltersCellGrid VTK::IOCellGrid
      conduit::conduit
      ${TEST_DEP_LIBS})
    add_test(NAME test-conduit-cellgrid
      COMMAND test-conduit-cellgrid
        ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid.json)

    # Test per-entry cell_types filter. Creates one source with two cell types,
    # read into a PDC with a single-cell-specific grid in each datasets[] item.
    add_executable(test-conduit-cellgrid-pdc test-conduit-cellgrid-pdc.cxx)
    target_link_libraries(test-conduit-cellgrid-pdc PRIVATE fides
      VTK::CommonCore VTK::CommonDataModel
      VTK::FiltersCellGrid VTK::IOCellGrid
      conduit::conduit
      ${TEST_DEP_LIBS})
    add_test(NAME test-conduit-cellgrid-pdc
      COMMAND test-conduit-cellgrid-pdc
        ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid-pdc.json)

    # Test Conduit variables with more than one block (one partition each),
    # through the data source API, a cell_grid and an unstructured_grid model.
    add_executable(test-conduit-multiblock test-conduit-multiblock.cxx)
    target_link_libraries(test-conduit-multiblock PRIVATE fides
      fides_rapidjson
      VTK::CommonCore VTK::CommonDataModel
      VTK::FiltersCellGrid VTK::IOCellGrid
      conduit::conduit
      ${TEST_DEP_LIBS})
    add_test(NAME test-conduit-multiblock
      COMMAND test-conduit-multiblock
        ${CMAKE_CURRENT_SOURCE_DIR}/test-conduit-cellgrid.json)
  endif()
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
