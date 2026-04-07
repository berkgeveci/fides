if(FIDES_USE_VISKORES)
  include(tests.viskores.cmake)
endif()

if(FIDES_USE_VTK)
  include(tests.vtk.cmake)
endif()

# Backend agnostic tests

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
add_test(NAME validate-structured
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/structured.json)
add_test(NAME validate-inline
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-inline.json)
add_test(NAME validate-xgc
  COMMAND validate-schema
  ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc.json)

add_executable(test-deprecated test-deprecated.cxx)
target_link_libraries(test-deprecated PRIVATE fides ${MPI_LIBS})
add_test(NAME test-deprecated
  COMMAND test-deprecated)

# To test a Fides installation, we will build a tiny consumer project against
# an installed version of Fides. The test cmake script will install fides
# (whatever the current build configuration is), then configure the tiny
# consumer project, then build it. So first we configure the test script with
# values from the current build configuration, then we can add the configured
# test.
configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/FidesInstallTest.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/FidesInstallTest.cmake
  @ONLY
)
add_test(NAME test-fides-install
  COMMAND ${CMAKE_COMMAND}
    -P ${CMAKE_CURRENT_BINARY_DIR}/FidesInstallTest.cmake
)

fides_sanitizer_apply_env(ALL_IN_DIRECTORY)
