set(VISKORES_LIBS viskores::io)

add_executable(test-basic test-basic.cxx)
viskores_add_target_information(test-basic
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-basic.cxx)
target_compile_definitions(test-basic PRIVATE ${MPI_DEFS})
target_link_libraries(test-basic PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-basic
  COMMAND test-basic
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-explicit test-explicit.cxx)
viskores_add_target_information(test-explicit
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-explicit.cxx)
target_compile_definitions(test-explicit PRIVATE ${MPI_DEFS})
target_link_libraries(test-explicit PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-explicit
  COMMAND test-explicit
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-3.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-unstructured-grids test-unstructured-grids.cxx)
viskores_add_target_information(test-unstructured-grids
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-unstructured-grids.cxx)
target_compile_definitions(test-unstructured-grids PRIVATE ${MPI_DEFS})
target_link_libraries(test-unstructured-grids
  PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-unstructured-grids
  COMMAND test-unstructured-grids
)
fides_test_workdir(test-unstructured-grids)

add_executable(test-streaming-bp5 test-streaming-bp5.cxx)
viskores_add_target_information(test-streaming-bp5
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-streaming-bp5.cxx)
target_compile_definitions(test-streaming-bp5 PRIVATE ${MPI_DEFS})
target_link_libraries(test-streaming-bp5 PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-streaming-bp5
  COMMAND test-streaming-bp5
    ${CMAKE_CURRENT_SOURCE_DIR}/streaming-dataset-bp5.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-streaming test-streaming.cxx)
viskores_add_target_information(test-streaming
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-streaming.cxx)
target_compile_definitions(test-streaming PRIVATE ${MPI_DEFS})
target_link_libraries(test-streaming PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-streaming
  COMMAND test-streaming
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-streaming-separate-sources
  test-streaming-separate-sources.cxx
)
viskores_add_target_information(test-streaming-separate-sources
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-streaming-separate-sources.cxx)
target_compile_definitions(test-streaming-separate-sources PRIVATE ${MPI_DEFS})
target_link_libraries(test-streaming-separate-sources
  PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS}
)
add_test(NAME test-streaming-separate-sources
  COMMAND test-streaming-separate-sources
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-sep.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data/
)

add_executable(test-time test-time.cxx)
viskores_add_target_information(test-time
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-time.cxx)
target_compile_definitions(test-time PRIVATE ${MPI_DEFS})
target_link_libraries(test-time PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-time
  COMMAND test-time
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-cartesian test-cartesian.cxx)
viskores_add_target_information(test-cartesian
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-cartesian.cxx)
target_compile_definitions(test-cartesian PRIVATE ${MPI_DEFS})
target_link_libraries(test-cartesian PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-cartesian
  COMMAND test-cartesian
    ${CMAKE_CURRENT_SOURCE_DIR}/cartesian.json
)

add_executable(test-viskores-write test-viskores-write.cxx)
viskores_add_target_information(test-viskores-write
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-viskores-write.cxx)
target_compile_definitions(test-viskores-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-viskores-write PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-viskores-write
  COMMAND test-viskores-write
)
fides_test_workdir(test-viskores-write)

if(FIDES_USE_MPI)
  add_executable(test-viskores-write-mpi test-viskores-write-mpi.cxx)
  viskores_add_target_information(test-viskores-write-mpi
                              DROP_UNUSED_SYMBOLS
                              MODIFY_CUDA_FLAGS
                              DEVICE_SOURCES test-viskores-write-mpi.cxx)
  target_link_libraries(test-viskores-write-mpi PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
  add_test(NAME test-viskores-write-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:test-viskores-write-mpi>
  )
  fides_test_workdir(test-viskores-write-mpi)
endif()

add_executable(test-write test-write.cxx)
viskores_add_target_information(test-write
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-write.cxx)
target_compile_definitions(test-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-write PRIVATE fides adios2::adios2 fides_rapidjson ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-write
  COMMAND test-write
)
fides_test_workdir(test-write)

add_executable(test-write-with-config test-write-with-config.cxx)
viskores_add_target_information(test-write-with-config
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-write-with-config.cxx)
target_compile_definitions(test-write-with-config PRIVATE ${MPI_DEFS})
target_link_libraries(test-write-with-config PRIVATE fides adios2::adios2 viskores::source viskores::filter fides_rapidjson ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-write-with-config
  COMMAND test-write-with-config
  ${CMAKE_CURRENT_SOURCE_DIR}/test-write-with-config.xml
)

add_executable(test-structured test-structured.cxx)
viskores_add_target_information(test-structured
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-structured.cxx)
target_compile_definitions(test-structured PRIVATE ${MPI_DEFS})
target_link_libraries(test-structured PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-structured
  COMMAND test-structured
    ${CMAKE_CURRENT_SOURCE_DIR}/structured.json
)

add_executable(test-structured-dimensions test-structured-dimensions.cxx)
viskores_add_target_information(test-structured-dimensions
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-structured-dimensions.cxx)
target_compile_definitions(test-structured-dimensions PRIVATE ${MPI_DEFS})
target_link_libraries(test-structured-dimensions PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-structured-dimensions
  COMMAND test-structured-dimensions
    ${CMAKE_CURRENT_SOURCE_DIR}/test-inline-dim-values.json
    ${CMAKE_CURRENT_SOURCE_DIR}/test-structured-cell-association.json
)

add_executable(test-structured-grids test-structured-grids.cxx)
viskores_add_target_information(test-structured-grids
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-structured-grids.cxx)
target_compile_definitions(test-structured-grids PRIVATE ${MPI_DEFS})
target_link_libraries(test-structured-grids PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-structured-grids
  COMMAND test-structured-grids
)
fides_test_workdir(test-structured-grids)

add_executable(test-rectilinear test-rectilinear.cxx)
viskores_add_target_information(test-rectilinear
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-rectilinear.cxx)
target_compile_definitions(test-rectilinear PRIVATE ${MPI_DEFS})
target_link_libraries(test-rectilinear PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-rectilinear
  COMMAND test-rectilinear
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-static-mesh test-static-mesh.cxx)
viskores_add_target_information(test-static-mesh
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-static-mesh.cxx)
target_compile_definitions(test-static-mesh PRIVATE ${MPI_DEFS})
target_link_libraries(test-static-mesh PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-static-mesh
  COMMAND test-static-mesh
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-inline test-inline.cxx)
viskores_add_target_information(test-inline
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-inline.cxx)
target_compile_definitions(test-inline PRIVATE ${MPI_DEFS})
target_link_libraries(test-inline PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-inline
  COMMAND test-inline
    ${CMAKE_CURRENT_SOURCE_DIR}/test-inline.json
)

add_executable(test-xgc test-xgc.cxx)
viskores_add_target_information(test-xgc
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-xgc.cxx)
target_compile_definitions(test-xgc PRIVATE ${MPI_DEFS})
target_link_libraries(test-xgc PRIVATE fides adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-xgc
  COMMAND test-xgc
    ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc.json
)

add_executable(test-gem test-gem.cxx)
viskores_add_target_information(test-gem
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-gem.cxx)
target_compile_definitions(test-gem PRIVATE ${MPI_DEFS})
target_link_libraries(test-gem PRIVATE fides adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-gem
  COMMAND test-gem
    ${CMAKE_CURRENT_SOURCE_DIR}/test-gem.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-groups test-groups.cxx)
viskores_add_target_information(test-groups
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-groups.cxx)
target_compile_definitions(test-groups PRIVATE ${MPI_DEFS})
target_link_libraries(test-groups PRIVATE fides adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-groups
  COMMAND test-groups
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-gtc test-gtc.cxx)
viskores_add_target_information(test-gtc
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-gtc.cxx)
target_compile_definitions(test-gtc PRIVATE ${MPI_DEFS})
target_link_libraries(test-gtc PRIVATE fides adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-gtc
  COMMAND test-gtc
    ${CMAKE_CURRENT_SOURCE_DIR}/test-gtc.json
)

add_executable(test-gx test-gx.cxx)
viskores_add_target_information(test-gx
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-gx.cxx)
target_compile_definitions(test-gx PRIVATE ${MPI_DEFS})
target_link_libraries(test-gx PRIVATE fides adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-gx
  COMMAND test-gx
    ${CMAKE_CURRENT_SOURCE_DIR}/test-gx.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-composite test-composite.cxx)
viskores_add_target_information(test-composite
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-composite.cxx)
target_compile_definitions(test-composite PRIVATE ${MPI_DEFS})
target_link_libraries(test-composite PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-composite
  COMMAND test-composite
    ${CMAKE_CURRENT_SOURCE_DIR}/test-composite-points.json
)

add_executable(test-constructors test-constructors.cxx)
viskores_add_target_information(test-constructors
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-constructors.cxx)
target_compile_definitions(test-constructors PRIVATE ${MPI_DEFS})
target_link_libraries(test-constructors PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-constructors
  COMMAND test-constructors
    ${CMAKE_CURRENT_SOURCE_DIR}/
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-predefined-model test-predefined-models.cxx)
viskores_add_target_information(test-predefined-model
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-predefined-models.cxx)

target_compile_definitions(test-predefined-model PRIVATE ${MPI_DEFS})
target_link_libraries(test-predefined-model PRIVATE fides adios2::adios2 fides_rapidjson ${MPI_LIBS} ${TEST_DEP_LIBS})
target_include_directories(test-predefined-model PRIVATE ${CMAKE_SOURCE_DIR}/internal)
add_test(NAME test-predefined-model-uniform
  COMMAND test-predefined-model
    uniform
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)
add_test(NAME test-predefined-model-rectilinear
  COMMAND test-predefined-model
    rectilinear
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)
add_test(NAME test-predefined-model-unstructured
  COMMAND test-predefined-model
    unstructured
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)
add_test(NAME test-predefined-model-unstructured-single
  COMMAND test-predefined-model
    unstructured_single
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)
add_test(NAME test-predefined-model-xgc
  COMMAND test-predefined-model
    xgc
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)

if(FIDES_USE_MPI AND TARGET fides_examples_sstWriter AND TARGET fides_examples_sstReader)
  add_test(NAME test-sst
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 4
        $<TARGET_FILE:fides_examples_sstWriter>
      :
      ${MPIEXEC_NUMPROC_FLAG} 2
        $<TARGET_FILE:fides_examples_sstReader> test
  )
endif()
