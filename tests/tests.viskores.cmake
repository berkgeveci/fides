set(VISKORES_LIBS viskores::io)

add_executable(test-legacy-bp4 test-legacy-bp4.cxx)
viskores_add_target_information(test-legacy-bp4
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-legacy-bp4.cxx)
target_compile_definitions(test-legacy-bp4 PRIVATE ${MPI_DEFS})
target_link_libraries(test-legacy-bp4
  PRIVATE fides adios2::adios2 fides_rapidjson ${MPI_LIBS} ${TEST_DEP_LIBS})
target_include_directories(test-legacy-bp4 PRIVATE ${CMAKE_SOURCE_DIR}/internal)
add_test(NAME test-legacy-bp4
  COMMAND test-legacy-bp4
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)

add_executable(test-block-selection-cache test-block-selection-cache.cxx)
viskores_add_target_information(test-block-selection-cache
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-block-selection-cache.cxx)
target_compile_definitions(test-block-selection-cache PRIVATE ${MPI_DEFS})
target_link_libraries(test-block-selection-cache
  PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-block-selection-cache
  COMMAND test-block-selection-cache
    ${CMAKE_CURRENT_SOURCE_DIR}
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

add_executable(test-viskores-ugrid-layout test-viskores-ugrid-layout.cxx)
viskores_add_target_information(test-viskores-ugrid-layout
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-viskores-ugrid-layout.cxx)
target_compile_definitions(test-viskores-ugrid-layout PRIVATE ${MPI_DEFS})
target_link_libraries(test-viskores-ugrid-layout PRIVATE fides ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-viskores-ugrid-layout
  COMMAND test-viskores-ugrid-layout
)
fides_test_workdir(test-viskores-ugrid-layout)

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

  add_test(NAME test-viskores-ugrid-layout-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-viskores-ugrid-layout>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-viskores-ugrid-layout-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-viskores-ugrid-layout-mpi)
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

# Materialize the fixtures through the public adapter (ReadDataSet + ToViskores).
add_executable(test-viskores-ir-adapter test-viskores-ir-adapter.cxx)
viskores_add_target_information(test-viskores-ir-adapter
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-viskores-ir-adapter.cxx)
target_compile_definitions(test-viskores-ir-adapter PRIVATE ${MPI_DEFS})
target_link_libraries(test-viskores-ir-adapter PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-viskores-ir-adapter
  COMMAND test-viskores-ir-adapter ${CMAKE_CURRENT_SOURCE_DIR})

# Viskores -> IR extraction (fides::FromViskores) on hand-built datasets.
add_executable(test-from-viskores test-from-viskores.cxx)
viskores_add_target_information(test-from-viskores
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES test-from-viskores.cxx)
target_compile_definitions(test-from-viskores PRIVATE ${MPI_DEFS})
target_link_libraries(test-from-viskores PRIVATE fides adios2::adios2 ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-from-viskores COMMAND test-from-viskores)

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
    ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc-multiblock.json
)
# Same checks with PSI declared as a point field (one plane) instead of
# field data: the derived Psi field must still be computed.
add_test(NAME test-xgc-psi-point-field
  COMMAND test-xgc
    ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc-psi-points.json
    ${CMAKE_CURRENT_SOURCE_DIR}/test-xgc-multiblock.json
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
fides_test_workdir(test-gtc)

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
# surface_min_index without surface_max_index: the range runs to the last
# surface in the file, which for this fixture is the same [190, 200).
add_test(NAME test-gx-min-only
  COMMAND test-gx
    ${CMAKE_CURRENT_SOURCE_DIR}/test-gx-min-only.json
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
add_test(NAME test-predefined-model-xgc
  COMMAND test-predefined-model
    xgc
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
)
# tris-blocks-time-attr.bp (unstructured_single) writes its mesh only in the
# first step, which the predefined model must read in every step.
foreach(model uniform rectilinear unstructured unstructured_single)
  add_test(NAME test-predefined-model-${model}
    COMMAND test-predefined-model
      ${model}
      ${CMAKE_CURRENT_SOURCE_DIR}/data
      ${CMAKE_CURRENT_SOURCE_DIR}/fides-schema.json
  )
endforeach()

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
