
if (NOT FIDES_HAS_VISKORES)
  return ()
endif ()

set(VISKORES_LIBS viskores::filter)
if (Viskores_ENABLE_RENDERING)
  set(RENDERING_DEFS USE_VISKORES_RENDERING)
  set(RENDERING_LIBS viskores::rendering)
endif()
add_executable(xgc xgc.cxx)
viskores_add_target_information(xgc
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES xgc.cxx)
target_compile_definitions(xgc PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(xgc
  PUBLIC fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})

add_executable(xgc-sst xgc-sst.cxx)
viskores_add_target_information(xgc-sst
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES xgc-sst.cxx)
target_compile_definitions(xgc-sst PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(xgc-sst
  PUBLIC fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})
