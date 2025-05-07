set(VISKORES_LIBS viskores::filter)
if (Viskores_ENABLE_RENDERING)
  set(RENDERING_DEFS USE_VISKORES_RENDERING)
  set(RENDERING_LIBS viskores::rendering)
endif()
add_executable(writer writer.cxx)
viskores_add_target_information(writer
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES writer.cxx)
target_compile_definitions(writer PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(writer fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})

add_executable(reader reader.cxx)
viskores_add_target_information(reader
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES reader.cxx)
target_compile_definitions(reader PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(reader fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})
