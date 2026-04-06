if (NOT FIDES_USE_VISKORES)
  return ()
endif ()

set(VISKORES_LIBS viskores::filter)
if (Viskores_ENABLE_RENDERING)
  set(RENDERING_DEFS USE_VISKORES_RENDERING)
  set(RENDERING_LIBS viskores::rendering)
endif()
add_executable(fides_examples_sstWriter sst_writer.cxx)
viskores_add_target_information(fides_examples_sstWriter
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES sst_writer.cxx)
target_compile_definitions(fides_examples_sstWriter PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(fides_examples_sstWriter
  PUBLIC fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})

add_executable(fides_examples_sstReader sst_reader.cxx)
viskores_add_target_information(fides_examples_sstReader
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES sst_reader.cxx)
target_compile_definitions(fides_examples_sstReader PRIVATE ${MPI_DEFS} ${RENDERING_DEFS})
target_link_libraries(fides_examples_sstReader
  PUBLIC fides adios2::adios2 ${VISKORES_LIBS} ${RENDERING_LIBS} ${MPI_LIBS})
