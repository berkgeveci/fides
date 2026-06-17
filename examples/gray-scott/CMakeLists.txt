if (NOT FIDES_USE_VISKORES)
  return ()
endif ()

if (FIDES_USE_MPI)
  add_executable(gray-scott
    simulation/main.cpp
    simulation/gray-scott.cpp
    simulation/settings.cpp
    simulation/writer.cpp
  )
  target_link_libraries(gray-scott adios2::adios2 ${MPI_LIBS})
  target_compile_definitions(gray-scott PRIVATE
    OMPI_SKIP_MPICXX=1
    MPICH_SKIP_MPICXX=1
    MPI_NO_CPPBIND=1
    _MPICC_H=1
  )

  add_executable(fides-sst-reader simulation/fides-sst-reader.cpp)
  viskores_add_target_information(fides-sst-reader
                            DROP_UNUSED_SYMBOLS
                            MODIFY_CUDA_FLAGS
                            DEVICE_SOURCES simulation/fides-sst-reader.cpp)
  set(VISKORES_LIBS viskores::cont viskores::rendering viskores::filter viskores::worklet)
  target_link_libraries(fides-sst-reader PUBLIC
    adios2::adios2 ${VISKORES_LIBS} ${MPI_LIBS} fides)

  # copy the files necessary for running example to the build dir
  # sst config files
  configure_file(adios2-fides.xml "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(fides-gray-scott.json "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(settings-staging.json "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(gs-vis.py "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  # inline/catalyst config files
  configure_file(adios2-inline-plugin.xml "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(settings-inline.json "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(gs-catalyst-fides.json "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
  configure_file(gs-catalyst-fides.py "${CMAKE_CURRENT_BINARY_DIR}" COPYONLY)
endif()
