add_executable(test-vtk-basic test-vtk-basic.cxx)
target_compile_definitions(test-vtk-basic PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-basic PRIVATE fides ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-vtk-basic
  COMMAND test-vtk-basic
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-vtk-structured test-vtk-structured.cxx)
target_compile_definitions(test-vtk-structured PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-structured PRIVATE fides ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-vtk-structured
  COMMAND test-vtk-structured
    ${CMAKE_CURRENT_SOURCE_DIR}/structured.json
)

add_executable(test-vtk-rectilinear test-vtk-rectilinear.cxx)
target_compile_definitions(test-vtk-rectilinear PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-rectilinear PRIVATE fides ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-vtk-rectilinear
  COMMAND test-vtk-rectilinear
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear.json
)

add_executable(test-vtk-cellgrid test-vtk-cellgrid.cxx)
target_compile_definitions(test-vtk-cellgrid PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-cellgrid PRIVATE fides VTK::CommonCore VTK::CommonDataModel
  VTK::FiltersCellGrid ${MPI_LIBS})
add_test(NAME test-vtk-cellgrid
  COMMAND test-vtk-cellgrid
    ${CMAKE_CURRENT_SOURCE_DIR}/test-vtk-cellgrid.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
    ${CMAKE_CURRENT_SOURCE_DIR}/test-vtk-cellgrid-static-conn.json
    ${CMAKE_CURRENT_SOURCE_DIR}/test-vtk-cellgrid-static-roles.json
)

add_executable(test-vtk-cellgrid-ghostspec test-vtk-cellgrid-ghostspec.cxx)
target_compile_definitions(test-vtk-cellgrid-ghostspec PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-cellgrid-ghostspec PRIVATE fides adios2::adios2
  VTK::CommonCore VTK::CommonDataModel VTK::FiltersCellGrid ${MPI_LIBS})
add_test(NAME test-vtk-cellgrid-ghostspec
  COMMAND test-vtk-cellgrid-ghostspec
    ${CMAKE_CURRENT_SOURCE_DIR}/test-vtk-cellgrid-ghostspec.json
)

add_executable(test-pdc-roundtrip test-pdc-roundtrip.cxx)
target_compile_definitions(test-pdc-roundtrip PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-roundtrip PRIVATE fides adios2::adios2
  VTK::CommonCore VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-pdc-roundtrip
  COMMAND test-pdc-roundtrip)

add_executable(test-pdc-write-roundtrip test-pdc-write-roundtrip.cxx)
target_compile_definitions(test-pdc-write-roundtrip PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-write-roundtrip PRIVATE fides
  VTK::CommonCore VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-pdc-write-roundtrip
  COMMAND test-pdc-write-roundtrip)

add_executable(test-pdc-vtk-write test-pdc-vtk-write.cxx)
target_compile_definitions(test-pdc-vtk-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-vtk-write PRIVATE fides
  VTK::CommonCore VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-pdc-vtk-write
  COMMAND test-pdc-vtk-write)

add_executable(test-pdc-collection-read test-pdc-collection-read.cxx)
target_compile_definitions(test-pdc-collection-read PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-collection-read PRIVATE fides
  VTK::CommonCore VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-pdc-collection-read
  COMMAND test-pdc-collection-read ${CMAKE_CURRENT_SOURCE_DIR}/data)

add_executable(test-pdc-polydata-write test-pdc-polydata-write.cxx)
target_compile_definitions(test-pdc-polydata-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-polydata-write PRIVATE fides
  VTK::CommonCore VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-pdc-polydata-write
  COMMAND test-pdc-polydata-write)

add_executable(test-vtk-write test-vtk-write.cxx)
target_compile_definitions(test-vtk-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-write PRIVATE fides ${MPI_LIBS} ${TEST_DEP_LIBS})
add_test(NAME test-vtk-write
  COMMAND test-vtk-write
)
fides_test_workdir(test-vtk-write)

# Fields that differ between partitions, ranks and steps (FidesWriter.h,
# rule 7), serially here and under MPI below.
add_executable(test-vtk-write-fields test-vtk-write-fields.cxx)
target_compile_definitions(test-vtk-write-fields PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-write-fields PRIVATE fides VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-write-fields
  COMMAND test-vtk-write-fields
)
fides_test_workdir(test-vtk-write-fields)

add_executable(test-random-access-steps test-random-access-steps.cxx)
target_compile_definitions(test-random-access-steps PRIVATE ${MPI_DEFS})
target_link_libraries(test-random-access-steps PRIVATE fides adios2::adios2 VTK::CommonCore
  VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-random-access-steps
  COMMAND test-random-access-steps
)
fides_test_workdir(test-random-access-steps)

add_executable(test-empty-steps test-empty-steps.cxx)
target_compile_definitions(test-empty-steps PRIVATE ${MPI_DEFS})
target_link_libraries(test-empty-steps PRIVATE fides adios2::adios2 VTK::CommonCore
  VTK::CommonDataModel ${MPI_LIBS})
add_test(NAME test-empty-steps
  COMMAND test-empty-steps
)
fides_test_workdir(test-empty-steps)

add_executable(test-empty-blocks test-empty-blocks.cxx)
target_compile_definitions(test-empty-blocks PRIVATE ${MPI_DEFS})
target_link_libraries(test-empty-blocks PRIVATE fides adios2::adios2 VTK::CommonCore
  VTK::CommonDataModel ${MPI_LIBS})
if(FIDES_USE_VISKORES)
  # Also reads the data sets with the Viskores backend.
  target_link_libraries(test-empty-blocks PRIVATE viskores::cont)
endif()
add_test(NAME test-empty-blocks
  COMMAND test-empty-blocks
)
fides_test_workdir(test-empty-blocks)

add_executable(test-vtk-ugrid-layout test-vtk-ugrid-layout.cxx)
target_compile_definitions(test-vtk-ugrid-layout PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-ugrid-layout PRIVATE fides VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-ugrid-layout
  COMMAND test-vtk-ugrid-layout
)
fides_test_workdir(test-vtk-ugrid-layout)
if(ADIOS2_HAVE_SST)
  add_test(NAME test-vtk-ugrid-layout-sst
    COMMAND test-vtk-ugrid-layout sst
  )
  set_tests_properties(test-vtk-ugrid-layout-sst PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-vtk-ugrid-layout-sst)
endif()

add_executable(test-vtk-cellgrid-write test-vtk-cellgrid-write.cxx)
target_compile_definitions(test-vtk-cellgrid-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-cellgrid-write PRIVATE fides VTK::CommonCore
  VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
add_test(NAME test-vtk-cellgrid-write
  COMMAND test-vtk-cellgrid-write
)
fides_test_workdir(test-vtk-cellgrid-write)

# vtkCellGrid items in collections, serially (test-write-step-rules and
# test-cellgrid-write-mpi cover them on several ranks).
add_executable(test-cellgrid-pdc-write test-cellgrid-pdc-write.cxx)
target_compile_definitions(test-cellgrid-pdc-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-cellgrid-pdc-write PRIVATE fides adios2::adios2 VTK::CommonCore
  VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
add_test(NAME test-cellgrid-pdc-write
  COMMAND test-cellgrid-pdc-write
)
fides_test_workdir(test-cellgrid-pdc-write)

# Cell grids whose partitions lack cell types that other partitions have.
add_executable(test-cellgrid-missing-types test-cellgrid-missing-types.cxx)
target_compile_definitions(test-cellgrid-missing-types PRIVATE ${MPI_DEFS})
target_link_libraries(test-cellgrid-missing-types PRIVATE fides VTK::CommonCore
  VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
add_test(NAME test-cellgrid-missing-types
  COMMAND test-cellgrid-missing-types
)
fides_test_workdir(test-cellgrid-missing-types)
if(ADIOS2_HAVE_SST)
  add_test(NAME test-cellgrid-missing-types-sst
    COMMAND test-cellgrid-missing-types sst
  )
  set_tests_properties(test-cellgrid-missing-types-sst PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-cellgrid-missing-types-sst)
endif()

add_executable(test-pdc-item-blocks test-pdc-item-blocks.cxx)
target_compile_definitions(test-pdc-item-blocks PRIVATE ${MPI_DEFS})
target_link_libraries(test-pdc-item-blocks PRIVATE fides VTK::CommonCore
  VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
add_test(NAME test-pdc-item-blocks
  COMMAND test-pdc-item-blocks
)
fides_test_workdir(test-pdc-item-blocks)

# The writer's step rules (FidesWriter.h), without a communicator here and
# on 3 ranks below.
add_executable(test-write-step-rules test-write-step-rules.cxx)
target_compile_definitions(test-write-step-rules PRIVATE ${MPI_DEFS})
target_link_libraries(test-write-step-rules PRIVATE fides VTK::CommonCore VTK::CommonDataModel
  VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
if(FIDES_USE_VISKORES)
  # Reads some files back as Viskores data sets too.
  target_link_libraries(test-write-step-rules PRIVATE viskores::cont)
endif()
add_test(NAME test-write-step-rules
  COMMAND test-write-step-rules
)
fides_test_workdir(test-write-step-rules)

# A refused write leaves the writer usable and no step in the file.
add_executable(test-write-step-error test-write-step-error.cxx)
target_compile_definitions(test-write-step-error PRIVATE ${MPI_DEFS})
target_link_libraries(test-write-step-error PRIVATE fides adios2::adios2 VTK::CommonCore
  VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
add_test(NAME test-write-step-error
  COMMAND test-write-step-error
)
fides_test_workdir(test-write-step-error)

add_executable(test-vtk-aliasing test-vtk-array-aliasing.cxx)
target_link_libraries(test-vtk-aliasing PRIVATE fides adios2::adios2 ${TEST_DEP_LIBS})
add_test(NAME test-vtk-aliasing
  COMMAND test-vtk-aliasing
)
fides_test_workdir(test-vtk-aliasing)

add_executable(test-read-error-recovery test-read-error-recovery.cxx)
target_compile_definitions(test-read-error-recovery PRIVATE ${MPI_DEFS})
target_link_libraries(test-read-error-recovery PRIVATE fides adios2::adios2 ${MPI_LIBS}
  ${TEST_DEP_LIBS})
add_test(NAME test-read-error-recovery
  COMMAND test-read-error-recovery
)
fides_test_workdir(test-read-error-recovery)

if(FIDES_USE_MPI)
  add_executable(test-vtk-write-mpi test-vtk-write-mpi.cxx)
  target_link_libraries(test-vtk-write-mpi PRIVATE fides VTK::CommonCore VTK::CommonDataModel
    ${MPI_LIBS})
  add_test(NAME test-vtk-write-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:test-vtk-write-mpi>
  )
  fides_test_workdir(test-vtk-write-mpi)

  add_test(NAME test-vtk-ugrid-layout-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-vtk-ugrid-layout>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-vtk-ugrid-layout-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-vtk-ugrid-layout-mpi)

  add_executable(test-cellgrid-write-mpi test-cellgrid-write-mpi.cxx)
  target_link_libraries(test-cellgrid-write-mpi PRIVATE fides VTK::CommonCore
    VTK::CommonDataModel VTK::FiltersCellGrid VTK::IOCellGrid ${MPI_LIBS})
  add_test(NAME test-cellgrid-write-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-cellgrid-write-mpi>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-cellgrid-write-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-cellgrid-write-mpi)

  add_test(NAME test-write-step-rules-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-write-step-rules>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-write-step-rules-mpi PROPERTIES TIMEOUT 300)
  fides_test_workdir(test-write-step-rules-mpi)

  add_test(NAME test-write-step-error-mpi
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
      ${MPIEXEC_NUMPROC_FLAG} 3 $<TARGET_FILE:test-write-step-error>
  )
  # A collective mismatch shows up as a hang, not a failure.
  set_tests_properties(test-write-step-error-mpi PROPERTIES TIMEOUT 120)
  fides_test_workdir(test-write-step-error-mpi)

  foreach(np 2 3)
    add_test(NAME test-vtk-write-fields-mpi-${np}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_EXTRA_FLAGS}
        ${MPIEXEC_NUMPROC_FLAG} ${np} $<TARGET_FILE:test-vtk-write-fields>
    )
    # A collective mismatch shows up as a hang, not a failure.
    set_tests_properties(test-vtk-write-fields-mpi-${np} PROPERTIES TIMEOUT 300)
    fides_test_workdir(test-vtk-write-fields-mpi-${np})
  endforeach()
endif()
