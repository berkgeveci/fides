add_executable(test-vtk-basic test-vtk-basic.cxx)
target_compile_definitions(test-vtk-basic PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-basic PRIVATE fides_core VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-basic
  COMMAND test-vtk-basic
    ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json
    ${CMAKE_CURRENT_SOURCE_DIR}/data
)

add_executable(test-vtk-structured test-vtk-structured.cxx)
target_compile_definitions(test-vtk-structured PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-structured PRIVATE fides_core VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-structured
  COMMAND test-vtk-structured
    ${CMAKE_CURRENT_SOURCE_DIR}/structured.json
)

add_executable(test-vtk-rectilinear test-vtk-rectilinear.cxx)
target_compile_definitions(test-vtk-rectilinear PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-rectilinear PRIVATE fides_core VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-rectilinear
  COMMAND test-vtk-rectilinear
    ${CMAKE_CURRENT_SOURCE_DIR}/rectilinear.json
)

add_executable(test-vtk-write test-vtk-write.cxx)
target_compile_definitions(test-vtk-write PRIVATE ${MPI_DEFS})
target_link_libraries(test-vtk-write PRIVATE fides_core VTK::CommonCore VTK::CommonDataModel
  ${MPI_LIBS})
add_test(NAME test-vtk-write
  COMMAND test-vtk-write
)
