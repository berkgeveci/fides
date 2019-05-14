add_executable(test_reader test.cxx)
target_link_libraries(test_reader PRIVATE adis adios2::adios2)
add_test(NAME test_unstructured COMMAND test_reader ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json ${CMAKE_CURRENT_SOURCE_DIR}/data)
