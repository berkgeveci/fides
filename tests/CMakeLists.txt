add_executable(test_reader test.cxx)
target_link_libraries(test_reader PRIVATE adis adios2::adios2)
add_test(NAME test_unstructured COMMAND test_reader ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json ${CMAKE_CURRENT_SOURCE_DIR}/data)

add_executable(test_reader_streaming test-streaming.cxx)
target_link_libraries(test_reader_streaming PRIVATE adis adios2::adios2)
add_test(NAME test_unstructured_streaming COMMAND test_reader_streaming ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json ${CMAKE_CURRENT_SOURCE_DIR}/data)

add_executable(test_reader_time test-time.cxx)
target_link_libraries(test_reader_time PRIVATE adis adios2::adios2)
add_test(NAME test_unstructured_time COMMAND test_reader_time ${CMAKE_CURRENT_SOURCE_DIR}/vtk-uns-grid-2.json ${CMAKE_CURRENT_SOURCE_DIR}/data)
