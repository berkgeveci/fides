add_executable(test_reader test.cxx)
target_link_libraries(test_reader PRIVATE adis adios2::adios2)
