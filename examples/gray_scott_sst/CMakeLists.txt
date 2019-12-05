cmake_minimum_required(VERSION 3.12)

set(CMAKE_CXX_STANDARD 11)
project(gray-scott C CXX)

find_package(MPI REQUIRED)
find_package(ADIOS2 REQUIRED)
find_package(VTKm REQUIRED)
find_package(ADIS REQUIRED)

add_executable(gray-scott
  simulation/main.cpp
  simulation/gray-scott.cpp
  simulation/settings.cpp
  simulation/writer.cpp
)
target_link_libraries(gray-scott adios2::adios2 MPI::MPI_C MPI::MPI_CXX adis)

add_executable(adis_sst_reader simulation/adis_sst_reader.cpp)
target_link_libraries(adis_sst_reader PUBLIC adios2::adios2 vtkm_cont vtkm_rendering MPI::MPI_C MPI::MPI_CXX adis)
