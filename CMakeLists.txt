cmake_minimum_required(VERSION 3.9)
project(VTKmXFM C CXX)

list(INSERT CMAKE_MODULE_PATH 0 "${PROJECT_SOURCE_DIR}/cmake")

find_package(RapidJSON REQUIRED)
find_package(ADIOS2 REQUIRED)
find_package(VTKm REQUIRED)

option(BUILD_SHARED_LIBS "Build vtkmxfm with shared libraries" ON)
set(VTKmXFM_BUILD_SHARED_LIBS ${BUILD_SHARED_LIBS})

set(srcs
  Array.cxx
  CellSet.cxx
  CoordinateSystem.cxx
  DataModel.cxx
  DataSetReader.cxx
  DataSource.cxx
  Field.cxx
)

include(cmake/vtkmxfm_generate_export_header.cmake)
add_library(vtkm_xfm ${srcs})

vtkmxfm_generate_export_header(vtkm_xfm)

target_link_libraries(vtkm_xfm PUBLIC vtkm_cont PRIVATE
  RapidJSON::RapidJSON adios2::adios2)
target_include_directories(vtkm_xfm PUBLIC
  "$<BUILD_INTERFACE:${VTKm_INCLUDE_DIRS}>"
  $<BUILD_INTERFACE:${VTKmXFM_SOURCE_DIR}>
  $<BUILD_INTERFACE:${VTKmXFM_BINARY_DIR}>
  $<INSTALL_INTERFACE:${VTKmXFM_INSTALL_INCLUDE_DIR}>
  )

add_subdirectory(tests)