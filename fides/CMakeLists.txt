# Base Fides sources
set(fides_srcs
  internal/Array.cxx
  internal/CellSet.cxx
  internal/CoordinateSystem.cxx
  internal/DataModel.cxx
  internal/DataWrapHelper.cxx
  internal/Field.cxx
  internal/OutputBuilder.cxx
  internal/Value.cxx
  internal/predefined/DataModelHelperFunctions.cxx
  internal/predefined/DataModelFactory.cxx
  internal/predefined/InternalMetadataSource.cxx
  internal/predefined/PredefinedDataModel.cxx
  internal/predefined/SupportedDataModels.cxx
  DataSetReader.cxx
  DataSource.cxx
  FidesTypes.cxx
  FidesWriter.cxx
  Keys.cxx
  MetaData.cxx
)

# These headers are private and will not be installed
set(private_headers
  internal/Array.h
  internal/CellSet.h
  internal/CoordinateSystem.h
  internal/DataModel.h
  internal/DataWrapHelper.h
  internal/Field.h
  internal/OutputBuilder.h
  internal/Value.h
  internal/predefined/DataModelHelperFunctions.h
  internal/predefined/DataModelFactory.h
  internal/predefined/InternalMetadataSource.h
  internal/predefined/PredefinedDataModel.h
  internal/predefined/SupportedDataModels.h
)

if(FIDES_USE_VISKORES)
  list(APPEND fides_srcs viskores/ViskoresBuilder.cxx xgc/XGCCommon.cxx DataSetWriter.cxx)
  list(APPEND private_headers viskores/ViskoresBuilder.h xgc/XGCCommon.h)
endif()

if(FIDES_USE_VTK)
  list(APPEND fides_srcs vtk/VTKBuilder.cxx vtk/VTKDataSetWriter.cxx)
  list(APPEND private_headers vtk/VTKBuilder.h)
endif()

set(headers
  Configure.h
  DataContainer.h
  DataSetReader.h
  DataSetWriter.h
  DataSource.h
  Deprecated.h
  FidesTypes.h
  FidesWriter.h
  Keys.h
  MetaData.h
  PartitionInfo.h
  fides_mpi.h
)

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/FidesOptions.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  @ONLY
)

# The sole target
add_library(fides ${fides_srcs} ${private_headers})

# Uses GenerateExportHeader internally, and then makes sure the header can
# be included by ourselves and consumers
include(${FIDES_SOURCE_DIR}/cmake/fides_generate_export_header.cmake)
fides_generate_export_header(fides)

# Unconditionally link against adios and rapidjson
target_link_libraries(fides PUBLIC adios2::adios2 PRIVATE fides_rapidjson)
target_compile_definitions(fides PRIVATE ${ADIOS_DEFS})

if(FIDES_USE_MPI)
  # Fides directly includes <mpi.h>, so we need to explicitly link MPI to make sure
  # include directories are always available
  target_link_libraries(fides PUBLIC ${MPI_LIBS})

  # Apply skip macros strictly to Fides internal compilation to strip deprecated
  # C++ bindings from libfides.so, but do so PRIVATEly to prevent them from
  # leaking to downstream consumers. (See fides_mpi.h)
  target_compile_definitions(fides PRIVATE
    OMPI_SKIP_MPICXX=1
    MPICH_SKIP_MPICXX=1
    MPI_NO_CPPBIND=1
    _MPICC_H=1
  )
endif()

# Set up include dirs with appropriate visibility
target_include_directories(fides
  PUBLIC
    $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>
    $<BUILD_INTERFACE:${FIDES_BINARY_DIR}/fides>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/internal
    ${CMAKE_CURRENT_SOURCE_DIR}/internal/predefined
    $<$<BOOL:${FIDES_USE_VISKORES}>:${FIDES_SOURCE_DIR}/viskores>
    $<$<BOOL:${FIDES_USE_VISKORES}>:${FIDES_SOURCE_DIR}/xgc>
)

# Warn about undefined preprocessor macros, and optionally allow
# those warnings to become errors
target_compile_options(fides PRIVATE -Wundef)
option(FIDES_ENABLE_STRICT_WARNINGS "Treat warnings as errors" OFF)

if(FIDES_ENABLE_STRICT_WARNINGS)
  if(MSVC)
    # C4668 warns if an undefined macro is evaluated in an #if directive
    target_compile_options(fides PRIVATE /we4668)
  else()
    target_compile_options(fides PRIVATE -Werror=undef)
  endif()
endif()

# Backend specific settings
if(FIDES_USE_VISKORES)
  target_link_libraries(fides PUBLIC viskores::cont viskores::filter_clean_grid)

  viskores_add_target_information(fides
    DROP_UNUSED_SYMBOLS
    MODIFY_CUDA_FLAGS
    DEVICE_SOURCES ${fides_srcs}
  )
  if(Viskores_ENABLE_CUDA)
    set_target_properties(fides PROPERTIES
      CUDA_SEPARABLE_COMPILATION ON
      POSITION_INDEPENDENT_CODE ON
    )
  endif()
endif()

if(FIDES_USE_VTK)
  target_link_libraries(fides PUBLIC VTK::CommonCore VTK::CommonDataModel)
endif()

# Packaging and installation logic
include(CMakePackageConfigHelpers)
configure_package_config_file(${FIDES_SOURCE_DIR}/cmake/Config.cmake.in
  "${FIDES_BINARY_DIR}/FidesConfig.cmake"
  INSTALL_DESTINATION lib/cmake/fides
  NO_SET_AND_CHECK_MACRO
)

install(FILES "${FIDES_BINARY_DIR}/FidesConfig.cmake" DESTINATION lib/cmake/fides)

install(TARGETS fides
  EXPORT ${FIDES_EXPORT_NAME}
  DESTINATION lib
)

install(EXPORT ${FIDES_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesTargets.cmake
  DESTINATION lib/cmake/fides
)

export(EXPORT ${FIDES_EXPORT_NAME}
  FILE FidesTargets.cmake
)

install(FILES
    ${headers}
    ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}
)
