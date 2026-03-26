# --- fides_core: always built ---
set(core_srcs
  Array.cxx
  CellSet.cxx
  CoordinateSystem.cxx
  DataModel.cxx
  DataSetReader.cxx
  DataSource.cxx
  FidesTypes.cxx
  FidesWriter.cxx
  Field.cxx
  Keys.cxx
  MetaData.cxx
  Value.cxx
  predefined/DataModelHelperFunctions.cxx
  predefined/DataModelFactory.cxx
  predefined/InternalMetadataSource.cxx
  predefined/PredefinedDataModel.cxx
  predefined/SupportedDataModels.cxx
)

if(FIDES_HAS_VISKORES)
  list(APPEND core_srcs viskores/ViskoresBuilder.cxx xgc/XGCCommon.cxx)
endif()

if(FIDES_HAS_VTK)
  list(APPEND core_srcs vtk/VTKBuilder.cxx vtk/VTKDataSetWriter.cxx)
endif()

set(headers
  Array.h
  CellSet.h
  Configure.h
  CoordinateSystem.h
  DataContainer.h
  DataModel.h
  DataSetReader.h
  DataSetWriter.h
  DataSource.h
  Deprecated.h
  FidesTypes.h
  FidesWriter.h
  Field.h
  Keys.h
  MetaData.h
  OutputBuilder.h
  PartitionInfo.h
  Value.h
)

set(private_headers
  DataWrapHelper.h)

set(headers_viskores
  viskores/ViskoresBuilder.h
)

set(headers_predefined
  predefined/DataModelHelperFunctions.h
  predefined/DataModelFactory.h
  predefined/InternalMetadataSource.h
  predefined/PredefinedDataModel.h
  predefined/SupportedDataModels.h
)

set(headers_vtk
  vtk/VTKBuilder.h
  vtk/VTKDataSetWriter.h
)

set(headers_xgc
  xgc/XGCCommon.h
)

include(${FIDES_SOURCE_DIR}/cmake/fides_generate_export_header.cmake)
add_library(fides_core ${core_srcs} ${private_headers})

# Generate export header with FIDES_EXPORT macros (not FIDES_CORE_EXPORT)
# so all existing headers continue to work unchanged.
set_target_properties(fides_core PROPERTIES DEFINE_SYMBOL fides_EXPORTS)
set(EXPORT_MACRO_NAME "FIDES")
set(EXPORT_IS_BUILT_STATIC 0)
get_target_property(_is_static fides_core TYPE)
if(_is_static STREQUAL "STATIC_LIBRARY")
  set(EXPORT_IS_BUILT_STATIC 1)
endif()
set(EXPORT_IMPORT_CONDITION "fides_EXPORTS")
configure_file(
  ${FIDES_SOURCE_DIR}/cmake/FidesExportHeaderTemplate.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/fides_export.h
  @ONLY)

target_compile_definitions(fides_core PUBLIC ${MPI_DEFS} PRIVATE ${ADIOS_DEFS})
target_link_libraries(fides_core PUBLIC adios2::adios2 PRIVATE fides_rapidjson)
target_include_directories(fides_core PUBLIC
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}/predefined>
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}/viskores>
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}/xgc>
  $<BUILD_INTERFACE:${FIDES_BINARY_DIR}/fides>
  $<INSTALL_INTERFACE:include>
)

# Always define FIDES_HAS_VISKORES so we can use #if instead of #ifdef
target_compile_definitions(fides_core PUBLIC
  FIDES_HAS_VISKORES=$<IF:$<BOOL:${FIDES_HAS_VISKORES}>,1,0>)

if(FIDES_HAS_VISKORES)
  target_link_libraries(fides_core PUBLIC viskores::cont viskores::filter_clean_grid)
  viskores_add_target_information(fides_core
    DROP_UNUSED_SYMBOLS
    MODIFY_CUDA_FLAGS
    DEVICE_SOURCES ${core_srcs})
  if(Viskores_ENABLE_CUDA)
    set_target_properties(fides_core PROPERTIES
      CUDA_SEPARABLE_COMPILATION ON
      POSITION_INDEPENDENT_CODE ON)
  endif()
endif()

# Always define FIDES_HAS_VTK so we can use #if instead of #ifdef
target_compile_definitions(fides_core PUBLIC
  FIDES_HAS_VTK=$<IF:$<BOOL:${FIDES_HAS_VTK}>,1,0>)

if(FIDES_HAS_VTK)
  target_link_libraries(fides_core PUBLIC VTK::CommonCore VTK::CommonDataModel)
endif()

# --- fides_viskores: only when Viskores is found ---
if(FIDES_HAS_VISKORES)
  set(viskores_srcs DataSetWriter.cxx)
  add_library(fides_viskores ${viskores_srcs})
  set_target_properties(fides_viskores PROPERTIES DEFINE_SYMBOL fides_EXPORTS)
  target_link_libraries(fides_viskores PUBLIC fides_core viskores::filter_clean_grid
    PRIVATE fides_rapidjson)
  viskores_add_target_information(fides_viskores
    DROP_UNUSED_SYMBOLS
    MODIFY_CUDA_FLAGS
    DEVICE_SOURCES ${viskores_srcs})
  if(Viskores_ENABLE_CUDA)
    set_target_properties(fides_viskores PROPERTIES
      CUDA_SEPARABLE_COMPILATION ON
      POSITION_INDEPENDENT_CODE ON)
  endif()
endif()

# --- backward-compatible alias ---
if(FIDES_HAS_VISKORES)
  add_library(fides ALIAS fides_viskores)
else()
  add_library(fides ALIAS fides_core)
endif()

#-------------------------------------------------------------------------------
# generate the config file that includes the exports
include(CMakePackageConfigHelpers)
configure_package_config_file(${FIDES_SOURCE_DIR}/cmake/Config.cmake.in
  "${FIDES_BINARY_DIR}/FidesConfig.cmake"
  INSTALL_DESTINATION lib/cmake/fides
  NO_SET_AND_CHECK_MACRO
  NO_CHECK_REQUIRED_COMPONENTS_MACRO
  )

install(FILES "${FIDES_BINARY_DIR}/FidesConfig.cmake" DESTINATION lib/cmake/fides)

install(TARGETS fides_core DESTINATION lib
  EXPORT ${FIDES_EXPORT_NAME})
if(FIDES_HAS_VISKORES)
  install(TARGETS fides_viskores DESTINATION lib
    EXPORT ${FIDES_EXPORT_NAME})
endif()

install(EXPORT ${FIDES_EXPORT_NAME} FILE FidesTargets.cmake DESTINATION lib/cmake/fides)

export(EXPORT ${FIDES_EXPORT_NAME}
  FILE FidesTargets.cmake
  )

install(FILES ${headers} ${CMAKE_CURRENT_BINARY_DIR}/fides_export.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR})
install(FILES ${headers_predefined}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/predefined)
install(FILES ${headers_viskores}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/viskores)
install(FILES ${headers_xgc}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/xgc)
if(FIDES_HAS_VTK)
  install(FILES ${headers_vtk}
    DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/vtk)
endif()
