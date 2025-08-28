set(srcs
  Array.cxx
  CellSet.cxx
  CoordinateSystem.cxx
  DataModel.cxx
  DataSetReader.cxx
  DataSetWriter.cxx
  DataSource.cxx
  FidesTypes.cxx
  Field.cxx
  FieldData.cxx
  FieldDataManager.cxx
  Keys.cxx
  MetaData.cxx
  Value.cxx
  predefined/DataModelHelperFunctions.cxx
  predefined/DataModelFactory.cxx
  predefined/InternalMetadataSource.cxx
  predefined/PredefinedDataModel.cxx
  predefined/SupportedDataModels.cxx
  xgc/XGCCommon.cxx
)

set(headers
  Array.h
  CellSet.h
  Configure.h
  CoordinateSystem.h
  DataModel.h
  DataSetReader.h
  DataSetWriter.h
  DataSource.h
  Deprecated.h
  FidesTypes.h
  Field.h
  FieldData.h
  FieldDataManager.h
  Keys.h
  MetaData.h
  Value.h
)

set(headers_predefined
  predefined/DataModelHelperFunctions.h
  predefined/DataModelFactory.h
  predefined/InternalMetadataSource.h
  predefined/PredefinedDataModel.h
  predefined/SupportedDataModels.h
)

set(headers_xgc
  xgc/XGCCommon.h
)

include(${FIDES_SOURCE_DIR}/cmake/fides_generate_export_header.cmake)
add_library(fides ${srcs})
viskores_add_target_information(fides
    DROP_UNUSED_SYMBOLS
    MODIFY_CUDA_FLAGS
    DEVICE_SOURCES ${srcs})

if (Viskores_ENABLE_CUDA)
  set_target_properties(fides PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
  set_target_properties(fides PROPERTIES POSITION_INDEPENDENT_CODE ON)
endif()

fides_generate_export_header(fides)

target_compile_definitions(fides PUBLIC ${MPI_DEFS} PRIVATE ${ADIOS_DEFS})
set(VISKORES_LIBS viskores::cont viskores::filter_clean_grid)
target_link_libraries(fides PUBLIC ${VISKORES_LIBS} adios2::adios2 PRIVATE
  fides_rapidjson)

target_include_directories(fides PUBLIC
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>/predefined
  $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>/xgc
  $<BUILD_INTERFACE:${FIDES_BINARY_DIR}/fides>
  $<INSTALL_INTERFACE:include>
  )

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

install(TARGETS fides DESTINATION lib
  EXPORT ${FIDES_EXPORT_NAME})

install(EXPORT ${FIDES_EXPORT_NAME} FILE FidesTargets.cmake DESTINATION lib/cmake/fides)

export(EXPORT ${FIDES_EXPORT_NAME}
  FILE FidesTargets.cmake
  )

install(FILES ${headers} ${CMAKE_CURRENT_BINARY_DIR}/fides_export.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR})
install(FILES ${headers_predefined}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/predefined)
install(FILES ${headers_xgc}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/xgc)
