# --- fides_core: always built ---
set(core_srcs
  internal/Array.cxx
  internal/CellSet.cxx
  internal/CoordinateSystem.cxx
  internal/DataModel.cxx
  internal/DataWrapHelper.cxx
  internal/Field.cxx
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

# TODO: Don't install these private_headers
set(private_headers
  internal/Array.h
  internal/CellSet.h
  internal/CoordinateSystem.h
  internal/DataModel.h
  internal/DataWrapHelper.h
  internal/Field.h
  internal/Value.h
  internal/predefined/DataModelHelperFunctions.h
  internal/predefined/DataModelFactory.h
  internal/predefined/InternalMetadataSource.h
  internal/predefined/PredefinedDataModel.h
  internal/predefined/SupportedDataModels.h
)

if(FIDES_USE_VISKORES)
  list(APPEND core_srcs viskores/ViskoresBuilder.cxx xgc/XGCCommon.cxx)
  list(APPEND private_headers viskores/ViskoresBuilder.h xgc/XGCCommon.h)
endif()

if(FIDES_USE_VTK)
  list(APPEND core_srcs vtk/VTKBuilder.cxx vtk/VTKDataSetWriter.cxx)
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
  OutputBuilder.h
  PartitionInfo.h
)

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/FidesOptions.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  @ONLY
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

target_compile_definitions(fides_core PRIVATE ${ADIOS_DEFS})
target_link_libraries(fides_core PUBLIC adios2::adios2 PRIVATE fides_rapidjson)
target_include_directories(fides_core
  PUBLIC
    $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>
    $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}/viskores>
    $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}/xgc>
    $<BUILD_INTERFACE:${FIDES_BINARY_DIR}/fides>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/internal
    ${CMAKE_CURRENT_SOURCE_DIR}/internal/predefined
)

# Always warn about undefined macros
target_compile_options(fides_core PRIVATE -Wundef)

# Create an option to make undefined macros an error
option(FIDES_ENABLE_STRICT_WARNINGS "Treat warnings as errors (e.g. to use inUSE)" OFF)

if(FIDES_ENABLE_STRICT_WARNINGS)
  if(MSVC)
    target_compile_options(fides_core PRIVATE /we4668)
  else()
    target_compile_options(fides_core PRIVATE -Werror=undef)
  endif()
endif()

if(FIDES_USE_VISKORES)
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

if(FIDES_USE_VTK)
  target_link_libraries(fides_core PUBLIC VTK::CommonCore VTK::CommonDataModel)
endif()

# --- fides_viskores: only when Viskores is found ---
if(FIDES_USE_VISKORES)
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
if(FIDES_USE_VISKORES)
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
if(FIDES_USE_VISKORES)
  install(TARGETS fides_viskores DESTINATION lib
    EXPORT ${FIDES_EXPORT_NAME})
endif()

install(
  EXPORT ${FIDES_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesTargets.cmake
  DESTINATION lib/cmake/fides)

export(EXPORT ${FIDES_EXPORT_NAME}
  FILE FidesTargets.cmake
  )

install(
  FILES
    ${headers}
    ${CMAKE_CURRENT_BINARY_DIR}/fides_export.h
    ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR})
