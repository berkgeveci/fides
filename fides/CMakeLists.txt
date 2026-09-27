# ============================================================================
# fides_core: the backend-agnostic library.
#
# JSON data model parsing, the ADIOS2 and Conduit data sources, the reader
# that produces the Conduit intermediate representation (fides::OutputBuilder,
# docs/dev/ir.md) and the writer that consumes it. Depends on ADIOS2, Conduit
# and RapidJSON only.
# ============================================================================

set(fides_core_srcs
  internal/Array.cxx
  internal/CellGridAttribute.cxx
  internal/CellGridModel.cxx
  internal/CellSet.cxx
  internal/CoordinateSystem.cxx
  internal/DataModel.cxx
  internal/DataSetModel.cxx
  internal/Field.cxx
  internal/FidesWriter.cxx
  internal/ReadPlan.cxx
  internal/Value.cxx
  internal/WriterPartition.cxx
  internal/XGCCommon.cxx
  internal/predefined/DataModelHelperFunctions.cxx
  internal/predefined/DataModelFactory.cxx
  internal/predefined/InternalMetadataSource.cxx
  internal/predefined/PredefinedDataModel.cxx
  internal/predefined/SupportedDataModels.cxx
  ADIOSDataSource.cxx
  ConduitDataSource.cxx
  DataSetReader.cxx
  DataSetWriter.cxx
  DataSourceFactory.cxx
  ExternalDataRegistry.cxx
  FidesTypes.cxx
  IRDecode.cxx
  Keys.cxx
  MetaData.cxx
  OutputBuilder.cxx
)

# These headers are private and are not installed.
set(fides_core_private_headers
  internal/Array.h
  internal/AssemblyNodeName.h
  internal/CellGridAttribute.h
  internal/CellGridModel.h
  internal/CellSet.h
  internal/CoordinateSystem.h
  internal/DataModel.h
  internal/DataObjectModel.h
  internal/DataSetModel.h
  internal/Field.h
  internal/FidesWriter.h
  internal/MpiHelper.h
  internal/PartitionInfo.h
  internal/ReadPlan.h
  internal/Value.h
  internal/WriterPartition.h
  internal/XGCCommon.h
  internal/predefined/DataModelHelperFunctions.h
  internal/predefined/DataModelFactory.h
  internal/predefined/InternalMetadataSource.h
  internal/predefined/PredefinedDataModel.h
  internal/predefined/SupportedDataModels.h
)

set(fides_core_public_headers
  ADIOSDataSource.h
  ConduitDataSource.h
  Configure.h
  DataSetReader.h
  DataSetWriter.h
  DataSource.h
  DataSourceFactory.h
  Deprecated.h
  ExternalDataRegistry.h
  FidesTypes.h
  IRDecode.h
  Keys.h
  MetaData.h
  OutputBuilder.h
  fides_mpi.h
)

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/FidesOptions.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  @ONLY
)

# Tell CMake to keep external library paths (eg Conduit) in the RPATH upon
# install, unless the configuring project decided otherwise (relocatable
# builds pass their own loader-relative CMAKE_INSTALL_RPATH and turn this off).
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
endif()

add_library(fides_core ${fides_core_srcs} ${fides_core_private_headers})

# fides_export.h / FIDES_EXPORT: the historical names, generated for fides_core.
include(${FIDES_SOURCE_DIR}/cmake/fides_generate_export_header.cmake)
fides_generate_export_header(fides_core BASE_NAME fides)

# Conduit is PUBLIC: conduit::Node appears in public Fides headers.
target_link_libraries(fides_core PUBLIC adios2::adios2 conduit::conduit PRIVATE fides_rapidjson)

if(FIDES_USE_MPI)
  # Fides directly includes <mpi.h>, so we need to explicitly link MPI to make sure
  # include directories are always available
  target_link_libraries(fides_core PUBLIC ${MPI_LIBS})
endif()

target_include_directories(fides_core
  PUBLIC
    $<BUILD_INTERFACE:${FIDES_SOURCE_DIR}>
    $<BUILD_INTERFACE:${FIDES_BINARY_DIR}>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/internal
    ${CMAKE_CURRENT_SOURCE_DIR}/internal/predefined
)

# Warn about undefined preprocessor macros, and optionally allow
# those warnings to become errors
option(FIDES_ENABLE_STRICT_WARNINGS "Treat warnings as errors" OFF)

function(fides_apply_warning_options target)
  target_compile_options(${target} PRIVATE -Wundef)
  if(FIDES_ENABLE_STRICT_WARNINGS)
    if(MSVC)
      # C4668 warns if an undefined macro is evaluated in an #if directive
      target_compile_options(${target} PRIVATE /we4668)
    else()
      target_compile_options(${target} PRIVATE -Werror=undef)
    endif()
  endif()
endfunction()

fides_apply_warning_options(fides_core)

# ============================================================================
# fides_viskores: optional adapter between the IR and Viskores.
#
# fides/viskores/Adapter.h: fides::ToViskores / ToViskoresCollection,
# fides::FromViskores / FromViskoresCollection and
# fides::io::ViskoresDataSetWriter. The fusion post-processing (XGC, GTC, GX)
# lives here as well.
# ============================================================================
if(FIDES_USE_VISKORES)
  set(fides_viskores_srcs
    viskores/Adapter.cxx
    viskores/FromViskores.cxx
    viskores/ViskoresBuilder.cxx
    viskores/internal/DataWrapHelper.cxx
  )
  set(fides_viskores_private_headers
    viskores/ViskoresBuilder.h
    viskores/internal/DataWrapHelper.h
    viskores/internal/FromViskoresInternal.h
    viskores/internal/FusionWorklets.h
    viskores/internal/GTCConnectivity.h
    viskores/internal/GXSynthesis.h
  )
  set(fides_viskores_public_headers
    viskores/Adapter.h
  )

  add_library(fides_viskores ${fides_viskores_srcs} ${fides_viskores_private_headers})
  fides_generate_export_header(fides_viskores)

  target_link_libraries(fides_viskores
    PUBLIC fides_core viskores::cont
    PRIVATE viskores::filter_clean_grid viskores::worklet)
  target_include_directories(fides_viskores
    PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/viskores
  )
  fides_apply_warning_options(fides_viskores)

  viskores_add_target_information(fides_viskores
    DROP_UNUSED_SYMBOLS
    MODIFY_CUDA_FLAGS
    DEVICE_SOURCES ${fides_viskores_srcs}
  )
  if(Viskores_ENABLE_CUDA)
    set_target_properties(fides_viskores PROPERTIES
      CUDA_SEPARABLE_COMPILATION ON
      POSITION_INDEPENDENT_CODE ON
    )
  endif()
endif()

# ============================================================================
# fides: umbrella target. Links fides_core plus fides_viskores when built, so
# `fides::fides` keeps working for consumers that want everything Fides was
# configured with. Backend-agnostic consumers (such as VTK) link
# fides::fides_core directly.
# ============================================================================
add_library(fides INTERFACE)
target_link_libraries(fides INTERFACE fides_core)
if(FIDES_USE_VISKORES)
  target_link_libraries(fides INTERFACE fides_viskores)
endif()

# ============================================================================
# Packaging and installation
# ============================================================================
include(CMakePackageConfigHelpers)
configure_package_config_file(${FIDES_SOURCE_DIR}/cmake/Config.cmake.in
  "${FIDES_BINARY_DIR}/FidesConfig.cmake"
  INSTALL_DESTINATION ${FIDES_INSTALL_CMAKE_DIR}
  NO_SET_AND_CHECK_MACRO
)

install(FILES "${FIDES_BINARY_DIR}/FidesConfig.cmake" DESTINATION ${FIDES_INSTALL_CMAKE_DIR})

set(fides_install_targets fides_core fides)
if(FIDES_USE_VISKORES)
  list(APPEND fides_install_targets fides_viskores)
endif()

install(TARGETS ${fides_install_targets}
  EXPORT ${FIDES_EXPORT_NAME}
  DESTINATION ${FIDES_INSTALL_LIB_DIR}
)

install(EXPORT ${FIDES_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesTargets.cmake
  DESTINATION ${FIDES_INSTALL_CMAKE_DIR}
)

export(EXPORT ${FIDES_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesTargets.cmake
)

install(FILES
    ${fides_core_public_headers}
    ${CMAKE_CURRENT_BINARY_DIR}/FidesOptions.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}
)

if(FIDES_USE_VISKORES)
  install(FILES ${fides_viskores_public_headers}
    DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/viskores
  )
endif()

# The following list of headers was made private by !199. Generate and install
# empty/error headers to prevent developers from wasting time trying to figure
# out why their build is broken. We only need to keep these around until our
# versioning rules allow us to remove them.
set(deprecated_headers
  Array.h
  CellSet.h
  CoordinateSystem.h
  DataModel.h
  Field.h
  Value.h
  predefined/DataModelFactory.h
  predefined/DataModelHelperFunctions.h
  predefined/InternalMetadataSource.h
  predefined/PredefinedDataModel.h
  predefined/SupportedDataModels.h
)

# Generate empty/error headers for each now-private header
foreach(dep_hdr IN LISTS deprecated_headers)
  set(gen_file_path "${CMAKE_CURRENT_BINARY_DIR}/deprecated_api/${dep_hdr}")
  file(WRITE "${gen_file_path}"
    "#error \"fides/${dep_hdr} is no longer part of the public API. It has been moved to fides/internal/ and is for internal use only. Please see changelog for details.\"\n"
  )
endforeach()

# Install the directory containing the generate empty/error headers,
# preserving the directory structure of the original headers
install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/deprecated_api/"
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}
)

# Headers that Fides 1.3.0 installed and that are gone without a public
# successor. fides/removed/ mirrors their install-relative paths; each file
# holds only an #error naming the replacement, so that a consumer gets that
# message instead of "file not found" or a stale header from an older install
# in the same prefix. They are installed only: nothing in Fides includes them
# and they are not part of any target.
install(FILES removed/xgc/XGCCommon.h
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}/xgc
)
