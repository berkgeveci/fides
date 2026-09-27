include(GenerateExportHeader)

#-----------------------------------------------------------------------------
# fides_generate_export_header(<target> [BASE_NAME <name>])
#
# Generates <name>_export.h (default <name> = <target>) defining
# <NAME>_EXPORT / <NAME>_NO_EXPORT / <NAME>_EXPORT_DEPRECATED for the given
# target, adds it to the target's sources and include directories and installs
# it. fides_core passes BASE_NAME fides so that the historical fides_export.h /
# FIDES_EXPORT names stay in use for the core headers.
function(fides_generate_export_header lib_name)
  cmake_parse_arguments(_feh "" "BASE_NAME" "" ${ARGN})
  set(base_name ${lib_name})
  if(_feh_BASE_NAME)
    set(base_name ${_feh_BASE_NAME})
  endif()
  string(TOUPPER ${base_name} BASE_NAME_UPPER)
  set(export_file "${CMAKE_CURRENT_BINARY_DIR}/${base_name}_export.h")

  # generate an export header
  generate_export_header(${lib_name}
    EXPORT_FILE_NAME "${export_file}"
    BASE_NAME ${BASE_NAME_UPPER}
    DEPRECATED_MACRO_NAME "${BASE_NAME_UPPER}_EXPORT_DEPRECATED"
  )

  # add export header to the target sources so cmake knows about it
  target_sources(${lib_name} PUBLIC
    "$<BUILD_INTERFACE:${export_file}>"
  )

  # make sure it will be found by us and consumers (installed below).
  # Headers install to ${FIDES_INSTALL_INCLUDE_DIR} (default include/fides),
  # so the include root consumers need is its parent.
  get_filename_component(_fides_include_root "${FIDES_INSTALL_INCLUDE_DIR}" DIRECTORY)
  if(NOT _fides_include_root)
    set(_fides_include_root ".")
  endif()
  target_include_directories(${lib_name} PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>"
    "$<INSTALL_INTERFACE:${_fides_include_root}>"
  )

  # handle when we build a static library
  get_target_property(type ${lib_name} TYPE)
  if(type STREQUAL "STATIC_LIBRARY")
    target_compile_definitions(${lib_name} PUBLIC ${BASE_NAME_UPPER}_STATIC_DEFINE)
  endif()

  # install generated header
  install(FILES "${export_file}"
    DESTINATION ${FIDES_INSTALL_INCLUDE_DIR}
    COMPONENT Development
  )
endfunction()
