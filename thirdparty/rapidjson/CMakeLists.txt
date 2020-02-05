add_library(adis_rapidjson INTERFACE)

adis_get_kit_name(kit_name kit_dir)

configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/adis_rapidjson.h.in"
  "${CMAKE_CURRENT_BINARY_DIR}/adis_rapidjson.h")

target_include_directories(adis_rapidjson INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
  $<INSTALL_INTERFACE:${ADIS_INSTALL_INCLUDE_DIR}/thirdparty/rapidjson>)

if (ADIS_USE_EXTERNAL_RAPIDJSON)
  target_link_libraries(adis_rapidjson INTERFACE RapidJSON::RapidJSON)
endif()

install(TARGETS adis_rapidjson
  EXPORT ${ADIS_EXPORT_NAME})

if (NOT ADIS_USE_EXTERNAL_RAPIDJSON)
  install(DIRECTORY adisrapidjson
    DESTINATION ${ADIS_INSTALL_INCLUDE_DIR}/${kit_dir}/)
endif()
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/adis_rapidjson.h
  DESTINATION ${ADIS_INSTALL_INCLUDE_DIR}/${kit_dir}/)

