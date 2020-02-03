add_library(adis_rapidjson INTERFACE)

adis_get_kit_name(kit_name kit_dir)

target_include_directories(adis_rapidjson INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${ADIS_INSTALL_INCLUDE_DIR}/thirdparty/rapidjson>)

install(TARGETS adis_rapidjson
  EXPORT ${ADIS_EXPORT_NAME})

install(DIRECTORY adisrapidjson
  DESTINATION ${ADIS_INSTALL_INCLUDE_DIR}/${kit_dir}/)
install(FILES
  ${CMAKE_CURRENT_SOURCE_DIR}/adis_rapidjson.h
  DESTINATION ${ADIS_INSTALL_INCLUDE_DIR}/${kit_dir}/)

