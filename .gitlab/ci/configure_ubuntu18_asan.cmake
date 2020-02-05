set(ADIS_ENABLE_SANITIZER ON CACHE BOOL "")
set(ADIS_SANITIZER "address" CACHE STRING "")

include("${CMAKE_CURRENT_LIST_DIR}/configure_ubuntu18.cmake")
