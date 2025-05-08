set(FIDES_ENABLE_SANITIZER ON CACHE BOOL "")
set(FIDES_SANITIZER "address" CACHE STRING "")

include("${CMAKE_CURRENT_LIST_DIR}/configure_ubuntu22.cmake")
