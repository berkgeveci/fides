# TODO: why not 3.9, same as Fides?
cmake_minimum_required(VERSION 3.21)
project(FidesInstallTest LANGUAGES C CXX)

# Require C++17 just like Fides
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Fides (The path to this will be provided by our test script)
# FIDES_REQ_COMPONENTS is populated by the configured test driver
if(FIDES_REQ_COMPONENTS)
  # Convert the space-separated CLI string safely back into a CMake list
  string(REPLACE " " ";" FIDES_REQ_COMPONENTS "${FIDES_REQ_COMPONENTS}")
  find_package(Fides REQUIRED COMPONENTS ${FIDES_REQ_COMPONENTS})
else()
  find_package(Fides REQUIRED)
endif()

add_executable(install_test main.cxx)

# Link against the imported target created by FidesConfig.cmake
target_link_libraries(install_test PRIVATE fides::fides)
