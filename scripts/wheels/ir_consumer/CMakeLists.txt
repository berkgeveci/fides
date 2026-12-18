# A C++ program that uses the Fides IR alone, built against an installed
# fides_ir (for example the fides-ir-libs wheel):
#   cmake -S . -B build -DFidesIR_DIR=$(python -m fides_ir_libs --cmake-dir)
# FidesIRConfig.cmake finds Conduit itself (the sibling conduit-libs wheel).
cmake_minimum_required(VERSION 3.21)
project(ir_consumer CXX)
set(CMAKE_CXX_STANDARD 17)
find_package(FidesIR REQUIRED)
add_executable(produce produce.cxx)
target_link_libraries(produce PRIVATE fides::fides_ir)
