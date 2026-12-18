set(fides_ir_srcs
  IRDecode.cxx
  IRTypes.cxx
  OutputBuilder.cxx
)

set(fides_ir_public_headers
  IRDecode.h
  IRTypes.h
  OutputBuilder.h
)

# Header-only, for Python extension modules (includes Python.h): the IR
# across modules as a "fides.OutputBuilder" capsule. Installed, not compiled
# into fides_ir, which does not depend on Python.
set(fides_ir_python_headers
  OutputBuilderCapsule.h
)

add_library(fides_ir ${fides_ir_srcs} ${fides_ir_public_headers})
# The name consumers use, here and with an installed fides_ir alike.
add_library(fides::fides_ir ALIAS fides_ir)

# fides_ir_export.h / FIDES_IR_EXPORT
include(${FIDES_IR_SOURCE_DIR}/../cmake/fides_generate_export_header.cmake)
fides_generate_export_header(fides_ir)

# Conduit is PUBLIC: conduit::Node is the IR.
target_link_libraries(fides_ir PUBLIC conduit::conduit)

# Headers are included as <fides/...>, from ir/ in the source tree and from
# the parent of the generated export header's directory in the build tree.
target_include_directories(fides_ir
  PUBLIC
    $<BUILD_INTERFACE:${FIDES_IR_SOURCE_DIR}>
    $<BUILD_INTERFACE:${FIDES_IR_BINARY_DIR}>
)
target_compile_options(fides_ir PRIVATE -Wundef)

install(TARGETS fides_ir
  EXPORT ${FIDES_IR_EXPORT_NAME}
  DESTINATION ${FIDES_INSTALL_LIB_DIR}
)

install(EXPORT ${FIDES_IR_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesIRTargets.cmake
  DESTINATION ${FIDES_IR_INSTALL_CMAKE_DIR}
)

export(EXPORT ${FIDES_IR_EXPORT_NAME}
  NAMESPACE fides::
  FILE FidesIRTargets.cmake
)

install(FILES ${fides_ir_public_headers} ${fides_ir_python_headers}
  DESTINATION ${FIDES_INSTALL_INCLUDE_DIR})
