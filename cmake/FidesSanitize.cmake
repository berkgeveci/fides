#=========================================================================
#
#  This software is distributed WITHOUT ANY WARRANTY; without even
#  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
#  PURPOSE.  See the above copyright notice for more information.
#
#=========================================================================

# This code has been adapted from remus (https://gitlab.kitware.com/cmb/remus)

if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" OR
   CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
  set(CMAKE_COMPILER_IS_CLANGXX 1)
endif()

if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_COMPILER_IS_CLANGXX)
  # Add a variable for specifying the asan library path
  set(FIDES_ASAN_LIBRARY "" CACHE FILEPATH "Path to the ASan shared library for LD_PRELOAD")
  mark_as_advanced(FIDES_ASAN_LIBRARY)

  # Add option for enabling sanitizers
  option(FIDES_ENABLE_SANITIZER "Build with sanitizer support." OFF)
  mark_as_advanced(FIDES_ENABLE_SANITIZER)

  # Add a variable for specifying sanitizer type
  set(FIDES_SANITIZER "address" CACHE STRING "Use sanitizer: address or undefined")
  mark_as_advanced(FIDES_SANITIZER)

  if(FIDES_ENABLE_SANITIZER)
    if (FIDES_SANITIZER STREQUAL "address" OR
        FIDES_SANITIZER STREQUAL "undefined")
      # If the user didn't provide the path, try to auto-detect it
      if (NOT FIDES_ASAN_LIBRARY)
        execute_process(
          COMMAND ${CMAKE_C_COMPILER} -print-file-name=libasan.so
          OUTPUT_VARIABLE DETECT_ASAN_OUTPUT
          ERROR_VARIABLE DETECT_ASAN_ERROR
          RESULT_VARIABLE DETECT_ASAN_STATUS
          OUTPUT_STRIP_TRAILING_WHITESPACE
        )

        if (DETECT_ASAN_STATUS EQUAL 0 AND IS_ABSOLUTE "${DETECT_ASAN_OUTPUT}" AND EXISTS "${DETECT_ASAN_OUTPUT}")
          # Update the cache with validated auto-detected value
          set_property(CACHE FIDES_ASAN_LIBRARY PROPERTY VALUE "${DETECT_ASAN_OUTPUT}")
        endif ()
      endif ()

      if (UNIX AND NOT APPLE)
        set(_fides_testing_ld_preload
          "${FIDES_ASAN_LIBRARY}")
      endif ()
    endif ()

    # We're setting the CXX flags and C flags beacuse they're propagated down
    # independent of build type.
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=${FIDES_SANITIZER}")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fsanitize=${FIDES_SANITIZER}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=${FIDES_SANITIZER}")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=${FIDES_SANITIZER}")
  endif()
endif()

function (fides_sanitizer_apply_env)
  cmake_parse_arguments(PARSE_ARGV 0 _fides_sanitizer
    "ALL_IN_DIRECTORY"
    ""
    "TESTS")

  if (_fides_sanitizer_UNPARSED_ARGUMENTS)
    message(FATAL_ERROR
      "Unrecognized arguments to `fides_sanitizer_apply_env`: ${_fides_sanitizer_UNPARSED_ARGUMENTS}")
  endif ()

  if (_fides_sanitizer_ALL_IN_DIRECTORY AND
      _fides_sanitizer_TESTS)
    message(FATAL_ERROR
      "`ALL_IN_DIRECTORY` conflicts with an explicit `TESTS` list")
  endif ()

  if (_fides_sanitizer_ALL_IN_DIRECTORY)
    get_property(_fides_sanitizer_TESTS
      DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
      PROPERTY TESTS)
  endif ()

  foreach (_fides_sanitizer_test IN LISTS _fides_sanitizer_TESTS)
    if (UNIX AND NOT APPLE)
      set_property(TEST "${_fides_sanitizer_test}" APPEND
        PROPERTY
          ENVIRONMENT "LD_PRELOAD=${_fides_testing_ld_preload}")
    endif ()
  endforeach ()
endfunction ()
