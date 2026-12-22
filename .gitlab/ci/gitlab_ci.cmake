# Shared setup for the CTest scripts in this directory. They run on GitLab CI
# and on GitHub Actions.

if (DEFINED "ENV{GITHUB_ACTIONS}")
  set(ci_source_directory "$ENV{GITHUB_WORKSPACE}")
  set(ci_project_name "fides")
  set(ci_site "github-actions")
  # Only the main repository submits to CDash; forks run without submitting.
  if ("$ENV{GITHUB_REPOSITORY}" STREQUAL "Kitware/fides")
    set(ci_submit TRUE)
  else ()
    set(ci_submit FALSE)
  endif ()
elseif (DEFINED "ENV{GITLAB_CI}")
  set(ci_source_directory "$ENV{CI_PROJECT_DIR}")
  set(ci_project_name "$ENV{CI_PROJECT_NAME}")
  set(ci_site "gitlab-ci")
  set(ci_submit TRUE)
else ()
  message(FATAL_ERROR
    "This script assumes it is being run inside of GitLab CI or GitHub Actions")
endif ()

# Set up the source and build paths.
set(CTEST_SOURCE_DIRECTORY "${ci_source_directory}")
set(CTEST_BINARY_DIRECTORY "${CTEST_SOURCE_DIRECTORY}/build")

if ("$ENV{CMAKE_CONFIGURATION}" STREQUAL "")
  message(FATAL_ERROR
    "The CMAKE_CONFIGURATION environment variable is required to know what "
    "cache initialization file to use.")
endif ()

# Set the build metadata.
set(CTEST_BUILD_NAME "${ci_project_name}-$ENV{CMAKE_CONFIGURATION}")
set(CTEST_SITE "${ci_site}")

# Default to Release builds.
if (NOT "$ENV{CMAKE_BUILD_TYPE}" STREQUAL "")
  set(CTEST_BUILD_CONFIGURATION "$ENV{CMAKE_BUILD_TYPE}")
endif ()
if (NOT CTEST_BUILD_CONFIGURATION)
  set(CTEST_BUILD_CONFIGURATION "Release")
endif ()

# Default to using Ninja.
if (NOT "$ENV{CMAKE_GENERATOR}" STREQUAL "")
  set(CTEST_CMAKE_GENERATOR "$ENV{CMAKE_GENERATOR}")
endif ()
if (NOT CTEST_CMAKE_GENERATOR)
  set(CTEST_CMAKE_GENERATOR "Ninja")
endif ()

# Determine the track to submit to.
set(ctest_track "Experimental")
if (DEFINED "ENV{GITHUB_ACTIONS}")
  if ("$ENV{GITHUB_EVENT_NAME}" STREQUAL "pull_request")
    set(ctest_track "merge-requests")
  elseif ("$ENV{GITHUB_REPOSITORY}" STREQUAL "Kitware/fides")
    if ("$ENV{GITHUB_REF_NAME}" STREQUAL "master")
      set(ctest_track "master")
    elseif ("$ENV{GITHUB_REF_NAME}" STREQUAL "release")
      set(ctest_track "release")
    endif ()
  endif ()
elseif (NOT "$ENV{CI_MERGE_REQUEST_ID}" STREQUAL "")
  set(ctest_track "merge-requests")
elseif ("$ENV{CI_PROJECT_PATH}" STREQUAL "vtk/fides")
  if ("$ENV{CI_COMMIT_REF_NAME}" STREQUAL "master")
    set(ctest_track "master")
  elseif ("$ENV{CI_COMMIT_REF_NAME}" STREQUAL "release")
    set(ctest_track "release")
  endif ()
endif ()
