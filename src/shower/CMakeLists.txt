cmake_minimum_required(VERSION 3.20)
project(obdeect_shower LANGUAGES CXX)

# Shared CMake helpers: the repository's cmake/ directory, or the copy staged next to the
# sdist (shared-cmake/). A parent that embeds this component has set the directory already.
if(NOT DEFINED OBDEECT_SHARED_CMAKE_DIR)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../../cmake/ObdeectCommon.cmake)
    set(OBDEECT_SHARED_CMAKE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../cmake)
  else()
    set(OBDEECT_SHARED_CMAKE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/shared-cmake)
  endif()
endif()
include("${OBDEECT_SHARED_CMAKE_DIR}/ObdeectCommon.cmake")

option(OBDEECT_SHOWER_BUILD_TESTING "Build the C++ tests" ON)
if(DEFINED SKBUILD_PLATLIB_DIR)
  set(OBDEECT_SHOWER_BUILD_PYTHON_API_DEFAULT ON)
else()
  set(OBDEECT_SHOWER_BUILD_PYTHON_API_DEFAULT OFF)
endif()
option(OBDEECT_SHOWER_BUILD_PYTHON_API "Build the Python extension" ${OBDEECT_SHOWER_BUILD_PYTHON_API_DEFAULT})

# The stream component (see obdeect_locate_stream in cmake/ObdeectCommon.cmake).
obdeect_locate_stream(shower)

# Header-only, standard-library-only core. Photon chunks use the obdeect stream headers.
add_library(obdeect_shower_core INTERFACE)
target_include_directories(obdeect_shower_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)
obdeect_set_core_options(obdeect_shower_core)
target_link_libraries(obdeect_shower_core INTERFACE obdeect::stream)

if(OBDEECT_SHOWER_BUILD_PYTHON_API)
  obdeect_add_python_module(shower obdeect_shower_core)
  install(DIRECTORY models/ DESTINATION obdeect/shower/models)
  # Self-contained, labeled example (config + atmosphere + model copy); runnable as-is.
  install(DIRECTORY examples/ DESTINATION obdeect/shower/examples)
endif()

if(OBDEECT_SHOWER_BUILD_TESTING)
  enable_testing()
  foreach(test_name particles sampling run properties_cherenkov properties_sampling)
    obdeect_add_native_test(shower ${test_name} obdeect_shower_core)
  endforeach()
  obdeect_check_test_sources(${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests)
endif()
