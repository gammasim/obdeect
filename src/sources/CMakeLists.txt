cmake_minimum_required(VERSION 3.20)
project(obdeect_sources LANGUAGES CXX)

# Shared CMake helpers: the repository's cmake/ directory, or the copy staged next to the
# sdist (shared-cmake/). A parent that embeds this component has set the directory already.
if(NOT DEFINED OBDEECT_SHARED_CMAKE_DIR)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../../cmake/ObdeectCommon.cmake)
    set(OBDEECT_SHARED_CMAKE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../cmake)
  else()
    set(OBDEECT_SHARED_CMAKE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/shared-cmake)
  endif()
endif()
include(${OBDEECT_SHARED_CMAKE_DIR}/ObdeectCommon.cmake)

option(OBDEECT_SOURCES_BUILD_TESTING "Build the C++ tests" ON)
if(DEFINED SKBUILD_PLATLIB_DIR)
  set(OBDEECT_SOURCES_BUILD_PYTHON_API_DEFAULT ON)
else()
  set(OBDEECT_SOURCES_BUILD_PYTHON_API_DEFAULT OFF)
endif()
option(OBDEECT_SOURCES_BUILD_PYTHON_API "Build the Python extension" ${OBDEECT_SOURCES_BUILD_PYTHON_API_DEFAULT})

# The stream component (see obdeect_locate_stream in cmake/ObdeectCommon.cmake).
obdeect_locate_stream(sources)

# Header-only, standard-library-only core. Photon chunks use the obdeect stream headers.
add_library(obdeect_sources_core INTERFACE)
target_include_directories(obdeect_sources_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)
target_link_libraries(obdeect_sources_core INTERFACE obdeect::stream)
obdeect_set_core_options(obdeect_sources_core)

if(OBDEECT_SOURCES_BUILD_PYTHON_API)
  obdeect_add_python_module(sources obdeect_sources_core)
endif()

if(OBDEECT_SOURCES_BUILD_TESTING)
  enable_testing()
  foreach(test_name properties_emission version density source emit run stream_contract)
    obdeect_add_native_test(sources ${test_name} obdeect_sources_core)
  endforeach()
  obdeect_check_test_sources(${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests)
endif()
