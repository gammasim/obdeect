cmake_minimum_required(VERSION 3.20)
# The version comes from the git tag (setuptools-scm), not from here.
project(obdeect_camera LANGUAGES CXX)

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

option(OBDEECT_CAMERA_BUILD_TESTING "Build the C++ tests" ON)
if(DEFINED SKBUILD_PLATLIB_DIR)
  set(OBDEECT_CAMERA_BUILD_PYTHON_API_DEFAULT ON)
else()
  set(OBDEECT_CAMERA_BUILD_PYTHON_API_DEFAULT OFF)
endif()
option(OBDEECT_CAMERA_BUILD_PYTHON_API "Build the Python extension" ${OBDEECT_CAMERA_BUILD_PYTHON_API_DEFAULT})

# The stream component (see obdeect_locate_stream in cmake/ObdeectCommon.cmake).
obdeect_locate_stream(camera)

# Header-only, standard-library-only core.
add_library(obdeect_camera_core INTERFACE)
target_include_directories(obdeect_camera_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)
target_link_libraries(obdeect_camera_core INTERFACE obdeect::stream)
obdeect_set_core_options(obdeect_camera_core)

if(OBDEECT_CAMERA_BUILD_PYTHON_API)
  obdeect_add_python_module(camera obdeect_camera_core)
endif()

if(OBDEECT_CAMERA_BUILD_TESTING)
  enable_testing()
  set(OBDEECT_CAMERA_TESTS model array_trigger trigger geometry electronics detection telescope statistics curved_geometry variations eventio_output curve intensity_templates)
  foreach(test_name ${OBDEECT_CAMERA_TESTS})
    add_executable(obdeect_camera_test_${test_name} cpp/tests/test_${test_name}.cpp)
    target_link_libraries(obdeect_camera_test_${test_name} PRIVATE obdeect_camera_core)
    # check.hpp lives with the stream tests; tests are built from the repository only.
    target_include_directories(obdeect_camera_test_${test_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../stream/cpp/tests)
    obdeect_enable_warnings(obdeect_camera_test_${test_name})
    obdeect_add_test(camera_${test_name} camera SOURCE test_${test_name}.cpp
                     COMMAND obdeect_camera_test_${test_name})
  endforeach()
  obdeect_check_test_sources(${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests)
endif()
