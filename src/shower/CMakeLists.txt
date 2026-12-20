cmake_minimum_required(VERSION 3.20)
project(obdeect_shower LANGUAGES CXX)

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

# The stream component: the target of the combined build, else the stream sources next to
# this component (builds from the repository), else the copy bundled into the sdist
# (stream-src, staged at release time), else an installed package.
if(NOT TARGET obdeect::stream)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../stream/CMakeLists.txt)
    set(OBDEECT_STREAM_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../stream)
  elseif(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/stream-src/CMakeLists.txt)
    set(OBDEECT_STREAM_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/stream-src)
  endif()
  if(OBDEECT_STREAM_SOURCE_DIR)
    set(OBDEECT_STREAM_BUILD_TESTING OFF CACHE BOOL "" FORCE)
    set(OBDEECT_STREAM_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
    set(OBDEECT_STREAM_BUILD_CAPI OFF CACHE BOOL "" FORCE)
    set(OBDEECT_STREAM_BUILD_PYTHON_API OFF CACHE BOOL "" FORCE)
    set(OBDEECT_STREAM_INSTALL OFF CACHE BOOL "" FORCE)
    add_subdirectory(${OBDEECT_STREAM_SOURCE_DIR} ${CMAKE_CURRENT_BINARY_DIR}/stream)
    message(STATUS "obdeect shower: using the stream sources in ${OBDEECT_STREAM_SOURCE_DIR}")
  else()
    find_package(Python 3.14 COMPONENTS Interpreter)
    if(Python_Interpreter_FOUND AND NOT obdeect_stream_DIR)
      execute_process(COMMAND "${Python_EXECUTABLE}" -m obdeect.stream --cmake-dir
                      OUTPUT_VARIABLE obdeect_stream_DIR OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    endif()
    find_package(obdeect_stream CONFIG REQUIRED)
    message(STATUS "obdeect shower: using the installed stream package ${obdeect_stream_VERSION} (${obdeect_stream_DIR})")
  endif()
endif()

# Header-only, standard-library-only core. Photon chunks use the obdeect stream headers.
add_library(obdeect_shower_core INTERFACE)
target_include_directories(obdeect_shower_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)
obdeect_set_core_options(obdeect_shower_core)
target_link_libraries(obdeect_shower_core INTERFACE obdeect::stream)

# Reuse the propagation profile interpolation without linking the propagation stage.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../propagation/cpp/include")
  set(OBDEECT_SHOWER_PROFILE_INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/../propagation/cpp/include")
else()
  set(OBDEECT_SHOWER_PROFILE_INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/propagation-profile")
endif()
target_include_directories(obdeect_shower_core INTERFACE "${OBDEECT_SHOWER_PROFILE_INCLUDE}")

function(obdeect_shower_enable_warnings target)
  obdeect_enable_warnings(${target})
  # GCC 13 reports false maybe-uninitialized warnings inside std::variant at -O3.
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(${target} PRIVATE -Wno-error=maybe-uninitialized)
  endif()
endfunction()

if(OBDEECT_SHOWER_BUILD_PYTHON_API)
  find_package(Python 3.14 COMPONENTS Interpreter Development.Module REQUIRED)
  execute_process(COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
                  OUTPUT_VARIABLE nanobind_DIR OUTPUT_STRIP_TRAILING_WHITESPACE
                  COMMAND_ERROR_IS_FATAL ANY)
  find_package(nanobind CONFIG REQUIRED)
  nanobind_add_module(_shower NB_STATIC NOMINSIZE cpp/bindings/core.cpp)
  target_link_libraries(_shower PRIVATE obdeect_shower_core)
  obdeect_shower_enable_warnings(_shower)
  install(TARGETS _shower LIBRARY DESTINATION obdeect/shower)
  install(DIRECTORY models/ DESTINATION obdeect/shower/models)
  # Self-contained, labeled example (config + atmosphere + model copy); runnable as-is.
  install(DIRECTORY examples/ DESTINATION obdeect/shower/examples)
endif()

if(OBDEECT_SHOWER_BUILD_TESTING)
  enable_testing()
  foreach(test_name particles sampling run properties_cherenkov properties_sampling)
    add_executable(obdeect_shower_test_${test_name} cpp/tests/test_${test_name}.cpp)
    target_link_libraries(obdeect_shower_test_${test_name} PRIVATE obdeect_shower_core)
    # check.hpp lives with the stream tests; tests are built from the repository only, never from an sdist.
    target_include_directories(obdeect_shower_test_${test_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../stream/cpp/tests)
    obdeect_shower_enable_warnings(obdeect_shower_test_${test_name})
    obdeect_add_test(shower_${test_name} shower SOURCE test_${test_name}.cpp
                     COMMAND obdeect_shower_test_${test_name})
  endforeach()
  obdeect_check_test_sources(${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests)
endif()
