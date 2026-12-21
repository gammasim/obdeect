# Registration of the native (ctest) tests of the obdeect components.
#
# Every test gets its component as a ctest label, a timeout, and the label "slow" when it
# takes longer than about 5 s (run `ctest -LE slow` for the fast set). A test with a
# source file is recorded, and obdeect_check_test_sources() fails the configure step when a
# cpp/tests/test_*.cpp file is not registered, so that no test is skipped silently.

# obdeect_add_test(<name> <component> [SOURCE <file.cpp>] [SLOW] COMMAND <command> [<args>...])
# SOURCE is the test source (a file name in cpp/tests) that the test runs; it is recorded for
# obdeect_check_test_sources().
function(obdeect_add_test name component)
  cmake_parse_arguments(ARG "SLOW" "SOURCE" "COMMAND" ${ARGN})
  if(NOT ARG_COMMAND)
    message(FATAL_ERROR "obdeect_add_test(${name}): COMMAND is required")
  endif()
  add_test(NAME ${name} COMMAND ${ARG_COMMAND})
  # Timeouts in seconds: 300 for a test, 900 for a slow one (a sanitizer build is several times slower).
  if(ARG_SLOW)
    set(labels "${component};slow")
    set(timeout 900)
  else()
    set(labels "${component}")
    set(timeout 300)
  endif()
  if(ARG_SOURCE)
    get_filename_component(source_name "${ARG_SOURCE}" NAME)
    if(source_name MATCHES "^test_properties_")
      list(APPEND labels property)
    elseif(source_name MATCHES "^test_statistics[_.]")
      list(APPEND labels statistical)
    elseif(source_name MATCHES "^test_integration[_.]")
      list(APPEND labels integration)
    endif()
    set_property(DIRECTORY APPEND PROPERTY OBDEECT_REGISTERED_TEST_SOURCES "${source_name}")
  endif()
  set_tests_properties(${name} PROPERTIES LABELS "${labels}" TIMEOUT ${timeout})
endfunction()

# obdeect_add_native_test(<component> <name> <core_target> [SLOW] [SOURCE <file.cpp>]
#                         [DEFINITIONS <def>...] [INCLUDES <dir>...])
# Builds cpp/tests/test_<name>.cpp (or SOURCE) as target obdeect_<component>_test_<name>, links
# it to <core_target>, adds the shared tests/native/check.hpp, and registers the ctest
# "<component>_<name>" through obdeect_add_test(). Tests are built from the repository only.
function(obdeect_add_native_test component name core_target)
  cmake_parse_arguments(ARG "SLOW" "SOURCE" "DEFINITIONS;INCLUDES" ${ARGN})
  if(NOT ARG_SOURCE)
    set(ARG_SOURCE test_${name}.cpp)
  endif()
  set(target obdeect_${component}_test_${name})
  add_executable(${target} ${CMAKE_CURRENT_SOURCE_DIR}/cpp/tests/${ARG_SOURCE})
  target_link_libraries(${target} PRIVATE ${core_target})
  target_include_directories(${target} PRIVATE
                             ${CMAKE_CURRENT_FUNCTION_LIST_DIR}/../tests/native ${ARG_INCLUDES})
  if(ARG_DEFINITIONS)
    target_compile_definitions(${target} PRIVATE ${ARG_DEFINITIONS})
  endif()
  obdeect_enable_warnings(${target})
  set(slow_arg)
  if(ARG_SLOW)
    set(slow_arg SLOW)
  endif()
  obdeect_add_test(${component}_${name} ${component} SOURCE ${ARG_SOURCE} ${slow_arg}
                   COMMAND ${target})
endfunction()

# Fails the configure step when a test_*.cpp file of the directory is not registered with
# obdeect_add_test(... SOURCE ...) in the calling directory.
function(obdeect_check_test_sources tests_dir)
  file(GLOB sources CONFIGURE_DEPENDS "${tests_dir}/test_*.cpp")
  get_property(registered DIRECTORY PROPERTY OBDEECT_REGISTERED_TEST_SOURCES)
  foreach(source IN LISTS sources)
    get_filename_component(source_name "${source}" NAME)
    if(NOT source_name IN_LIST registered)
      message(FATAL_ERROR
              "obdeect: ${source_name} is not registered as a test in ${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt "
              "(add it to the test list there, with its source)")
    endif()
  endforeach()
endfunction()
