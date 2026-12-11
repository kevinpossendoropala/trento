# Create a meta-target which will depend on all the actual testing targets.
# Target 'test' is reserved by CMake.
add_custom_target(tests)

# Run the compiled executable normally and let the sanitizers do their thing.
# Even if compiled without sanitizers, this won't hurt.
add_custom_target(sanitizer COMMAND ${PROJECT_NAME} p Pb 10 > /dev/null VERBATIM)
add_dependencies(tests sanitizer)

# Download the Catch test header automatically, pinned by version and checksum.
# (Catch 2.4.0, used before, does not compile with current glibc.)
set(CATCH_DIR "${CMAKE_CURRENT_BINARY_DIR}/catch")
set(CATCH_FILE "${CATCH_DIR}/catch.hpp")
set(SCRIPT_FILE "${CMAKE_CURRENT_BINARY_DIR}/download_catch.cmake")
file(WRITE ${SCRIPT_FILE}
"message(STATUS \"Downloading Catch test header\")

file(DOWNLOAD
  \"https://github.com/catchorg/Catch2/releases/download/v2.13.10/catch.hpp\"
  \"${CATCH_FILE}\"
  TIMEOUT 60
  EXPECTED_HASH SHA256=3725c0f0a75f376a5005dde31ead0feb8f7da7507644c201b814443de8355170
  STATUS status
  TLS_VERIFY ON)

list(GET status 0 status_code)
list(GET status 1 status_string)

if(NOT status_code EQUAL 0)
  message(FATAL_ERROR
    \"download failed: code \${status_code} \${status_string}\")
endif()
")
add_custom_command(OUTPUT ${CATCH_FILE} COMMAND ${CMAKE_COMMAND} -P ${SCRIPT_FILE})

# Compile the Catch test executable.
set(TEST_SOURCES
  test_collider.cxx
  test_event.cxx
  test_fast_exp.cxx
  test_nucleon.cxx
  test_nucleus.cxx
  test_output.cxx
  test_fork.cxx
  test_cli.cxx
  test_known_issues.cxx
)
set(TEST_EXE "test-${PROJECT_NAME}")
add_executable(${TEST_EXE} EXCLUDE_FROM_ALL
  ${CATCH_FILE}
  catch.cxx
  util.cxx
  ${TEST_SOURCES}
)
target_include_directories(${TEST_EXE} PRIVATE ${CATCH_DIR})
target_link_libraries(${TEST_EXE} ${LIBRARY_NAME} ${Boost_LIBRARIES} ${HDF5_LIBRARIES})
# The command-line tests run the program itself.
target_compile_definitions(${TEST_EXE} PRIVATE
  TRENTO_EXE="$<TARGET_FILE:${PROJECT_NAME}>"
  TRENTO_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
add_dependencies(${TEST_EXE} ${PROJECT_NAME})

# Add a target to actually run the tests (all of them, known issues excluded).
add_custom_target(catch COMMAND ${TEST_EXE} "~[known_issue]")
add_dependencies(tests catch)

set(TEST_DATA_HOME "${CMAKE_CURRENT_BINARY_DIR}/data")
file(MAKE_DIRECTORY "${TEST_DATA_HOME}")

# One CTest test per Catch test case, found by reading the sources. Test cases
# tagged [known_issue] get the label "quarantine": they document reported problems
# and are expected to fail; the others get the label "unit".
foreach(source ${TEST_SOURCES})
  file(STRINGS ${source} cases REGEX "^TEST_CASE\\(")
  foreach(case ${cases})
    if(NOT case MATCHES "^TEST_CASE\\( *\"([^\"]+)\"( *, *\"([^\"]*)\")?")
      message(FATAL_ERROR "cannot read the test case name in ${source}: ${case}")
    endif()
    set(name "${CMAKE_MATCH_1}")
    set(tags "${CMAKE_MATCH_3}")
    # CTest names without spaces (older CMake splits them); Catch gets the real name.
    string(REPLACE " " "_" test_name "${name}")
    add_test(NAME ${test_name} COMMAND ${TEST_EXE} "${name}")
    # The partonic cross section is cached under XDG_DATA_HOME (default ~/.local/share).
    set_tests_properties(${test_name} PROPERTIES
      ENVIRONMENT "XDG_DATA_HOME=${TEST_DATA_HOME}")
    if(tags MATCHES "\\[known_issue\\]")
      set_tests_properties(${test_name} PROPERTIES LABELS quarantine)
    else()
      set_tests_properties(${test_name} PROPERTIES LABELS unit)
    endif()
  endforeach()
endforeach()

# Coverage.
find_program(GCOVR gcovr)
if(GCOVR)
  add_custom_target(cov
    COMMAND ${GCOVR}
    --root=${CMAKE_SOURCE_DIR}
    --exclude=${CMAKE_CURRENT_SOURCE_DIR}
    --exclude=${CMAKE_SOURCE_DIR}/src/${PROJECT_NAME}.cxx
    VERBATIM
    DEPENDS catch)
  add_dependencies(tests cov)
endif()
