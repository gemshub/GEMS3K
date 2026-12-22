add_executable(pstall_default_test pstall_default_test.cpp)

if(TARGET GEMS3K-static)
    target_link_libraries(pstall_default_test PRIVATE GEMS3K-static)
else()
    target_link_libraries(pstall_default_test PRIVATE GEMS3K)
endif()

target_compile_definitions(
    pstall_default_test
    PRIVATE GEMS3K_TEST_DATA_DIR="${CMAKE_SOURCE_DIR}/nodearray-gem-build/TestRW"
)

add_test(NAME pstall_default_reset COMMAND pstall_default_test)

# The structure of the code does not get worse: tools/code_counts.txt holds the highest allowed counts
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
    add_test(NAME code_counts COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/code_counts.py --check)
else()
    message(STATUS "Python 3 not found: the test code_counts is not added")
endif()
