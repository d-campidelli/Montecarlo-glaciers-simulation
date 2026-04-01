cmake_minimum_required(VERSION 3.14)
project(GlacierMonteCarlo VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ---------------------------------------------------------------------------
# Compiler warnings
# ---------------------------------------------------------------------------
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    add_compile_options(-Wall -Wextra -Wpedantic -Wno-unused-parameter)
endif()

# ---------------------------------------------------------------------------
# Library (all modules except main.cpp)
# ---------------------------------------------------------------------------
set(LIB_SOURCES
    src/glacier.cpp
    src/climate.cpp
    src/interpolation.cpp
    src/statistics.cpp
    src/simulation.cpp
)

add_library(glacier_lib STATIC ${LIB_SOURCES})
target_include_directories(glacier_lib PUBLIC include)

# Link against the filesystem library where needed (GCC < 9)
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND
    CMAKE_CXX_COMPILER_VERSION VERSION_LESS "9.0")
    target_link_libraries(glacier_lib PUBLIC stdc++fs)
endif()

# ---------------------------------------------------------------------------
# Main executable
# ---------------------------------------------------------------------------
add_executable(glacier_sim src/main.cpp)
target_link_libraries(glacier_sim PRIVATE glacier_lib)

# Copy data files next to the executable so relative paths work out-of-the-box
add_custom_command(TARGET glacier_sim POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        "${CMAKE_SOURCE_DIR}/data"
        "$<TARGET_FILE_DIR:glacier_sim>/data"
    COMMENT "Copying data files to build directory"
)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
enable_testing()

add_executable(test_simulation tests/test_simulation.cpp)
target_link_libraries(test_simulation PRIVATE glacier_lib)

# Copy data files next to the test executable as well
add_custom_command(TARGET test_simulation POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        "${CMAKE_SOURCE_DIR}/data"
        "$<TARGET_FILE_DIR:test_simulation>/data"
    COMMENT "Copying data files to test directory"
)

add_test(NAME unit_tests COMMAND test_simulation)

# ---------------------------------------------------------------------------
# Install
# ---------------------------------------------------------------------------
install(TARGETS glacier_sim DESTINATION bin)
install(DIRECTORY data/ DESTINATION share/glacier_sim/data)
