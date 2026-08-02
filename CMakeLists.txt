cmake_minimum_required(VERSION 3.24)
project(pricecore CXX)

# C++17 required, no compiler extensions (CLAUDE.md: build and style)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Set default build type if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Export compile commands for clangd
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Build options
option(BUILD_PYTHON_BINDINGS "Build Python bindings with pybind11" ON)
option(BUILD_BENCHMARKS "Build Google Benchmark suite" OFF)

# Include FetchContent for dependencies
include(FetchContent)

# Fetch GoogleTest
FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.17.0
)
set(INSTALL_GTEST OFF CACHE BOOL "Install googletest" FORCE)
FetchContent_MakeAvailable(googletest)

# Fetch pybind11 if Python bindings are enabled
if(BUILD_PYTHON_BINDINGS)
    FetchContent_Declare(
        pybind11
        GIT_REPOSITORY https://github.com/pybind/pybind11.git
        GIT_TAG v2.13.0
    )
    FetchContent_MakeAvailable(pybind11)
endif()

# Enable testing
enable_testing()
include(GoogleTest)

# Library target
add_library(pricecore
    src/placeholder.cpp
)
target_include_directories(pricecore PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
# Apply warning flags to library target only
target_compile_options(pricecore PRIVATE -Wall -Wextra -Wpedantic -Werror)

# Public headers. Every entry must have a matching tests/headers/check_<name>.cpp
# that includes it alone; see the self-containment check below.
set(PRICECORE_HEADERS
    types
    payoff
    analytic
    rng
    mc
    fd
    localvol
)

# Per-header self-containment sources: one translation unit per header, each of
# which includes exactly that header, first and alone. If any header depends on a
# prior include, its check TU fails to compile.
set(PRICECORE_HEADER_CHECK_SOURCES "")
foreach(header IN LISTS PRICECORE_HEADERS)
    set(check_source "${CMAKE_CURRENT_SOURCE_DIR}/tests/headers/check_${header}.cpp")
    if(NOT EXISTS "${check_source}")
        message(FATAL_ERROR
            "Missing self-containment check for include/pricecore/${header}.hpp. "
            "Create ${check_source} containing only '#include <pricecore/${header}.hpp>'.")
    endif()
    list(APPEND PRICECORE_HEADER_CHECK_SOURCES "${check_source}")
endforeach()

# Test target
add_executable(test_pricecore
    tests/test_smoke.cpp
    tests/test_headers.cpp
    ${PRICECORE_HEADER_CHECK_SOURCES}
)
target_link_libraries(test_pricecore PRIVATE
    pricecore
    gtest_main
)
# Apply warning flags to test target only
target_compile_options(test_pricecore PRIVATE -Wall -Wextra -Wpedantic -Werror)

# Discover tests from GoogleTest
gtest_discover_tests(test_pricecore)

# Python bindings target
if(BUILD_PYTHON_BINDINGS)
    pybind11_add_module(pricecore_py
        python/bindings.cpp
    )
    target_link_libraries(pricecore_py PRIVATE pricecore)
    target_compile_options(pricecore_py PRIVATE -Wall -Wextra -Wpedantic -Werror)
    set_target_properties(pricecore_py PROPERTIES OUTPUT_NAME pricecore)
endif()

# Benchmark target
if(BUILD_BENCHMARKS)
    FetchContent_Declare(
        benchmark
        GIT_REPOSITORY https://github.com/google/benchmark.git
        GIT_TAG v1.8.5
    )
    set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "Enable benchmark testing" FORCE)
    set(BENCHMARK_ENABLE_GTEST_TESTS OFF CACHE BOOL "Enable gtest tests in benchmark" FORCE)
    FetchContent_MakeAvailable(benchmark)

    add_executable(bench_pricecore
        bench/placeholder.cpp
    )
    target_link_libraries(bench_pricecore PRIVATE
        pricecore
        benchmark::benchmark_main
    )
    target_compile_options(bench_pricecore PRIVATE -Wall -Wextra -Wpedantic -Werror)
endif()

# clang-format target
find_program(CLANG_FORMAT_EXECUTABLE clang-format)
if(CLANG_FORMAT_EXECUTABLE)
    add_custom_target(format
        COMMAND ${CLANG_FORMAT_EXECUTABLE} -i
            include/pricecore/*.hpp
            src/*.cpp
            tests/*.cpp
            tests/headers/*.cpp
            python/*.cpp
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        COMMENT "Running clang-format"
    )
endif()
