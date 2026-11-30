# SatSim - orbit propagator (Part 1). Attitude control (Part 2) is optional,
# see below. Standard C++17 only, no third-party libraries.
# Code style: Google C++ Style Guide, see STYLE.md and .clang-format.
cmake_minimum_required(VERSION 3.16)
project(SatSim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Core library: headers in include/satsim/, implementation in src/.
add_library(satsim STATIC
    src/astro_time.cc
    src/frames.cc
    src/kepler.cc
    src/linalg.cc
    src/propagator.cc
    src/sgp4_epoch.cc
    src/tle.cc)
target_include_directories(satsim PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
if(MSVC)
    target_compile_options(satsim PUBLIC /W4)
else()
    target_compile_options(satsim PUBLIC -Wall -Wextra -Wpedantic)
endif()

# Orbit propagator program.
# The data/output folders are baked in so it works no matter which folder it
# runs from (CLion runs programs from cmake-build-*/).
add_executable(orbit_sim apps/orbit_sim.cc)
target_link_libraries(orbit_sim PRIVATE satsim)
target_compile_definitions(orbit_sim PRIVATE
    SATSIM_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
    SATSIM_OUTPUT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/output")

# Tests (run with `ctest` from the build directory).
enable_testing()
add_executable(orbit_tests tests/test_orbit.cc)
target_link_libraries(orbit_tests PRIVATE satsim)
add_test(NAME orbit_tests COMMAND orbit_tests)

# ---- Part 2: attitude control (off by default) -------------------------------
# Turn on in CLion via Settings > Build > CMake > CMake options:
#   -DSATSIM_BUILD_ATTITUDE=ON
option(SATSIM_BUILD_ATTITUDE "Build the Part 2 attitude-control simulator" OFF)
if(SATSIM_BUILD_ATTITUDE)
    add_library(satsim_attitude STATIC
        attitude/src/circular_orbit.cc
        attitude/src/controller.cc
        attitude/src/simulator.cc
        attitude/src/spacecraft.cc)
    target_include_directories(satsim_attitude PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/attitude/include)
    target_link_libraries(satsim_attitude PUBLIC satsim)

    add_executable(attitude_demo attitude/apps/attitude_demo.cc
            attitude/apps/attitude_demo.cc
            attitude/apps/attitude_demo.cc)
    target_link_libraries(attitude_demo PRIVATE satsim_attitude)
    target_compile_definitions(attitude_demo PRIVATE
        ATTITUDE_OUTPUT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/output")

    add_executable(attitude_tests attitude/tests/test_attitude.cc)
    target_link_libraries(attitude_tests PRIVATE satsim_attitude)
    add_test(NAME attitude_tests COMMAND attitude_tests)
endif()
