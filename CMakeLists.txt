cmake_minimum_required(VERSION 3.16)
project(mc_options_pricer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Threads REQUIRED)

add_library(mc_core STATIC src/pricer.cpp)
target_include_directories(mc_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(mc_core PUBLIC Threads::Threads)

if(MSVC)
    target_compile_options(mc_core PRIVATE /W4)
else()
    target_compile_options(mc_core PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(mc_pricer src/main.cpp)
target_link_libraries(mc_pricer PRIVATE mc_core)

enable_testing()
add_executable(test_pricer tests/test_pricer.cpp)
target_link_libraries(test_pricer PRIVATE mc_core)
add_test(NAME test_pricer COMMAND test_pricer)
