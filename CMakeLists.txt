cmake_minimum_required(VERSION 3.14)
project(mbff LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -Wall -Wextra -pedantic")

find_package(Threads REQUIRED)

add_executable(mbff
    src/main.cpp
    src/parser.cpp
    src/algorithm_utils.cpp
    src/algorithm_core.cpp
    src/refinement.cpp
    src/flow_windows.cpp
)

target_link_libraries(mbff PRIVATE Threads::Threads)
