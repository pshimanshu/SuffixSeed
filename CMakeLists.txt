cmake_minimum_required(VERSION 3.16)
project(suffixseed VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(BUILD_TESTS "Build unit tests" ON)

file(GLOB_RECURSE LIB_SOURCES
    src/io/*.cpp
    src/index/*.cpp
    src/search/*.cpp
    src/align/*.cpp
    src/util/*.cpp
)

add_library(ss_core STATIC ${LIB_SOURCES})
target_include_directories(ss_core PUBLIC include)

add_executable(suffixseed src/cli/main.cpp)
target_link_libraries(suffixseed PRIVATE ss_core)

if(BUILD_TESTS)
    include(FetchContent)
    FetchContent_Declare(
        Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG        v3.5.2
    )
    FetchContent_MakeAvailable(Catch2)
    enable_testing()
    add_subdirectory(tests)
endif()
