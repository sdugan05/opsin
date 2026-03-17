cmake_minimum_required(VERSION 3.16)
project(opsin_photoreception C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(APPLE AND EXISTS "/opt/homebrew/opt/raylib")
    list(APPEND CMAKE_PREFIX_PATH "/opt/homebrew/opt/raylib")
endif()

find_package(raylib REQUIRED CONFIG)

add_executable(opsin_photoreception
    src/main.c
    src/opsin_sim.c
)

target_include_directories(opsin_photoreception PRIVATE src)
target_link_libraries(opsin_photoreception PRIVATE raylib)
