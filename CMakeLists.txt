cmake_minimum_required(VERSION 3.16)
project(UDUC_Prototype C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(MSVC)
    add_compile_options(/W4 /utf-8)
else()
    add_compile_options(-Wall -Wextra -Wpedantic -O2)
endif()

add_executable(uduc
    src/main.c
    src/util.c
    src/rinex.c
    src/sinex.c
    src/products.c
    src/nav.c
    src/antex.c
    src/ionex.c
    src/filter.c
    src/solver.c
)

if(NOT MSVC)
    target_link_libraries(uduc PRIVATE m)
endif()
