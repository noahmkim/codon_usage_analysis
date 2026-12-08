cmake_minimum_required(VERSION 4.1)
project(CSCI114FinalProject)

set(CMAKE_CXX_STANDARD 20)
include(FetchContent)
FetchContent_Declare(
        matplotplusplus
        GIT_REPOSITORY https://github.com/alandefreitas/matplotplusplus
        GIT_TAG origin/master
)

set(MATPLOTPP_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
SET(MATPLOTPP_BUILD_TESTS OFF CACHE BOOL "" FORCE)

FetchContent_MakeAvailable(matplotplusplus)

add_executable(CSCI114FinalProject main.cpp codon_data.cpp analysis.cpp
        codon_data.h
        codon_data.h
        codon_data.cpp
        codon_data.cpp
        analysis.h
        analysis.cpp)
target_link_libraries(CSCI114FinalProject PUBLIC matplot)
