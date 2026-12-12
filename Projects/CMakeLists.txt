# @file neopz/Projects/CMakeLists.txt
# Branch Unsatsoil: the projects of the article "An adaptive finite element fully coupled formulation for stability
# analysis of unsaturated soil slopes considering water-air flow caused by rainfall infiltration" (u - p_w - p_a model
# with the Mohr-Coulomb return mapping of Cecilio, J. Eng. Math. 157:10, 2026). See README.md in this folder.

cmake_minimum_required(VERSION 3.14)

project(UnsaturatedSoilTests LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_IS_PZ_BUILDTREE)
    find_package(NeoPZ REQUIRED)
endif()

# Catch2 (v2, single header)
if(NOT TARGET Catch2::Catch2)
    find_package(Catch2 2 QUIET)
endif()
if(NOT TARGET Catch2::Catch2)
    include(FetchContent)
    FetchContent_Declare(Catch2 GIT_REPOSITORY https://github.com/catchorg/Catch2.git GIT_TAG v2.13.10)
    FetchContent_MakeAvailable(Catch2)
endif()

enable_testing()

# header-only code shared by the tests (model, meshes, analysis, factors of safety, reference solutions)
add_library(unsat_common INTERFACE)
target_include_directories(unsat_common INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/UnsatCommon)

# add_unsat_test(<name> <sources...>): Catch2 executable linked to pz, registered in CTest
function(add_unsat_test name)
    add_pz_target(NAME ${name} SOURCES ${ARGN} REQUIRED PZ_BUILD_PLASTICITY_MATERIALS)
    target_link_libraries(${name} PRIVATE unsat_common Catch2::Catch2)
    target_compile_definitions(${name} PRIVATE UNSAT_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    set_target_properties(${name} PROPERTIES FOLDER "UnsaturatedSoil")
    add_test(NAME ${name} COMMAND ${name})
endfunction()

add_subdirectory(TerzaguiMandel)           # Section 4.1.1: Terzaghi's and Mandel's problems, 8-node quadrilaterals
add_subdirectory(UnsaturatedConsolidation) # Section 4.1.2: unsaturated consolidation with active air, 8-node quadrilaterals
add_subdirectory(LiakopoulosColumn)        # Section 4.1.3: Liakopoulos drainage test, 8-node quadrilaterals
add_subdirectory(UnsatAdensamento)         # unsaturated consolidation with active air against the linearized exact solution
add_subdirectory(Rahardjo2007)             # Section 4.2: Series B of Rahardjo et al. (2007), transient analysis and FS in time
