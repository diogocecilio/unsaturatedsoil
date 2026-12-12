# Liakopoulos drainage test with 8-node quadrilaterals and the smallest number of elements
add_pz_target(NAME LiakopoulosColumn SOURCES main.cpp REQUIRED PZ_BUILD_PLASTICITY_MATERIALS)
target_link_libraries(LiakopoulosColumn PRIVATE unsat_common)
target_compile_definitions(LiakopoulosColumn PRIVATE PASTA="${CMAKE_CURRENT_SOURCE_DIR}")
