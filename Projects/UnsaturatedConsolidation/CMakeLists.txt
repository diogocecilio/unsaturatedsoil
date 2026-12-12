# Unsaturated consolidation with active air, with 8-node quadrilaterals and the smallest number of elements
add_pz_target(NAME UnsaturatedConsolidation SOURCES main.cpp REQUIRED PZ_BUILD_PLASTICITY_MATERIALS)
target_link_libraries(UnsaturatedConsolidation PRIVATE unsat_common)
target_compile_definitions(UnsaturatedConsolidation PRIVATE PASTA="${CMAKE_CURRENT_SOURCE_DIR}")
