# Series B of Rahardjo et al. (2007), J. Geotech. Geoenviron. Eng. 133(12):1532-1543: homogeneous slope at 45 degrees
# under 24 h rainfalls, three soils and seven intensities per soil; transient analysis with the models of the article
# and FS by the SRM in time. Uses the classes in ../SlopeRandomFieldRefinement (UnsatModel, UnsatAnalysis, HPMaterial,
# LayerGMesh, PointLocator, RainTransient), compiled here from there
set(SRF ${CMAKE_CURRENT_SOURCE_DIR}/../SlopeRandomFieldRefinement)
add_pz_target(NAME Rahardjo2007
              SOURCES main.cpp ${SRF}/UnsatModel.cpp ${SRF}/UnsatModel.h ${SRF}/UnsatAnalysis.cpp ${SRF}/UnsatAnalysis.h
                      ${SRF}/HPMaterial.h ${SRF}/LayerGMesh.cpp ${SRF}/LayerGMesh.h ${SRF}/PointLocator.h
                      ${SRF}/RainTransient.cpp ${SRF}/RainTransient.h
              REQUIRED PZ_BUILD_PLASTICITY_MATERIALS)
target_include_directories(Rahardjo2007 PRIVATE ${SRF})
