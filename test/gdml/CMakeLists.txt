#    \file CMakeLists.txt
#    \brief tests the library for interoperation of VecGeom with GDML
#
#    \authors Author:  Dmitry Savin
#
#    \license Distributed under the Apache license 2.0

# CMake-provided module for test discovery
include(GoogleTest)

# Executable for Backend/Frontend/Middleware/Schema types
foreach(_vgdml_test TestXercesBackend TestXercesFrontend TestXercesMiddleware ReadMiddlewareData
                    TestVGDMLAuxiliary TestVGDMLNavigation TestBVHNavigator TestVGDMLVolumeAuxiliaryInfo)
  add_executable(${_vgdml_test} ${_vgdml_test}/${_vgdml_test}.cpp)
  cuda_rdc_target_link_libraries(${_vgdml_test} PUBLIC ${_exec_extra_libs} vgdml vecgeom)
endforeach()

add_executable(BVHNavigationBenchmark BVHNavigationBenchmark/BVHNavigationBenchmark.cpp)
if(VECGEOM_ENABLE_DEVICE)
  cuda_rdc_target_sources(BVHNavigationBenchmark PRIVATE BVHNavigationBenchmark/BVHNavigationBenchmark.cu)
endif()
cuda_rdc_target_link_libraries(BVHNavigationBenchmark PUBLIC ${_exec_extra_libs} vgdml)

add_executable(TestVGDMLBuilderClosure TestVGDMLBuilderClosure/TestVGDMLBuilderClosure.cpp)
cuda_rdc_target_link_libraries(TestVGDMLBuilderClosure PUBLIC
  ${_exec_extra_libs}
  vg_test_lib
  GTest::gtest_main
)
gtest_discover_tests(TestVGDMLBuilderClosure)

# Middleware test also needs ROOT support
if(VECGEOM_ROOT)
  cuda_rdc_target_link_libraries(TestXercesMiddleware PRIVATE VecGeomTest)
endif()

# Tests of VGDML's types for the GDML schema and translations
add_test(NAME TestVGDMLAuxiliary COMMAND TestVGDMLAuxiliary)
add_test(NAME TestVGDMLVolumeAuxiliaryInfo COMMAND TestVGDMLVolumeAuxiliaryInfo "${CMAKE_CURRENT_SOURCE_DIR}/gdmls/auxiliary.gdml" )

# Add tests for each type with needed input GDML file
# - Backend
file(GLOB GDMLS ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/*.gdml)
foreach(GDML ${GDMLS})
  get_filename_component(BASENAMEGDML ${GDML} NAME)
  add_test(NAME TestXercesBackend-${BASENAMEGDML} COMMAND TestXercesBackend ${GDML} -validate false)
endforeach()

# - Middleware
foreach(BASENAMEGDML oneOrb oneSphere oneTorus oneBox oneTube oneConeSegment oneParallelepiped oneTrapezoid oneParaboloid oneGeneralTrapezoid oneHyperbolicTube oneCutTube aConstant twoBoxes aPosition aRotation solidIntersection solidSubtraction solidUnion onePolycone onePolyhedron cms2018)
  set(GDMLFILE ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/${BASENAMEGDML}.gdml)
  add_test(NAME TestXercesMiddleware-${BASENAMEGDML} COMMAND TestXercesMiddleware ${GDMLFILE})
endforeach()

# - Navigation tests using GDML input file

foreach(NAVIGATOR SimpleABBoxNavigator HybridNavigator)
  foreach(GDML trackML cms2018)
    set(GDML_FILE ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/${GDML}.gdml)
    add_test(NAME Test${NAVIGATOR}-${GDML}
      COMMAND TestVGDMLNavigation -i 1000 -n ${NAVIGATOR} ${GDML_FILE})
  endforeach()
endforeach()

foreach(GDML trackML cms2018)
  set(GDML_FILE ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/${GDML}.gdml)
  add_test(NAME TestBVHNavigator-${GDML}
  COMMAND TestBVHNavigator -i 1000 ${GDML_FILE})
endforeach()

add_test(NAME TestBVHNavigator-cms2018-fixed-seed
  COMMAND TestBVHNavigator -i 1000 -s 409752566
          ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/cms2018.gdml)

add_test(NAME BVHNavigationBenchmark-trackML
  COMMAND BVHNavigationBenchmark
          -ntracks 32
          -maxSteps 8
          -seed 12345
          -stepModel exponential
          -repeat 1
          -ongpu 0
          -refout ${CMAKE_CURRENT_BINARY_DIR}/BVHNavigationBenchmark-trackML.ref
          ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/trackML.gdml)

add_test(NAME BVHNavigationBenchmark-trackML-physics
  COMMAND BVHNavigationBenchmark
          -ntracks 32
          -maxSteps 16
          -seed 12345
          -transportMode physics
          -physicsBoundaryInterval 4
          -refFormat full
          -repeat 1
          -ongpu 0
          -refout ${CMAKE_CURRENT_BINARY_DIR}/BVHNavigationBenchmark-trackML-physics.ref
          ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/trackML.gdml)

add_test(NAME BVHNavigationBenchmark-trackML-safety-boundary
  COMMAND BVHNavigationBenchmark
          -ntracks 32
          -maxSteps 64
          -seed 12345
          -safetyBoundaryCheck 1
          -stepMean 0.035
          -repeat 1
          -ongpu 0
          ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/trackML.gdml)
set_tests_properties(BVHNavigationBenchmark-trackML-safety-boundary PROPERTIES
  PASS_REGULAR_EXPRESSION
    "safety_boundary_check.*safety_checks=[1-9][0-9]*.*boundary_input_steps=[1-9][0-9]*.*physics_steps=[1-9][0-9]*.*boundary_steps=[1-9][0-9]*.*violations=0")

add_test(NAME BVHNavigationBenchmark-trackML-safety-boundary-replay
  COMMAND BVHNavigationBenchmark
          -ntracks 4
          -maxSteps 3
          -seed 12345
          -safetyBoundaryCheck 1
          -stepMean 0.035
          -debugTrack 3
          -debugStep 2
          -repeat 1
          -ongpu 0
          ${CMAKE_CURRENT_SOURCE_DIR}/gdmls/trackML.gdml)
set_tests_properties(BVHNavigationBenchmark-trackML-safety-boundary-replay PROPERTIES
  PASS_REGULAR_EXPRESSION
    "safety_boundary_check.*violations=0.*distance_failures=0.*replay_track=3.*replay_step=2.*replay_track_found=1.*replay_step_found=1")
