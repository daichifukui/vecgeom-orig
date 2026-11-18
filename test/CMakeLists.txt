#------------------------------- -*- cmake -*- -------------------------------#
# Copyright VecGeom contributors
# SPDX-License-Identifier: Apache-2.0
#-----------------------------------------------------------------------------#

# Googletest harness setup
file(TO_CMAKE_PATH "${PROJECT_SOURCE_DIR}" VECGEOM_SOURCE_DIR)
configure_file(vg_test_config.h.in vg_test_config.h @ONLY)

add_library(vg_test_lib
  TestBase.cpp
  TestMacros.cpp
)
set(_vg_test_libs
  GTest::gtest  # For testing
  vecgeom # Code to be tested
)
if(VECGEOM_GDML)
  list(APPEND _vg_test_libs vgdml)
endif()

cuda_rdc_target_link_libraries(vg_test_lib PUBLIC ${_vg_test_libs})
cuda_rdc_target_include_directories(vg_test_lib PUBLIC
  "${CMAKE_CURRENT_BINARY_DIR}"
  "${CMAKE_CURRENT_SOURCE_DIR}"
)

#-----------------------------------------------------------------------------#

# New test from navigation/NavView.Box.test.cpp
# Target name: navigation_NavView_Box_test
# Executable name: test/navigation_NavView_Box
# GDML name: navigation/data/Box.gdml
function(vecgeom_add_test dir classname problem)
  cmake_parse_arguments(_ARGS "GDML;CUDA" "" "" ${ARGN})

  if(problem)
    set(_target ${classname}_${problem}_test)
    set(_source "${classname}.${problem}.test.cpp")
    set(_cuda_source "${classname}.${problem}.test.cu")
    set(_output_name "${classname}_${problem}")
    set(_test "${classname}:${problem}")
  else()
    set(_target ${classname}_test)
    set(_source "${classname}.test.cpp")
    set(_cuda_source "${classname}.test.cu")
    set(_output_name "${classname}")
    set(_test "${classname}")
  endif()

  if(dir)
    set(_target      "${dir}_${_target}")
    set(_source      "${dir}/${_source}")
    set(_cuda_source "${dir}/${_cuda_source}")
    set(_output_name "${dir}_${_output_name}")
    set(_test        "${dir}/${_test}")
  endif()

  add_executable("${_target}" "${_source}")
  if(VECGEOM_ENABLE_CUDA AND _ARGS_CUDA)
    target_sources(${_target} PRIVATE "${_cuda_source}")
  endif()
  set_property(TARGET ${_target} PROPERTY
    OUTPUT_NAME "${_output_name}"
  )
  cuda_rdc_target_link_libraries(${_target} PUBLIC
    vg_test_lib
    GTest::gtest_main
  )
  set(_props
    FAIL_REGULAR_EXPRESSION "no tests were run"
  )
  if(VECGEOM_ENABLE_CUDA AND _ARGS_CUDA)
    list(APPEND _props LABELS cuda)
  endif()
  if(_ARGS_GDML)
    if(NOT problem)
      message(SEND_ERROR "Cannot add GDML: no problem specified")
    endif()
    list(APPEND _props
      REQUIRED_FILES "${CMAKE_CURRENT_SOURCE_DIR}/${dir}/data/${problem}.gdml"
    )
    if(NOT VECGEOM_GDML)
      list(APPEND _props DISABLED True)
    endif()
  endif()

  add_test(NAME "${_test}" COMMAND "$<TARGET_FILE:${_target}>")
  set_tests_properties("${_test}" PROPERTIES ${_props})
endfunction()

vecgeom_add_test(navigation NavView BoundaryNormals CUDA)
vecgeom_add_test(navigation NavView Box GDML CUDA)
vecgeom_add_test(navigation NavView FourLevels GDML)

################################################################################
## OLD TESTING
################################################################################
# Helper Macros/Functions
################################################################################
# - Build and CTest a GTest-based VecGeom test
function(vecgeom_basic_add_test EXECUTABLE)
  get_filename_component(TARGET_NAME ${EXECUTABLE} NAME_WE)
  add_executable(${TARGET_NAME} ${EXECUTABLE})
  cuda_rdc_target_link_libraries(${TARGET_NAME} PRIVATE
    vecgeom
    GTest::gtest_main
  )
  add_test(${TARGET_NAME} ${TARGET_NAME})
endfunction()

################################################################################

add_definitions(-UNDEBUG) # ensure asserts are enabled in all tests

macro(build_executables EXECUTABLES)
  foreach(EXECUTABLE ${EXECUTABLES})
    get_filename_component(TARGET_NAME ${EXECUTABLE} NAME_WE)
    add_executable(${TARGET_NAME} ${EXECUTABLE})
    cuda_rdc_target_link_libraries(${TARGET_NAME} PUBLIC VecGeomTest)
  endforeach()
endmacro()

function(add_to_ctest EXECUTABLES)
  foreach(EXECUTABLE ${EXECUTABLES})
    get_filename_component(TARGET_NAME ${EXECUTABLE} NAME_WE)
    add_test(${TARGET_NAME} ${TARGET_NAME})
  endforeach()
endfunction()

function(add_shape_contract_case_tests TARGET_NAME TIER LABELS)
  foreach(SOLID_CASE ${ARGN})
    add_test(NAME ${TARGET_NAME}:${TIER}:${SOLID_CASE}
      COMMAND ${TARGET_NAME} -tier ${TIER} -test_family all -case_name ${SOLID_CASE})
    set_tests_properties(${TARGET_NAME}:${TIER}:${SOLID_CASE} PROPERTIES LABELS "${LABELS}")
  endforeach()
endfunction()

function(add_shape_manual_edge_case_tests TARGET_NAME TIER LABELS)
  foreach(SOLID_CASE ${ARGN})
    add_test(NAME ${TARGET_NAME}:${TIER}:manual_edge_cases:${SOLID_CASE}
      COMMAND ${TARGET_NAME} -tier ${TIER} -test_family manual_edge_cases -case_name ${SOLID_CASE})
    set_tests_properties(${TARGET_NAME}:${TIER}:manual_edge_cases:${SOLID_CASE}
      PROPERTIES LABELS "${LABELS};manual_edge_cases")
  endforeach()
endfunction()

function(add_tests_for_files TEST_NAME)
  set(COMMAND_ARGS)
  set(GEOMS_ARGS)
  set(COLLECTING_COMMAND_ARGS OFF)
  set(COLLECTING_GEOMS_ARGS OFF)
  # Loop through the arguments
  foreach(ARG IN LISTS ARGN)
    if(ARG STREQUAL "COMMAND")
      set(COLLECTING_COMMAND_ARGS ON)
      set(COLLECTING_GEOMS_ARGS OFF)
    elseif(ARG STREQUAL "GEOMS")
      set(COLLECTING_GEOMS_ARGS ON)
      set(COLLECTING_COMMAND_ARGS OFF)
    elseif(COLLECTING_COMMAND_ARGS)
      list(APPEND COMMAND_ARGS "${ARG}")
    elseif(COLLECTING_GEOMS_ARGS)
      list(APPEND GEOMS_ARGS "${ARG}")
    endif()
  endforeach()
  # Iterate over the file list
  foreach(FILE ${GEOMS_ARGS})
    # Get the file name without the path
    get_filename_component(FILE_NAME ${FILE} NAME)
    # Create a test with the command and the file name
    add_test(NAME ${TEST_NAME}:${FILE_NAME} COMMAND ${COMMAND_ARGS} ${FILE})
  endforeach()
endfunction()

# actual function for managing the download
function(DOWNLOAD_IF_NOT_INSTALLED FILE_URL LOCALFILE TARGETPATH MD5HASH )
  set(FILENAME "${TARGETPATH}/${LOCALFILE}")
  if(EXISTS "${FILENAME}")
    file(MD5 "${FILENAME}" MD5ACTUAL)
    if(MD5ACTUAL STREQUAL MD5HASH)
      return()
    else()
      message(WARNING "Hash not correct for data file ${FILENAME}:\n"
        "expected: ${MD5HASH}\n"
        "actual  : ${MD5ACTUAL}\n"
        "Trying to re-download")
    endif()
  endif()

  message(STATUS "Downloading ${LOCALFILE}")
  file(DOWNLOAD ${FILE_URL} ${FILENAME} SHOW_PROGRESS EXPECTED_HASH MD5=${MD5HASH})
endfunction()

# Get all files in a directory
function(get_files_in_directory DIR OUTPUT_VAR)
    if(NOT IS_DIRECTORY ${DIR})
        message(FATAL_ERROR "Directory does not exist: ${DIR}")
    endif()
    file(GLOB FILES_IN_DIR "${DIR}/*")
    set(${OUTPUT_VAR} ${FILES_IN_DIR} PARENT_SCOPE)
endfunction()
################################################################################

################################################################################
# Download data if required
message(STATUS "Checking data files required for tests")
if(VECGEOM_ROOT)
  download_if_not_installed("https://geant4-data.web.cern.ch/geometry/detectors/cms2015.root"
    "cms2015.root"
    "${CMAKE_CURRENT_BINARY_DIR}"
    "fb3ede867532b372c5e6f7138d00c07e")
  download_if_not_installed("https://geant4-data.web.cern.ch/geometry/detectors/ExN03.root"
    "ExN03.root"
    "${CMAKE_CURRENT_BINARY_DIR}"
    "b6b0cfdd5035117171bfe1b7f1f40c3f")
endif()

################################################################################
# Define Testing libraries
################################################################################
add_subdirectory(VecGeomTest)


################################################################################
# Define executables
################################################################################
# - Dedicated Benchmark tests
if(VECGEOM_TEST_BENCHMARK)
  add_subdirectory(benchmark)
endif()

################################################################################
# - Static Analysis tests
if(VECGEOM_TEST_STATIC_ANALYSIS)
  add_subdirectory(static_analysis)
endif()

################################################################################
# - Core Tests
vecgeom_add_test("" TestMacros "")

vecgeom_basic_add_test(core/TestVector.cpp)
vecgeom_basic_add_test(core/TestVoxelHashMap.cpp)

set(TEST_EXECUTABLES_CORE
  core/RNGTest.cpp
  core/SafetyEstimatorTest.cpp
  core/ShapeCheckResultTest.cpp
  core/BVHBuildExecutorTest.cpp
  core/BVHSubdivisionRecipeTest.cpp
  core/ClippedExtentTest.cpp
  core/ShapeContractDeterministicTest.cpp
  core/ShapeSampleSetTest.cpp
  core/ContainerTest.cpp
  core/create_geometry.cpp
  core/BitSetTest.cpp
  core/PlanesTest.cpp
  core/QuadrilateralTest.cpp
  core/Transformation3DTest.cpp
  core/PhiWedgeTest.cpp
  core/ThetaConeTest.cpp
  core/TestConvexity.cpp
  core/BooleanConvexityTest.cpp
  unit_tests/TestEstimateSurfaceArea.cpp
  unit_tests/TestVecGeomPolycone.cpp
  unit_tests/TestNavStateIndex.cpp
  core/TestSExtru.cpp
  unit_tests/TestExtruded.cpp
  core/TestExtrudedMesh.cpp
  core/TestTessellatedMesh.cpp
  # to be enabled when running cleanly
  unit_tests/TestBooleans.cpp
  unit_tests/TestHalfSpace.cpp
  unit_tests/TestScaledShape.cpp
  core/AssemblyTest.cpp
  core/TestMakeInstance.cpp
  core/TestMaskedAssign.cpp
  core/TestOvershoot.cpp
  core/TestHybridBVH.cpp
  core/TestBVH.cpp
  core/PropagatedStateTest.cpp
  core/TestIndexedBVHVolume.cpp
  core/TestEarlyReturns.cpp
  # core/CreateTessels.cpp //--> To be adapted to new struct
  core/CreateExtruded.cpp
  core/TestTopMatrix.cpp
  core/TestGeoManager.cpp
  core/TestBVHNavigatorV.cpp
  core/TestTriangularFacet.cpp
  core/TestNavigationState.cpp
  core/TestRelocationExclusion.cpp
  core/TestLastExitedReentry.cpp
  )

if (VECGEOM_USE_SURF)
  list(APPEND TEST_EXECUTABLES_CORE surfaces/testLogic.cpp)
  list(APPEND TEST_EXECUTABLES_CORE surfaces/testEM3.cpp)
  list(APPEND TEST_EXECUTABLES_CORE surfaces/testTubeSurfaces.cpp)
  list(APPEND TEST_EXECUTABLES_CORE surfaces/testTrdSurfaces.cpp)
  list(APPEND TEST_EXECUTABLES_CORE surfaces/testEmbedding.cpp)

  if (VECGEOM_GDML)
    get_files_in_directory("${CMAKE_SOURCE_DIR}/test/gdml/gdmls/unit_tests" SURFACE_MODEL_TESTS)
    if (VECGEOM_ENABLE_CUDA)
      add_executable(testRaytracing surfaces/testRaytracing.cpp surfaces/testRaytracing.cu)
      cuda_rdc_target_link_libraries(testRaytracing PUBLIC vgdml)
      add_test(NAME testRaytracing COMMAND testRaytracing -gdml_name ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/trackML.gdml)
      add_tests_for_files(testRaytracing COMMAND testRaytracing -nrays 100000 -mmunit 0.1 -debug 1 -ongpu 1 -accept_zeros 1 -test_bvh 1 -gdml_name GEOMS ${SURFACE_MODEL_TESTS})
      get_property(_surface_cuda_tests DIRECTORY PROPERTY TESTS)
      list(FILTER _surface_cuda_tests INCLUDE REGEX "^testRaytracing(:|$)")
      set_property(TEST ${_surface_cuda_tests} APPEND PROPERTY LABELS cuda)
    else()
      add_executable(testRaytracing surfaces/testRaytracing.cpp)
      cuda_rdc_target_link_libraries(testRaytracing PUBLIC vgdml)
      add_test(NAME testRaytracing COMMAND testRaytracing -ongpu 0 -gdml_name ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/trackML.gdml)
      add_tests_for_files(testRaytracing COMMAND testRaytracing -nrays 100000 -mmunit 0.1 -debug 1 -ongpu 0 -accept_zeros 1 -test_bvh 1 -gdml_name GEOMS ${SURFACE_MODEL_TESTS})
    endif()
    add_executable(testBVH surfaces/testBVH.cpp)
    cuda_rdc_target_link_libraries(testBVH PUBLIC vgdml)
  endif()

  if (VECGEOM_ENABLE_CUDA AND VECGEOM_GDML)
    add_executable(testCUDA surfaces/testCUDA.cpp surfaces/testCUDA.cu)
    cuda_rdc_target_link_libraries(testCUDA PUBLIC vecgeom vgdml)
    add_test(NAME testCUDA COMMAND testCUDA)
    set_property(TEST testCUDA APPEND PROPERTY LABELS cuda)
  endif()
endif()

build_executables("${TEST_EXECUTABLES_CORE}")
add_to_ctest("${TEST_EXECUTABLES_CORE}")

add_executable(BVHSubdivisionNavigationReproducer core/BVHSubdivisionNavigationReproducer.cpp)
cuda_rdc_target_link_libraries(BVHSubdivisionNavigationReproducer PUBLIC VecGeomTest)
add_test(NAME BVHSubdivisionNavigationReproducer COMMAND BVHSubdivisionNavigationReproducer)

add_executable(ShapeContractTest core/ShapeContractTest.cpp)
cuda_rdc_target_link_libraries(ShapeContractTest PUBLIC VecGeomTest)
if(VECGEOM_GDML)
  # -gdml <file> loads sampled cases from a GDML solid collection
  cuda_rdc_target_link_libraries(ShapeContractTest PUBLIC vgdml)
endif()

set(VECGEOM_SHAPE_CONTRACT_CTEST_TIER "medium" CACHE STRING
  "ShapeContractTest tier registered in CTest (fast, medium, or slow)")
set_property(CACHE VECGEOM_SHAPE_CONTRACT_CTEST_TIER PROPERTY STRINGS fast medium slow)
cmake_dependent_option(VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS
  "Register ShapeContractTest cases for the curated LHC solid collection" ON "VECGEOM_GDML" OFF)
set(VECGEOM_SHAPE_CONTRACT_LHC_TIMEOUT 300 CACHE STRING
  "Timeout in seconds for curated LHC solid tests (increase for unoptimized builds)")
option(VECGEOM_SHAPE_CONTRACT_OFFBAND
  "Register the opt-in ShapeContractTest off-band family (built-in and LHC solids)" OFF)
option(VECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS
  "Register the opt-in ShapeContractTest safety-usefulness family (built-in and LHC solids)" OFF)
set(_VECGEOM_SHAPE_CONTRACT_ALLOWED_CTEST_TIERS fast medium slow)
if(NOT VECGEOM_SHAPE_CONTRACT_CTEST_TIER IN_LIST _VECGEOM_SHAPE_CONTRACT_ALLOWED_CTEST_TIERS)
  message(FATAL_ERROR
    "Unsupported VECGEOM_SHAPE_CONTRACT_CTEST_TIER='${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}'. "
    "Use fast, medium, or slow.")
endif()

set(SHAPE_CONTRACT_SOLID_CASES
  # Box
  box

  # Tube
  tube_fullphi
  tube_section
  tube_thin_wall_long
  tube_narrow_phi
  tube_almost_full_phi
  tube_short_disk

  # Cone
  cone_fullphi
  cone_section
  cone_thin_shell
  cone_almost_cylinder
  cone_narrow_phi
  cone_almost_full_phi
  cone_closing_ring

  # Ellipsoid
  ellipsoid

  # EllipticalCone
  elliptical_cone
  elliptical_cone_apex

  # EllipticalTube
  elliptical_tube
  elliptical_tube_thin
  elliptical_tube_long

  # Parallelepiped
  parallelepiped_general
  parallelepiped_high_shear

  # Tet
  tet
  tet_sliver_like

  # Trd
  trd_boxlike
  trd_extreme_aspect
  trd_increasing_xy

  # Trapezoid
  trapezoid_corners
  trapezoid_extreme_skew
  trapezoid_near_para

  polycone_cms_like
  polycone_hec_liquid_argon
  generic_polycone_irregular
  generic_polycone_narrow_sector
  generic_polycone_wide_sector
  polycone_two_section_sharp_jump
  polycone_many_section_alternating
  polycone_many_section_sector
  polycone_narrow_sector
  polycone_nearly_repeated_z
  generic_polycone_zigzag_profile
  paraboloid
  paraboloid_apex

  # CutTube
  cuttube_section_inner

  # Hype
  hype
  hype_hollow_cylinder
  hype_solid_stereo
  hype_inner_apex

  # Orb
  orb

  # Sphere
  sphere_thin_shell
  sphere_narrow_phi
  sphere_narrow_theta
  sphere_almost_full_phi
  sphere_angular_patch
  sphere_solid_angular_patch
  sphere_section
  sphere_far_patch_mirror

  # Torus2
  torus2_simple
  torus2_general
  torus2_wide_sector
  torus2_hgtd_cooling_fluid
  torus2_ring_wire

  # Polyhedron
  polyhedron_full_phi
  polyhedron_prism
  polyhedron_phi_section
  polyhedron_narrow_sector

  # GenTrap
  gentrap_planar
  gentrap_twisted
  gentrap_rotated_top
  gentrap_emec
  gentrap_partial_heavy_twist
  gentrap_mixed_planar_twisted

  # SExtru
  sextru_circular
  sextru_concave

  # Extruded
  extruded_simple_convex
  extruded_simple_concave
  extruded_multilayer
  extruded_convex_multilayer
  extruded_shifted_concave
  extruded_concave_star

  # Tessellated
  tessellated_orb
  tessellated_indented_tetrahedron

  # MultiUnion
  multiunion_single_box
  multiunion_boxes

  # ScaledShape
  scaled_box
  scaled_orb

  # Boolean
  boolean_union_offset_boxes
  boolean_union_rotated_touching_boxes
  boolean_union_overlapping_tube_cone
  boolean_union_disjoint_tubes
  boolean_intersection_boxes
  boolean_intersection_box_tube
  boolean_intersection_rotated_boxes
  boolean_intersection_rotated_tube_cone
  boolean_intersection_nested_union
  boolean_subtraction_box_tube
  boolean_subtraction_box_halfspace
  boolean_subtraction_tube_halfspace
  boolean_subtraction_halfspace_union_from_box
  boolean_subtraction_tube_from_cone
  boolean_subtraction_union_from_box
  boolean_subtraction_exact_phi_wedge
  boolean_union_of_subtractions
  boolean_intersection_of_subtractions
  boolean_nested_transformed_subtraction
  boolean_subtraction_exact_polycone_sections
  boolean_subtraction_polyhedron_exact_z_slab
  boolean_subtraction_polyhedron_exact_radial_shell
  boolean_subtraction_polyhedron_side_cut_tube
  boolean_subtraction_polyhedron_phi_seam_rotated
  boolean_subtraction_polyhedron_near_coincident
  )

if(VECGEOM_TEST_STATIC_ANALYSIS)
  list(REMOVE_ITEM SHAPE_CONTRACT_SOLID_CASES extruded_multilayer)
endif()

set(SHAPE_CONTRACT_MANUAL_EDGE_CASE_SOLID_CASES
  extruded_shifted_concave
  box
  multiunion_single_box
  multiunion_boxes
  scaled_box
  scaled_orb
  boolean_union_offset_boxes
  boolean_intersection_boxes
  boolean_intersection_box_tube
  boolean_subtraction_box_tube
  boolean_intersection_rotated_boxes
  boolean_nested_transformed_subtraction
  boolean_subtraction_box_halfspace
  boolean_subtraction_tube_halfspace
  boolean_subtraction_halfspace_union_from_box
  boolean_subtraction_polyhedron_exact_z_slab
  boolean_subtraction_polyhedron_exact_radial_shell
  boolean_subtraction_polyhedron_side_cut_tube
  boolean_subtraction_polyhedron_phi_seam_rotated
  boolean_subtraction_polyhedron_near_coincident
  cuttube_section_inner
  cone_fullphi
  cone_narrow_phi
  cone_section
  cone_thin_shell
  ellipsoid
  elliptical_cone
  elliptical_cone_apex
  elliptical_tube
  extruded_convex_multilayer
  extruded_multilayer
  extruded_simple_convex
  extruded_simple_concave
  generic_polycone_irregular
  generic_polycone_narrow_sector
  generic_polycone_wide_sector
  generic_polycone_zigzag_profile
  gentrap_planar
  gentrap_emec
  gentrap_mixed_planar_twisted
  gentrap_twisted
  gentrap_rotated_top
  gentrap_partial_heavy_twist
  hype
  hype_hollow_cylinder
  hype_inner_apex
  hype_solid_stereo
  orb
  paraboloid
  paraboloid_apex
  parallelepiped_general
  polycone_cms_like
  polycone_hec_liquid_argon
  polycone_many_section_sector
  polycone_narrow_sector
  polycone_nearly_repeated_z
  polycone_two_section_sharp_jump
  sextru_concave
  sextru_circular
  polyhedron_phi_section
  polyhedron_narrow_sector
  sphere_angular_patch
  sphere_narrow_phi
  sphere_section
  sphere_solid_angular_patch
  tessellated_orb
  tessellated_indented_tetrahedron
  tet
  tet_sliver_like
  torus2_simple
  torus2_general
  torus2_wide_sector
  torus2_hgtd_cooling_fluid
  torus2_ring_wire
  trapezoid_corners
  trd_increasing_xy
  tube_fullphi
  tube_narrow_phi
  tube_section
  )

# Register one unit test per configured solid in the selected CTest tier.
set(SHAPE_CONTRACT_CTEST_TIERS ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER})

foreach(SHAPE_CONTRACT_CTEST_TIER_NAME ${SHAPE_CONTRACT_CTEST_TIERS})
  if(SHAPE_CONTRACT_CTEST_TIER_NAME STREQUAL "fast")
    set(SHAPE_CONTRACT_CASE_LABELS "fast;contracts;normals;surface;distance_to_out;distance_to_in;safeties;hit_consistency;clipped_extent")
    set(SHAPE_CONTRACT_MANUAL_LABELS "fast;manual_edge_cases")
  elseif(SHAPE_CONTRACT_CTEST_TIER_NAME STREQUAL "medium")
    set(SHAPE_CONTRACT_CASE_LABELS "medium;contracts;normals;surface;distance_to_out;distance_to_in;safeties;hit_consistency;clipped_extent;seeded")
    set(SHAPE_CONTRACT_MANUAL_LABELS "medium;manual_edge_cases")
  elseif(SHAPE_CONTRACT_CTEST_TIER_NAME STREQUAL "slow")
    set(SHAPE_CONTRACT_CASE_LABELS "slow;contracts;normals;surface;distance_to_out;distance_to_in;safeties;hit_consistency;clipped_extent;seeded")
    set(SHAPE_CONTRACT_MANUAL_LABELS "slow;manual_edge_cases")
  endif()

  add_shape_contract_case_tests(ShapeContractTest ${SHAPE_CONTRACT_CTEST_TIER_NAME} "${SHAPE_CONTRACT_CASE_LABELS}"
    ${SHAPE_CONTRACT_SOLID_CASES})
  add_shape_manual_edge_case_tests(ShapeContractTest ${SHAPE_CONTRACT_CTEST_TIER_NAME} "${SHAPE_CONTRACT_MANUAL_LABELS}"
    ${SHAPE_CONTRACT_MANUAL_EDGE_CASE_SOLID_CASES})
endforeach()

# -gdml replay: cases sharing nested Boolean solids must sample the same points
# in collection and single-case mode.
if(VECGEOM_GDML)
  add_test(NAME ShapeContractTest:gdml_replay
    COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:ShapeContractTest>
      -DGDML=${PROJECT_SOURCE_DIR}/test/gdml/gdmls/shared_nested_boolean.gdml
      -DCASES=b_outer$<SEMICOLON>c_inner$<SEMICOLON>d_scaled -P ${CMAKE_CURRENT_SOURCE_DIR}/core/ShapeContractGdmlReplay.cmake)
  set_tests_properties(ShapeContractTest:gdml_replay PROPERTIES LABELS "gdml_replay")
endif()

# Curated LHC solid collection: one test per non-world volume of the GDML file.
# Cases exposing known kernel defects stay runnable with -gdml but are not registered.
if(VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS)
  set(SHAPE_CONTRACT_LHC_GDML "${PROJECT_SOURCE_DIR}/test/gdml/gdmls/lhc_solids.gdml")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${SHAPE_CONTRACT_LHC_GDML}")
  file(STRINGS "${SHAPE_CONTRACT_LHC_GDML}" _lhc_volume_lines REGEX "<volume name=\"[^\"]+\"")
  set(SHAPE_CONTRACT_LHC_CASES)
  foreach(_line ${_lhc_volume_lines})
    string(REGEX REPLACE ".*<volume name=\"([^\"]+)\".*" "\\1" _case "${_line}")
    if(NOT _case STREQUAL "World")
      list(APPEND SHAPE_CONTRACT_LHC_CASES ${_case})
    endif()
  endforeach()
  # Cases exposing a known kernel defect stay runnable with -gdml but are not
  # registered. Empty: all LHC solids pass every family at -npoints 10000000.
  set(SHAPE_CONTRACT_LHC_KNOWN_FAILING_CASES)
  list(REMOVE_ITEM SHAPE_CONTRACT_LHC_CASES ${SHAPE_CONTRACT_LHC_KNOWN_FAILING_CASES})
  # Not registered at the slow tier: 75-310 s each there (next heaviest ~12 s),
  # too close to CI time limits. Run them explicitly with -tier slow or -npoints.
  set(SHAPE_CONTRACT_LHC_SLOW_EXCLUDED_CASES
    subtraction_depthgt10
    subtraction_depthgt10_cm
    subtraction_trd_curvedcut
    union_depthgt10
    subtraction_sphere_planarcut
    subtraction_depth2to3
    )
  if(VECGEOM_SHAPE_CONTRACT_CTEST_TIER STREQUAL "slow")
    list(REMOVE_ITEM SHAPE_CONTRACT_LHC_CASES ${SHAPE_CONTRACT_LHC_SLOW_EXCLUDED_CASES})
  endif()
  foreach(_case ${SHAPE_CONTRACT_LHC_CASES})
    set(_test ShapeContractTest:${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}:lhc_solids:${_case})
    add_test(NAME ${_test} COMMAND ShapeContractTest -gdml ${SHAPE_CONTRACT_LHC_GDML}
      -tier ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER} -test_family all -case_name ${_case})
    # Optimized builds take ~13 s fast, ~41 s medium, ~12 s slow for the
    # heaviest case. Allow slower Debug runners to retain the same coverage.
    set_tests_properties(${_test} PROPERTIES LABELS "${VECGEOM_SHAPE_CONTRACT_CTEST_TIER};lhc_solids"
      TIMEOUT ${VECGEOM_SHAPE_CONTRACT_LHC_TIMEOUT})
  endforeach()
endif()

# Opt-in off-band family: shallow rays from just beyond the tolerance band. Not part of -test_family all;
# registered only on request while the kernel defects it exposes are being fixed.
if(VECGEOM_SHAPE_CONTRACT_OFFBAND)
  foreach(_case ${SHAPE_CONTRACT_SOLID_CASES})
    set(_test ShapeContractTest:${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}:offband:${_case})
    add_test(NAME ${_test} COMMAND ShapeContractTest -tier ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}
      -test_family offband -case_name ${_case})
    set_tests_properties(${_test} PROPERTIES LABELS "${VECGEOM_SHAPE_CONTRACT_CTEST_TIER};offband" TIMEOUT 300)
  endforeach()
  if(VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS)
    foreach(_collection lhc_solids)
      set(_gdml "${PROJECT_SOURCE_DIR}/test/gdml/gdmls/${_collection}.gdml")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_gdml}")
      file(STRINGS "${_gdml}" _volume_lines REGEX "<volume name=\"[^\"]+\"")
      foreach(_line ${_volume_lines})
        string(REGEX REPLACE ".*<volume name=\"([^\"]+)\".*" "\\1" _case "${_line}")
        if(_case STREQUAL "World")
          continue()
        endif()
        set(_test ShapeContractTest:${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}:offband:${_collection}:${_case})
        add_test(NAME ${_test} COMMAND ShapeContractTest -gdml ${_gdml} -tier ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}
          -test_family offband -case_name ${_case})
        set_tests_properties(${_test} PROPERTIES LABELS "${VECGEOM_SHAPE_CONTRACT_CTEST_TIER};offband;${_collection}"
          TIMEOUT 300)
      endforeach()
    endforeach()
  endif()
endif()

# Opt-in safety-usefulness family: safety must stay a useful fraction of the distance. Report-only (sampled
# reference distances cannot prove a violation); not part of -test_family all.
if(VECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS)
  foreach(_case ${SHAPE_CONTRACT_SOLID_CASES})
    set(_test ShapeContractTest:${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}:safety_usefulness:${_case})
    add_test(NAME ${_test} COMMAND ShapeContractTest -tier ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}
      -test_family safety_usefulness -case_name ${_case})
    set_tests_properties(${_test} PROPERTIES LABELS "${VECGEOM_SHAPE_CONTRACT_CTEST_TIER};safety_usefulness"
      TIMEOUT 300)
  endforeach()
  if(VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS)
    set(_gdml "${PROJECT_SOURCE_DIR}/test/gdml/gdmls/lhc_solids.gdml")
    file(STRINGS "${_gdml}" _volume_lines REGEX "<volume name=\"[^\"]+\"")
    foreach(_line ${_volume_lines})
      string(REGEX REPLACE ".*<volume name=\"([^\"]+)\".*" "\\1" _case "${_line}")
      if(_case STREQUAL "World")
        continue()
      endif()
      set(_test ShapeContractTest:${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}:safety_usefulness:lhc_solids:${_case})
      add_test(NAME ${_test} COMMAND ShapeContractTest -gdml ${_gdml} -tier ${VECGEOM_SHAPE_CONTRACT_CTEST_TIER}
        -test_family safety_usefulness -case_name ${_case})
      set_tests_properties(${_test} PROPERTIES
        LABELS "${VECGEOM_SHAPE_CONTRACT_CTEST_TIER};safety_usefulness;lhc_solids" TIMEOUT 300)
    endforeach()
  endif()
endif()

################################################################################
# - ROOT Tests
if(VECGEOM_ROOT)
  set(TEST_EXECUTABLES_ROOT
    core/BoxBoxIntersectionTest.cpp
    core/SplittedABBox.cpp
    root/root_geometry.cpp
    root/complex_test1.cpp
    root/E03Test.cpp
    root/ImportFromRootFileTest.cpp
    root/ImportTGeoPgon.cpp
    root/TestExportToROOT.cpp
    root/ExitingOrEntering.cpp
    root/AssemblyExample.cpp
    # higher level benchmarks or executables
    globalbenchmarks/LocatePointsBenchmark.cpp
    globalbenchmarks/SafetyKernelBenchmarker.cpp
    globalbenchmarks/NavigationKernelBenchmarker.cpp
    globalbenchmarks/TraceTrack.cpp
    globalbenchmarks/XRayBenchmarkFromROOTFile.cpp
    globalbenchmarks/BVHBenchmark.cpp
    # ???
    services/NavigationSpecializerTest.cpp
    services/LibraryGenerator.cpp)

  if(VECGEOM_TEST_BENCHMARK)
    list(APPEND TEST_EXECUTABLES_ROOT
      root/BenchmarkShapeFromROOTFile.cpp
      root/BenchmarkShapeFromROOTFile_WithVisualization.cpp
      root/CompareDistances.cpp
      root/GenerateSurfacePoints.cpp
      shape_tester/shapeDebug.cpp)
  endif()

  if(VECGEOM_EMBREE)
    list(APPEND TEST_EXECUTABLES_ROOT core/EmbreeManagerTest.cpp)
  endif()

  # - separate list for ROOT UNIT tests
  set(TEST_UNITTESTEXECUTABLES_ROOT
    root/complex_test1.cpp
    root/E03Test.cpp
    root/TestExportToROOT.cpp
    root/ImportTGeoPgon.cpp)

  build_executables("${TEST_EXECUTABLES_ROOT}")
  add_to_ctest("${TEST_UNITTESTEXECUTABLES_ROOT}")
endif()

################################################################################
# - Visualization tests
if(VECGEOM_ROOT)
  set(TEST_EXECUTABLES_VISUALIZATION
    visualization/VisualizeTrap.cpp
    visualization/VisualizePolycone.cpp
    visualization/VisualizePolyhedron.cpp
    visualization/VisualizeParboloid.cpp
    visualization/VisualizeCone.cpp
    # visualization/VisualizeTorus.cpp
    visualization/VisualizeTube.cpp
    visualization/VisualizeScaled.cpp
    visualization/DebugTube.cpp
    visualization/DebugPolyhedron.cpp
    visualization/VisualizeSphere.cpp
    visualization/VisualizeGenTrap.cpp
    visualization/VisualizeHype.cpp
    visualization/VisualizeParallelepiped.cpp
    visualization/VisualizeCutTube.cpp
    # visualization/VisualizeExtruded.cpp
    )

  if(NOT VECGEOM_ENABLE_CUDA)
    list(APPEND TEST_EXECUTABLES_VISUALIZATION visualization/VisualizeMultiUnion.cpp)
  endif()

  build_executables("${TEST_EXECUTABLES_VISUALIZATION}")
endif()

################################################################################
# - Shape Tests
set(TEST_EXECUTABLES_SHAPES
  unit_tests/TestBox.cpp
  unit_tests/TestCons.cpp
  unit_tests/TestGenTrap.cpp
  unit_tests/TestTube.cpp
  unit_tests/TestEllipticalTube.cpp
  unit_tests/TestEllipticalCone.cpp
  unit_tests/TestEllipsoid.cpp
  unit_tests/TestCoaxialCones.cpp
  unit_tests/TestGenericPolycone.cpp
  unit_tests/TestLegendPolycone.cpp
  unit_tests/TestHype.cpp
  unit_tests/TestTrd.cpp
  unit_tests/TestTrap.cpp
  unit_tests/TestParallelepiped.cpp
  unit_tests/TestPolycone.cpp
  unit_tests/TestPolyhedra.cpp
  unit_tests/TestTet.cpp
  unit_tests/TestOrb.cpp
  unit_tests/TestSphere.cpp
  unit_tests/TestTorus2.cpp
  unit_tests/TestParaboloid.cpp
  unit_tests/TestReducedPolycone.cpp
  unit_tests/TestUtils3D.cpp
  unit_tests/TestMarchingCubes.cpp
  unit_tests/TestTessellated.cpp
  unit_tests/TestVECGEOM-601.cpp)

if(NOT VECGEOM_ENABLE_CUDA)
  list(APPEND TEST_EXECUTABLES_SHAPES
    unit_tests/TestMesh.cpp)
endif()

build_executables("${TEST_EXECUTABLES_SHAPES}")
# add unit tests
add_test(NAME TestBox COMMAND TestBox)
add_test(NAME TestCone COMMAND TestCons)
add_test(NAME TestCoaxialCones COMMAND TestCoaxialCones)
add_test(NAME TestEllipsoid COMMAND TestEllipsoid)
add_test(NAME TestEllipticalTube COMMAND TestEllipticalTube)
add_test(NAME TestGenTrap COMMAND TestGenTrap)
add_test(NAME TestEllipticalCone COMMAND TestEllipticalCone)
add_test(NAME TestHype COMMAND TestHype)
#add_test(NAME TestLegendPolycone COMMAND TestLegendPolycone)
add_test(NAME TestOrb COMMAND TestOrb)
add_test(NAME TestGenericPolycone COMMAND TestGenericPolycone)
add_test(NAME TestReducedPolycone COMMAND TestReducedPolycone)
add_test(NAME TestPolycone COMMAND TestPolycone)
add_test(NAME TestPolyhedra COMMAND TestPolyhedra)
add_test(NAME TestParallelepiped COMMAND TestParallelepiped)
add_test(NAME TestParaboloid COMMAND TestParaboloid)
add_test(NAME TestSphere COMMAND TestSphere)
add_test(NAME TestTet COMMAND TestTet)
add_test(NAME TestTrap COMMAND TestTrap)
add_test(NAME TestTrd COMMAND TestTrd)
add_test(NAME TestTube COMMAND TestTube)
add_test(NAME TestTorus2 COMMAND TestTorus2)
add_test(NAME TestVECGEOM-601 COMMAND TestVECGEOM-601)
add_test(NAME TestTessellated COMMAND TestTessellated)

################################################################################
# - CUDA tests
if(VECGEOM_ENABLE_CUDA)
  add_executable(IndexedBVHVolumeDeviceProbe cuda/IndexedBVHVolumeDeviceProbe.cu
                                             cuda/IndexedBVHVolumeDeviceProbe.cpp)
  cuda_rdc_target_link_libraries(IndexedBVHVolumeDeviceProbe PUBLIC vecgeom)
  add_test(NAME IndexedBVHVolumeDeviceProbe COMMAND IndexedBVHVolumeDeviceProbe)

  add_executable(BVHSplitDeviceInitProbe cuda/BVHSplitDeviceInitProbe.cu cuda/BVHSplitDeviceInitProbe.cpp)
  cuda_rdc_target_link_libraries(BVHSplitDeviceInitProbe PUBLIC vecgeom)
  add_test(NAME BVHSplitDeviceInitProbe COMMAND BVHSplitDeviceInitProbe)
  set_property(TEST IndexedBVHVolumeDeviceProbe BVHSplitDeviceInitProbe APPEND PROPERTY LABELS cuda)

  if(VECGEOM_GDML)
    add_executable(BVHTest cuda/BVHTest.cu cuda/BVHTest.cpp )
    add_executable(BVHDeviceInitProbe cuda/BVHDeviceInitProbe.cu cuda/BVHDeviceInitProbe.cpp)
    add_executable(GeometryTest cuda/GeometryTest.cpp cuda/GeometryTest.cu)

    cuda_rdc_target_link_libraries(BVHTest      PUBLIC vecgeom vgdml)
    cuda_rdc_target_link_libraries(BVHDeviceInitProbe PUBLIC vecgeom vgdml)
    cuda_rdc_target_link_libraries(GeometryTest PUBLIC vecgeom vgdml)

    add_test(NAME BVHTest      COMMAND BVHTest ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/trackML.gdml)
    add_test(NAME BVHDeviceInitProbe
      COMMAND BVHDeviceInitProbe ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/trackML.gdml)
    add_test(NAME GeometryTest-Device-trackML
      COMMAND GeometryTest ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/trackML.gdml -validate false)
    add_test(NAME GeometryTest-Device-cms2018
      COMMAND GeometryTest ${PROJECT_SOURCE_DIR}/test/gdml/gdmls/cms2018.gdml -validate false -stacksize 32768)
    set_property(TEST BVHTest BVHDeviceInitProbe GeometryTest-Device-trackML GeometryTest-Device-cms2018
      APPEND PROPERTY LABELS cuda)
  endif()
endif()

################################################################################
# - Shape Tester tests
set(TEST_EXECUTABLES_SHAPETESTER
  shape_tester/shape_testBox.cpp
  shape_tester/shape_testSExtru.cpp
  shape_tester/shape_testOrb.cpp
  shape_tester/shape_testSphere.cpp
  shape_tester/shape_testCone.cpp
  shape_tester/shape_testEllipticalCone.cpp
  shape_tester/shape_testTube.cpp
  shape_tester/shape_testEllipticalTube.cpp
  shape_tester/shape_testEllipsoid.cpp
  shape_tester/shape_testHype.cpp
  shape_tester/shape_testTrd.cpp
  shape_tester/shape_testTrapezoid.cpp
  shape_tester/shape_testTet.cpp
  shape_tester/shape_testParaboloid.cpp
  shape_tester/shape_testPolycone.cpp
  shape_tester/shape_testGenericPolycone.cpp
  shape_tester/shape_testGenTrap.cpp
  shape_tester/shape_testParallelepiped.cpp
  shape_tester/convention_testTube.cpp
  shape_tester/shape_testPolyhedron.cpp
  shape_tester/shape_testTorus2.cpp
  shape_tester/shape_testCutTube.cpp
  shape_tester/shape_testHalfSpace.cpp
  shape_tester/shape_testScaledShape.cpp
  shape_tester/shape_testExtruded.cpp
  shape_tester/shape_testMultiUnion.cpp
  shape_tester/shape_testTessellated.cpp
)

if(VECGEOM_ROOT)
  list(APPEND TEST_EXECUTABLES_SHAPETESTER
    shape_tester/shape_testFromROOTFile.cpp
    shape_tester/shape_debugFromROOTFile.cpp)
endif()

if(VECGEOM_TEST_BENCHMARK)
  build_executables("${TEST_EXECUTABLES_SHAPETESTER}")
endif()


if(VECGEOM_TEST_VALIDATION AND VECGEOM_ROOT)
  macro(add_cmsshapevalidation_test TESTNAME SHAPEFILE)
    add_test(NAME ${TESTNAME} COMMAND bash -c "${PROJECT_SOURCE_DIR}/test/scripts/RunRandomValidation ${PROJECT_BINARY_DIR}/BenchmarkShapeFromROOTFile  ${CMAKE_CURRENT_BINARY_DIR}/cms2015.root  ${PROJECT_SOURCE_DIR}/test/cmstestdata/${SHAPEFILE}" )
  endmacro()

  # Adding various shapes tests for nightlies
  add_cmsshapevalidation_test( tubevalidation cmstubes.txt )
  add_cmsshapevalidation_test( trapvalidation cmstraps.txt )
  add_cmsshapevalidation_test( polyconevalidation cmspolycones.txt )
  add_cmsshapevalidation_test( polyhedravalidation cmspolyhedra.txt )
  add_cmsshapevalidation_test( conevalidation cmscones.txt )
  add_cmsshapevalidation_test( boxvalidation cmsboxes.txt )
  #taken out due to problems: add_cmsshapevalidation_test( booleanvalidation cmsbooleans.txt )
  #taken out due to Issue-133: add_cmsshapevalidation_test( torusvalidation cmstori.txt )
endif()

################################################################################
# - GDML tests
if(VECGEOM_GDML)
  add_subdirectory(gdml)
endif()
