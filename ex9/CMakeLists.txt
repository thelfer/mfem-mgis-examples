cmake_minimum_required(VERSION 3.16)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(mfem-mgis-ex9 LANGUAGES CXX)
  enable_testing()
endif()

if(NOT TARGET mfem-mgis::MFEMMGIS)
  find_package(MFEMMGIS REQUIRED)
endif()

if(NOT TARGET check)
  add_custom_target(check
    COMMAND ${CMAKE_CTEST_COMMAND} -C $<CONFIGURATION> --output-on-failure)
endif()

if(NOT DEFINED MFEM_MGIS_EXAMPLES_FULL_TESTS)
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../config/TestMode.cmake")
    include("${CMAKE_CURRENT_SOURCE_DIR}/../config/TestMode.cmake")
  else()
    set(MFEM_MGIS_EXAMPLES_TEST_MODE "auto" CACHE STRING
      "Test mode when running ex9 standalone (auto, full, restricted)")
    if(MFEM_MGIS_EXAMPLES_TEST_MODE STREQUAL "restricted")
      set(MFEM_MGIS_EXAMPLES_FULL_TESTS OFF)
    else()
      set(MFEM_MGIS_EXAMPLES_FULL_TESTS ON)
    endif()
  endif()
endif()

get_target_property(_ex9_mfem_mgis_inc mfem-mgis::MFEMMGIS
  INTERFACE_INCLUDE_DIRECTORIES)
set(_ex9_has_additional_criterion FALSE)
if(_ex9_mfem_mgis_inc)
  foreach(_inc IN LISTS _ex9_mfem_mgis_inc)
    if(EXISTS "${_inc}/MFEMMGIS/NonLinearSolvers/AbstractAdditionalConvergenceCriterion.hxx")
      set(_ex9_has_additional_criterion TRUE)
      break()
    endif()
  endforeach()
endif()

add_library(ex9_utils STATIC ThirdMediumUtils.cxx)
target_link_libraries(ex9_utils PUBLIC mfem-mgis::MFEMMGIS)
if(_ex9_has_additional_criterion)
  target_compile_definitions(ex9_utils
    PRIVATE MFEM_MGIS_HAS_ADDITIONAL_CONVERGENCE_CRITERION)
endif()

find_program(MFRONT_EXECUTABLE mfront REQUIRED)
set(_ex9_mfront_files
  Elasticity.mfront
  ElasticityHertz.mfront
  ThirdMediumContactHyperElasticBehaviour.mfront)
set(_ex9_copied_mfront_files)
foreach(_mfront_file IN LISTS _ex9_mfront_files)
  configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/${_mfront_file}"
    "${CMAKE_CURRENT_BINARY_DIR}/${_mfront_file}"
    COPYONLY)
  list(APPEND _ex9_copied_mfront_files
    "${CMAKE_CURRENT_BINARY_DIR}/${_mfront_file}")
endforeach()

set(_ex9_behaviour_lib
  "${CMAKE_CURRENT_BINARY_DIR}/src/libBehaviour${CMAKE_SHARED_LIBRARY_SUFFIX}")
add_custom_command(
  OUTPUT "${_ex9_behaviour_lib}"
  COMMAND "${MFRONT_EXECUTABLE}" --obuild --interface=generic
          ${_ex9_mfront_files}
  DEPENDS ${_ex9_copied_mfront_files}
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
  COMMENT "Compiling MFront behaviours for ex9")
add_custom_target(generate-libBehaviour-ex9 ALL
  DEPENDS "${_ex9_behaviour_lib}")

set(_ex9_mesh_files
  meshes/beam_bending/msh_files/bending.msh
  meshes/beam_bending/msh_files/bending_cushion.msh
  meshes/beam_bending/msh_files/bending_quad.msh
  meshes/beam_bending/msh_files/bending_quad_regular.msh
  meshes/beam_bending/msh_files/bending3D.msh
  meshes/beam_bending/msh_files/bending3D_thin.msh
  meshes/beam_bending/msh_files/bending3D_quad.msh
  meshes/beam_bending/msh_files/bending3D_quad_v2_medium_ref.msh
  meshes/beam_bending/msh_files/bending3D_quad_v2.msh
  meshes/beam_bending/msh_files/bending3D_quad_v2_high.msh
  meshes/beam_bending/msh_files/bending3D_refined.msh
  meshes/beam_bending/msh_files/bending3D_tetrahedral.msh
  meshes/cshape/msh_files/cshape.msh
  meshes/cshape/msh_files/cshape_full.msh
  meshes/cshape/msh_files/cshape_full_regular.msh
  meshes/cshape/msh_files/point_load_approx.msh
  meshes/cshape/msh_files/point_load_approx_full.msh
  meshes/hertz/msh_files/hertz2D_test.msh
  meshes/hertz/msh_files/hertz3D_test.msh
  meshes/hertz/msh_files/hertz3D_test_refined.msh)
foreach(_mesh_rel IN LISTS _ex9_mesh_files)
  get_filename_component(_mesh_name "${_mesh_rel}" NAME)
  configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/${_mesh_rel}"
    "${CMAKE_CURRENT_BINARY_DIR}/${_mesh_name}"
    COPYONLY)
endforeach()

set(_ex9_aux_files
  Hertz2D.cxx
  Hertz3D.cxx
  meshes/hertz/geo_files/hertz2D_test.geo
  meshes/hertz/geo_files/hertz3D_test.geo
  hertz_validation.py
  hertz2D_validation.py
  hertz_pressure.py
  hertz2D.gp
  hertz3D.gp
  visualize_displacements.py
  linear_iterations.py)
foreach(_aux_rel IN LISTS _ex9_aux_files)
  get_filename_component(_aux_name "${_aux_rel}" NAME)
  configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/${_aux_rel}"
    "${CMAKE_CURRENT_BINARY_DIR}/${_aux_name}"
    COPYONLY)
endforeach()

set(_ex9_executables
  BendingTest
  BendingTest3D
  CShapeContact
  Hertz2D
  Hertz3D)
foreach(_exe IN LISTS _ex9_executables)
  add_executable(${_exe} "${_exe}.cxx")
  target_link_libraries(${_exe} PRIVATE ex9_utils mfem-mgis::MFEMMGIS)
  add_dependencies(check ${_exe})
endforeach()
add_dependencies(check generate-libBehaviour-ex9)

function(add_ex9_test test_name)
  if(MPIEXEC_EXECUTABLE)
    add_test(
      NAME "${test_name}"
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
              ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${test_name}>
              ${ARGN} -d "ctest-output-${test_name}/" -pp 0)
  else()
    add_test(
      NAME "${test_name}"
      COMMAND $<TARGET_FILE:${test_name}>
              ${ARGN} -d "ctest-output-${test_name}/" -pp 0)
  endif()
  set_tests_properties("${test_name}" PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    ENVIRONMENT "OMP_NUM_THREADS=1")
endfunction()

if(MFEM_MGIS_EXAMPLES_FULL_TESTS)
  add_ex9_test(BendingTest)
  add_ex9_test(BendingTest3D)
  add_ex9_test(CShapeContact)
  add_ex9_test(Hertz2D)
  add_ex9_test(Hertz3D)
else()
  add_ex9_test(BendingTest -te 0.1 -ns 5)
  add_ex9_test(BendingTest3D -te 0.06 -ns 3)
  add_ex9_test(CShapeContact -te 0.1 -ns 5)
  add_ex9_test(Hertz2D -te 0.1 -ns 5)
  add_ex9_test(Hertz3D -te 0.06 -ns 3)
endif()
