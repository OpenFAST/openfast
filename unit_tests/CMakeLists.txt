#
# Copyright 2017-2025 National Renewable Energy Laboratory
# Copyright 2025-2026 National Laboratory of the Rockies
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

# -----------------------------------------------------------
# -- OpenFAST Unit Testing
# -----------------------------------------------------------

include(CTest)

# Test-Drive library
add_library(testdrivelib test-drive/testdrive.F90 test-drive/testdrive_version.f90)

# AeroDyn Unit Tests
add_executable(aerodyn_utest 
  ${PROJECT_SOURCE_DIR}/modules/aerodyn/tests/aerodyn_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/aerodyn/tests/test_AD_FVW.F90
)
target_link_libraries(aerodyn_utest aerodynlib versioninfolib testdrivelib)
add_test(NAME aerodyn_utest COMMAND aerodyn_utest)

get_property(_aerodyn_utest_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if (_aerodyn_utest_multi_config)
  set(_aerodyn_utest_config_args "-DCMAKE_CONFIGURATION_TYPES=Debug")
  set(_aerodyn_utest_expect_multi_config ON)
else()
  set(_aerodyn_utest_config_args "-DCMAKE_BUILD_TYPE=Debug")
  set(_aerodyn_utest_expect_multi_config OFF)
endif()
add_test(NAME aerodyn_utest_trapping_flags
  COMMAND ${CMAKE_COMMAND}
    -S "${PROJECT_SOURCE_DIR}/cmake/tests/aerodyn_trapping"
    -B "${CMAKE_CURRENT_BINARY_DIR}/aerodyn_trapping_flags"
    -G "${CMAKE_GENERATOR}"
    "-DCMAKE_MAKE_PROGRAM=${CMAKE_MAKE_PROGRAM}"
    -DFIXTURE_COMPILER_ID=GNU
    -DFIXTURE_EXPECT_OPTIMIZATION=OFF
    -DFIXTURE_EXPECT_MULTI_CONFIG=${_aerodyn_utest_expect_multi_config}
    ${_aerodyn_utest_config_args}
    -DCMAKE_Fortran_FLAGS_DEBUG=-ffpe-trap=invalid,zero,overflow
)

# BeamDyn Unit Tests
add_executable(beamdyn_utest 
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/beamdyn_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_Crv.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_Misc.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_RotFrameLin.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_diffmtc.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_MemberEta.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_MirrorBladeData.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_QuadraturePointData.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_ShapeFuncs.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_TrapezoidalPointWeight.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_BD_InitializeNodalLocations.F90
  ${PROJECT_SOURCE_DIR}/modules/beamdyn/tests/test_tools.F90
)
target_link_libraries(beamdyn_utest beamdynlib versioninfolib testdrivelib)
add_test(NAME beamdyn_utest COMMAND beamdyn_utest)

# RigidDyn Unit Tests
add_executable(rigiddyn_utest
  ${PROJECT_SOURCE_DIR}/modules/rigiddyn/tests/rigiddyn_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/rigiddyn/tests/test_RD.F90
)
target_link_libraries(rigiddyn_utest rigiddynlib versioninfolib testdrivelib)
add_test(NAME rigiddyn_utest COMMAND rigiddyn_utest)

# InflowWind Unit Tests
add_executable(inflowwind_utest 
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/inflowwind_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_bladed_wind.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_grid3d_field.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_grid4d_field.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_hawc_wind.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_outputs.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_steady_wind.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_turbsim_wind.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/test_uniform_wind.F90
  ${PROJECT_SOURCE_DIR}/modules/inflowwind/tests/ifw_test_tools.F90
)
target_link_libraries(inflowwind_utest ifwlib versioninfolib testdrivelib)
add_test(NAME inflowwind_utest COMMAND inflowwind_utest)

# WakeDynamics Unit Tests
add_executable(wakedynamics_utest 
  ${PROJECT_SOURCE_DIR}/modules/wakedynamics/tests/wakedynamics_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/wakedynamics/tests/test_addvelocitycurl.F90
  ${PROJECT_SOURCE_DIR}/modules/wakedynamics/tests/test_axisymmetric2cartesian.F90
  ${PROJECT_SOURCE_DIR}/modules/wakedynamics/tests/test_wd_oobidx.F90
  ${PROJECT_SOURCE_DIR}/modules/wakedynamics/tests/test_wd_maxplanes_warning.F90
)
target_link_libraries(wakedynamics_utest wdlib versioninfolib testdrivelib)
add_test(NAME wakedynamics_utest COMMAND wakedynamics_utest)

# NWTC Library Unit Tests
add_executable(nwtc_library_utest 
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/nwtc_library_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_IEEE.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/NWTC_Library_test_tools.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_IO_FileInfo.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_RandomNumber.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_C_Binding.F90
<<<<<<< HEAD
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_FFTPACK.F90
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_BlockTriSolve.F90
=======
  ${PROJECT_SOURCE_DIR}/modules/nwtc-library/tests/test_NWTC_VTK_SP.F90
>>>>>>> OpenFAST/main
)
target_link_libraries(nwtc_library_utest nwtclibs testdrivelib)

add_test(NAME nwtc_library_utest COMMAND nwtc_library_utest)

# Version Info Unit Tests
add_executable(versioninfo_utest 
  ${PROJECT_SOURCE_DIR}/modules/version/tests/versioninfo_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/version/tests/VersionInfo_test_tools.F90
  ${PROJECT_SOURCE_DIR}/modules/version/tests/test_VersionInfo_CheckArgs.F90
)
target_link_libraries(versioninfo_utest versioninfolib testdrivelib)
add_test(NAME versioninfo_utest COMMAND versioninfo_utest)

# ExternalInflow Unit Tests
add_executable(externalinflow_utest
  ${PROJECT_SOURCE_DIR}/modules/externalinflow/tests/externalinflow_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/externalinflow/tests/test_ExtInfw_LineLoadsToPoints.F90
  ${PROJECT_SOURCE_DIR}/modules/externalinflow/tests/test_ExtInfw_VelNodes.F90
)
target_link_libraries(externalinflow_utest extinflowlib versioninfolib testdrivelib)
add_test(NAME externalinflow_utest COMMAND externalinflow_utest)

# OpenFAST library (glue code) Unit Tests
add_executable(openfast_library_utest
  ${PROJECT_SOURCE_DIR}/modules/openfast-library/tests/openfast_library_utest.F90
  ${PROJECT_SOURCE_DIR}/modules/openfast-library/tests/test_FAST_InputSolve_ExtInfw.F90
)
# Link the static library: the utest-* CI jobs run from an archive of build/unit_tests only,
# so the unit test executables must not depend on shared libraries from the build tree.
target_link_libraries(openfast_library_utest openfastlib_static versioninfolib testdrivelib)
add_test(NAME openfast_library_utest COMMAND openfast_library_utest)

# Custom target combining all the unit tests
add_custom_target(
  unit_tests
  DEPENDS 
    nwtc_library_utest 
    versioninfo_utest
    beamdyn_utest
    rigiddyn_utest
    aerodyn_utest
    inflowwind_utest 
    externalinflow_utest
    openfast_library_utest
    wakedynamics_utest 
)

if (AMREX_READER AND BUILD_FASTFARM)
  # Need input files
  add_custom_target(copy_amrex_reader_utest_files ALL
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/modules/awae/tests/data ${CMAKE_BINARY_DIR}/unit_tests/data
  )
  # FAST.Farm AMReX reader test
  add_executable(amrex_reader_utest
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/AMReX_reader_utest.F90
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/test_AMReX_reader.f90
  )
  target_link_libraries(amrex_reader_utest awaelib nwtclibs testdrivelib)
  # Both sources are Fortran and main is a Fortran program, but awaelib pulls in the C++
  # awaelib_c, so CMake picks the C++ driver to link with and its crt1.o then looks for a
  # C main. Pin the linker to Fortran, as glue-codes/fast-farm does for the same reason.
  set_target_properties(amrex_reader_utest PROPERTIES LINKER_LANGUAGE Fortran)
  add_test(NAME amrex_reader_utest COMMAND amrex_reader_utest)
  add_dependencies(amrex_reader_utest copy_amrex_reader_utest_files)     # copy input files needed for this test
  add_dependencies(unit_tests amrex_reader_utest)     # add to the unit_tests target
endif()

if (BUILD_FASTFARM)
  # AWAE unit tests (wake-plane domain exit)
  add_executable(awae_utest
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/awae_utest.F90
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/test_awae_planeoutofdomain.F90
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/test_awae_readmask.F90
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/test_awae_amrexboxes.F90
    ${CMAKE_SOURCE_DIR}/modules/awae/tests/test_awae_interpplanes.F90
  )
  target_link_libraries(awae_utest awaelib nwtclibs testdrivelib)
  # awaelib may pull in the C++ awaelib_c (AMReX); pin the linker to Fortran as for amrex_reader_utest
  set_target_properties(awae_utest PROPERTIES LINKER_LANGUAGE Fortran)
  add_test(NAME awae_utest COMMAND awae_utest)
  add_dependencies(unit_tests awae_utest)
endif()
