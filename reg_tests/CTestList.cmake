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

#===============================================================================
# Generic test functions
#===============================================================================

function(regression TEST_SCRIPT EXECUTABLE SOURCE_DIRECTORY BUILD_DIRECTORY STEADYSTATE_FLAG TESTNAME LABEL OTHER_FLAGS)

  file(TO_NATIVE_PATH "${EXECUTABLE}" EXECUTABLE)
  file(TO_NATIVE_PATH "${TEST_SCRIPT}" TEST_SCRIPT)
  file(TO_NATIVE_PATH "${SOURCE_DIRECTORY}" SOURCE_DIRECTORY)
  file(TO_NATIVE_PATH "${BUILD_DIRECTORY}" BUILD_DIRECTORY)

  string(REPLACE "\\" "\\\\" EXECUTABLE ${EXECUTABLE})
  string(REPLACE "\\" "\\\\" TEST_SCRIPT ${TEST_SCRIPT})
  string(REPLACE "\\" "\\\\" SOURCE_DIRECTORY ${SOURCE_DIRECTORY})
  string(REPLACE "\\" "\\\\" BUILD_DIRECTORY ${BUILD_DIRECTORY})

  set(PLOT_FLAG "")
  if(CTEST_PLOT_ERRORS)
    set(PLOT_FLAG "-p")
  endif()

  set(RUN_VERBOSE_FLAG "")
  if(CTEST_RUN_VERBOSE_FLAG)
    set(RUN_VERBOSE_FLAG "-v")
  endif()

  set(TESTDIR ${TESTNAME})

  set(extra_args ${ARGN})
  list(LENGTH extra_args n_args)
  if(n_args EQUAL 1)
    set(TESTDIR ${extra_args})
  endif()

  set(NO_RUN_FLAG "")
  if(CTEST_NO_RUN_FLAG)
    set(NO_RUN_FLAG "-n")
  endif()

  if(STEADYSTATE_FLAG STREQUAL " ")
    set(STEADYSTATE_FLAG "")
  endif()

  if(OTHER_FLAGS STREQUAL " ")
    set(OTHER_FLAGS "")
  endif()

  add_test(
    ${TESTNAME} ${Python_EXECUTABLE}
       ${TEST_SCRIPT}
       ${TESTDIR}
       ${EXECUTABLE}
       ${SOURCE_DIRECTORY}              # openfast source directory
       ${BUILD_DIRECTORY}               # build directory for test
       ${CTEST_RTEST_RTOL}
       ${CTEST_RTEST_ATOL}
       ${PLOT_FLAG}                     # empty or "-p"
       ${RUN_VERBOSE_FLAG}              # empty or "-v"
       ${NO_RUN_FLAG}                   # empty or "-n"
       ${STEADYSTATE_FLAG}              # empty or "-steadystate"
       ${OTHER_FLAGS}
  )
  # limit each test to 90 minutes: 5400s
  set_tests_properties(${TESTNAME} PROPERTIES TIMEOUT 5400 WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}" LABELS "${LABEL}")
endfunction(regression)

#===============================================================================
# Module specific regression test calls
#===============================================================================

# openfast
function(of_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastRegressionCase.py")
  set(OPENFAST_EXECUTABLE "${CTEST_OPENFAST_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast")
  regression(${TEST_SCRIPT} ${OPENFAST_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(of_regression)

function(of_aeromap_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastRegressionCase.py")
  set(OPENFAST_EXECUTABLE "${CTEST_OPENFAST_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast")
  set(STEADYSTATE_FLAG "-steadystate")
  regression(${TEST_SCRIPT} ${OPENFAST_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} ${STEADYSTATE_FLAG} ${TESTNAME} "${LABEL}" " ")
endfunction(of_aeromap_regression)

function(of_fastlib_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastRegressionCase.py")
  set(OPENFAST_EXECUTABLE "${CMAKE_BINARY_DIR}/glue-codes/openfast/openfast_lib_driver")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast")
  # extra flag in call to "regression" on next line sets the ${TESTDIR}
  regression(${TEST_SCRIPT} ${OPENFAST_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " "${TESTNAME}_fastlib" "${LABEL}" " " ${TESTNAME})
endfunction(of_fastlib_regression)

# openfast aeroacoustic
function(of_regression_aeroacoustic TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastAeroAcousticRegressionCase.py")
  set(OPENFAST_EXECUTABLE "${CTEST_OPENFAST_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast")
  regression(${TEST_SCRIPT} ${OPENFAST_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(of_regression_aeroacoustic)

# FAST Farm
function(ff_regression TESTNAME OTHER_FLAGS LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeFASTFarmRegressionCase.py")
  set(FASTFARM_EXECUTABLE "${CTEST_FASTFARM_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/fast-farm")
  set(OTHER_FLAGS "${OTHER_FLAGS}")    # Set name of file to compare, otherwise default
  regression(${TEST_SCRIPT} ${FASTFARM_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" "${OTHER_FLAGS}")
endfunction(ff_regression)

# openfast linearized
function(of_regression_linear TESTNAME OTHER_FLAGS LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastLinearRegressionCase.py")
  set(OPENFAST_EXECUTABLE "${CTEST_OPENFAST_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast")
  set(OTHER_FLAGS "${OTHER_FLAGS}")
  regression(${TEST_SCRIPT} ${OPENFAST_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" "${OTHER_FLAGS}")
endfunction(of_regression_linear)

# openfast C++ interface
function(of_cpp_interface_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeOpenfastCppRegressionCase.py")
  set(OPENFAST_CPP_EXECUTABLE "${CTEST_OPENFASTCPP_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/openfast-cpp")
  regression(${TEST_SCRIPT} ${OPENFAST_CPP_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(of_cpp_interface_regression)

# openfast Python-interface
function(of_regression_py TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executePythonRegressionCase.py")
  set(EXECUTABLE "None")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/python")
  regression(${TEST_SCRIPT} ${EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(of_regression_py)

# aerodyn
function(ad_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeAerodynRegressionCase.py")
  set(AERODYN_EXECUTABLE "${CTEST_AERODYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/aerodyn")
  regression(${TEST_SCRIPT} ${AERODYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(ad_regression)

# aerodyn-Py
function(py_ad_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeAerodynPyRegressionCase.py")
  set(AERODYN_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/aerodyn")
  regression(${TEST_SCRIPT} ${AERODYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_ad_regression)


# UnsteadyAero driver
function(ua_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeUnsteadyAeroRegressionCase.py")
  set(AERODYN_EXECUTABLE "${CTEST_UADRIVER_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/unsteadyaero")
  regression(${TEST_SCRIPT} ${AERODYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(ua_regression)


# beamdyn
function(bd_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeBeamdynRegressionCase.py")
  set(BEAMDYN_EXECUTABLE "${CTEST_BEAMDYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/beamdyn")
  regression(${TEST_SCRIPT} ${BEAMDYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(bd_regression)

# hydrodyn
function(hd_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeHydrodynRegressionCase.py")
  set(HYDRODYN_EXECUTABLE "${CTEST_HYDRODYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/hydrodyn")
  regression(${TEST_SCRIPT} ${HYDRODYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(hd_regression)

# py_hydrodyn
function(py_hd_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeHydrodynPyRegressionCase.py")
  set(HYDRODYN_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/hydrodyn")
  regression(${TEST_SCRIPT} ${HYDRODYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_hd_regression)

# subdyn
function(sd_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeSubdynRegressionCase.py")
  set(SUBDYN_EXECUTABLE "${CTEST_SUBDYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/subdyn")
  regression(${TEST_SCRIPT} ${SUBDYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(sd_regression)

# inflowwind
function(ifw_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeInflowwindRegressionCase.py")
  set(INFLOWWIND_EXECUTABLE "${CTEST_INFLOWWIND_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/inflowwind")
  regression(${TEST_SCRIPT} ${INFLOWWIND_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(ifw_regression)

# py_inflowwind
function(py_ifw_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeInflowwindPyRegressionCase.py")
  set(INFLOWWIND_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/inflowwind")
  regression(${TEST_SCRIPT} ${INFLOWWIND_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_ifw_regression)

# seastate
function(seast_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeSeaStateRegressionCase.py")
  set(SEASTATE_EXECUTABLE "${CTEST_SEASTATE_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/seastate")
  regression(${TEST_SCRIPT} ${SEASTATE_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(seast_regression)

# py_seastate
function(py_seast_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeSeaStatePyRegressionCase.py")
  set(SEASTATE_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/seastate")
  regression(${TEST_SCRIPT} ${SEASTATE_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_seast_regression)

# moordyn
function(md_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeMoordynRegressionCase.py")
  set(MOORDYN_EXECUTABLE "${CTEST_MOORDYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/moordyn")
  regression(${TEST_SCRIPT} ${MOORDYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(md_regression)

# py_moordyn c-bindings interface
function(py_md_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeMoordynPyRegressionCase.py")
  set(MOORDYN_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/moordyn")
  regression(${TEST_SCRIPT} ${MOORDYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_md_regression)

# aerodisk
function(adsk_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeAerodiskRegressionCase.py")
  set(AERODISK_EXECUTABLE "${CTEST_AERODISK_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/aerodisk")
  regression(${TEST_SCRIPT} ${AERODISK_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(adsk_regression)

# simple-elastodyn
function(sed_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeSimpleElastodynRegressionCase.py")
  set(SED_EXECUTABLE "${CTEST_SED_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/simple-elastodyn")
  regression(${TEST_SCRIPT} ${SED_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(sed_regression)

# rigiddyn
function(rd_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeRigiddynRegressionCase.py")
  set(RIGIDDYN_EXECUTABLE "${CTEST_RIGIDDYN_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/modules/rigiddyn")
  regression(${TEST_SCRIPT} ${RIGIDDYN_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(rd_regression)

# # Python-based OpenFAST Library tests
# function(py_openfast_library_regression TESTNAME LABEL)
#   set(test_module "${CMAKE_SOURCE_DIR}/modules/openfast-library/tests/test_openfast_library.py")
#   set(input_file "${CMAKE_SOURCE_DIR}/reg_tests/r-test/glue-codes/openfast/5MW_OC4Jckt_ExtPtfm/5MW_OC4Jckt_ExtPtfm.fst")
#   add_test(${TESTNAME} ${Python_EXECUTABLE} ${test_module} ${input_file} )
# endfunction(py_openfast_library_regression)

# Python-based OpenFAST IO Library tests
function(py_openfast_io_library_pytest TESTNAME LABEL)
  set(module "-m")
  set(pytest "pytest")
  set(pytestVerbose "--verbose")
  set(py_test_file "${CMAKE_CURRENT_LIST_DIR}/../openfast_io/openfast_io/tests/test_of_io_pytest.py")
  set(executable "--executable=${CTEST_OPENFAST_EXECUTABLE}")
  set(source_dir "--source_dir=${CMAKE_CURRENT_LIST_DIR}/..")
  set(build_dir "--build_dir=${CTEST_BINARY_DIR}")
  add_test(${TESTNAME} ${Python_EXECUTABLE} ${module} ${pytest} ${pytestVerbose} ${py_test_file} ${executable} ${source_dir} ${build_dir})
  set_tests_properties(${TESTNAME} PROPERTIES TIMEOUT 5400 WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}" LABELS "${LABEL}")
endfunction(py_openfast_io_library_pytest)


# py_wavetank
function(py_wavetank_regression TESTNAME LABEL)
  set(TEST_SCRIPT "${CMAKE_CURRENT_LIST_DIR}/executeWavetankPyRegressionCase.py")
  set(SEASTATE_EXECUTABLE "${Python_EXECUTABLE}")
  set(SOURCE_DIRECTORY "${CMAKE_CURRENT_LIST_DIR}/..")
  set(BUILD_DIRECTORY "${CTEST_BINARY_DIR}/glue-codes/other")
  regression(${TEST_SCRIPT} ${SEASTATE_EXECUTABLE} ${SOURCE_DIRECTORY} ${BUILD_DIRECTORY} " " ${TESTNAME} "${LABEL}" " ")
endfunction(py_wavetank_regression)

#===============================================================================
# Regression tests
#===============================================================================

# OpenFAST regression tests
of_regression("AWT_YFix_WSt"                           "openfast;elastodyn;aerodyn;servodyn")
of_regression("AWT_WSt_StartUp_HighSpShutDown"         "openfast;elastodyn;aerodyn;servodyn")
of_regression("AWT_WSt_StartUp_HighSpShutDown_MirrorRotor" "openfast;elastodyn;aerodyn;servodyn;mirrorrotor")
of_regression("AWT_YFree_WSt"                          "openfast;elastodyn;aerodyn;servodyn")
of_regression("AWT_YFree_WTurb"                        "openfast;elastodyn;aerodyn;servodyn")
of_regression("AWT_WSt_StartUpShutDown"                "openfast;elastodyn;aerodyn;servodyn")
of_regression("AOC_WSt"                                "openfast;elastodyn;aerodyn;servodyn")
of_regression("AOC_YFree_WTurb"                        "openfast;elastodyn;aerodyn;servodyn")
of_regression("AOC_YFix_WSt"                           "openfast;elastodyn;aerodyn;servodyn")
of_regression("AOC_YFriction_Loading"                  "openfast;elastodyn;aerodyn;servodyn")
of_regression("AOC_YFriction_Stiffness"                "openfast;elastodyn;aerodyn;servodyn")
of_regression("UAE_Dnwind_YRamp_WSt"                   "openfast;elastodyn;aerodyn;servodyn")
of_regression("UAE_Upwind_Rigid_WRamp_PwrCurve"        "openfast;elastodyn;aerodyn;servodyn")
of_regression("WP_VSP_WTurb_PitchFail"                 "openfast;elastodyn;aerodyn;servodyn")
of_regression("WP_VSP_ECD"                             "openfast;elastodyn;aerodyn;servodyn")
of_regression("WP_VSP_WTurb"                           "openfast;elastodyn;aerodyn;servodyn")
of_regression("SWRT_YFree_VS_EDG01"                    "openfast;elastodyn;aerodyn;servodyn")
of_regression("SWRT_YFree_VS_EDC01"                    "openfast;elastodyn;aerodyn;servodyn")
of_regression("SWRT_YFree_VS_WTurb"                    "openfast;elastodyn;aerodyn;servodyn")
of_regression("5MW_Land_DLL_WTurb"                     "openfast;elastodyn;aerodyn;servodyn")
of_regression("5MW_Land_DLL_WTurb_MirrorRotor"         "openfast;elastodyn;aerodyn;servodyn;mirrorrotor")
of_regression("5MW_Land_noDLL_Steady_CW"               "openfast;elastodyn;aerodyn;mirrorrotor")
of_regression("5MW_Land_noDLL_Steady_MirrorRotor"      "openfast;elastodyn;aerodyn;mirrorrotor")
of_regression("5MW_Land_BD_noDLL_Steady_CW"            "openfast;elastodyn;beamdyn;aerodyn;mirrorrotor")
of_regression("5MW_Land_BD_noDLL_Steady_MirrorRotor"   "openfast;elastodyn;beamdyn;aerodyn;mirrorrotor")
of_regression("5MW_Land_DLL_WTurb_wNacDrag"            "openfast;elastodyn;aerodyn;servodyn")
of_regression("5MW_Land_DLL_WTurb_wBlPDyn"             "openfast;elastodyn;aerodyn;servodyn")
of_regression("5MW_OC3Mnpl_DLL_WTurb_WavesIrr"         "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;offshore")
of_regression("5MW_OC3Mnpl_DLL_WTurb_WavesIrr_IceDyn"  "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;icedyn;offshore")
of_regression("5MW_OC3Mnpl_DLL_WTurb_WavesIrr_IceFloe" "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;icefloe;offshore")
of_regression("5MW_OC3Mnpl_DLL_WTurb_WavesIrr_Restart" "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;offshore;restart")
of_regression("5MW_OC3Trpd_DLL_WSt_WavesReg"           "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;offshore")
of_regression("5MW_OC4Jckt_DLL_WTurb_WavesIrr_MGrowth" "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;offshore")
of_regression("5MW_ITIBarge_DLL_WTurb_WavesIrr"        "openfast;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression("5MW_TLP_DLL_WTurb_WavesIrr_WavesMulti"  "openfast;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression("5MW_OC3Spar_DLL_WTurb_WavesIrr"         "openfast;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression("5MW_OC4Semi_WSt_WavesWN"                "openfast;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;offshore")
of_regression("5MW_OC4Semi_WSt_WavesWN_MirrorRotor"   "openfast;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;offshore;mirrorrotor")
of_regression("5MW_MRSemi_DLL_WSt_WavesIrr_MirrorRotor" "openfast;elastodyn;aerodyn;servodyn;hydrodyn;subdyn;moordyn;offshore;olaf;multirotor;mirrorrotor")
of_regression("MHK_RM1_Floating_Steady_CW"           "openfast;elastodyn;aerodyn;hydrodyn;moordyn;offshore;mhk;mirrorrotor")
of_regression("MHK_RM1_Floating_Steady_MirrorRotor"  "openfast;elastodyn;aerodyn;hydrodyn;moordyn;offshore;mhk;mirrorrotor")
of_regression("5MW_MRSemi_DLL_WSt_WavesIrr"            "openfast;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;offshore;subdyn;olaf;multirotor")
of_regression("5MW_Land_BD_DLL_WTurb"                  "openfast;beamdyn;aerodyn;servodyn")
of_regression("5MW_Land_BD_DLL_WTurb_MirrorRotor"      "openfast;beamdyn;aerodyn;servodyn;mirrorrotor")
of_regression("5MW_Land_BD_DLL_WTurb_StC"              "openfast;beamdyn;aerodyn;servodyn;stc")
of_regression("5MW_Land_BD_Init"                       "openfast;beamdyn;aerodyn;servodyn")
of_regression("5MW_Land_QuadRotor_DLL_WSt_OLAF"        "openfast;elastodyn;aerodyn;servodyn;subdyn;olaf;multirotor")
of_regression("5MW_OC4Jckt_ExtPtfm"                    "openfast;elastodyn;extptfm;offshore")
of_regression("HelicalWake_OLAF"                       "openfast;aerodyn;olaf")
of_regression("EllipticalWing_OLAF"                    "openfast;aerodyn;olaf")
of_regression("StC_test_OC4Semi"                       "openfast;servodyn;hydrodyn;moordyn;offshore;stc")
of_regression("StC_test_OC4Semi_blade2"                "openfast;servodyn;hydrodyn;moordyn;offshore;stc")
of_regression("MHK_RM1_Fixed"                          "openfast;elastodyn;aerodyn;mhk;offshore")
of_regression("MHK_RM1_Floating"                       "openfast;elastodyn;aerodyn;hydrodyn;moordyn;mhk;offshore")
of_regression("MHK_RM1_Floating_MR"                    "openfast;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;multirotor;offshore")
of_regression("MHK_RM1_Floating_wNacDrag"              "openfast;elastodyn;aerodyn;hydrodyn;moordyn;mhk;offshore")
of_regression("MHK_RM1_Floating_Tank-scaled"           "openfast;elastodyn;aerodyn;hydrodyn;moordyn;mhk;offshore;scaled")
of_regression("Tailfin_FreeYaw1DOF_PolarBased"         "openfast;elastodyn;aerodyn")
of_regression("Tailfin_FreeYaw1DOF_Unsteady"           "openfast;elastodyn;aerodyn")
of_regression("5MW_Land_DLL_WTurb_ADsk"                "openfast;elastodyn;aerodisk")
of_regression("5MW_Land_DLL_WTurb_ADsk_SED"            "openfast;simple-elastodyn;aerodisk")
of_regression("5MW_Land_DLL_WTurb_ADsk_SED_MirrorRotor" "openfast;simple-elastodyn;aerodisk;mirrorrotor")
of_regression("5MW_Land_ADsk_SED_Yaw_CW"              "openfast;simple-elastodyn;aerodisk;mirrorrotor")
of_regression("5MW_Land_ADsk_SED_Yaw_MirrorRotor"     "openfast;simple-elastodyn;aerodisk;mirrorrotor")
of_regression("5MW_Land_DLL_WTurb_SED"                 "openfast;simple-elastodyn;aerodyn")
of_regression("IEA22MW_ModalDamping"                   "openfast;beamdyn;servodyn")
of_regression("IEA22MW_ModalDampingLoose"              "openfast;beamdyn;servodyn")
of_regression("OC6_phaseII"                            "openfast;soildyn;subdyn;hydrodyn;offshore;stc")
of_regression("MinimalExample"                         "openfast;elastodyn")
of_regression("Floating_Cylinder_Guide_Ropes"          "openfast;hydrodyn;moordyn;offshore")
of_regression("Floating_Cylinder_RigidDyn"             "openfast;rigiddyn;seastate;hydrodyn;offshore")
of_regression("Floating_Cylinder_RigidDyn_Guide_Ropes" "openfast;rigiddyn;seastate;hydrodyn;moordyn;offshore")
of_regression("Floating_Cylinder_RigidDyn_3Rods"       "openfast;rigiddyn;seastate;hydrodyn;moordyn;offshore")
of_regression("OC7_PhaseII_VolturnUS_Strip"            "openfast;elastodyn;subdyn;seastate;hydrodyn;map;offshore")
of_regression("OC7_PhaseII_VolturnUS_PotFlow"          "openfast;elastodyn;subdyn;seastate;hydrodyn;map;offshore")

of_aeromap_regression("5MW_Land_AeroMap"               "aeromap;elastodyn;aerodyn")

# OpenFAST C++ API test
if(BUILD_OPENFAST_CPP_DRIVER)
  of_cpp_interface_regression("5MW_Land_DLL_WTurb_cpp" "openfast;fastlib;cpp")
  of_cpp_interface_regression("5MW_Restart_cpp"        "openfast;fastlib;cpp;restart")
  of_cpp_interface_regression("5MW_Land_DLL_WTurb_ExtInfw_cpp" "openfast;fastlib;extinfw;cpp")
endif()

# OpenFAST Driver test for OpenFAST C++ Library
# This tests the FAST Library and FAST_Library.h
if(BUILD_OPENFAST_LIB_DRIVER)
  of_fastlib_regression("AWT_YFree_WSt"                    "fastlib;elastodyn;aerodyn;servodyn")
endif()

# OpenFAST Python API test
of_regression_py("5MW_Land_DLL_WTurb_py"                     "openfast;fastlib;python;elastodyn;aerodyn;servodyn")
of_regression_py("5MW_ITIBarge_DLL_WTurb_WavesIrr_py"        "openfast;fastlib;python;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression_py("5MW_TLP_DLL_WTurb_WavesIrr_WavesMulti_py"  "openfast;fastlib;python;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression_py("5MW_OC3Spar_DLL_WTurb_WavesIrr_py"         "openfast;fastlib;python;elastodyn;aerodyn;servodyn;hydrodyn;map;offshore")
of_regression_py("5MW_OC4Semi_WSt_WavesWN_py"                "openfast;fastlib;python;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;offshore")
of_regression_py("5MW_Land_BD_DLL_WTurb_py"                  "openfast;fastlib;python;beamdyn;aerodyn;servodyn")
of_regression_py("HelicalWake_OLAF_py"                       "openfast;fastlib;python;aerodyn;olaf")
of_regression_py("EllipticalWing_OLAF_py"                    "openfast;fastlib;python;aerodyn;olaf")

# AeroAcoustic regression test
of_regression_aeroacoustic("IEA_LB_RWT-AeroAcoustics"  "openfast;aerodyn;aeroacoustics")

# Linearized OpenFAST regression tests
of_regression_linear("Fake5MW_AeroLin_B1_UA4_DBEMT3"  "-highpass=0.05"  "openfast;linear;elastodyn;aerodyn")
of_regression_linear("Fake5MW_AeroLin_B3_UA6"         "-highpass=0.05"  "openfast;linear;elastodyn;aerodyn")
of_regression_linear("WP_Stationary_Linear"           ""                "openfast;linear;elastodyn")
of_regression_linear("Ideal_Beam_Fixed_Free_Linear"   "-highpass=0.10"  "openfast;linear;beamdyn")
of_regression_linear("Ideal_Beam_Free_Free_Linear"    "-highpass=0.10"  "openfast;linear;beamdyn")
of_regression_linear("Damped_Beam_Fixed"              "-highpass=0.10"  "openfast;linear;beamdyn")
of_regression_linear("Damped_Beam_Rotating"           "-highpass=0.10"  "openfast;linear;beamdyn")
of_regression_linear("Damped_Beam_Rotated"            "-highpass=0.10"  "openfast;linear;beamdyn")
of_regression_linear("5MW_Land_Linear_Aero"           "-highpass=0.25"  "openfast;linear;elastodyn;servodyn;aerodyn")
of_regression_linear("5MW_Land_Linear_Aero_CalcSteady" "-highpass=0.25"  "openfast;linear;elastodyn;servodyn;aerodyn")
of_regression_linear("5MW_Land_BD_Linear"             ""                "openfast;linear;beamdyn;servodyn")
of_regression_linear("5MW_Land_BD_Linear_Aero"        "-highpass=0.25"  "openfast;linear;beamdyn;servodyn;aerodyn")
of_regression_linear("5MW_OC4Semi_Linear"             ""                "openfast;linear;hydrodyn;servodyn;map")
of_regression_linear("5MW_OC4Semi_MD_Linear"          ""                "openfast;linear;hydrodyn;servodyn;moordyn")
of_regression_linear("StC_test_OC4Semi_Linear_Nac"    ""                "openfast;linear;servodyn;stc")
of_regression_linear("StC_test_OC4Semi_Linear_Tow"    ""                "openfast;linear;servodyn;stc")
of_regression_linear("WP_Stationary_Linear"           ""                "openfast;linear;elastodyn")
of_regression_linear("5MW_OC3Spar_Linear"             ""                "openfast;linear;map;hydrodyn")
of_regression_linear("5MW_OC3Mnpl_Linear"             ""                "openfast;linear;hydrodyn;servodyn;moordyn")
of_regression_linear("MHK_RM1_Floating_MR_Linear"     "-highpass=0.05"  "openfast;linear;elastodyn;aerodyn;servodyn;hydrodyn;moordyn;multirotor;offshore;mhk")
of_regression_linear("RigidDyn_DoublePendulum_Linear" ""                "openfast;linear;rigiddyn")
of_regression_linear("RigidDyn_SubmergedPendulum_Linear" ""             "openfast;linear;rigiddyn;seastate;hydrodyn;offshore")
of_regression_linear("RigidDyn_SpinningDisk_Linear"   ""                "openfast;linear;rigiddyn")

# FAST Farm regression tests
if(BUILD_FASTFARM)
  ff_regression("AMReX"             ""                               "fastfarm")
  ff_regression("TSinflow"          ""                               "fastfarm")
  ff_regression("LESinflow"         ""                               "fastfarm")
  ff_regression("TSinflow_curl"     ""                               "fastfarm")
  ff_regression("SteadyInflow_curl_MirrorRotor" ""                   "fastfarm;mirrorrotor")
  ff_regression("ModAmb_3"          ""                               "fastfarm")
  ff_regression("TSinflowADskSED"   ""                               "fastfarm;aerodisk;simple-elastodyn")
  ff_regression("MD_Shared"         "-compFile=FAST.Farm.FarmMD.MD"  "fastfarm;moordyn")
  # TSinflow_curl reads ../TSinflow/90m_08mps.bts, which only exists in the build tree after the
  # TSinflow test has copied its case directory there. The fixture makes ctest run TSinflow first
  # (and pulls it in when TSinflow_curl is selected alone, e.g. `ctest -R TSinflow_curl`).
  set_tests_properties(TSinflow      PROPERTIES FIXTURES_SETUP    ff_TSinflow_bts)
  set_tests_properties(TSinflow_curl PROPERTIES FIXTURES_REQUIRED ff_TSinflow_bts)
endif()

# AeroDyn regression tests
ad_regression("ad_timeseries_shutdown"      "aerodyn;bem")
ad_regression("ad_EllipticalWingInf_OLAF"   "aerodyn;bem")
ad_regression("ad_HelicalWakeInf_OLAF"      "aerodyn;bem")
ad_regression("ad_Kite_OLAF"                "aerodyn;bem")
ad_regression("ad_MultipleHAWT"             "aerodyn;bem")
ad_regression("ad_MultipleHAWT_MirrorRotor" "aerodyn;bem;mirrorrotor")
ad_regression("ad_QuadRotor_OLAF"           "aerodyn;bem")
ad_regression("ad_VerticalAxis_OLAF"        "aerodyn;bem")
ad_regression("ad_MHK_RM1_Fixed"            "aerodyn;bem;mhk")
ad_regression("ad_MHK_RM1_Floating"         "aerodyn;bem;mhk")
ad_regression("ad_5MW_GSPotent"             "aerodyn;bem;GS")
ad_regression("ad_AWT_GSShadow"             "aerodyn;bem;GS")
ad_regression("ad_BAR_CombinedCases"        "aerodyn;bem") # NOTE: doing BAR at the end to avoid copy errors
ad_regression("ad_BAR_OLAF"                 "aerodyn;bem")
ad_regression("ad_BAR_OLAF_RegFunctionPart2" "aerodyn;bem")
ad_regression("ad_BAR_SineMotion"           "aerodyn;bem")
ad_regression("ad_BAR_SineMotion_UA4_DBEMT3" "aerodyn;bem")
ad_regression("ad_BAR_RNAMotion"            "aerodyn;bem")
ad_regression("ad_B1n2_OLAF"                "aerodyn;OLAF")
ad_regression("ad_B1n2_OLAF_CW"             "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_B1n2_OLAF_MirrorRotor"    "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_B1n3_OLAF_FW_CW"          "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_B1n3_OLAF_FW_MirrorRotor" "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_B1n2_OLAF_UA_CW"          "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_B1n2_OLAF_UA_MirrorRotor" "aerodyn;OLAF;mirrorrotor")
ad_regression("ad_Sphere_OLAF"              "aerodyn;OLAF")
py_ad_regression("py_ad_5MW_OC4Semi_WSt_WavesWN"     "aerodyn;bem;python")
py_ad_regression("py_ad_B1n2_OLAF"                   "aerodyn;OLAF;python")
py_ad_regression("py_ad_MHK_RM1_Fixed"               "aerodyn;bem;python;mhk")

# UnsteadyAero
ua_regression("ua_redfreq"                  "unsteadyaero")

# BeamDyn regression tests
bd_regression("bd_5MW_dynamic"               "beamdyn;dynamic")
bd_regression("bd_5MW_dynamic_substep"       "beamdyn;dynamic")
bd_regression("bd_5MW_dynamic_gravity_Az00"  "beamdyn;dynamic")
bd_regression("bd_5MW_dynamic_gravity_Az90"  "beamdyn;dynamic")
bd_regression("bd_5MW_dynamic_modal_damping" "beamdyn;dynamic")
bd_regression("bd_curved_beam"              "beamdyn;static")
bd_regression("bd_isotropic_rollup"         "beamdyn;static")
bd_regression("bd_static_cantilever_beam"   "beamdyn;static")
bd_regression("bd_static_twisted_with_k1"   "beamdyn;static")

# HydroDyn regression tests
hd_regression("hd_5MW_ITIBarge_DLL_WTurb_WavesIrr"          "hydrodyn;offshore")
hd_regression("hd_5MW_OC3Spar_DLL_WTurb_WavesIrr"           "hydrodyn;offshore")
hd_regression("hd_5MW_OC4Semi_WSt_WavesWN"                  "hydrodyn;offshore")
hd_regression("hd_5MW_TLP_DLL_WTurb_WavesIrr_WavesMulti"    "hydrodyn;offshore")
hd_regression("hd_TaperCylinderPitchMoment"                 "hydrodyn;offshore")
hd_regression("hd_NBodyMod1"                                "hydrodyn;offshore")
hd_regression("hd_NBodyMod2"                                "hydrodyn;offshore")
hd_regression("hd_NBodyMod3"                                "hydrodyn;offshore")
hd_regression("hd_WaveStMod1"                               "hydrodyn;offshore")
hd_regression("hd_WaveStMod2"                               "hydrodyn;offshore")
hd_regression("hd_WaveStMod3"                               "hydrodyn;offshore")
hd_regression("hd_MHstLMod2"                                "hydrodyn;offshore")
hd_regression("hd_MHstLMod1_compare"                        "hydrodyn;offshore")
hd_regression("hd_MHstLMod2_compare"                        "hydrodyn;offshore")
hd_regression("hd_MHstLMod2_RectMmbr"                       "hydrodyn;offshore")
hd_regression("hd_MCF_WaveStMod0"                           "hydrodyn;offshore")
hd_regression("hd_MCF_WaveStMod1"                           "hydrodyn;offshore")
hd_regression("hd_MCF_WaveStMod2"                           "hydrodyn;offshore")
hd_regression("hd_MCF_WaveStMod3"                           "hydrodyn;offshore")
hd_regression("hd_ExctnMod1_ExctnDisp1"                     "hydrodyn;offshore")
hd_regression("hd_ExctnMod1_ExctnDisp2"                     "hydrodyn;offshore")
hd_regression("hd_ExctnMod1_ExctnDisp2_PtfmYMod1"           "hydrodyn;offshore")
hd_regression("hd_5MW_OC4Semi_WSt_WavesWN_PtfmYMod0_LargeYaw" "hydrodyn;offshore")
hd_regression("hd_5MW_OC4Semi_WSt_WavesWN_PtfmYMod1_LargeYaw" "hydrodyn;offshore")
hd_regression("hd_NonlinearFKHst"                           "hydrodyn;offshore")
hd_regression("hd_HMember_SurgeHeave"                       "hydrodyn;offshore")

# Py-HydroDyn regression tests
py_hd_regression("py_hd_5MW_OC4Semi_WSt_WavesWN"            "hydrodyn;offshore;python")

# SubDyn regression tests
sd_regression("SD_Cable_5Joints"                              "subdyn;offshore")
sd_regression("SD_PendulumDamp"                               "subdyn;offshore")
sd_regression("SD_Rigid"                                      "subdyn;offshore")
sd_regression("SD_SparHanging"                                "subdyn;offshore")
sd_regression("SD_AnsysComp1_PinBeam"                         "subdyn;offshore") # TODO Issue #855
sd_regression("SD_AnsysComp2_Cable"                           "subdyn;offshore")
sd_regression("SD_AnsysComp3_PinBeamCable"                    "subdyn;offshore") # TODO Issue #855
sd_regression("SD_Spring_Case1"                               "subdyn;offshore")
sd_regression("SD_Spring_Case2"                               "subdyn;offshore")
sd_regression("SD_Spring_Case3"                               "subdyn;offshore")
sd_regression("SD_Revolute_Joint"                             "subdyn;offshore")
sd_regression("SD_2Beam_Spring"                               "subdyn;offshore")
sd_regression("SD_2Beam_Cantilever"                           "subdyn;offshore")
sd_regression("SD_2Beam_MixedDiscretization"                  "subdyn;offshore")
sd_regression("SD_CantileverBeam_Rectangular"                 "subdyn;offshore")
sd_regression("SD_SelfWeight_FloatingSystem"                  "subdyn;offshore")
sd_regression("SD_YFrame_NoTP"                                "subdyn;offshore")
# TODO test below are bugs, should be added when fixed
# sd_regression("SD_Force"                                      "subdyn;offshore")
# sd_regression("SD_AnsysComp4_UniversalCableRigid"             "subdyn;offshore")
# sd_regression("SD_Rigid2Interf_Cables"                        "subdyn;offshore")

# InflowWind regression tests
ifw_regression("ifw_turbsimff"                                "inflowwind")
ifw_regression("ifw_uniform"                                  "inflowwind")
ifw_regression("ifw_nativeBladed"                             "inflowwind")
ifw_regression("ifw_BoxExceed"                                "inflowwind")
ifw_regression("ifw_BoxExceedTwr"                             "inflowwind")
ifw_regression("ifw_HAWC"                                     "inflowwind")

# Py-InflowWind regression tests
py_ifw_regression("py_ifw_turbsimff"                          "inflowwind;python")

# SeaState regression tests
seast_regression("seastate_1"                                "seastate")
seast_regression("seastate_wr_kin1"                          "seastate")
seast_regression("seastate_CNW1"                             "seastate")
seast_regression("seastate_CNW2"                             "seastate")
seast_regression("seastate_WaveMod7_WaveStMod1"              "seastate")
seast_regression("seastate_WaveMod7_WaveStMod2"              "seastate")
seast_regression("seastate_WaveMod7_WaveStMod3"              "seastate")
seast_regression("seastate_WvCrntMod1"                       "seastate")
seast_regression("seastate_WvCrntMod2"                       "seastate")
seast_regression("seastate_CurrMod3"                         "seastate")
seast_regression("seastate_wavemod5"                         "seastate")   # place at end since it reads outputs generated by seastate_wr_kin1
py_seast_regression("py_seastate_1"                          "seastate;python")

# MoorDyn regression tests
md_regression("md_5MW_OC4Semi"                                "moordyn")
md_regression("md_lineFail"                                   "moordyn")
md_regression("md_BodiesAndRods"                              "moordyn")
md_regression("md_bodyDrag"                                   "moordyn")
md_regression("md_cable"                                      "moordyn")
md_regression("md_case2"                                      "moordyn")
md_regression("md_case5"                                      "moordyn")
md_regression("md_float"                                      "moordyn")
md_regression("md_horizontal"                                 "moordyn")
md_regression("md_no_line"                                    "moordyn")
md_regression("md_vertical"                                   "moordyn")
md_regression("md_BdyExtLdDmpg"                               "moordyn")
md_regression("md_VIV"                                        "moordyn")
md_regression("md_waterkin2"                                  "moordyn")
md_regression("md_waterkin3"                                  "moordyn")
# md_waterkin3 peaks at ~8.7 GB RSS (measured Nov 2026). Run it alone so it can't share a 16 GB
# CI runner with md_waterkin2 / hd_MCF_* and push the runner into swap.
set_tests_properties(md_waterkin3 PROPERTIES RUN_SERIAL TRUE)
py_md_regression("py_md_5MW_OC4Semi"                          "moordyn;python")
# the following tests are excessively slow in double precision, so skip these in normal testing
#md_regression("md_Single_Line_Quasi_Static_Test"              "moordyn")
md_regression("md_viscoelastic"                               "moordyn")
md_regression("md_syrope"                                     "moordyn")
md_regression("md_SlipSupport_LuGre"                          "moordyn")
md_regression("md_attachment"                                 "moordyn")

#  OpenFAST IO Library regression tests
py_openfast_io_library_pytest("openfast_io_library" "openfast_io;python")

add_test(openfast_driver_stderr "${Python_EXECUTABLE}" "${CMAKE_CURRENT_LIST_DIR}/lib/test_openfastDrivers.py" -v)
set_tests_properties(openfast_driver_stderr PROPERTIES TIMEOUT 120 LABELS "python;driver")

# TurbSim generates its own small, deterministic wind fields in a temporary directory.
if(TARGET turbsim)
  add_test(NAME turbsim_divergence
           COMMAND "${Python_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/modules/turbsim/tests/test_divergence.py"
                   "$<TARGET_FILE:turbsim>")
  set_tests_properties(turbsim_divergence PROPERTIES TIMEOUT 180 LABELS "turbsim;python"
                       ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
endif()

# AeroDisk regression tests
adsk_regression("adsk_timeseries_shutdown"                    "aerodisk")

# SimplifiedElastoDyn regression tests
sed_regression("sed_test_HSSbrk"                              "simple-elastodyn")
sed_regression("sed_test_freewheel"                           "simple-elastodyn")

# RigidDyn regression tests (standalone driver)
rd_regression("rd_free_tumble"                                "rigiddyn")
rd_regression("rd_heavy_top"                                  "rigiddyn")
rd_regression("rd_double_pendulum"                            "rigiddyn")
rd_regression("rd_redundant_hinge"                            "rigiddyn")
rd_regression("rd_fourbar"                                    "rigiddyn")
rd_regression("rd_bushing_oscillator"                         "rigiddyn")
rd_regression("rd_revolute_spring"                            "rigiddyn")
rd_regression("rd_free_spin"                                  "rigiddyn")
rd_regression("rd_mass_ratio"                                 "rigiddyn")
rd_regression("rd_drone_rotor"                                "rigiddyn")
rd_regression("rd_three_body"                                 "rigiddyn")
rd_regression("rd_prismatic_pto"                              "rigiddyn")
rd_regression("rd_cylindrical_slide"                          "rigiddyn")
rd_regression("rd_prismatic_two_body"                         "rigiddyn")
rd_regression("rd_dof_locks"                                  "rigiddyn")
rd_regression("rd_driven_joint"                               "rigiddyn")
rd_regression("rd_unbalanced_shaft"                           "rigiddyn")

# Wavetank library interface (MD + SS + AD)
py_wavetank_regression("py_wavetank_test1"                    "wavetank;aerodyn;moordyn;seastate;python;scaled")
