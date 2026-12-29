!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2024-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of the NWTC Subroutine Library.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!*********************************************************************************************************************************
program nwtc_library_utest
use, intrinsic :: iso_fortran_env, only: error_unit
use testdrive, only: run_testsuite, new_testsuite, testsuite_type

use test_NWTC_IO_FileInfo, only: test_NWTC_IO_FileInfo_suite
use test_NWTC_IEEE, only: test_NWTC_IEEE_suite
use test_NWTC_RandomNumber, only: test_NWTC_RandomNumber_suite
use test_NWTC_C_Binding, only: test_NWTC_C_Binding_suite
<<<<<<< HEAD
use test_NWTC_FFTPACK, only: test_NWTC_FFTPACK_suite
use test_NWTC_BlockTriSolve, only: test_NWTC_BlockTriSolve_suite
=======
use test_NWTC_VTK_SP, only: test_NWTC_VTK_SP_suite
>>>>>>> OpenFAST/main
use NWTC_Num

implicit none
integer :: stat, is
type(testsuite_type), allocatable :: testsuites(:)
character(len=*), parameter :: fmt = '("#", *(1x, a))'

stat = 0

call SetConstants()

testsuites = [ &
             new_testsuite("test_NWTC_IEEE", test_NWTC_IEEE_suite), &
             new_testsuite("test_NWTC_IO_FileInfo", test_NWTC_IO_FileInfo_suite), &
             new_testsuite("test_NWTC_RandomNumber_suite", test_NWTC_RandomNumber_suite), &
             new_testsuite("test_NWTC_C_Binding", test_NWTC_C_Binding_suite), &
<<<<<<< HEAD
             new_testsuite("test_NWTC_FFTPACK", test_NWTC_FFTPACK_suite), &
             new_testsuite("test_NWTC_BlockTriSolve", test_NWTC_BlockTriSolve_suite) &
=======
             new_testsuite("test_NWTC_VTK_SP", test_NWTC_VTK_SP_suite) &
>>>>>>> OpenFAST/main
             ]

do is = 1, size(testsuites)
   write (error_unit, fmt) "Testing:", testsuites(is)%name
   call run_testsuite(testsuites(is)%collect, error_unit, stat, parallel=.false.)
end do

if (stat > 0) then
   write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
   error stop
end if

write (error_unit, fmt) "All tests PASSED"

end program
