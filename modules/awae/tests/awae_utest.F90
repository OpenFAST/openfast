program awae_utest
use, intrinsic :: iso_fortran_env, only: error_unit
use testdrive, only: run_testsuite, new_testsuite, testsuite_type
use test_awae_planeoutofdomain, only: test_awae_planeoutofdomain_suite
use test_awae_readmask, only: test_awae_readmask_suite
use test_awae_amrexboxes, only: test_awae_amrexboxes_suite
use test_awae_interpplanes, only: test_awae_interpplanes_suite
use NWTC_Num

implicit none
integer :: stat, is
type(testsuite_type), allocatable :: testsuites(:)
character(len=*), parameter :: fmt = '("#", *(1x, a))'

stat = 0

call SetConstants()

testsuites = [ &
             new_testsuite("AWAE_WakePlaneOutOfDomain", test_awae_planeoutofdomain_suite), &
             new_testsuite("AWAE_ComputeReadMask", test_awae_readmask_suite), &
             new_testsuite("AWAE_AMReXBoxes", test_awae_amrexboxes_suite), &
             new_testsuite("AWAE_InterpPlanes2Point", test_awae_interpplanes_suite) &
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
