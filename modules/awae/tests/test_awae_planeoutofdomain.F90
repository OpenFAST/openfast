module test_awae_planeoutofdomain

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE, only: WakePlaneOutOfDomain
use NWTC_Library

implicit none
private
public :: test_awae_planeoutofdomain_suite

! Low-resolution domain used by all tests: x in [0,1000], y in [-200,200], z in [0,300]
real(ReKi), parameter :: oXYZ(3)  = [0.0_ReKi, -200.0_ReKi, 0.0_ReKi]
real(ReKi), parameter :: Size(3)  = [1000.0_ReKi, 400.0_ReKi, 300.0_ReKi]
real(ReKi), parameter :: HalfW    = 50.0_ReKi
real(DbKi), parameter :: dt_low   = 2.0_DbKi
real(ReKi), parameter :: Ufarm(3) = [8.0_ReKi, 0.5_ReKi, -0.25_ReKi]
real(ReKi), parameter :: tol      = 1.0e-4_ReKi

contains

!> Collect all exported unit tests
subroutine test_awae_planeoutofdomain_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("in_domain_unchanged", test_in_domain), &
               new_unittest("below_z_lower_bound", test_below_z), &
               new_unittest("repeated_call_no_accumulation", test_no_accumulation), &
               new_unittest("x_upper_and_y_lower_upper", test_x_y_exits), &
               new_unittest("issue3537_no_stored_state", test_no_stored_state), &
               new_unittest("two_dimensions_outside", test_two_dims) &
               ]
end subroutine

!> (a) a plane inside the domain is not flagged and V_plane is untouched
subroutine test_in_domain(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3)
   integer(IntKi) :: exitDir(3)
   V = [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]
   call WakePlaneOutOfDomain([500.0_ReKi, 0.0_ReKi, 100.0_ReKi], HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == 0_IntKi), "exitDir should be zero for an in-domain plane"); if (allocated(error)) return
   call check(error, all(V == [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]), "V_plane should be unchanged for an in-domain plane")
end subroutine

!> (b) plane below the Z lower bound: kicked exactly to oXYZ(3)-HalfW in one step, other components = Ufarm
subroutine test_below_z(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3), p(3)
   integer(IntKi) :: exitDir(3)
   p = [500.0_ReKi, 0.0_ReKi, -7.0_ReKi]
   V = [99.0_ReKi, 98.0_ReKi, 97.0_ReKi]   ! stale values that must be discarded
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, exitDir(3) == -1_IntKi, "exitDir(3) should be -1"); if (allocated(error)) return
   call check(error, exitDir(1) == 0_IntKi .and. exitDir(2) == 0_IntKi, "exitDir(1:2) should be 0"); if (allocated(error)) return
   call check(error, p(3) + V(3)*real(dt_low,ReKi), oXYZ(3) - HalfW, thr=tol, message="plane should land at lower Z boundary - HalfW"); if (allocated(error)) return
   call check(error, V(1), Ufarm(1), thr=tol, message="Vx should equal Ufarm(1)"); if (allocated(error)) return
   call check(error, V(2), Ufarm(2), thr=tol, message="Vy should equal Ufarm(2)")
end subroutine

!> (c) feeding the returned V_plane back in at the same position gives the same V_plane
subroutine test_no_accumulation(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3), V1(3), p(3)
   integer(IntKi) :: exitDir(3), i
   p = [500.0_ReKi, 0.0_ReKi, -7.0_ReKi]
   V = 0.0_ReKi
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   V1 = V
   do i = 1, 3
      call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   end do
   call check(error, maxval(abs(V - V1)) < tol, "V_plane should not accumulate on repeated calls")
end subroutine

!> (d) upper X, lower Y and upper Y exits
subroutine test_x_y_exits(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3), p(3)
   integer(IntKi) :: exitDir(3)

   p = [1010.0_ReKi, 0.0_ReKi, 100.0_ReKi]   ! upper X
   V = 0.0_ReKi
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == [1_IntKi, 0_IntKi, 0_IntKi]), "upper X exitDir"); if (allocated(error)) return
   call check(error, p(1) + V(1)*real(dt_low,ReKi), oXYZ(1) + Size(1) + HalfW, thr=tol, message="upper X target"); if (allocated(error)) return
   call check(error, V(1) > Ufarm(1), "plane just past the upper X bound is pushed on out to the target beyond it"); if (allocated(error)) return
   call check(error, V(2) == Ufarm(2) .and. V(3) == Ufarm(3), "other components = Ufarm (upper X)"); if (allocated(error)) return

   p = [500.0_ReKi, -230.0_ReKi, 100.0_ReKi]   ! lower Y
   V = 0.0_ReKi
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == [0_IntKi, -1_IntKi, 0_IntKi]), "lower Y exitDir"); if (allocated(error)) return
   call check(error, p(2) + V(2)*real(dt_low,ReKi), oXYZ(2) - HalfW, thr=tol, message="lower Y target"); if (allocated(error)) return
   call check(error, V(1) == Ufarm(1) .and. V(3) == Ufarm(3), "other components = Ufarm (lower Y)"); if (allocated(error)) return

   p = [500.0_ReKi, 205.0_ReKi, 100.0_ReKi]   ! upper Y
   V = 0.0_ReKi
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == [0_IntKi, 1_IntKi, 0_IntKi]), "upper Y exitDir"); if (allocated(error)) return
   call check(error, p(2) + V(2)*real(dt_low,ReKi), oXYZ(2) + Size(2) + HalfW, thr=tol, message="upper Y target"); if (allocated(error)) return
   call check(error, V(1) == Ufarm(1) .and. V(3) == Ufarm(3), "other components = Ufarm (upper Y)")
end subroutine

!> (e) issue #3537: an in-domain plane is classified as inside even right after a call for an outside plane
subroutine test_no_stored_state(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3)
   integer(IntKi) :: exitDir(3)
   ! "Plane at index k" exits the domain...
   V = 0.0_ReKi
   call WakePlaneOutOfDomain([500.0_ReKi, 0.0_ReKi, -7.0_ReKi], HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, exitDir(3) == -1_IntKi, "first plane should be outside"); if (allocated(error)) return
   ! ...then a different, in-domain plane reaches the same index
   V = [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]
   call WakePlaneOutOfDomain([500.0_ReKi, 0.0_ReKi, 100.0_ReKi], HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == 0_IntKi), "in-domain plane must not be flagged"); if (allocated(error)) return
   call check(error, all(V == [1.0_ReKi, 2.0_ReKi, 3.0_ReKi]), "in-domain plane V_plane must be untouched")
end subroutine

!> (f) plane outside in two dimensions: both components are kicked
subroutine test_two_dims(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: V(3), p(3)
   integer(IntKi) :: exitDir(3)
   p = [500.0_ReKi, 230.0_ReKi, -7.0_ReKi]
   V = 0.0_ReKi
   call WakePlaneOutOfDomain(p, HalfW, oXYZ, Size, dt_low, Ufarm, V, exitDir)
   call check(error, all(exitDir == [0_IntKi, 1_IntKi, -1_IntKi]), "exitDir for Y-upper/Z-lower"); if (allocated(error)) return
   call check(error, p(2) + V(2)*real(dt_low,ReKi), oXYZ(2) + Size(2) + HalfW, thr=tol, message="Y target"); if (allocated(error)) return
   call check(error, p(3) + V(3)*real(dt_low,ReKi), oXYZ(3) - HalfW, thr=tol, message="Z target"); if (allocated(error)) return
   call check(error, V(1), Ufarm(1), thr=tol, message="Vx = Ufarm(1)")
end subroutine

end module
