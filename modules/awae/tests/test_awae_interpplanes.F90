module test_awae_interpplanes

! Unit tests for interp_planes_2_point: the wake volumes (pairs of consecutive wake planes) of one turbine that
! contain a grid point, and the wake velocity interpolated from each.
!
! One turbine, four planes, all facing +X. The wake grid in each plane is 5 x 5 points, 10 m apart, so a plane's
! footprint is +/-20 m in Y and Z about its center. Plane np carries a uniform axial wake velocity Vx(np), so the
! value interpolated between two planes is delta*Vx(np+1) + (1-delta)*Vx(np).

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE, only: interp_planes_2_point
use AWAE_Types
use NWTC_Library

implicit none
private
public :: test_awae_interpplanes_suite

integer(IntKi), parameter :: NumRadii = 3, MaxPlanes = 4
real(ReKi),     parameter :: Vx(0:3) = [-4.0_ReKi, -3.0_ReKi, -2.0_ReKi, -1.0_ReKi]
real(ReKi),     parameter :: tol = 1.0e-5_ReKi

contains

subroutine test_awae_interpplanes_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("ordered_planes_one_volume", test_ordered), &
               new_unittest("overtaken_plane_all_volumes_combined", test_overtaken), &
               new_unittest("volume_missing_point_does_not_hide_later_volume", test_footprint_miss), &
               new_unittest("point_outside_every_volume", test_outside) &
               ]
end subroutine

! Planes at the given X positions and Y offsets
subroutine setup(p, u, m, xPlane, yPlane)
   type(AWAE_ParameterType), intent(out) :: p
   type(AWAE_InputType),     intent(out) :: u
   type(AWAE_MiscVarType),   intent(out) :: m
   real(ReKi),               intent(in)  :: xPlane(0:3), yPlane(0:3)
   integer(IntKi) :: i

   p%NumTurbines = 1
   p%NumRadii    = NumRadii
   p%MaxPlanes   = MaxPlanes
   p%WAT_Enabled = .false.
   allocate(p%y(1-NumRadii:NumRadii-1), p%z(1-NumRadii:NumRadii-1))
   do i = 1-NumRadii, NumRadii-1
      p%y(i) = 10.0_ReKi*i
      p%z(i) = 10.0_ReKi*i
   end do

   allocate(u%xhat_plane(3, 0:MaxPlanes-1, 1), u%p_plane(3, 0:MaxPlanes-1, 1))
   allocate(u%Vx_wake(1-NumRadii:NumRadii-1, 1-NumRadii:NumRadii-1, 0:MaxPlanes-1, 1))
   allocate(u%Vy_wake(1-NumRadii:NumRadii-1, 1-NumRadii:NumRadii-1, 0:MaxPlanes-1, 1))
   allocate(u%Vz_wake(1-NumRadii:NumRadii-1, 1-NumRadii:NumRadii-1, 0:MaxPlanes-1, 1))
   u%Vy_wake = 0.0_ReKi
   u%Vz_wake = 0.0_ReKi
   do i = 0, MaxPlanes-1
      u%xhat_plane(:,i,1) = [1.0_ReKi, 0.0_ReKi, 0.0_ReKi]
      u%p_plane(:,i,1)    = [xPlane(i), yPlane(i), 0.0_ReKi]
      u%Vx_wake(:,:,i,1)  = Vx(i)
   end do

   ! Parallel planes: the plane center is interpolated linearly between the two planes
   allocate(m%parallelFlag(0:MaxPlanes-2, 1))
   m%parallelFlag = .true.
end subroutine

! Run the search for one point over all three volumes; returns the number of wakes stored and their axial velocities
subroutine search(p, u, m, Pt, nWake, V)
   type(AWAE_ParameterType), intent(in)  :: p
   type(AWAE_InputType),     intent(in)  :: u
   type(AWAE_MiscVarType),   intent(in)  :: m
   real(ReKi),               intent(in)  :: Pt(3)
   integer(IntKi),           intent(out) :: nWake
   real(ReKi),               intent(out) :: V(3)
   real(ReKi) :: wk_R_p2i(3,3,3), wk_V(3,3), wk_WAT_k(3)
   nWake = 0
   wk_V  = 0.0_ReKi
   call interp_planes_2_point(u, p, m, Pt, 1, MaxPlanes-2, nWake, wk_R_p2i, wk_V, wk_WAT_k)
   V = wk_V(1,:)
end subroutine

! Planes in order along X: a point lies in exactly one volume
subroutine test_ordered(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   integer(IntKi) :: nWake
   real(ReKi)     :: V(3)
   call setup(p, u, m, [0.0_ReKi, 100.0_ReKi, 200.0_ReKi, 300.0_ReKi], [0.0_ReKi, 0.0_ReKi, 0.0_ReKi, 0.0_ReKi])
   call search(p, u, m, [125.0_ReKi, 5.0_ReKi, -5.0_ReKi], nWake, V)
   call check(error, nWake, 1, "one volume contains the point"); if (allocated(error)) return
   ! between planes 1 and 2, a quarter of the way
   call check(error, V(1), 0.25_ReKi*Vx(2) + 0.75_ReKi*Vx(1), "interpolated Vx", thr=tol)
end subroutine

! Plane 2 (X = 60) has fallen behind plane 1 (X = 100). The point at X = 80 lies between planes 0-1, between planes
! 1-2 (the folded volume) and between planes 2-3: all three are stored, to be combined by mergeWakeVel.
subroutine test_overtaken(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   integer(IntKi) :: nWake
   real(ReKi)     :: V(3)
   call setup(p, u, m, [0.0_ReKi, 100.0_ReKi, 60.0_ReKi, 160.0_ReKi], [0.0_ReKi, 0.0_ReKi, 0.0_ReKi, 0.0_ReKi])
   call search(p, u, m, [80.0_ReKi, 0.0_ReKi, 0.0_ReKi], nWake, V)
   call check(error, nWake, 3, "three volumes contain the point"); if (allocated(error)) return
   call check(error, V(1), 0.8_ReKi*Vx(1) + 0.2_ReKi*Vx(0), "volume 0-1", thr=tol); if (allocated(error)) return
   call check(error, V(2), 0.5_ReKi*Vx(2) + 0.5_ReKi*Vx(1), "volume 1-2", thr=tol); if (allocated(error)) return
   call check(error, V(3), 0.2_ReKi*Vx(3) + 0.8_ReKi*Vx(2), "volume 2-3", thr=tol)
end subroutine

! Planes 0 and 1 are offset 100 m in Y, planes 2 and 3 are on the axis. The point at X = 80 on the axis is between
! the endcaps of volumes 0-1 and 1-2 but outside their footprints, and inside volume 2-3. Only that one is stored;
! the earlier volumes must not end the search.
subroutine test_footprint_miss(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   integer(IntKi) :: nWake
   real(ReKi)     :: V(3)
   call setup(p, u, m, [0.0_ReKi, 100.0_ReKi, 50.0_ReKi, 150.0_ReKi], [100.0_ReKi, 100.0_ReKi, 0.0_ReKi, 0.0_ReKi])
   call search(p, u, m, [80.0_ReKi, 0.0_ReKi, 0.0_ReKi], nWake, V)
   call check(error, nWake, 1, "only the volume whose footprint holds the point"); if (allocated(error)) return
   call check(error, V(1), 0.3_ReKi*Vx(3) + 0.7_ReKi*Vx(2), "volume 2-3", thr=tol)
end subroutine

! A point beyond the last plane is in no volume
subroutine test_outside(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   integer(IntKi) :: nWake
   real(ReKi)     :: V(3)
   call setup(p, u, m, [0.0_ReKi, 100.0_ReKi, 200.0_ReKi, 300.0_ReKi], [0.0_ReKi, 0.0_ReKi, 0.0_ReKi, 0.0_ReKi])
   call search(p, u, m, [350.0_ReKi, 0.0_ReKi, 0.0_ReKi], nWake, V)
   call check(error, nWake, 0, "no volume contains the point")
end subroutine

end module
