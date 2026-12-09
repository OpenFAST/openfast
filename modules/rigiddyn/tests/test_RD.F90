!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of RigidDyn.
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
!> RigidDyn unit tests (Implementation Plan 8): rotation conventions, constraint primitives vs finite differences,
!! Schur complement vs dense KKT, bushing frame invariance and momentum conservation, angle unwrapping, active-set
!! re-detection, joint reactions, projection, analytical input Jacobians vs finite differences.
module test_RD

   use testdrive, only: new_unittest, unittest_type, error_type, check
   use NWTC_Library
   use RigidDyn_Types
   use RigidDyn_Kin
   use RigidDyn_Solve
   use RigidDyn_IO, only: RD_Energy
   use RigidDyn

   implicit none
   private
   public :: test_RD_suite

   integer, parameter :: LL = 256

   type :: RD_Model
      type(RD_InitInputType)        :: InitInp
      type(RD_InitOutputType)       :: InitOut
      type(RD_InputType)            :: u
      type(RD_ParameterType)        :: p
      type(RD_ContinuousStateType)  :: x
      type(RD_DiscreteStateType)    :: xd
      type(RD_ConstraintStateType)  :: z
      type(RD_OtherStateType)       :: OtherSt
      type(RD_OutputType)           :: y
      type(RD_MiscVarType)          :: m
   end type

   character(LL), parameter :: NoRows(0) = [character(LL) ::]

contains

subroutine test_RD_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
      new_unittest("rotation_conventions", test_rotation_conventions), &
      new_unittest("primitives_vs_fd", test_primitives_vs_fd), &
      new_unittest("sliding_primitives_vs_fd", test_sliding_vs_fd), &
      new_unittest("prismatic_spring_power_momentum", test_prismatic_spring), &
      new_unittest("dof_locks_vs_fd", test_locks_vs_fd), &
      new_unittest("dof_lock_projection", test_lock_projection), &
      new_unittest("dof_lock_load", test_lock_load), &
      new_unittest("drive_reference", test_drive_reference), &
      new_unittest("drives_vs_fd", test_drives_vs_fd), &
      new_unittest("drive_load_tracking", test_drive_load), &
      new_unittest("schur_vs_kkt", test_schur_vs_kkt), &
      new_unittest("bushing_invariance_momentum", test_bushing), &
      new_unittest("revolute_unwrap", test_unwrap), &
      new_unittest("active_set_redetection", test_redetect), &
      new_unittest("joint_reaction", test_reaction), &
      new_unittest("projection", test_projection), &
      new_unittest("input_jacobian_vs_fd", test_input_jacobian), &
      new_unittest("spinning_orientation_kinematics", test_spin_kinematics), &
      new_unittest("output_channel_prefix", test_channel_prefix), &
      new_unittest("sensor_channel_ids", test_sensor_ids), &
      new_unittest("unique_element_ids", test_element_ids), &
      new_unittest("flipped_joint_branch", test_joint_branch), &
      new_unittest("drive_mode_keywords", test_drive_modes) &
      ]
end subroutine

!==================================================================================================================================
! Helpers
!==================================================================================================================================

!> Assemble an input file (Plan 6 layout) from table rows; damping rows are zero.
subroutine BuildFile(Bodies, Inertia, IC, Bush, Axial, Joints, Spr, HDPRPBody, Cpl, Markers, Sensors, Outs, L, DOFs, Drv)
   character(*), intent(in) :: Bodies(:), Inertia(:), IC(:), Bush(:), Axial(:), Joints(:), Spr(:), Cpl(:), Markers(:), &
                               Sensors(:), Outs(:)
   integer,      intent(in) :: HDPRPBody
   character(LL), allocatable, intent(out) :: L(:)
   character(*), optional, intent(in) :: DOFs(:)     !< BODY DOFS rows (default: all DOFs free)
   character(*), optional, intent(in) :: Drv(:)      !< JOINT DRIVES rows (default: none)
   integer :: k
   allocate(L(0))
   call Add('------- RIGIDDYN v1.00.* INPUT FILE -------')
   call Add('unit test model')
   call Add('------- SIMULATION CONTROL -------')
   call Add('False   Echo')
   call Add('0.01    DT')
   call Add('------- BODIES -------')
   call Add(trim(Num2LStr(size(Bodies)))//'   NBody')
   call Add('BodyID Name RefX RefY RefZ Mass CoGX CoGY CoGZ InertiaRef'); call Add('(-)')
   do k = 1, size(Bodies); call Add(Bodies(k)); end do
   call Add('------- INERTIA -------'); call Add('BodyID Ixx Iyy Izz Ixy Ixz Iyz'); call Add('(-)')
   do k = 1, size(Inertia); call Add(Inertia(k)); end do
   call Add('------- INITIAL CONDITIONS -------'); call Add('BodyID dX ...'); call Add('(-)')
   do k = 1, size(IC); call Add(IC(k)); end do
   call Add('------- BODY DOFS -------'); call Add('BodyID SurgeDOF ...'); call Add('(-)')
   if (present(DOFs)) then
      do k = 1, size(DOFs); call Add(DOFs(k)); end do
   else
      do k = 1, size(Bodies); call Add(trim(Num2LStr(k))//' True True True True True True'); end do
   end if
   call Add('------- BODY DAMPING -------'); call Add('BodyID C_tx ...'); call Add('(-)')
   do k = 1, size(Bodies); call Add(trim(Num2LStr(k))//' 0 0 0 0 0 0'); end do
   call Add('------- LINEAR BUSHINGS -------'); call Add(trim(Num2LStr(size(Bush)))//'  NBushing'); call Add('ID ...'); call Add('(-)')
   do k = 1, size(Bush); call Add(Bush(k)); end do
   call Add('------- AXIAL SPRINGS -------'); call Add(trim(Num2LStr(size(Axial)))//'  NAxial'); call Add('ID ...'); call Add('(-)')
   do k = 1, size(Axial); call Add(Axial(k)); end do
   call Add('------- JOINTS -------'); call Add(trim(Num2LStr(size(Joints)))//'  NJoint'); call Add('ID ...'); call Add('(-)')
   do k = 1, size(Joints); call Add(Joints(k)); end do
   call Add('------- JOINT SPRING-DAMPERS -------'); call Add(trim(Num2LStr(size(Spr)))//'  NJntSpr'); call Add('JointID ...'); call Add('(-)')
   do k = 1, size(Spr); call Add(Spr(k)); end do
   if (present(Drv)) then
      call Add('------- JOINT DRIVES -------'); call Add(trim(Num2LStr(size(Drv)))//'  NJntDrv'); call Add('JointID ...'); call Add('(-)')
      do k = 1, size(Drv); call Add(Drv(k)); end do
   else
      call Add('------- JOINT DRIVES -------'); call Add('0  NJntDrv'); call Add('JointID ...'); call Add('(-)')
   end if
   call Add('------- MODULE COUPLING -------'); call Add(trim(Num2LStr(HDPRPBody))//'  HDPRPBody'); call Add('BodyID HD MD ADsk'); call Add('(-)')
   do k = 1, size(Cpl); call Add(Cpl(k)); end do
   call Add('------- COUPLING MARKERS -------'); call Add(trim(Num2LStr(size(Markers)))//'  NMarker'); call Add('MarkerID ...'); call Add('(-)')
   do k = 1, size(Markers); call Add(Markers(k)); end do
   call Add('------- SENSORS -------'); call Add(trim(Num2LStr(size(Sensors)))//'  NSensor'); call Add('ID ...'); call Add('(-)')
   do k = 1, size(Sensors); call Add(Sensors(k)); end do
   call Add('------- OUTPUT -------')
   call Add('False   SumPrint')
   call Add('        OutList')
   do k = 1, size(Outs); call Add(Outs(k)); end do
   call Add('END of OutList')
contains
   subroutine Add(s)
      character(*), intent(in) :: s
      L = [character(LL) :: L, s]
   end subroutine
end subroutine

subroutine InitModel(Lines, Gravity, Md, ErrStat, ErrMsg)
   character(LL),    intent(in)    :: Lines(:)
   real(R8Ki),       intent(in)    :: Gravity
   type(RD_Model),   intent(inout) :: Md
   integer(IntKi),   intent(out)   :: ErrStat
   character(*),     intent(out)   :: ErrMsg
   real(DbKi) :: Interval
   call InitFileInfo(Lines, Md%InitInp%PassedFileData, ErrStat, ErrMsg)
   if (ErrStat >= AbortErrLev) return
   Md%InitInp%UseInputFile = .false.
   Md%InitInp%InputFile    = 'rd_utest.dat'
   Md%InitInp%RootName     = 'rd_utest'
   Md%InitInp%Gravity      = Gravity
   Interval = 0.01_DbKi
   call RD_Init(Md%InitInp, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, Interval, Md%InitOut, ErrStat, ErrMsg)
end subroutine

!> Advance positions kinematically by time h with constant v, w (spatial rotation increment).
subroutine Drift(p, x, h, xt)
   type(RD_ParameterType),       intent(in)    :: p
   type(RD_ContinuousStateType), intent(in)    :: x
   real(R8Ki),                   intent(in)    :: h
   type(RD_ContinuousStateType), intent(inout) :: xt
   integer :: k
   do k = 1, p%NBody
      xt%u(:,k)    = x%u(:,k) + h*x%v(:,k)
      xt%quat(:,k) = RD_QuatFromRot(matmul(RD_ExpSO3(h*x%w(:,k)), RD_RotFromQuat(x%quat(:,k))))
      xt%v(:,k)    = x%v(:,k)
      xt%w(:,k)    = x%w(:,k)
   end do
end subroutine

!> A generic off-manifold state for 2 or 3 bodies.
subroutine SetGenericState(p, x)
   type(RD_ParameterType),       intent(in)    :: p
   type(RD_ContinuousStateType), intent(inout) :: x
   integer :: k
   real(R8Ki) :: e(3)
   do k = 1, p%NBody
      e = [0.3_R8Ki*k, -0.2_R8Ki + 0.1_R8Ki*k, 0.5_R8Ki - 0.3_R8Ki*k]
      x%u(:,k)    = [0.05_R8Ki*k, -0.02_R8Ki, 0.03_R8Ki*k]
      x%quat(:,k) = RD_QuatFromRot(transpose(EulerConstructZYX(e)))
      x%v(:,k)    = [0.4_R8Ki, -0.3_R8Ki*k, 0.2_R8Ki]
      x%w(:,k)    = [0.7_R8Ki*k, -1.1_R8Ki, 0.9_R8Ki - 0.2_R8Ki*k]
   end do
end subroutine

function RelErr(a, b) result(e)
   real(R8Ki), intent(in) :: a(:), b(:)
   real(R8Ki) :: e
   e = maxval(abs(a - b))/max(maxval(abs(b)), 1.0e-12_R8Ki)
end function

!==================================================================================================================================
! Tests
!==================================================================================================================================

subroutine test_rotation_conventions(error)
   type(error_type), allocatable, intent(out) :: error
   real(R8Ki) :: R(3,3), q(3), p4(4), p4b(4), dpsi(3), Rn(3,3), R2(3,3)
   call SetConstants()
   R  = transpose(EulerConstructZYX([0.3_R8Ki, -0.4_R8Ki, 1.2_R8Ki]))
   q  = RD_QuatFromRot(R)
   call check(error, maxval(abs(RD_RotFromQuat(q) - R)) < 1.0e-14_R8Ki, 'quaternion round trip'); if (allocated(error)) return
   p4 = RD_Quat4FromQuat3(q)
   call check(error, maxval(abs(RD_Quat4ToRot(p4) - R)) < 1.0e-14_R8Ki, 'active 4-quaternion'); if (allocated(error)) return
   call check(error, maxval(abs(RD_Quat3FromQuat4(p4) - q)) < 1.0e-15_R8Ki, '4 -> 3 quaternion'); if (allocated(error)) return
   ! Glue increment q_new = quat_compose(q, rvec_to_quat(dpsi)) is the spatial increment R_new = exp(dpsi~) R
   dpsi = [0.01_R8Ki, -0.02_R8Ki, 0.03_R8Ki]
   Rn = RD_RotFromQuat(quat_compose(q, rvec_to_quat(dpsi)))
   call check(error, maxval(abs(Rn - matmul(RD_ExpSO3(dpsi), R))) < 1.0e-14_R8Ki, 'spatial increment'); if (allocated(error)) return
   ! Quaternion product composes active rotations
   R2  = RD_ExpSO3([0.5_R8Ki, 0.1_R8Ki, -0.7_R8Ki])
   p4b = RD_Quat4FromQuat3(RD_QuatFromRot(R2))
   call check(error, maxval(abs(RD_Quat4ToRot(RD_QuatMul(p4b, p4)) - matmul(R2, R))) < 1.0e-14_R8Ki, 'quaternion product')
end subroutine

subroutine test_primitives_vs_fd(error)
   type(error_type), allocatable, intent(out) :: error
   call CheckPrimitivesFD(error, [character(LL) :: '1 REVOLUTE 1 2 1 0 0 0.3 1 0.2 0 0 0', &
                                  '2 UNIVERSAL 0 1 0 0 0 0 0 1 0 1 0', '3 FIXED 2 0 2 1 0 0 0 0 0 0 0', &
                                  '4 SPHERICAL 1 2 0.5 0.5 0.5 0 0 0 0 0 0'])
end subroutine

!> Sliding joints (P2 + P3 rows), with ground as Body1 and as Body2
subroutine test_sliding_vs_fd(error)
   type(error_type), allocatable, intent(out) :: error
   call CheckPrimitivesFD(error, [character(LL) :: '1 CYLINDRICAL 1 2 1 0.2 -0.1 0.3 1 0.2 0 0 0', &
                                  '2 PRISMATIC 0 1 -0.5 0.4 0.2 0.5 -0.2 1 0 0 0', '3 PRISMATIC 2 0 2 1 0 0.1 0.7 -0.4 0 0 0', &
                                  '4 CYLINDRICAL 0 2 0.3 -1 0.6 0 0 1 0 0 0'])
end subroutine

!> DOF locks hold the ZYX Euler angles and RefPos components at their initial values exactly (Theory 5.2b):
!! drift the state off the manifold, project, and compare. Also: a free DOF is not held.
subroutine test_lock_projection(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki)                   :: q(6), q0(6), vRef(3)
   character(LL)                :: DOFrow(2)
   logical                      :: free(6)
   integer                      :: icase, n
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   ! Two complementary patterns, so every lock row is exercised both locked and free
   DOFrow = [character(LL) :: '1 False True False False True False', '1 True False True True False True']
   q0 = [0.6_R8Ki, -0.2_R8Ki, 0.3_R8Ki, 10.0_R8Ki*D2R_D, -25.0_R8Ki*D2R_D, 40.0_R8Ki*D2R_D]   ! RefPos + IC, Euler angles
   do icase = 1, 2
      read(DOFrow(icase), *) n, free
      call BuildFile([character(LL) :: '1 "A" 0.5 0 0 10 0.2 0.1 -0.5 0'], [character(LL) :: '1 4 5 6 0.1 0.2 0.3'], &
         [character(LL) :: '1 0.1 -0.2 0.3 10 -25 40 0 0 0 0 0 0'], NoRows, NoRows, NoRows, NoRows, 0, &
         [character(LL) :: '1 False False False'], NoRows, NoRows, NoRows, L, [DOFrow(icase)])
      call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
      call check(error, Md%p%NCnstr == count(.not. free) .and. Md%OtherSt%NActive == Md%p%NCnstr, 'independent lock rows')
      if (allocated(error)) return

      ! Perturb position, orientation and velocities, then project
      Md%x%u(:,1)    = Md%x%u(:,1) + [0.02_R8Ki, -0.03_R8Ki, 0.01_R8Ki]
      Md%x%quat(:,1) = RD_QuatFromRot(matmul(RD_ExpSO3([0.03_R8Ki, -0.02_R8Ki, 0.04_R8Ki]), RD_RotFromQuat(Md%x%quat(:,1))))
      Md%x%v(:,1)    = [0.3_R8Ki, -0.2_R8Ki, 0.5_R8Ki]
      Md%x%w(:,1)    = [0.4_R8Ki, 0.7_R8Ki, -0.3_R8Ki]
      call RD_ProjectStates(0.0_DbKi, Md%p, Md%x, Md%OtherSt, Md%m, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'projection: '//trim(ErrMsg)); if (allocated(error)) return
      call RD_BodyKin(Md%p, Md%x, Md%m)
      q(1:3) = Md%m%rC(:,1) + matmul(Md%m%R(:,:,1), Md%p%sBarRef(:,1))
      q(4:6) = EulerExtractZYX(transpose(Md%m%R(:,:,1)))
      do n = 1, 6
         if (free(n)) then
            call check(error, abs(q(n) - q0(n)) > 1.0e-3_R8Ki, 'case '//trim(Num2LStr(icase))//': DOF '// &
                       trim(Num2LStr(n))//' should be free')
         else
            call check(error, abs(q(n) - q0(n)) < 1.0e-10_R8Ki, 'case '//trim(Num2LStr(icase))//': DOF '// &
                       trim(Num2LStr(n))//' not held, error '//trim(Num2LStr(q(n) - q0(n))))
         end if
         if (allocated(error)) return
      end do
      ! Locked translations: the RefPos velocity component is zero; all rows: G V = 0
      vRef = Md%x%v(:,1) + RD_Cross(Md%x%w(:,1), q(1:3) - Md%m%rC(:,1))
      call check(error, maxval(abs(merge(0.0_R8Ki, vRef, free(1:3)))) < 1.0e-10_R8Ki, 'locked RefPos rates zero')
      if (allocated(error)) return
      call RD_Constraints(0.0_DbKi, Md%p, Md%x, Md%m); call RD_PackVel(Md%p, Md%x, Md%m%VVec)
      call check(error, maxval(abs(matmul(Md%m%G, Md%m%VVec))) < 1.0e-12_R8Ki, 'velocities on the manifold')
      if (allocated(error)) return
      call RD_End(Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   end do
end subroutine

!> A fully locked body at rest under gravity: the lock load at RefPos is the weight and its moment about RefPos
subroutine test_lock_load(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki), parameter        :: mass = 10.0_R8Ki, g = 9.81_R8Ki
   real(R8Ki)                   :: tolOut, Mref(3)
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile([character(LL) :: '1 "A" 1 2 3 10 1.3 2 2 0'], [character(LL) :: '1 1 2 3 0.1 0.2 0.3'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, NoRows, NoRows, 0, &
      [character(LL) :: '1 False False False'], NoRows, NoRows, &
      [character(LL) :: '"RDB1LockFxi, RDB1LockFyi, RDB1LockFzi, RDB1LockMxi, RDB1LockMyi, RDB1LockMzi"'], L, &
      [character(LL) :: '1 False False False False False False'])
   call InitModel(L, g, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   call RD_CalcOutput(0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   tolOut = max(1.0e-9_R8Ki, 10.0_R8Ki*epsilon(1.0_ReKi))*mass*g
   Mref   = RD_Cross([0.3_R8Ki, 0.0_R8Ki, -1.0_R8Ki], [0.0_R8Ki, 0.0_R8Ki, mass*g])   ! (CoG - RefPos) x (m g ez)
   call check(error, maxval(abs(Md%y%WriteOutput(1:3) - [0.0_R8Ki, 0.0_R8Ki, mass*g])) < tolOut, 'lock force = weight')
   if (allocated(error)) return
   call check(error, maxval(abs(Md%y%WriteOutput(4:6) - Mref)) < tolOut, 'lock moment about RefPos, My = '// &
              trim(Num2LStr(Md%y%WriteOutput(5))))
end subroutine

!> Write a small text file (a drive speed table) in the working directory
subroutine WriteTable(FileName, Rows)
   character(*), intent(in) :: FileName, Rows(:)
   integer :: Un, k, ios
   open(newunit=Un, file=FileName, status='replace', action='write', iostat=ios)
   write(Un, '(A)') 'Time   Speed'
   write(Un, '(A)') '(s)    (deg/s | m/s)'
   do k = 1, size(Rows)
      write(Un, '(A)') trim(Rows(k))
   end do
   close(Un)
end subroutine

!> Drive reference coordinate, speed and its rate vs hand-integrated values of a piecewise-linear speed table,
!! before, inside and after the table (the speed is held at the end values outside it)
subroutine test_drive_reference(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_DriveType) :: Dr
   real(R8Ki)         :: Xr, Vr, Ar
   real(DbKi), parameter :: tt(4) = [-0.1_DbKi, 0.1_DbKi, 0.35_DbKi, 1.4_DbKi]
   real(R8Ki), parameter :: Xe(4) = 1.5_R8Ki + [-1.0_R8Ki, 1.0_R8Ki, 2.375_R8Ki, 15.0_R8Ki]
   real(R8Ki), parameter :: Ve(4) = [10.0_R8Ki, 10.0_R8Ki, -5.0_R8Ki, 30.0_R8Ki]
   real(R8Ki), parameter :: Ae(4) = [0.0_R8Ki, 0.0_R8Ki, -100.0_R8Ki, 0.0_R8Ki]
   integer :: k
   Dr%NTab = 3
   Dr%TabT = [0.2_R8Ki, 0.5_R8Ki, 1.0_R8Ki]
   Dr%TabV = [10.0_R8Ki, -20.0_R8Ki, 30.0_R8Ki]
   Dr%X0   = 1.5_R8Ki
   call RD_DriveSetup(Dr)
   do k = 1, 4
      call RD_DriveRef(Dr, tt(k), Xr, Vr, Ar)
      call check(error, abs(Xr - Xe(k)) < 1.0e-13_R8Ki .and. abs(Vr - Ve(k)) < 1.0e-13_R8Ki .and. &
                 abs(Ar - Ae(k)) < 1.0e-10_R8Ki, 't = '//trim(Num2LStr(tt(k)))//': X, V, A = '//trim(Num2LStr(Xr))//', '// &
                 trim(Num2LStr(Vr))//', '//trim(Num2LStr(Ar)))
      if (allocated(error)) return
   end do
end subroutine

!> Drive rows (revolute and prismatic, constant and tabulated speed, ground as Body1 and as Body2) vs finite differences,
!! at a time inside a sloped table segment so that the speed-rate terms are exercised
subroutine test_drives_vs_fd(error)
   type(error_type), allocatable, intent(out) :: error
   call WriteTable('rd_utest_speed.dat', [character(LL) :: '0.0  0.0', '0.2  50.0', '0.5  -20.0', '1.0  10.0'])
   call CheckPrimitivesFD(error, [character(LL) :: '1 REVOLUTE 1 2 1 0 0 0.3 1 0.2 0 0 0', &
                                  '2 PRISMATIC 0 1 -0.5 0.4 0.2 0.5 -0.2 1 0 0 0'], &
                          Drv=[character(LL) :: '1 TABLE "rd_utest_speed.dat"', '2 CONSTANT 0.7'], t0=0.37_DbKi)
   if (allocated(error)) return
   call CheckPrimitivesFD(error, [character(LL) :: '1 REVOLUTE 2 0 2 1 0 0.1 0.7 -0.4 0 0 0', &
                                  '2 PRISMATIC 1 0 0.3 -1 0.6 0.2 0.3 1 0 0 0'], &
                          Drv=[character(LL) :: '1 CONSTANT -45', '2 TABLE "rd_utest_speed.dat"'], t0=0.37_DbKi)
end subroutine

!> Driven pendulum (revolute to ground, constant speed) and driven slider (prismatic to ground, speed ramp): the joint starts
!! at the drive speed, follows the prescribed coordinate, and the drive load is the one that balances gravity and inertia
subroutine test_drive_load(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   type(RD_InputType)           :: uArr(1)
   character(LL), allocatable   :: L(:)
   real(R8Ki), parameter        :: mass = 10.0_R8Ki, g = 9.81_R8Ki, acc = 2.0_R8Ki
   real(R8Ki)                   :: tol, th, ref(4), Om
   real(DbKi)                   :: t
   integer                      :: icase, n
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call SetConstants()
   Om = 30.0_R8Ki*D2R_D
   call WriteTable('rd_utest_ramp.dat', [character(LL) :: '0.0  0.0', '1.0  2.0'])
   do icase = 1, 2
      if (icase == 1) then
         ! CoG 1 m from the hinge along x, hinge axis y; inertia principal, so no gyroscopic moment about the hinge
         call BuildFile([character(LL) :: '1 "A" 0 0 0 10 1 0 0 0'], [character(LL) :: '1 2 3 4 0 0 0'], &
            [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, [character(LL) :: '1 REVOLUTE 0 1 0 0 0 0 1 0 0 0 0'], &
            NoRows, 0, [character(LL) :: '1 False False False'], NoRows, NoRows, &
            [character(LL) :: '"RDJ1DrvLd, RDJ1DrvPwr, RDJ1AngVel, RDJ1Ang"'], L, Drv=[character(LL) :: '1 CONSTANT 30'])
      else
         call BuildFile([character(LL) :: '1 "A" 0 0 0 10 0 0 0 0'], [character(LL) :: '1 2 3 4 0 0 0'], &
            [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, [character(LL) :: '1 PRISMATIC 0 1 0 0 0 0 0 1 0 0 0'], &
            NoRows, 0, [character(LL) :: '1 False False False'], NoRows, NoRows, &
            [character(LL) :: '"RDJ1DrvLd, RDJ1DrvPwr, RDJ1Vel, RDJ1Disp"'], L, Drv=[character(LL) :: '1 TABLE "rd_utest_ramp.dat"'])
      end if
      call InitModel(L, g, Md, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
      call RD_CopyInput(Md%u, uArr(1), MESH_NEWCOPY, ErrStat, ErrMsg)
      t = 0.0_DbKi
      do n = 0, 50
         if (n > 0) then
            call RD_UpdateStates(t, n, uArr, [t], Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%m, ErrStat, ErrMsg)
            call check(error, ErrStat < AbortErrLev, 'step: '//trim(ErrMsg)); if (allocated(error)) return
            t = t + Md%p%DT
         end if
         if (n /= 0 .and. n /= 50) cycle
         call RD_CalcOutput(t, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
         if (icase == 1) then
            th  = Om*t                                     ! drive load balances the gravity moment m g L cos(th) about y
            ref = [-mass*g*cos(th), -mass*g*cos(th)*Om, Om*R2D_D, th*R2D_D]
         else
            ref = [mass*(g + acc), mass*(g + acc)*acc*t, acc*t, 0.5_R8Ki*acc*t**2]
         end if
         tol = max(1.0e-8_R8Ki, 10.0_R8Ki*epsilon(1.0_ReKi))
         call check(error, maxval(abs(Md%y%WriteOutput(1:4) - ref)/max(abs(ref), 1.0_R8Ki)) < tol, 'case '// &
                    trim(Num2LStr(icase))//', t = '//trim(Num2LStr(t))//': outputs '//trim(Num2LStr(Md%y%WriteOutput(1)))// &
                    ', '//trim(Num2LStr(Md%y%WriteOutput(2)))//', '//trim(Num2LStr(Md%y%WriteOutput(3)))//', '// &
                    trim(Num2LStr(Md%y%WriteOutput(4))))
         if (allocated(error)) return
      end do
      call RD_DestroyInput(uArr(1), ErrStat, ErrMsg)
      call RD_End(Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   end do
end subroutine

!> Body DOF locks (P3 and P2 rows to ground) at nonzero initial angles, alone and with a joint
subroutine test_locks_vs_fd(error)
   type(error_type), allocatable, intent(out) :: error
   character(LL), parameter :: IC(2) = [character(LL) :: '1 0.1 -0.2 0.3 10 -25 40 0 0 0 0 0 0', &
                                                         '2 0 0 0 -5 15 -30 0 0 0 0 0 0']
   call CheckPrimitivesFD(error, NoRows, [character(LL) :: '1 False True False False True False', &
                                          '2 True False True True False True'], IC)
   if (allocated(error)) return
   ! Prismatic: start near a consistent pose (a far-off start can be projected onto the 180-deg branch, now rejected)
   call CheckPrimitivesFD(error, [character(LL) :: '1 PRISMATIC 1 2 1 0.2 -0.1 0.3 1 0.2 0 0 0'], &
                          [character(LL) :: '1 False False False True True True', '2 True True True True True False'], &
                          [character(LL) :: IC(1), '2 0 0 0 13 -22 35 0 0 0 0 0 0'])
end subroutine

!> G*V and gamma of all constraint rows vs finite differences along a constant-velocity motion, two-body model.
!! With drives, time advances with the motion (from t0), so the explicit time terms of nu and gamma are checked too.
subroutine CheckPrimitivesFD(error, Joints, DOFs, IC, Drv, t0)
   type(error_type), allocatable, intent(out) :: error
   character(LL),                 intent(in)  :: Joints(:)
   character(LL),       optional, intent(in)  :: DOFs(:), IC(:), Drv(:)
   real(DbKi),          optional, intent(in)  :: t0
   character(LL)                :: ICrows(2)
   type(RD_Model)               :: Md
   type(RD_ContinuousStateType) :: xt
   character(LL), allocatable   :: L(:)
   real(R8Ki), allocatable      :: Pp(:), Pm(:), P0(:), GV(:)
   real(R8Ki), parameter        :: h = 1.0e-4_R8Ki
   real(DbKi)                   :: t
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   ICrows = [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0', '2 0 0 0 0 0 0 0 0 0 0 0 0']
   if (present(IC)) ICrows = IC
   t = 0.0_DbKi
   if (present(t0)) t = t0
   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 1 0 0 5 1.5 -0.2 0.1 0'], &
      [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], ICrows, &
      NoRows, NoRows, Joints, &
      NoRows, 0, [character(LL) :: '1 False False False', '2 False False False'], NoRows, NoRows, NoRows, L, DOFs, Drv)
   call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return

   call SetGenericState(Md%p, Md%x)
   call RD_CopyContState(Md%x, xt, MESH_NEWCOPY, ErrStat, ErrMsg)
   allocate(GV(Md%p%NCnstr))
   ! G*V and gamma at the state
   call RD_BodyKin(Md%p, Md%x, Md%m); call RD_Constraints(t, Md%p, Md%x, Md%m)
   call RD_PackVel(Md%p, Md%x, Md%m%VVec)
   GV = matmul(Md%m%G, Md%m%VVec) - Md%m%Nu
   P0 = Md%m%Phi
   call Drift(Md%p, Md%x,  h, xt); call RD_BodyKin(Md%p, xt, Md%m); call RD_Constraints(t + h, Md%p, xt, Md%m); Pp = Md%m%Phi
   call Drift(Md%p, Md%x, -h, xt); call RD_BodyKin(Md%p, xt, Md%m); call RD_Constraints(t - h, Md%p, xt, Md%m); Pm = Md%m%Phi
   call RD_BodyKin(Md%p, Md%x, Md%m); call RD_Constraints(t, Md%p, Md%x, Md%m)
   ! dPhi/dt = G V - nu ;  d2Phi/dt2 = -gamma along a motion with constant v, w
   call check(error, RelErr((Pp - Pm)/(2*h), GV) < 1.0e-7_R8Ki, 'G*V vs FD, rel err '// &
              trim(Num2LStr(RelErr((Pp - Pm)/(2*h), GV)))); if (allocated(error)) return
   call check(error, RelErr((Pp - 2*P0 + Pm)/h**2, -Md%m%Gam) < 1.0e-5_R8Ki, 'gamma vs FD, rel err '// &
              trim(Num2LStr(RelErr((Pp - 2*P0 + Pm)/h**2, -Md%m%Gam))))
end subroutine

subroutine test_schur_vs_kkt(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki), allocatable      :: A(:,:), b(:)
   integer, allocatable         :: ipiv(:)
   integer                      :: n6, nc, k, info
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   external :: dgesv

   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 1 0 0 5 1.5 -0.2 0.1 0'], &
      [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0', '2 0 0 0 0 0 0 0 0 0 0 0 0'], &
      [character(LL) :: '1 0 0 0 -1 1 0 0 -1 100 200 300 1 2 3'], NoRows, &
      [character(LL) :: '1 REVOLUTE 1 2 1 0 0 0.3 1 0.2 0 0 0', '2 UNIVERSAL 0 1 0 0 0 0 0 1 0 1 0'], &
      [character(LL) :: '1 50 3 10'], 0, [character(LL) :: '1 False False False', '2 False False False'], &
      NoRows, NoRows, NoRows, L)
   call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   call check(error, Md%OtherSt%NActive == Md%p%NCnstr, 'no redundancy expected'); if (allocated(error)) return

   call SetGenericState(Md%p, Md%x)
   call RD_ComputeAcc(0.0_DbKi, Md%u, Md%p, Md%x, Md%OtherSt, Md%m, ErrStat, ErrMsg)
   n6 = 6*Md%p%NBody; nc = Md%p%NCnstr
   allocate(A(n6+nc, n6+nc), b(n6+nc), ipiv(n6+nc))
   A = 0.0_R8Ki
   do k = 1, Md%p%NBody
      A(6*k-5:6*k-3, 6*k-5:6*k-3) = Md%p%Mass(k)*RD_I33
      A(6*k-2:6*k, 6*k-2:6*k) = matmul(Md%m%R(:,:,k), matmul(Md%p%Jbar(:,:,k), transpose(Md%m%R(:,:,k))))
   end do
   A(1:n6, n6+1:) = transpose(Md%m%G)
   A(n6+1:, 1:n6) = Md%m%G
   b(1:n6) = Md%m%Q
   b(n6+1:) = Md%m%Gam          ! loose coupling: Baumgarte gains are zero
   call dgesv(n6+nc, 1, A, n6+nc, ipiv, b, n6+nc, info)
   call check(error, RelErr(Md%m%Acc, b(1:n6)) < 1.0e-10_R8Ki, 'accelerations vs KKT'); if (allocated(error)) return
   call check(error, RelErr(Md%m%Lam, b(n6+1:)) < 1.0e-9_R8Ki, 'multipliers vs KKT')
end subroutine

subroutine test_bushing(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki)                   :: Rc(3,3), T(3), W(3), V0(3), Jg(3,3), Ftot(3), Mtot(3)
   integer                      :: k
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 3 0 0 5 3.5 -0.2 0.1 0'], &
      [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0', '2 0 0 0 0 0 0 0 0 0 0 0 0'], &
      [character(LL) :: '1 1 1 0 0 2 2 0.5 0 1000 2000 3000 10 20 30'], NoRows, NoRows, NoRows, 0, &
      [character(LL) :: '1 False False False', '2 False False False'], NoRows, NoRows, NoRows, L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return

   ! 1) A common rigid motion of both bodies produces no bushing load (frame invariance)
   Rc = transpose(EulerConstructZYX([0.4_R8Ki, -0.3_R8Ki, 1.0_R8Ki]))
   T  = [0.5_R8Ki, -1.0_R8Ki, 2.0_R8Ki]; W = [0.3_R8Ki, -0.8_R8Ki, 1.2_R8Ki]; V0 = [1.0_R8Ki, 0.5_R8Ki, -0.2_R8Ki]
   do k = 1, 2
      Md%x%u(:,k)    = T + matmul(Rc, Md%p%rCoGRef(:,k)) - Md%p%rCoGRef(:,k)
      Md%x%quat(:,k) = RD_QuatFromRot(Rc)
      Md%x%w(:,k)    = W
      Md%x%v(:,k)    = V0 + RD_Cross(W, T + matmul(Rc, Md%p%rCoGRef(:,k)))
   end do
   call RD_BodyKin(Md%p, Md%x, Md%m)
   call RD_Loads(0.0_DbKi, Md%u, Md%p, Md%x, Md%OtherSt, Md%m)
   do k = 1, 2
      Jg = matmul(Md%m%R(:,:,k), matmul(Md%p%Jbar(:,:,k), transpose(Md%m%R(:,:,k))))
      call check(error, maxval(abs(Md%m%Q(6*k-5:6*k-3))) < 1.0e-9_R8Ki, 'rigid motion: no bushing force'); if (allocated(error)) return
      call check(error, maxval(abs(Md%m%Q(6*k-2:6*k) + RD_Cross(W, matmul(Jg, W)))) < 1.0e-9_R8Ki, &
                 'rigid motion: no bushing moment'); if (allocated(error)) return
   end do

   ! 2) General relative motion (w = 0, so no gyroscopic terms): the pair is momentum conserving
   call SetGenericState(Md%p, Md%x)
   Md%x%w = 0.0_R8Ki
   call RD_BodyKin(Md%p, Md%x, Md%m)
   call RD_Loads(0.0_DbKi, Md%u, Md%p, Md%x, Md%OtherSt, Md%m)
   Ftot = 0.0_R8Ki; Mtot = 0.0_R8Ki
   do k = 1, 2
      Ftot = Ftot + Md%m%Q(6*k-5:6*k-3)
      Mtot = Mtot + Md%m%Q(6*k-2:6*k) + RD_Cross(Md%m%rC(:,k), Md%m%Q(6*k-5:6*k-3))
   end do
   call check(error, maxval(abs(Md%m%Q)) > 1.0_R8Ki, 'bushing loads are nonzero'); if (allocated(error)) return
   call check(error, maxval(abs(Ftot)) < 1.0e-9_R8Ki*maxval(abs(Md%m%Q)), 'net force zero'); if (allocated(error)) return
   call check(error, maxval(abs(Mtot)) < 1.0e-9_R8Ki*maxval(abs(Md%m%Q)), 'net moment zero')
end subroutine

!> Prismatic spring-damper: with K only and no gravity, the spring power Q.V equals -dPE/dt (virtual-work consistency
!! of the pair applied at pB with the axis carried by Body1), and the pair has zero net force and moment.
subroutine test_prismatic_spring(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   type(RD_ContinuousStateType) :: xt
   character(LL), allocatable   :: L(:)
   real(R8Ki), parameter        :: h = 1.0e-5_R8Ki
   real(R8Ki)                   :: KE, PEp, PEm, Pw, Jg(3,3), Ftot(3), Mtot(3), Qs(12)
   integer                      :: k
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 1 0 0 5 1.5 -0.2 0.1 0'], &
      [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0', '2 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, &
      [character(LL) :: '1 PRISMATIC 1 2 1 0.2 -0.1 0.3 1 0.2 0 0 0'], [character(LL) :: '1 400 0 0.15'], 0, &
      [character(LL) :: '1 False False False', '2 False False False'], NoRows, NoRows, &
      [character(LL) :: '"RDJ1Disp, RDJ1Vel, RDJ1SpLd"'], L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   call check(error, trim(Md%InitOut%WriteOutputUnt(3)) == '(N)', 'J1SpLd units (N) for a prismatic joint'); if (allocated(error)) return

   ! A generic (off-manifold) state: spring loads only, plus gyroscopic terms that do no work
   call SetGenericState(Md%p, Md%x)
   call RD_BodyKin(Md%p, Md%x, Md%m)
   call RD_Loads(0.0_DbKi, Md%u, Md%p, Md%x, Md%OtherSt, Md%m)
   call check(error, abs(Md%m%JntSpLd(1)) > 1.0_R8Ki, 'spring load is nonzero'); if (allocated(error)) return
   do k = 1, 2
      Jg = matmul(Md%m%R(:,:,k), matmul(Md%p%Jbar(:,:,k), transpose(Md%m%R(:,:,k))))
      Qs(6*k-5:6*k-3) = Md%m%Q(6*k-5:6*k-3)
      Qs(6*k-2:6*k)   = Md%m%Q(6*k-2:6*k) + RD_Cross(Md%x%w(:,k), matmul(Jg, Md%x%w(:,k)))   ! remove the gyroscopic part
   end do
   call RD_PackVel(Md%p, Md%x, Md%m%VVec)
   Pw = dot_product(Qs, Md%m%VVec)
   call RD_CopyContState(Md%x, xt, MESH_NEWCOPY, ErrStat, ErrMsg)
   call Drift(Md%p, Md%x,  h, xt); call RD_BodyKin(Md%p, xt, Md%m); call RD_Loads(0.0_DbKi, Md%u, Md%p, xt, Md%OtherSt, Md%m)
   call RD_Energy(Md%p, xt, Md%m, KE, PEp)
   call Drift(Md%p, Md%x, -h, xt); call RD_BodyKin(Md%p, xt, Md%m); call RD_Loads(0.0_DbKi, Md%u, Md%p, xt, Md%OtherSt, Md%m)
   call RD_Energy(Md%p, xt, Md%m, KE, PEm)
   call check(error, abs(Pw + (PEp - PEm)/(2*h)) < 1.0e-6_R8Ki*abs(Pw), 'spring power vs -dPE/dt: '// &
              trim(Num2LStr(Pw))//' vs '//trim(Num2LStr(-(PEp - PEm)/(2*h)))); if (allocated(error)) return

   ! Net force and moment of the pair (about the origin) vanish
   Ftot = 0.0_R8Ki; Mtot = 0.0_R8Ki
   call RD_BodyKin(Md%p, Md%x, Md%m)
   do k = 1, 2
      Ftot = Ftot + Qs(6*k-5:6*k-3)
      Mtot = Mtot + Qs(6*k-2:6*k) + RD_Cross(Md%m%rC(:,k), Qs(6*k-5:6*k-3))
   end do
   call check(error, maxval(abs(Ftot)) < 1.0e-9_R8Ki*maxval(abs(Qs)), 'net force zero'); if (allocated(error)) return
   call check(error, maxval(abs(Mtot)) < 1.0e-9_R8Ki*maxval(abs(Qs)), 'net moment zero')
end subroutine

subroutine test_unwrap(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki)                   :: th, thd, h(3)
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile([character(LL) :: '1 "A" 0 0 0 10 0 0 0 0'], [character(LL) :: '1 1 2 3 0 0 0'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, &
      [character(LL) :: '1 REVOLUTE 0 1 0 0 0 0 0 1 0 0 0'], NoRows, 0, [character(LL) :: '1 False False False'], &
      NoRows, NoRows, NoRows, L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   Md%x%quat(:,1) = RD_QuatFromRot(RD_ExpSO3([0.0_R8Ki, 0.0_R8Ki, 3.5_R8Ki]))
   call RD_BodyKin(Md%p, Md%x, Md%m)
   call RD_RevAngle(Md%p%Joint(1), Md%x, Md%m, 3.0_R8Ki, th, thd, h)
   call check(error, abs(th - 3.5_R8Ki) < 1.0e-12_R8Ki, 'unwrapped past +pi'); if (allocated(error)) return
   call RD_RevAngle(Md%p%Joint(1), Md%x, Md%m, 0.0_R8Ki, th, thd, h)
   call check(error, abs(th - (3.5_R8Ki - TwoPi_D)) < 1.0e-12_R8Ki, 'nearest branch to 0'); if (allocated(error)) return
   call RD_RevAngle(Md%p%Joint(1), Md%x, Md%m, 3.0_R8Ki + 4.0_R8Ki*Pi_D, th, thd, h)
   call check(error, abs(th - (3.5_R8Ki + 4.0_R8Ki*Pi_D)) < 1.0e-12_R8Ki, 'multiple turns')
end subroutine

subroutine test_redetect(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   integer(IntKi)               :: nAct0
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   ! Pendulum hinged by two sphericals on the y axis: 6 rows, rank 5 (Theory 4.5)
   call BuildFile([character(LL) :: '1 "A" 0 0 0 30 0.4 0 -1 0'], [character(LL) :: '1 5 6 2 0.3 0.1 0'], &
      [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, &
      [character(LL) :: '1 SPHERICAL 1 0 0 -0.7 0 0 0 0 0 0 0', '2 SPHERICAL 1 0 0 0.9 0 0 0 0 0 0 0'], NoRows, 0, &
      [character(LL) :: '1 False False False'], NoRows, NoRows, NoRows, L)
   call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   nAct0 = Md%OtherSt%NActive
   call check(error, nAct0 == 5, 'rank 5 expected, got '//trim(Num2LStr(nAct0))); if (allocated(error)) return

   ! Make the active set stale (drop an independent row), then violate the constraints: re-detection must restore rank 5
   Md%OtherSt%NActive = 4
   Md%x%u(:,1) = Md%x%u(:,1) + [1.0e-3_R8Ki, 2.0e-3_R8Ki, -1.0e-3_R8Ki]
   call RD_UpdateOtherStates(0.0_DbKi, Md%p, Md%x, Md%OtherSt, Md%m, ErrStat, ErrMsg)
   call check(error, ErrStat == ErrID_Warn, 'a re-detection warning is expected'); if (allocated(error)) return
   call check(error, Md%OtherSt%NActive == 5, 'rank restored to 5')
end subroutine

subroutine test_reaction(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki), parameter        :: mass = 10.0_R8Ki, g = 9.81_R8Ki
   integer                      :: icase
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL)                :: jrow
   real(R8Ki)                   :: sgn, tolOut

   ! Pendulum hanging at rest. Reaction = load of Body1 on Body2 at the joint point, in Body1 axes (Theory 7.3).
   ! Cases 3-4: the same body hanging from a horizontal prismatic slide (axis x).
   do icase = 1, 4
      select case (icase)
      case (1); jrow = '1 REVOLUTE 0 1 0 0 0 0 1 0 0 0 0';  sgn =  1.0_R8Ki   ! ground on body: upward
      case (2); jrow = '1 REVOLUTE 1 0 0 0 0 0 1 0 0 0 0';  sgn = -1.0_R8Ki   ! body on ground: downward
      case (3); jrow = '1 PRISMATIC 0 1 0 0 0 1 0 0 0 0 0'; sgn =  1.0_R8Ki
      case (4); jrow = '1 PRISMATIC 1 0 0 0 0 1 0 0 0 0 0'; sgn = -1.0_R8Ki
      end select
      call BuildFile([character(LL) :: '1 "A" 0 0 0 10 0 0 -1 0'], [character(LL) :: '1 1 1 0.1 0 0 0'], &
         [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, [jrow], NoRows, 0, &
         [character(LL) :: '1 False False False'], NoRows, NoRows, &
         [character(LL) :: '"RDJ1Fx, RDJ1Fy, RDJ1Fz, RDJ1Mx, RDJ1My, RDJ1Mz"'], L)
      call InitModel(L, g, Md, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
      call RD_CalcOutput(0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
      ! WriteOutput is ReKi: in single-precision builds it resolves the load only to ~1e-7 relative
      tolOut = max(1.0e-9_R8Ki, 10.0_R8Ki*epsilon(1.0_ReKi))*mass*g
      call check(error, abs(Md%y%WriteOutput(3) - sgn*mass*g) < tolOut, 'J1Fz = '// &
                 trim(Num2LStr(Md%y%WriteOutput(3)))); if (allocated(error)) return
      call check(error, maxval(abs(Md%y%WriteOutput([1,2,4,5,6]))) < tolOut, 'other reaction components zero')
      if (allocated(error)) return
      call RD_End(Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   end do
end subroutine

subroutine test_projection(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   character(LL)                :: Jrows(2,2)
   integer                      :: icase
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   Jrows(:,1) = [character(LL) :: '1 REVOLUTE 1 2 1 0 0 0.3 1 0.2 0 0 0', '2 UNIVERSAL 0 1 0 0 0 0 0 1 0 1 0']
   Jrows(:,2) = [character(LL) :: '1 CYLINDRICAL 1 2 1 0 0 0.3 1 0.2 0 0 0', '2 PRISMATIC 0 1 0 0 0 0.5 -0.2 1 0 0 0']
   do icase = 1, 2
      call BuildFile( &
         [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 1 0 0 5 1.5 -0.2 0.1 0'], &
         [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], &
         [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0', '2 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, &
         Jrows(:,icase), NoRows, 0, [character(LL) :: '1 False False False', '2 False False False'], NoRows, NoRows, NoRows, L)
      call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
      ! Small drift off the manifold, then project
      Md%x%u(:,2) = Md%x%u(:,2) + [1.0e-4_R8Ki, -2.0e-4_R8Ki, 1.0e-4_R8Ki]
      Md%x%w(:,1) = Md%x%w(:,1) + [0.01_R8Ki, 0.02_R8Ki, -0.01_R8Ki]
      call RD_ProjectStates(0.0_DbKi, Md%p, Md%x, Md%OtherSt, Md%m, ErrStat, ErrMsg)
      call check(error, ErrStat < AbortErrLev, 'projection: '//trim(ErrMsg)); if (allocated(error)) return
      call RD_BodyKin(Md%p, Md%x, Md%m); call RD_Constraints(0.0_DbKi, Md%p, Md%x, Md%m)
      call RD_PackVel(Md%p, Md%x, Md%m%VVec)
      call check(error, maxval(abs(Md%m%Phi)) < 1.0e-10_R8Ki, 'positions on the manifold'); if (allocated(error)) return
      call check(error, maxval(abs(matmul(Md%m%G, Md%m%VVec) - Md%m%Nu)) < 1.0e-12_R8Ki, 'velocities on the manifold')
      if (allocated(error)) return
      call RD_End(Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   end do
end subroutine

subroutine test_input_jacobian(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   real(R8Ki), allocatable      :: dYdu(:,:), dXdu(:,:), dYduFD(:,:), dXduFD(:,:)
   real(R8Ki)                   :: tolJac, eX, eY
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 10 0.2 0.1 -0.5 0', '2 "B" 1 0 0 5 1.5 -0.2 0.1 0'], &
      [character(LL) :: '1 4 5 6 0.1 0.2 0.3', '2 1 2 1.5 0 0.1 0'], &
      [character(LL) :: '1 0 0 0 5 0 0 0.1 0 0 0 0 10', '2 0 0 0 0 0 0 0 0 0 0 0 0'], &
      [character(LL) :: '1 0 0 0 -1 1 0 0 -1 100 200 300 1 2 3'], NoRows, &
      [character(LL) :: '1 REVOLUTE 1 2 1 0 0 0.3 1 0.2 0 0 0'], [character(LL) :: '1 50 3 10'], 1, &
      [character(LL) :: '1 True False False', '2 True False False'], [character(LL) :: '1 2 2 0 0 True False False'], &
      [character(LL) :: '1 2 2 0.5 0'], [character(LL) :: '"RDB1TAxi, RDS1TAzi, RDS1Fspxb, RDJ1Fz, RDJ1Mx, RDKinEnergy"'], L)
   call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   call check(error, Md%InitOut%Vars%Nu == 18, 'three HD nodes x (force, moment)'); if (allocated(error)) return
   call RD_JacobianPInput(Md%InitOut%Vars, 0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg, &
                          dYdu=dYdu, dXdu=dXdu)
   call RD_JacobianPInputFD(Md%InitOut%Vars, 0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg, &
                            dYdu=dYduFD, dXdu=dXduFD)
   ! The model is affine in u, so central differences are exact up to round-off. The mesh inputs and
   ! outputs are ReKi, so in single-precision builds the FD Jacobians carry errors of ~epsilon(ReKi).
   tolJac = max(1.0e-9_R8Ki, 100.0_R8Ki*epsilon(1.0_ReKi))
   eX = maxval(abs(dXdu - dXduFD))/maxval(abs(dXduFD))
   eY = maxval(abs(dYdu - dYduFD))/maxval(abs(dYduFD))
   call check(error, eX < tolJac, 'dXdu analytical vs FD, rel err '//trim(Num2LStr(eX))); if (allocated(error)) return
   call check(error, eY < tolJac, 'dYdu analytical vs FD, rel err '//trim(Num2LStr(eY)))
end subroutine

!> Linearization kinematics of a spinning body. A torque-free body with isotropic inertia keeps w constant, so
!! Drift is its exact motion. Perturb the orientation (and the angular velocity) with the glue's own convention
!! (MV_Perturb), let both the reference and the perturbed state drift, measure the rate of the orientation
!! difference with MV_ComputeDiff, and compare it with the orientation rows of dXdx. This needs
!! A(eps,eps) = skew(w0): finite differences of dxdt alone give zero there.
subroutine test_spin_kinematics(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   type(RD_ContinuousStateType) :: xp, xt
   type(ModVarType)             :: VarP
   real(R8Ki), allocatable      :: dXdx(:,:), a0(:), ap(:), aPos(:), aNeg(:), dP(:), dN(:)
   real(R8Ki), parameter        :: h = 1.0e-4_R8Ki, del = 1.0e-6_R8Ki
   real(R8Ki)                   :: rate(3), pred(3), e, eMax, wNorm
   integer(IntKi)               :: iV, iE, iCol, j, k, ErrStat
   character(ErrMsgLen)         :: ErrMsg

   call BuildFile( &
      [character(LL) :: '1 "A" 0 0 0 2 0 0 0 0'], [character(LL) :: '1 0.5 0.5 0.5 0 0 0'], &
      [character(LL) :: '1 0 0 0 10 -20 30 0 0 0 40 -60 25'], NoRows, NoRows, NoRows, NoRows, 0, &
      [character(LL) :: '1 False False False'], NoRows, NoRows, [character(LL) :: '"RDB1RVxi"'], L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'init: '//trim(ErrMsg)); if (allocated(error)) return
   wNorm = TwoNorm(Md%x%w(:,1))
   call check(error, wNorm > 1.0_R8Ki, 'initial spin not applied'); if (allocated(error)) return

   call RD_JacobianPContState(Md%InitOut%Vars, 0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, &
                              ErrStat, ErrMsg, dXdx=dXdx)
   call check(error, ErrStat < AbortErrLev, 'dXdx: '//trim(ErrMsg)); if (allocated(error)) return

   associate (Vars => Md%InitOut%Vars)
      allocate(a0(Vars%Nx), ap(Vars%Nx), aPos(Vars%Nx), aNeg(Vars%Nx), dP(Vars%Nx), dN(Vars%Nx))
      call RD_CopyContState(Md%x, xp, MESH_NEWCOPY, ErrStat, ErrMsg)
      call RD_CopyContState(Md%x, xt, MESH_NEWCOPY, ErrStat, ErrMsg)
      call RD_VarsPackContState(Vars, Md%x, a0)
      iE = 0
      eMax = 0.0_R8Ki
      do iV = 1, size(Vars%x)
         if (Vars%x(iV)%Field == FieldOrientation) iE = Vars%x(iV)%iLoc(1)
         if (Vars%x(iV)%Field /= FieldOrientation .and. Vars%x(iV)%Field /= FieldAngularVel) cycle
         VarP = Vars%x(iV)
         VarP%Perturb = del
         do j = 1, 3
            iCol = Vars%x(iV)%iLoc(1) + j - 1
            call MV_Perturb(VarP, j, 1, a0, ap)
            call RD_VarsUnpackContState(Vars, ap, xp)
            ! Orientation difference (perturbed vs reference) after drifting both by +h and by -h
            do k = 1, 2
               call Drift(Md%p, xp, merge(h, -h, k == 1), xt); call RD_VarsPackContState(Vars, xt, aPos)
               call Drift(Md%p, Md%x, merge(h, -h, k == 1), xt); call RD_VarsPackContState(Vars, xt, aNeg)
               if (k == 1) then
                  call MV_ComputeDiff(Vars%x, aPos, aNeg, dP)
               else
                  call MV_ComputeDiff(Vars%x, aPos, aNeg, dN)
               end if
            end do
            rate = (dP(iE:iE+2) - dN(iE:iE+2))/(2.0_R8Ki*h)
            pred = dXdx(iE:iE+2, iCol)*del
            e = maxval(abs(rate - pred))/(del*max(wNorm, 1.0_R8Ki))
            eMax = max(eMax, e)
         end do
      end do
   end associate
   call check(error, iE > 0, 'orientation variable not found'); if (allocated(error)) return
   call check(error, eMax < 1.0e-5_R8Ki, 'orientation rows of dXdx vs drifted perturbation, rel err '//trim(Num2LStr(eMax)))
end subroutine

!> Output channel names carry the "RD" prefix (no clashes with e.g. HydroDyn's B<n>Roll). Prefixed names, with or
!! without a sign, are accepted in any case; an unprefixed name is rejected with a hint.
subroutine test_channel_prefix(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md, Md2
   character(LL), allocatable   :: L(:)
   real(R8Ki)                   :: wx
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL), parameter     :: Body(1) = [character(LL) :: '1 "A" 0 0 0 2 0 0 0 0'], &
                                   Inert(1) = [character(LL) :: '1 0.5 0.5 0.5 0 0 0'], &
                                   IC(1) = [character(LL) :: '1 0 0 0 0 0 0 0 0 0 40 0 0'], &
                                   Cpl(1) = [character(LL) :: '1 False False False']

   call BuildFile(Body, Inert, IC, NoRows, NoRows, NoRows, NoRows, 0, Cpl, NoRows, NoRows, &
                  [character(LL) :: '"RDB1RVxi, -RDB1RVxi, rdKinEnergy"'], L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'prefixed names: '//trim(ErrMsg)); if (allocated(error)) return
   call RD_CalcOutput(0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'CalcOutput: '//trim(ErrMsg)); if (allocated(error)) return
   wx = 40.0_R8Ki
   call check(error, abs(Md%y%WriteOutput(1) - wx) < 1.0e-4_R8Ki*wx, 'RDB1RVxi value'); if (allocated(error)) return
   call check(error, abs(Md%y%WriteOutput(2) + wx) < 1.0e-4_R8Ki*wx, '-RDB1RVxi sign'); if (allocated(error)) return

   call BuildFile(Body, Inert, IC, NoRows, NoRows, NoRows, NoRows, 0, Cpl, NoRows, NoRows, &
                  [character(LL) :: '"B1RVxi"'], L)
   call InitModel(L, 0.0_R8Ki, Md2, ErrStat, ErrMsg)
   call check(error, ErrStat >= AbortErrLev, 'unprefixed name B1RVxi was accepted'); if (allocated(error)) return
   call check(error, index(ErrMsg, 'RDB1RVxi') > 0, 'hint missing from: '//trim(ErrMsg))
end subroutine

!> Sensor channels refer to the sensor ID, not the row: two sensors with IDs 7 and 3 (in that row order) on a body
!! spinning about x give the velocities w x r of their own points; RDS1 (a row number, not an ID) and duplicate IDs are
!! rejected
subroutine test_sensor_ids(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md, Md2, Md3
   character(LL), allocatable   :: L(:)
   real(R8Ki)                   :: w
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL), parameter     :: Body(1) = [character(LL) :: '1 "A" 0 0 0 2 0 0 0 0'], &
                                   Inert(1) = [character(LL) :: '1 0.5 0.5 0.5 0 0 0'], &
                                   IC(1) = [character(LL) :: '1 0 0 0 0 0 0 0 0 0 40 0 0'], &
                                   Cpl(1) = [character(LL) :: '1 False False False'], &
                                   Sns(2) = [character(LL) :: '7 1 0 1 0', '3 1 0 0 1']

   call BuildFile(Body, Inert, IC, NoRows, NoRows, NoRows, NoRows, 0, Cpl, NoRows, Sns, &
                  [character(LL) :: '"RDS7TVzi, RDS3TVyi"'], L)
   call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'sensor IDs 7 and 3: '//trim(ErrMsg)); if (allocated(error)) return
   call RD_CalcOutput(0.0_DbKi, Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   call check(error, ErrStat < AbortErrLev, 'CalcOutput: '//trim(ErrMsg)); if (allocated(error)) return
   w = 40.0_R8Ki*D2R_D
   call check(error, abs(Md%y%WriteOutput(1) - w) < 1.0e-4_R8Ki*w, 'RDS7TVzi (point 0,1,0)'); if (allocated(error)) return
   call check(error, abs(Md%y%WriteOutput(2) + w) < 1.0e-4_R8Ki*w, 'RDS3TVyi (point 0,0,1)'); if (allocated(error)) return

   call BuildFile(Body, Inert, IC, NoRows, NoRows, NoRows, NoRows, 0, Cpl, NoRows, Sns, [character(LL) :: '"RDS1TVzi"'], L)
   call InitModel(L, 0.0_R8Ki, Md2, ErrStat, ErrMsg)
   call check(error, ErrStat >= AbortErrLev, 'RDS1TVzi accepted although no sensor has ID 1'); if (allocated(error)) return

   call BuildFile(Body, Inert, IC, NoRows, NoRows, NoRows, NoRows, 0, Cpl, NoRows, &
                  [character(LL) :: '7 1 0 1 0', '7 1 0 0 1'], [character(LL) :: '"RDS7TVzi"'], L)
   call InitModel(L, 0.0_R8Ki, Md3, ErrStat, ErrMsg)
   call check(error, ErrStat >= AbortErrLev, 'duplicate sensor IDs accepted'); if (allocated(error)) return
   call check(error, index(ErrMsg, 'used more than once') > 0, 'duplicate-ID message: '//trim(ErrMsg))
end subroutine

!> Initial conditions that put Body2 on the 180-deg branch of the joint equations are rejected; a joint rotation that
!! the joint allows (revolute turned 180 deg about its axis) and a flipped universal cross are accepted
subroutine test_joint_branch(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model), allocatable  :: Md(:)
   character(LL), allocatable   :: L(:)
   integer                      :: k
   character(LL)                :: ICrow(1), JntRow(1)
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL), parameter     :: Body(1) = [character(LL) :: '1 "A" 0 0 0 2 0 0 0 0'], &
                                   Inert(1) = [character(LL) :: '1 0.5 0.6 0.7 0 0 0'], &
                                   Cpl(1) = [character(LL) :: '1 False False False']
   ! Joint to ground at the body reference point, initial Euler angles (roll, pitch, yaw), expected message ('' = accepted)
   character(LL), parameter     :: Jnt(6) = [character(LL) :: '1 REVOLUTE 0 1 0 0 0 0 0 1 0 0 0', &
                                             '1 REVOLUTE 0 1 0 0 0 0 0 1 0 0 0', &
                                             '1 FIXED 0 1 0 0 0 0 0 0 0 0 0', &
                                             '1 PRISMATIC 0 1 0 0 0 0 0 1 0 0 0', &
                                             '1 CYLINDRICAL 0 1 0 0 0 0 0 1 0 0 0', &
                                             '1 UNIVERSAL 0 1 0 0 0 1 0 0 0 1 0']
   character(LL), parameter     :: Ang(6) = [character(LL) :: '180 0 0', '0 0 180', '180 0 0', '0 0 180', '0 180 0', &
                                             '180 0 0']
   character(LL), parameter     :: Msg(6) = [character(LL) :: 'Ax1 of Body2 points opposite', '', &
                                             'the y axis of Body2 points opposite', &
                                             'a direction normal to Ax1 of Body2 points opposite', &
                                             'Ax1 of Body2 points opposite', '']

   allocate(Md(size(Jnt)))
   do k = 1, size(Jnt)
      ICrow(1)  = '1 0 0 0 '//trim(Ang(k))//' 0 0 0 0 0 0'
      JntRow(1) = Jnt(k)
      call BuildFile(Body, Inert, ICrow, NoRows, NoRows, JntRow, NoRows, 0, Cpl, NoRows, NoRows, NoRows, L)
      call InitModel(L, 0.0_R8Ki, Md(k), ErrStat, ErrMsg)
      if (len_trim(Msg(k)) == 0) then
         call check(error, ErrStat < AbortErrLev, 'case '//trim(Num2LStr(k))//' rejected: '//trim(ErrMsg))
      else
         call check(error, ErrStat >= AbortErrLev .and. index(ErrMsg, trim(Msg(k))) > 0, &
                    'case '//trim(Num2LStr(k))//' not rejected as expected: '//trim(ErrMsg))
      end if
      if (allocated(error)) return
   end do
end subroutine

!> Bushing, axial spring, coupling marker and sensor IDs must be positive and unique; distinct positive IDs are accepted
subroutine test_element_ids(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   integer                      :: k
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL), parameter     :: Body(1) = [character(LL) :: '1 "A" 0 0 0 2 0 0 0 0'], &
                                   Inert(1) = [character(LL) :: '1 0.5 0.5 0.5 0 0 0'], &
                                   IC(1) = [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], &
                                   Cpl(1) = [character(LL) :: '1 False False False']
   character(LL)                :: Bsh(2), Axl(2), Mrk(2), Sns(1)
   character(LL), parameter     :: What(6) = [character(LL) :: 'Bushing ID 4', 'Axial spring ID 4', &
                                              'Coupling marker ID 4', 'Bushing ID 0', 'Coupling marker ID -2', 'Sensor ID 0']
   character(LL), parameter     :: Why(6)  = [character(LL) :: 'is used more than once', 'is used more than once', &
                                              'is used more than once', 'must be positive', 'must be positive', &
                                              'must be positive']

   ! 0: all IDs distinct and positive; 1-3: a duplicate ID in the bushings, axial springs or markers;
   ! 4-6: a bushing ID of 0, a marker ID of -2, a sensor ID of 0
   do k = 0, 6
      Bsh = [character(LL) :: '4 0 0 0 0 1 0 0 0 1000 1000 1000 10 10 10', '5 0 1 0 0 1 1 0 0 1000 1000 1000 10 10 10']
      Axl = [character(LL) :: '4 0 0 0 1 1 0 0 0 1000 10 -1 False', '5 0 1 0 1 1 1 0 0 1000 10 -1 False']
      Mrk = [character(LL) :: '4 1 0 0 -1 False False False', '5 1 0 0 1 False False False']
      if (k == 1) Bsh(2)(1:1) = '4'
      if (k == 2) Axl(2)(1:1) = '4'
      Sns = [character(LL) :: '1 1 0 0 1']
      if (k == 3) Mrk(2)(1:1) = '4'
      if (k == 4) Bsh(1)(1:1) = '0'
      if (k == 5) Mrk(1) = '-2 1 0 0 -1 False False False'
      if (k == 6) Sns(1)(1:1) = '0'
      call BuildFile(Body, Inert, IC, Bsh, Axl, NoRows, NoRows, 0, Cpl, Mrk, Sns, NoRows, L)
      call InitModel(L, 0.0_R8Ki, Md, ErrStat, ErrMsg)
      if (k == 0) then
         call check(error, ErrStat < AbortErrLev, 'distinct IDs: '//trim(ErrMsg)); if (allocated(error)) return
      else
         call check(error, ErrStat >= AbortErrLev, 'duplicate '//trim(What(k))//' accepted'); if (allocated(error)) return
         call check(error, index(ErrMsg, trim(What(k))//' '//trim(Why(k))) > 0, &
                    'duplicate-ID message: '//trim(ErrMsg)); if (allocated(error)) return
      end if
      call RD_End(Md%u, Md%p, Md%x, Md%xd, Md%z, Md%OtherSt, Md%y, Md%m, ErrStat, ErrMsg)
   end do
end subroutine

!> Drive Mode keywords: CONSTANT takes a value and TABLE a file; a mismatched value, the old SPEED keyword and an unknown
!! keyword are rejected with a message that names the valid modes
subroutine test_drive_modes(error)
   type(error_type), allocatable, intent(out) :: error
   type(RD_Model)               :: Md
   character(LL), allocatable   :: L(:)
   integer                      :: k
   integer(IntKi)               :: ErrStat
   character(ErrMsgLen)         :: ErrMsg
   character(LL), parameter     :: Rows(5) = [character(LL) :: '1 CONSTANT 30', '1 CONSTANT "rd_utest_ramp.dat"', &
                                              '1 TABLE 30', '1 SPEED 30', '1 control 30']
   character(LL), parameter     :: Hint(5) = [character(LL) :: '', 'Mode TABLE', 'Mode CONSTANT', 'CONSTANT and TABLE', &
                                              'CONSTANT and TABLE']

   call SetConstants()
   call WriteTable('rd_utest_ramp.dat', [character(LL) :: '0.0  0.0', '1.0  2.0'])
   do k = 1, size(Rows)
      call BuildFile([character(LL) :: '1 "A" 0 0 0 10 1 0 0 0'], [character(LL) :: '1 2 3 4 0 0 0'], &
         [character(LL) :: '1 0 0 0 0 0 0 0 0 0 0 0 0'], NoRows, NoRows, [character(LL) :: '1 REVOLUTE 0 1 0 0 0 0 1 0 0 0 0'], &
         NoRows, 0, [character(LL) :: '1 False False False'], NoRows, NoRows, [character(LL) :: '"RDJ1AngVel"'], L, &
         Drv=[character(LL) :: Rows(k)])
      call InitModel(L, 9.81_R8Ki, Md, ErrStat, ErrMsg)
      if (k == 1) then
         call check(error, ErrStat < AbortErrLev, trim(Rows(k))//': '//trim(ErrMsg)); if (allocated(error)) return
      else
         call check(error, ErrStat >= AbortErrLev, trim(Rows(k))//' was accepted'); if (allocated(error)) return
         call check(error, index(ErrMsg, trim(Hint(k))) > 0, trim(Rows(k))//': hint missing from: '//trim(ErrMsg))
         if (allocated(error)) return
      end if
   end do
end subroutine

end module test_RD
