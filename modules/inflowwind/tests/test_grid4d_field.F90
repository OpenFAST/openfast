!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of InflowWind.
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
module test_grid4d_field

use testdrive, only: new_unittest, unittest_type, error_type, check
use IfW_FlowField
use IfW_FlowField_Types
use NWTC_Library

implicit none
private
public :: test_grid4d_field_suite

contains

!> Collect all exported unit tests
subroutine test_grid4d_field_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("test_grid4d_long_run_time_window", test_grid4d_long_run_time_window) &
               ]
end subroutine

!> Uses a Grid4D field the way FAST.Farm uses the high-resolution wind of each turbine (#3349).
!! At every low-resolution step FAST.Farm moves the time window of the field with
!! FWrap_SetWindTStart (TimeStart = t - DT_High), and the turbine then asks for the wind at
!! times up to t + DT_Low, which is the last time slice of the window. If TimeStart is stored
!! with less precision than the simulation time, its rounding error grows with t. In a
!! single-precision build it passes the tolerance at the last slice once t passes 2048 s
!! (DT_High = 0.1 s), and the query fails with "Outside the grid bounds".
!! The U component of the field is the time-slice index, so the test also checks that the
!! correct slices are interpolated at each time.
subroutine test_grid4d_long_run_time_window(error)
   type(error_type), allocatable, intent(out) :: error

   real(DbKi), parameter     :: DT_LOW = 1.0_DbKi
   real(DbKi), parameter     :: DT_HIGH = 0.1_DbKi
   real(DbKi), parameter     :: TMAX = 6500.0_DbKi
   integer(IntKi), parameter :: N_HIGH_LOW = 10      ! DT_LOW/DT_HIGH

   type(FlowFieldType)       :: FF
   real(ReKi), allocatable   :: Position(:, :), VelUVW(:, :), AccelUVW(:, :)
   integer(IntKi)            :: it, j, k, NumSteps
   integer(IntKi)            :: TmpErrStat
   character(ErrMsgLen)      :: TmpErrMsg
   real(DbKi)                :: t, QueryTime
   real(ReKi)                :: Expected

   ! Build a Grid4D field as FAST.Farm does: 2x2x2 points in space and N_HIGH_LOW+2 slices in
   ! time (one slice at t-DT_High, then t to t+DT_Low). The time step is passed through a ReKi
   ! variable (FAST_ExternInitType%windGrid_delta) before it is stored.
   FF%FieldType = Grid4D_FieldType
   FF%RotateWindBox = .false.
   FF%Grid4D%n = [2, 2, 2, N_HIGH_LOW + 2]
   FF%Grid4D%delta(1:3) = 10.0_DbKi
   FF%Grid4D%delta(4) = real(real(DT_HIGH, ReKi), DbKi)
   FF%Grid4D%pZero = 0.0_ReKi
   FF%Grid4D%RefHeight = 5.0_ReKi

   ! zero-based indices, as AWAE allocates Vdist_High
   allocate (FF%Grid4D%Vel(3, 0:1, 0:1, 0:1, 0:FF%Grid4D%n(4) - 1))
   FF%Grid4D%Vel = 0.0_SiKi
   do it = 0, FF%Grid4D%n(4) - 1
      FF%Grid4D%Vel(1, :, :, :, it) = real(it, SiKi)
   end do

   allocate (Position(3, 1), VelUVW(3, 1))
   Position(:, 1) = [5.0_ReKi, 5.0_ReKi, 5.0_ReKi]

   NumSteps = nint(TMAX/DT_LOW)
   do k = 0, NumSteps
      t = real(k, DbKi)*DT_LOW

      ! same as FWrap_SetWindTStart
      FF%Grid4D%TimeStart = t - FF%Grid4D%delta(4)

      ! every high-resolution time in the window, including both ends
      do j = -1, N_HIGH_LOW
         QueryTime = t + real(j, DbKi)*DT_HIGH
         Expected = real(j + 1, ReKi)

         call IfW_FlowField_GetVelAcc(FF, 1, QueryTime, Position, VelUVW, AccelUVW, TmpErrStat, TmpErrMsg)
         call check(error, TmpErrStat, ErrID_None, message='Grid4D query at T = '//trim(Num2LStr(QueryTime))// &
                    ' s with TimeStart = '//trim(Num2LStr(FF%Grid4D%TimeStart))//' s: '//trim(TmpErrMsg))
         if (allocated(error)) return

         call check(error, VelUVW(1, 1), Expected, thr=5.0e-3_ReKi, message='Wrong time slice at T = '// &
                    trim(Num2LStr(QueryTime))//' s')
         if (allocated(error)) return
      end do
   end do

end subroutine

end module
