!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of AWAE.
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
module test_awae_activeregion

! Unit tests for ComputeActiveRegionBounds: the low-res region read by partial AMReX reads.
!
! Low-res grid: 21 x 11 x 5 points, origin (0,0,0), spacing 10 m. Eight chunks, 4 in X by 2 in Y (1-based,
! inclusive, adjacent chunks share a boundary point):
!    X: [1,6] [6,11] [11,16] [16,21]     Y: [1,6] [6,11]
! Chunk c = iX + 4*(iY-1). Windowed-jinc meander (C_ScaleDiam = 0.5*C_Meander*2.23313 > C_Meander/2), so the
! sampling-disk radius is R = C_ScaleDiam*D_wake.

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE, only: ComputeActiveRegionBounds
use AWAE_Types
use NWTC_Library

implicit none
private
public :: test_awae_activeregion_suite

real(ReKi), parameter :: C_Meander   = 1.9_ReKi
real(ReKi), parameter :: C_ScaleDiam = 0.5_ReKi*C_Meander*2.23313_ReKi

contains

subroutine test_awae_activeregion_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("init_step_reads_full_domain", test_init_full), &
               new_unittest("no_chunk_active_reads_full_domain", test_none_active), &
               new_unittest("all_chunks_active_read_full_domain", test_all_active), &
               new_unittest("active_chunk_plus_margin", test_chunk_only), &
               new_unittest("sampling_disk_beyond_chunks", test_disk_beyond_chunks), &
               new_unittest("plane_outside_domain_clamped", test_plane_outside) &
               ]
end subroutine

! Grid, chunks and one turbine with room for one plane; no chunk active, no planes
subroutine setup(p, u, m)
   type(AWAE_ParameterType), intent(out) :: p
   type(AWAE_InputType),     intent(out) :: u
   type(AWAE_MiscVarType),   intent(out) :: m
   integer(IntKi), parameter :: xs(2,4) = reshape([1,6, 6,11, 11,16, 16,21], [2,4])
   integer(IntKi), parameter :: ys(2,2) = reshape([1,6, 6,11], [2,2])
   integer(IntKi) :: iX, iY, c

   p%LowRes%nXYZ = [21, 11, 5]
   p%LowRes%oXYZ = 0.0_ReKi
   p%LowRes%dXYZ = 10.0_ReKi
   allocate(p%LowRes%WakeChunks(8))
   do iY = 1, 2
      do iX = 1, 4
         c = iX + 4*(iY-1)
         p%LowRes%WakeChunks(c)%iSubGridX = xs(:,iX)
         p%LowRes%WakeChunks(c)%iSubGridY = ys(:,iY)
         p%LowRes%WakeChunks(c)%iSubGridZ = [1, 5]
      end do
   end do
   p%NumTurbines = 1
   p%C_Meander   = C_Meander
   p%C_ScaleDiam = C_ScaleDiam

   allocate(u%NumPlanes(1));         u%NumPlanes = 0.0_ReKi
   allocate(u%p_plane(3,0:0,1));     u%p_plane   = 0.0_ReKi
   allocate(u%D_wake(0:0,1));        u%D_wake    = 0.0_ReKi

   allocate(m%LowResChunkHasWake(8)); m%LowResChunkHasWake = .false.
end subroutine

! Expected region (0-based X and Y bounds; Z always full)
subroutine check_region(error, m, ReadFull, lo, hi)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_MiscVarType),        intent(in)  :: m
   logical,                       intent(in)  :: ReadFull
   integer(IntKi),                intent(in)  :: lo(2), hi(2)
   call check(error, m%ReadFullDomain .eqv. ReadFull, "ReadFullDomain"); if (allocated(error)) return
   call check(error, m%ActiveLo(1), lo(1), "ActiveLo(1) (X)"); if (allocated(error)) return
   call check(error, m%ActiveLo(2), lo(2), "ActiveLo(2) (Y)"); if (allocated(error)) return
   call check(error, m%ActiveHi(1), hi(1), "ActiveHi(1) (X)"); if (allocated(error)) return
   call check(error, m%ActiveHi(2), hi(2), "ActiveHi(2) (Y)"); if (allocated(error)) return
   call check(error, m%ActiveLo(3), 0,     "ActiveLo(3) (Z) must be the bottom of the domain"); if (allocated(error)) return
   call check(error, m%ActiveHi(3), 4,     "ActiveHi(3) (Z) must be the top of the domain")
end subroutine

! n = 0 (AWAE_Init): full domain even if chunks are active
subroutine test_init_full(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(2) = .true.
   call ComputeActiveRegionBounds(0, p, u, m)
   call check_region(error, m, .true., [0,0], [20,10])
end subroutine

subroutine test_none_active(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   call ComputeActiveRegionBounds(5, p, u, m)
   call check_region(error, m, .true., [0,0], [20,10])
end subroutine

subroutine test_all_active(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake = .true.
   call ComputeActiveRegionBounds(5, p, u, m)
   call check_region(error, m, .true., [0,0], [20,10])
end subroutine

! Chunk (iX=2, iY=1): X points 6-11, Y 1-6 (1-based) -> 0-based X 5-10, Y 0-5; plus one cell -> X 4-11, Y 0-6
subroutine test_chunk_only(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(2) = .true.
   call ComputeActiveRegionBounds(5, p, u, m)
   call check_region(error, m, .false., [4,0], [11,6])
end subroutine

! Chunk (2,1) plus a plane at (75, 20) with D_wake = 20 m: R = C_ScaleDiam*20 = 42.43 m
!   X: floor((75-42.43)/10) = 3,  ceiling((75+42.43)/10) = 12 -> with chunk X 5-10: 3-12, plus one cell: 2-13
!   Y: floor((20-42.43)/10) = -3, ceiling((20+42.43)/10) = 7  -> with chunk Y 0-5: -3-7, plus one cell, clamped: 0-8
subroutine test_disk_beyond_chunks(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(2) = .true.
   u%NumPlanes(1)   = 1.0_ReKi
   u%p_plane(:,0,1) = [75.0_ReKi, 20.0_ReKi, 20.0_ReKi]
   u%D_wake(0,1)    = 20.0_ReKi
   call ComputeActiveRegionBounds(5, p, u, m)
   call check_region(error, m, .false., [2,0], [13,8])
end subroutine

! Chunk (4,2): 0-based X 15-20, Y 5-10. A plane beyond the +X end of the domain at (500, 50), D_wake = 10 m
! (R = 21.2 m): X 47-53 -> combined 15-53, plus one cell, clamped: 14-20; Y 2-8 -> combined 2-10 -> 1-10
subroutine test_plane_outside(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(8) = .true.
   u%NumPlanes(1)   = 1.0_ReKi
   u%p_plane(:,0,1) = [500.0_ReKi, 50.0_ReKi, 20.0_ReKi]
   u%D_wake(0,1)    = 10.0_ReKi
   call ComputeActiveRegionBounds(5, p, u, m)
   call check_region(error, m, .false., [14,1], [20,10])
end subroutine

end module
