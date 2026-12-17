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
module test_awae_readmask

! Unit tests for ComputeReadMask: the low-res X-Y cells read by partial AMReX reads.
!
! Low-res grid: 21 x 11 x 5 points, origin (0,0,0), spacing 10 m. Eight chunks, 4 in X by 2 in Y (1-based,
! inclusive, adjacent chunks share a boundary point):
!    X: [1,6] [6,11] [11,16] [16,21]     Y: [1,6] [6,11]
! Chunk c = iX + 4*(iY-1). Windowed-jinc meander (C_ScaleDiam = 0.5*C_Meander*2.23313 > C_Meander/2), so the
! sampling-disk half-width is R = C_ScaleDiam*D_wake. Masks are (0:20, 0:10).

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE, only: ComputeReadMask, OutPtStencil
use AWAE_Types
use NWTC_Library

implicit none
private
public :: test_awae_readmask_suite

real(ReKi), parameter :: C_Meander   = 1.9_ReKi
real(ReKi), parameter :: C_ScaleDiam = 0.5_ReKi*C_Meander*2.23313_ReKi

contains

subroutine test_awae_readmask_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("no_chunk_active_reads_full_domain", test_none_active), &
               new_unittest("all_chunks_active_read_full_domain", test_all_active), &
               new_unittest("active_chunk_plus_margin", test_chunk_only), &
               new_unittest("separate_chunks_skip_the_gap", test_separate_chunks), &
               new_unittest("sampling_disk_beyond_chunks", test_disk_beyond_chunks), &
               new_unittest("plane_outside_domain_marks_nothing", test_plane_outside), &
               new_unittest("output_point_stencil_is_read", test_output_point), &
               new_unittest("output_point_stencil_clipped_to_grid", test_output_point_stencil) &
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

! Expected mask: cells inside any of the nRect rectangles rects(:,k) = [xlo, ylo, xhi, yhi] (0-based) are 1, others 0
subroutine check_mask(error, m, ReadFull, rects)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_MiscVarType),        intent(in)  :: m
   logical,                       intent(in)  :: ReadFull
   integer(IntKi),                intent(in)  :: rects(:,:)
   integer(IntKi) :: ix, iy, k, expected
   call check(error, m%ReadFullDomain .eqv. ReadFull, "ReadFullDomain"); if (allocated(error)) return
   call check(error, allocated(m%ReadMask), "ReadMask allocated"); if (allocated(error)) return
   call check(error, all(lbound(m%ReadMask) == [0,0]) .and. all(ubound(m%ReadMask) == [20,10]), &
              "ReadMask must be (0:20, 0:10)"); if (allocated(error)) return
   do iy = 0, 10
      do ix = 0, 20
         expected = 0
         do k = 1, size(rects,2)
            if (ix >= rects(1,k) .and. iy >= rects(2,k) .and. ix <= rects(3,k) .and. iy <= rects(4,k)) expected = 1
         end do
         call check(error, m%ReadMask(ix,iy), expected, &
                    "ReadMask("//trim(Num2LStr(ix))//","//trim(Num2LStr(iy))//")")
         if (allocated(error)) return
      end do
   end do
end subroutine

subroutine test_none_active(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .true., reshape([0,0,20,10], [4,1]))
end subroutine

subroutine test_all_active(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake = .true.
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .true., reshape([0,0,20,10], [4,1]))
end subroutine

! Chunk (iX=2, iY=1): X points 6-11, Y 1-6 (1-based) -> 0-based X 5-10, Y 0-5; plus one cell -> X 4-11, Y 0-6
subroutine test_chunk_only(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(2) = .true.
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .false., reshape([4,0,11,6], [4,1]))
end subroutine

! Chunks (1,1) and (4,2), at opposite corners: each is marked with its margin, and the cells between them are not.
! (1,1): X 0-5, Y 0-5 -> X 0-6, Y 0-6.  (4,2): X 15-20, Y 5-10 -> X 14-20, Y 4-10.
subroutine test_separate_chunks(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(1) = .true.
   m%LowResChunkHasWake(8) = .true.
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .false., reshape([0,0,6,6, 14,4,20,10], [4,2]))
end subroutine

! Chunk (2,1) plus a plane at (75, 20) with D_wake = 20 m: R = C_ScaleDiam*20 = 42.43 m
!   X: floor((75-42.43)/10) = 3,  ceiling((75+42.43)/10) = 12 -> plus one cell: 2-13
!   Y: floor((20-42.43)/10) = -3, ceiling((20+42.43)/10) = 7  -> plus one cell, clipped: 0-8
! The disk square contains the chunk's square (X 4-11, Y 0-6).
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
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .false., reshape([2,0,13,8], [4,1]))
end subroutine

! Chunk (4,2) -> X 14-20, Y 4-10. A plane beyond the +X end of the domain at (500, 50), D_wake = 10 m, is not sampled
! and marks nothing.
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
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .false., reshape([14,4,20,10], [4,1]))
end subroutine

! A wind-velocity output point far from the active chunk (2,1): its stencil cells are read as well.
! Point (173, 82) m on a 10 m grid -> cells X 17-18, Y 8-9.
subroutine test_output_point(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_InputType)     :: u
   type(AWAE_MiscVarType)   :: m
   call setup(p, u, m)
   m%LowResChunkHasWake(2) = .true.
   allocate(p%OutPtCellLo(2,1), p%OutPtCellHi(2,1))
   call OutPtStencil([173.0_ReKi, 82.0_ReKi], p%LowRes%oXYZ(1:2), p%LowRes%dXYZ(1:2), p%LowRes%nXYZ(1:2), &
                     p%OutPtCellLo(:,1), p%OutPtCellHi(:,1))
   call ComputeReadMask(p, u, m)
   call check_mask(error, m, .false., reshape([4,0,11,6, 17,8,18,9], [4,2]))
end subroutine

! Stencil of a point: the cell holding it and the next one up, clamped to the grid like TrilinearInterpRegGrid
subroutine test_output_point_stencil(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi),     parameter :: o(2) = [100.0_ReKi, -50.0_ReKi], d(2) = [10.0_ReKi, 5.0_ReKi]
   integer(IntKi), parameter :: n(2) = [21, 11]
   integer(IntKi) :: lo(2), hi(2)
   ! interior point: X (137-100)/10 = 3.7 -> 3,4;  Y (-38+50)/5 = 2.4 -> 2,3
   call OutPtStencil([137.0_ReKi, -38.0_ReKi], o, d, n, lo, hi)
   call check(error, all(lo == [3,2]) .and. all(hi == [4,3]), "interior stencil"); if (allocated(error)) return
   ! on the last grid line in X, below the grid in Y
   call OutPtStencil([300.0_ReKi, -80.0_ReKi], o, d, n, lo, hi)
   call check(error, all(lo == [20,0]) .and. all(hi == [20,1]), "last line / below grid"); if (allocated(error)) return
   ! beyond the grid in both directions
   call OutPtStencil([999.0_ReKi, 999.0_ReKi], o, d, n, lo, hi)
   call check(error, all(lo == [20,10]) .and. all(hi == [20,10]), "beyond grid")
end subroutine

end module
