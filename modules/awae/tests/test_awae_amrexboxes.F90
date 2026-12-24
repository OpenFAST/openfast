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
module test_awae_amrexboxes

! Unit tests for AMReXBoxReadFlags and BoxWireframe (VTK wireframes of the AMReX boxes read), and for
! ChunkWireframes (VTK wireframes of the low-res wake chunks in use).
!
! Boxes (0-based grid indices) of a 6 x 6 x 4 grid, X fastest then Y then Z, as in the tiled test plotfile:
!    X: [0,2] [3,5]     Y: [0,3] [4,5]     Z: [0,1] [2,3]
! Box b = ix + 2*iy + 4*iz (0-based). Masks are (0:5, 0:5).

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE_vtk, only: AMReXBoxReadFlags, BoxWireframe, ChunkWireframes, Write_WakePlane_Series, WakePlaneWritten, &
                    Write_Step_Series
use AWAE_Types, only: LRGChunkType, AWAE_ParameterType, AWAE_MiscVarType
use NWTC_Library

implicit none
private
public :: test_awae_amrexboxes_suite

contains

subroutine test_awae_amrexboxes_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("wakeplane_series_names_only_files_written", test_wakeplane_series), &
               new_unittest("step_series_lists_every_output_step", test_step_series), &
               new_unittest("boxflags_one_cell_all_heights", test_flags_one_cell), &
               new_unittest("boxflags_cell_on_box_edge", test_flags_edge), &
               new_unittest("boxflags_empty_mask", test_flags_empty), &
               new_unittest("boxflags_full_mask", test_flags_full), &
               new_unittest("boxwireframe_corners_at_cell_faces", test_wire_corners), &
               new_unittest("boxwireframe_twelve_distinct_edges", test_wire_edges), &
               new_unittest("chunkwireframes_two_flagged", test_chunks_two), &
               new_unittest("chunkwireframes_none_flagged", test_chunks_none) &
               ]
end subroutine

subroutine layout(BoxLo, BoxHi)
   integer(IntKi), allocatable, intent(out) :: BoxLo(:,:), BoxHi(:,:)
   integer(IntKi), parameter :: xs(2,2) = reshape([0,2, 3,5], [2,2])
   integer(IntKi), parameter :: ys(2,2) = reshape([0,3, 4,5], [2,2])
   integer(IntKi), parameter :: zs(2,2) = reshape([0,1, 2,3], [2,2])
   integer(IntKi) :: ix, iy, iz, ib
   allocate(BoxLo(3,8), BoxHi(3,8))
   ib = 0
   do iz = 1, 2
      do iy = 1, 2
         do ix = 1, 2
            ib = ib + 1
            BoxLo(:,ib) = [xs(1,ix), ys(1,iy), zs(1,iz)]
            BoxHi(:,ib) = [xs(2,ix), ys(2,iy), zs(2,iz)]
         end do
      end do
   end do
end subroutine

! One marked cell (X 4, Y 5) is in the footprint X 3-5, Y 4-5: its two boxes, one at each height
subroutine test_flags_one_cell(error)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
   integer(IntKi) :: mask(0:5,0:5)
   logical        :: expected(8)
   call layout(BoxLo, BoxHi)
   mask = 0;  mask(4,5) = 1
   expected = .false.;  expected([4, 8]) = .true.
   call check(error, all(AMReXBoxReadFlags(BoxLo, BoxHi, mask) .eqv. expected), .true., &
              more="only the boxes over the cell, at all heights"); if (allocated(error)) return
   call check(error, count(AMReXBoxReadFlags(BoxLo, BoxHi, mask)), 2)
end subroutine

! Cells on the edge of a footprint mark that footprint only, not its neighbors (X 2 | X 3, Y 3 | Y 4)
subroutine test_flags_edge(error)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
   integer(IntKi) :: mask(0:5,0:5)
   logical        :: expected(8)
   call layout(BoxLo, BoxHi)
   mask = 0;  mask(2,3) = 1   ! last X and last Y cell of footprint (X 0-2, Y 0-3)
   expected = .false.;  expected([1, 5]) = .true.
   call check(error, all(AMReXBoxReadFlags(BoxLo, BoxHi, mask) .eqv. expected), .true., &
              more="corner cell of a footprint marks only that footprint"); if (allocated(error)) return
   mask = 0;  mask(3,4) = 1   ! first X and first Y cell of footprint (X 3-5, Y 4-5)
   expected = .false.;  expected([4, 8]) = .true.
   call check(error, all(AMReXBoxReadFlags(BoxLo, BoxHi, mask) .eqv. expected), .true., &
              more="first cell of a footprint marks only that footprint")
end subroutine

subroutine test_flags_empty(error)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
   integer(IntKi) :: mask(0:5,0:5)
   call layout(BoxLo, BoxHi)
   mask = 0
   call check(error, any(AMReXBoxReadFlags(BoxLo, BoxHi, mask)), .false., more="no box is read")
end subroutine

subroutine test_flags_full(error)
   type(error_type), allocatable, intent(out) :: error
   integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
   integer(IntKi) :: mask(0:5,0:5)
   call layout(BoxLo, BoxHi)
   mask = 1
   call check(error, all(AMReXBoxReadFlags(BoxLo, BoxHi, mask)), .true., more="every box is read")
end subroutine

! Box lo (3,4,5) to hi (5,7,6) on a grid with origin (100,200,300) and spacing (10,20,30)
subroutine test_wire_corners(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: Points(3,8), lo_f(3), hi_f(3)
   integer(IntKi) :: Lines(2,12), ic, i
   logical        :: found
   real(ReKi), parameter :: o(3) = [100.0_ReKi, 200.0_ReKi, 300.0_ReKi]
   real(ReKi), parameter :: d(3) = [10.0_ReKi, 20.0_ReKi, 30.0_ReKi]
   call BoxWireframe([3,4,5], [5,7,6], o, d, Points, Lines)
   lo_f = [125.0_ReKi, 270.0_ReKi, 435.0_ReKi]   ! o + (lo - 0.5)*d
   hi_f = [155.0_ReKi, 350.0_ReKi, 495.0_ReKi]   ! o + (hi + 0.5)*d
   do ic = 0, 7
      found = .false.
      do i = 1, 8
         if (all(abs(Points(:,i) - [merge(hi_f(1), lo_f(1), btest(ic,0)), &
                                    merge(hi_f(2), lo_f(2), btest(ic,1)), &
                                    merge(hi_f(3), lo_f(3), btest(ic,2))]) < 1.0e-4_ReKi)) found = .true.
      end do
      call check(error, found, .true., more="corner "//trim(Num2LStr(ic))//" is missing"); if (allocated(error)) return
   end do
end subroutine

! Twelve distinct edges, each joining two corners that differ in exactly one coordinate
subroutine test_wire_edges(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)     :: Points(3,8)
   integer(IntKi) :: Lines(2,12), ie, je, ndiff
   call BoxWireframe([3,4,5], [5,7,6], [100.0_ReKi, 200.0_ReKi, 300.0_ReKi], &
                     [10.0_ReKi, 20.0_ReKi, 30.0_ReKi], Points, Lines)
   call check(error, all(Lines >= 0 .and. Lines <= 7), .true., more="0-based point indices"); if (allocated(error)) return
   do ie = 1, 12
      ndiff = count(abs(Points(:, Lines(1,ie)+1) - Points(:, Lines(2,ie)+1)) > 1.0e-4_ReKi)
      call check(error, ndiff, 1, more="edge "//trim(Num2LStr(ie))//" joins corners differing in one coordinate"); if (allocated(error)) return
      do je = ie+1, 12
         call check(error, all(Lines(:,ie) == Lines(:,je)) .or. &
                           all(Lines(:,ie) == Lines([2,1],je)), .false., &
                    more="edges "//trim(Num2LStr(ie))//" and "//trim(Num2LStr(je))//" are the same"); if (allocated(error)) return
      end do
   end do
end subroutine


! 2 x 2 chunks of a 6 x 6 x 4 grid, in the order AWAE_IO builds them (X outer, Y inner):
!    chunk 1: X 1-3, Y 1-4    chunk 2: X 1-3, Y 5-6    chunk 3: X 4-6, Y 1-4    chunk 4: X 4-6, Y 5-6
! (1-based grid points). Origin (100,200,300), spacing (10,20,30).
subroutine chunk_layout(Chunks)
   type(LRGChunkType), intent(out) :: Chunks(4)
   integer(IntKi), parameter :: xs(2,2) = reshape([1,3, 4,6], [2,2])
   integer(IntKi), parameter :: ys(2,2) = reshape([1,4, 5,6], [2,2])
   integer(IntKi) :: i, j, k
   k = 0
   do i = 1, 2
      do j = 1, 2
         k = k + 1
         Chunks(k)%iChunk    = [i, j, 1]
         Chunks(k)%iSubGridX = xs(:,i)
         Chunks(k)%iSubGridY = ys(:,j)
         Chunks(k)%iSubGridZ = [1, 4]
      end do
   end do
end subroutine

! Chunks 2 and 3 flagged: two boxes at the cell faces, with chunk indices as cell data
subroutine test_chunks_two(error)
   type(error_type), allocatable, intent(out) :: error
   type(LRGChunkType)          :: Chunks(4)
   real(ReKi),     allocatable :: Points(:,:)
   integer(IntKi), allocatable :: Lines(:,:), ChunkIndex(:), ChunkIX(:), ChunkIY(:)
   real(ReKi), parameter :: tol = 1.0e-4_ReKi
   call chunk_layout(Chunks)
   call ChunkWireframes(Chunks, [.false., .true., .true., .false.], 4, [100.0_ReKi, 200.0_ReKi, 300.0_ReKi], &
                        [10.0_ReKi, 20.0_ReKi, 30.0_ReKi], Points, Lines, ChunkIndex, ChunkIX, ChunkIY)
   call check(error, size(Points, 2), 16, more="points"); if (allocated(error)) return
   call check(error, size(Lines, 2), 24, more="lines"); if (allocated(error)) return
   ! Chunk 2: X points 1-3, Y 5-6, Z 1-4 -> faces x 95-125, y 270-310, z 285-405
   call check(error, all(abs(minval(Points(:,1:8), dim=2) - [ 95.0_ReKi, 270.0_ReKi, 285.0_ReKi]) < tol), .true., &
              more="chunk 2 lower faces"); if (allocated(error)) return
   call check(error, all(abs(maxval(Points(:,1:8), dim=2) - [125.0_ReKi, 310.0_ReKi, 405.0_ReKi]) < tol), .true., &
              more="chunk 2 upper faces"); if (allocated(error)) return
   ! Chunk 3: X points 4-6, Y 1-4 -> faces x 125-155, y 190-270 (shares the x = 125 face with chunk 2's column)
   call check(error, all(abs(minval(Points(:,9:16), dim=2) - [125.0_ReKi, 190.0_ReKi, 285.0_ReKi]) < tol), .true., &
              more="chunk 3 lower faces"); if (allocated(error)) return
   call check(error, all(abs(maxval(Points(:,9:16), dim=2) - [155.0_ReKi, 270.0_ReKi, 405.0_ReKi]) < tol), .true., &
              more="chunk 3 upper faces"); if (allocated(error)) return
   ! Edges of each box use only that box's points (0-based)
   call check(error, all(Lines(:,1:12) >= 0 .and. Lines(:,1:12) <= 7), .true., more="box 1 point indices"); if (allocated(error)) return
   call check(error, all(Lines(:,13:24) >= 8 .and. Lines(:,13:24) <= 15), .true., more="box 2 point indices"); if (allocated(error)) return
   ! Cell data
   call check(error, all(ChunkIndex(1:12) == 2) .and. all(ChunkIndex(13:24) == 3), .true., more="ChunkIndex"); if (allocated(error)) return
   call check(error, all(ChunkIX(1:12) == 1) .and. all(ChunkIX(13:24) == 2), .true., more="ChunkIX"); if (allocated(error)) return
   call check(error, all(ChunkIY(1:12) == 2) .and. all(ChunkIY(13:24) == 1), .true., more="ChunkIY"); if (allocated(error)) return
end subroutine

! No chunk flagged: empty outputs
subroutine test_chunks_none(error)
   type(error_type), allocatable, intent(out) :: error
   type(LRGChunkType)          :: Chunks(4)
   real(ReKi),     allocatable :: Points(:,:)
   integer(IntKi), allocatable :: Lines(:,:), ChunkIndex(:), ChunkIX(:), ChunkIY(:)
   call chunk_layout(Chunks)
   call ChunkWireframes(Chunks, [.false., .false., .false., .false.], 4, [0.0_ReKi, 0.0_ReKi, 0.0_ReKi], &
                        [1.0_ReKi, 1.0_ReKi, 1.0_ReKi], Points, Lines, ChunkIndex, ChunkIX, ChunkIY)
   call check(error, size(Points, 2), 0, more="points"); if (allocated(error)) return
   call check(error, size(Lines, 2), 0, more="lines"); if (allocated(error)) return
   call check(error, size(ChunkIndex), 0, more="cell data"); if (allocated(error)) return
end subroutine

! Wake-plane .vtk.series files. One turbine, four output steps; the turbine has 2, 3, 1 and 2 planes at them, so
! slot 0 is always written, slot 1 is written, written, missing, written, and slot 2 only at the second step.
! A step where a slot was not written must point to the null plane, not to a data file that does not exist.
subroutine test_wakeplane_series(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   type(AWAE_MiscVarType)   :: m
   character(1024)          :: line
   character(*), parameter  :: Root = "utest_wpseries"
   logical                  :: IsData(0:3), Exists
   integer(IntKi)           :: Un, ios, k, np
   logical, parameter       :: Expected(0:3,0:2) = reshape([.true., .true., .true., .true.,   &
                                                            .true., .true., .false., .true.,  &
                                                            .false., .true., .false., .false.], [4,3])

   call check(error, all(WakePlaneWritten([2, 3, 1, 2], 1) .eqv. [.true., .true., .false., .true.]), "WakePlaneWritten")
   if (allocated(error)) return

   p%WrPlanes         = .true.
   p%NumTurbines      = 1
   p%MaxPlanes        = 4
   p%NumDT            = 4
   p%WrDisSkp1        = 1
   p%dt_low           = 2.0_DbKi
   p%VTK_tWidth       = 2
   p%VTK_tWidthPlanes = 2
   p%OutFileFFvtkWakeRoot     = Root
   p%OutFileFFvtkWakeNullData = "FF.WakePlane_Null.vtk"
   allocate(m%WakeVTK_NumPlanes(0:3,1))
   m%WakeVTK_NumPlanes(:,1) = [2, 3, 1, 2]

   call Write_WakePlane_Series(p, m)

   do np = 0, 2
      call GetNewUnit(Un)
      open(Un, file=Root//".T1.WakePlane_0"//trim(Num2LStr(np))//".vtk.series", status="old", action="read", iostat=ios)
      call check(error, ios, 0, "series file of slot "//trim(Num2LStr(np))//" exists"); if (allocated(error)) return
      k = -1
      do
         read(Un, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, '"name"') == 0) cycle
         k = k + 1
         if (k <= 3) IsData(k) = index(line, "WakePlane_Null") == 0
      end do
      close(Un, status="delete")
      call check(error, k, 3, "four entries in the series of slot "//trim(Num2LStr(np))); if (allocated(error)) return
      call check(error, all(IsData .eqv. Expected(:,np)), "data/null entries of slot "//trim(Num2LStr(np)))
      if (allocated(error)) return
   end do

   ! slot 3 was never written: no series file
   inquire(file=Root//".T1.WakePlane_03.vtk.series", exist=Exists)
   call check(error, .not. Exists, "no series file for a slot never written")
end subroutine

! Series file of files written at every output step: the high-res disturbed wind of turbine 2, as binary files.
! Seven low-res steps with output every second step give output steps 0..3 at 0, 4, 8 and 12 s.
subroutine test_step_series(error)
   type(error_type), allocatable, intent(out) :: error
   type(AWAE_ParameterType) :: p
   character(1024)          :: line
   character(*), parameter  :: Root = "utest_stepseries"
   character(*), parameter  :: SeriesFile = Root//".HighT2.Dis.vtk.series"
   integer(IntKi)           :: Un, ios, k, i
   real(DbKi)               :: t

   p%NumDT            = 7
   p%WrDisSkp1        = 2
   p%dt_low           = 2.0_DbKi
   p%VTK_tWidth       = 3
   p%OutFileFFvtkRoot = Root
   call Write_Step_Series(p, "HighT2.Dis", ".bin.vtk")

   call GetNewUnit(Un)
   open(Un, file=SeriesFile, status="old", action="read", iostat=ios)
   call check(error, ios, 0, "series file exists"); if (allocated(error)) return
   k = -1
   do
      read(Un, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '"name"') == 0) cycle
      k = k + 1
      call check(error, index(line, '"'//Root//".HighT2.Dis.00"//trim(Num2LStr(k))//'.bin.vtk"') > 0, &
                 "entry name of step "//trim(Num2LStr(k))//": "//trim(line))
      if (allocated(error)) exit
      i = index(line, '"time" :')
      read(line(i+8:index(line, '}')-1), *) t
      call check(error, t, 4.0_DbKi*k, "time of step "//trim(Num2LStr(k)))
      if (allocated(error)) exit
   end do
   close(Un, status="delete")
   if (allocated(error)) return
   call check(error, k, 3, "four entries")
end subroutine

end module
