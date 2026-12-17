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

! Unit tests for AMReXBoxReadFlags and BoxWireframe (VTK wireframes of the AMReX boxes read).
!
! Boxes (0-based grid indices) of a 6 x 6 x 4 grid, X fastest then Y then Z, as in the tiled test plotfile:
!    X: [0,2] [3,5]     Y: [0,3] [4,5]     Z: [0,1] [2,3]
! Box b = ix + 2*iy + 4*iz (0-based). Masks are (0:5, 0:5).

use testdrive, only: new_unittest, unittest_type, error_type, check
use AWAE_vtk, only: AMReXBoxReadFlags, BoxWireframe
use NWTC_Library

implicit none
private
public :: test_awae_amrexboxes_suite

contains

subroutine test_awae_amrexboxes_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("boxflags_one_cell_all_heights", test_flags_one_cell), &
               new_unittest("boxflags_cell_on_box_edge", test_flags_edge), &
               new_unittest("boxflags_empty_mask", test_flags_empty), &
               new_unittest("boxflags_full_mask", test_flags_full), &
               new_unittest("boxwireframe_corners_at_cell_faces", test_wire_corners), &
               new_unittest("boxwireframe_twelve_distinct_edges", test_wire_edges) &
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

end module
