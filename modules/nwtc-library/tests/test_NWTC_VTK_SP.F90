!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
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
module test_NWTC_VTK_SP

! Unit tests for the legacy vtk structured_points writers (WrVTK_SP_header, WrVTK_SP_vectors3D) in ASCII and BINARY form.
! Grid: 3 x 2 x 2 points, vectors (3 components per point). Value at component c of point (i,j,k), all 1-based:
!    100*c + 10*i + j + 0.25*k

use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
use testdrive, only: new_unittest, unittest_type, error_type, check
use NWTC_Library
use VTK, only: WrVTK_SP_header, WrVTK_SP_vectors3D

implicit none
private
public :: test_NWTC_VTK_SP_suite

integer(IntKi), parameter :: dims(3) = [3, 2, 2]
real(ReKi),     parameter :: origin(3)  = [835.0_ReKi, -165.0_ReKi, 5.0_ReKi]
real(ReKi),     parameter :: spacing(3) = [10.0_ReKi, 10.17_ReKi, 2.5_ReKi]

contains

subroutine test_NWTC_VTK_SP_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("binary_header_and_big_endian_values", test_binary), &
               new_unittest("binary_keeps_nan", test_binary_nan), &
               new_unittest("binary_replaces_longer_file", test_binary_replace), &
               new_unittest("ascii_is_default_and_unchanged", test_ascii) &
               ]
end subroutine

subroutine fill(V)
   real(SiKi), intent(out) :: V(3, dims(1), dims(2), dims(3))
   integer(IntKi) :: c, i, j, k
   do k = 1, dims(3); do j = 1, dims(2); do i = 1, dims(1); do c = 1, 3
      V(c,i,j,k) = 100.0_SiKi*c + 10.0_SiKi*i + real(j,SiKi) + 0.25_SiKi*k
   end do; end do; end do; end do
end subroutine

! Write a file with the given values
subroutine write_file(FileName, V, Binary, ErrStat, ErrMsg)
   character(*),   intent(in)  :: FileName
   real(SiKi),     intent(in)  :: V(:,:,:,:)
   logical,        intent(in)  :: Binary
   integer(IntKi), intent(out) :: ErrStat
   character(*),   intent(out) :: ErrMsg
   integer(IntKi) :: Un
   call WrVTK_SP_header(FileName, "unit test file", Un, ErrStat, ErrMsg, Binary=Binary)
   if (ErrStat >= AbortErrLev) return
   call WrVTK_SP_vectors3D(Un, "Velocity", dims, origin, spacing, V, ErrStat, ErrMsg, Binary=Binary)
end subroutine

! Read a whole file as bytes
subroutine read_bytes(FileName, Bytes, ios)
   character(*),              intent(in)  :: FileName
   character(:), allocatable, intent(out) :: Bytes
   integer(IntKi),            intent(out) :: ios
   integer(IntKi) :: Un, FileSize
   call GetNewUnit(Un)
   open(Un, file=FileName, status="old", access="stream", form="unformatted", action="read", iostat=ios)
   if (ios /= 0) return
   inquire(Un, size=FileSize)
   allocate(character(FileSize) :: Bytes)
   read(Un, iostat=ios) Bytes
   close(Un, status="delete")
end subroutine

! Decode the 32-bit float stored most significant byte first at Bytes(pos:pos+3)
function be_float(Bytes, pos) result(val)
   character(*),   intent(in) :: Bytes
   integer(IntKi), intent(in) :: pos
   real(SiKi)    :: val
   integer(B4Ki) :: bits
   bits = ior( ior( ishft(int(iachar(Bytes(pos  :pos  )), B4Ki), 24), ishft(int(iachar(Bytes(pos+1:pos+1)), B4Ki), 16) ), &
               ior( ishft(int(iachar(Bytes(pos+2:pos+2)), B4Ki),  8),       int(iachar(Bytes(pos+3:pos+3)), B4Ki) ) )
   val = transfer(bits, val)
end function

! Split a binary file into its nine header lines and the position of the first data byte
subroutine split_header(Bytes, Lines, DataPos)
   character(*),   intent(in)  :: Bytes
   character(200), intent(out) :: Lines(9)
   integer(IntKi), intent(out) :: DataPos
   integer(IntKi) :: i, e
   DataPos = 1
   Lines   = ""
   do i = 1, 9
      e = index(Bytes(DataPos:), achar(10))
      if (e == 0) return
      Lines(i) = Bytes(DataPos:DataPos+e-2)
      DataPos  = DataPos + e
   end do
end subroutine

subroutine test_binary(error)
   type(error_type), allocatable, intent(out) :: error
   real(SiKi)                :: V(3, dims(1), dims(2), dims(3))
   character(:), allocatable :: Bytes
   character(200)            :: Lines(9)
   character(ErrMsgLen)      :: ErrMsg
   integer(IntKi)            :: ErrStat, ios, DataPos, c, i, j, k, n, d3(3), nPts
   real(ReKi)                :: r3(3)
   character(20)             :: key

   call fill(V)
   call write_file("utest_vtk_sp.bin.vtk", V, .true., ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, more="write: "//trim(ErrMsg)); if (allocated(error)) return
   call read_bytes("utest_vtk_sp.bin.vtk", Bytes, ios)
   call check(error, ios, 0, more="read back"); if (allocated(error)) return
   call split_header(Bytes, Lines, DataPos)

   call check(error, trim(Lines(1)), "# vtk DataFile Version 3.0"); if (allocated(error)) return
   call check(error, trim(Lines(2)), "unit test file"); if (allocated(error)) return
   call check(error, trim(Lines(3)), "BINARY"); if (allocated(error)) return
   call check(error, trim(Lines(4)), "DATASET STRUCTURED_POINTS"); if (allocated(error)) return
   read(Lines(5), *) key, d3
   call check(error, trim(key) == "DIMENSIONS" .and. all(d3 == dims), "DIMENSIONS line: "//trim(Lines(5))); if (allocated(error)) return
   read(Lines(6), *) key, r3
   call check(error, trim(key) == "ORIGIN" .and. all(abs(r3 - origin) < 1.0e-4_ReKi), "ORIGIN line: "//trim(Lines(6))); if (allocated(error)) return
   read(Lines(7), *) key, r3
   call check(error, trim(key) == "SPACING" .and. all(abs(r3 - spacing) < 1.0e-5_ReKi), "SPACING line (10.17 m must not be rounded): "//trim(Lines(7))); if (allocated(error)) return
   read(Lines(8), *) key, nPts
   call check(error, trim(key) == "POINT_DATA" .and. nPts == product(dims), "POINT_DATA line: "//trim(Lines(8))); if (allocated(error)) return
   call check(error, trim(Lines(9)), "VECTORS Velocity float"); if (allocated(error)) return

   ! data: 4 bytes per value, then one line feed, and nothing else
   call check(error, len(Bytes), DataPos - 1 + 4*size(V) + 1, more="file size"); if (allocated(error)) return
   call check(error, Bytes(len(Bytes):len(Bytes)) == achar(10), "file must end with a line feed"); if (allocated(error)) return
   n = 0
   do k = 1, dims(3); do j = 1, dims(2); do i = 1, dims(1); do c = 1, 3
      call check(error, be_float(Bytes, DataPos + 4*n) == V(c,i,j,k), "value "//trim(Num2LStr(n))//" (X fastest, big endian)")
      if (allocated(error)) return
      n = n + 1
   end do; end do; end do; end do
end subroutine

subroutine test_binary_nan(error)
   type(error_type), allocatable, intent(out) :: error
   real(SiKi)                :: V(3, dims(1), dims(2), dims(3))
   character(:), allocatable :: Bytes
   character(200)            :: Lines(9)
   character(ErrMsgLen)      :: ErrMsg
   integer(IntKi)            :: ErrStat, ios, DataPos, n

   call fill(V)
   V(:,2,1,2) = ieee_value(1.0_SiKi, ieee_quiet_nan)      ! point (2,1,2): flat point index 7 (0-based), values 21-23
   call write_file("utest_vtk_sp_nan.bin.vtk", V, .true., ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, more="write: "//trim(ErrMsg)); if (allocated(error)) return
   call read_bytes("utest_vtk_sp_nan.bin.vtk", Bytes, ios)
   call check(error, ios, 0, more="read back"); if (allocated(error)) return
   call split_header(Bytes, Lines, DataPos)
   do n = 0, size(V) - 1
      call check(error, ieee_is_nan(be_float(Bytes, DataPos + 4*n)) .eqv. (n >= 21 .and. n <= 23), &
                 "NaN expected only in values 21-23; value "//trim(Num2LStr(n)))
      if (allocated(error)) return
   end do
end subroutine

! A binary file written over a longer file of the same name must not keep the old tail
subroutine test_binary_replace(error)
   type(error_type), allocatable, intent(out) :: error
   real(SiKi)                :: V(3, dims(1), dims(2), dims(3))
   character(:), allocatable :: Bytes
   character(200)            :: Lines(9)
   character(ErrMsgLen)      :: ErrMsg
   integer(IntKi)            :: ErrStat, ios, DataPos

   call fill(V)
   call write_file("utest_vtk_sp_repl.bin.vtk", V, .false., ErrStat, ErrMsg)     ! ASCII: longer
   call check(error, ErrStat, ErrID_None, more="first write: "//trim(ErrMsg)); if (allocated(error)) return
   call write_file("utest_vtk_sp_repl.bin.vtk", V, .true., ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, more="second write: "//trim(ErrMsg)); if (allocated(error)) return
   call read_bytes("utest_vtk_sp_repl.bin.vtk", Bytes, ios)
   call check(error, ios, 0, more="read back"); if (allocated(error)) return
   call split_header(Bytes, Lines, DataPos)
   call check(error, len(Bytes), DataPos - 1 + 4*size(V) + 1, more="file size after replacing a longer file")
end subroutine

! Without the Binary argument the file is the ASCII file written before the argument existed
subroutine test_ascii(error)
   type(error_type), allocatable, intent(out) :: error
   real(SiKi)           :: V(3, dims(1), dims(2), dims(3)), row(3)
   character(ErrMsgLen) :: ErrMsg
   character(200)       :: Line
   integer(IntKi)       :: ErrStat, Un, ios, i

   call fill(V)
   call WrVTK_SP_header("utest_vtk_sp.vtk", "unit test file", Un, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, more="header: "//trim(ErrMsg)); if (allocated(error)) return
   call WrVTK_SP_vectors3D(Un, "Velocity", dims, origin, spacing, V, ErrStat, ErrMsg)
   call check(error, ErrStat, ErrID_None, more="vectors: "//trim(ErrMsg)); if (allocated(error)) return

   call GetNewUnit(Un)
   open(Un, file="utest_vtk_sp.vtk", status="old", action="read", iostat=ios)
   call check(error, ios, 0, more="open ASCII file"); if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "# vtk DataFile Version 3.0");            if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "unit test file");                        if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "ASCII");                                 if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "DATASET STRUCTURED_POINTS");             if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "DIMENSIONS     3     2     2");          if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "ORIGIN     835.00    -165.00       5.00"); if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "SPACING      10.00      10.17       2.50"); if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "POINT_DATA              12");            if (allocated(error)) return
   read(Un, '(A)') Line;  call check(error, trim(Line), "VECTORS Velocity float");                if (allocated(error)) return
   read(Un, *) row
   call check(error, all(abs(row - V(:,1,1,1)) < 0.006_SiKi), "first data row")
   do i = 2, product(dims)
      read(Un, *, iostat=ios) row
   end do
   call check(error, ios, 0, more="twelve data rows")
   close(Un, status="delete")
end subroutine

end module
