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
module amrex_utils
use iso_c_binding
use NWTC_Library

#ifdef ENABLE_AMREX_LIB
use amrex_base_module, only: amrex_init, amrex_finalize
#endif

implicit none

private

interface
   subroutine amrex_read_header_c(dir_path, t, dims, dx, origin, err_stat, err_msg, err_msg_len) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      real(kind=c_double), intent(out)      :: t
      integer(kind=c_int), intent(out)      :: dims(3)
      real(kind=c_double), intent(out)      :: dx(3)
      real(kind=c_double), intent(out)      :: origin(3)
      integer(kind=c_int), intent(out)      :: err_stat
      character(kind=c_char), intent(out)   :: err_msg(*)
      integer(kind=c_int), intent(in)       :: err_msg_len
   end subroutine

   subroutine amrex_read_data_c(dir_path, data, dims_expected, err_stat, err_msg, err_msg_len) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      real(kind=c_float), intent(out)       :: data(*)
      integer(kind=c_int), intent(in)       :: dims_expected(3)
      integer(kind=c_int), intent(out)      :: err_stat
      character(kind=c_char), intent(out)   :: err_msg(*)
      integer(kind=c_int), intent(in)       :: err_msg_len
   end subroutine
   
   subroutine amrex_read_data_masked_c(dir_path, data, dims_expected, read_mask, n_boxes_read, n_boxes, &
                                       err_stat, err_msg, err_msg_len) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      real(kind=c_float), intent(inout)     :: data(*)          ! cells of boxes not read are not modified
      integer(kind=c_int), intent(in)       :: dims_expected(3)
      integer(kind=c_int), intent(in)       :: read_mask(*)     ! [NX, NY]; nonzero = needed
      integer(kind=c_int), intent(out)      :: n_boxes_read
      integer(kind=c_int), intent(out)      :: n_boxes
      integer(kind=c_int), intent(out)      :: err_stat
      character(kind=c_char), intent(out)   :: err_msg(*)
      integer(kind=c_int), intent(in)       :: err_msg_len
   end subroutine

   subroutine amrex_box_layout_c(dir_path, dims_expected, capacity, n_boxes, box_lo, box_hi, &
                                 err_stat, err_msg, err_msg_len) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      integer(kind=c_int), intent(in)       :: dims_expected(3)
      integer(kind=c_int), intent(in)       :: capacity         ! 0 = count only
      integer(kind=c_int), intent(out)      :: n_boxes
      integer(kind=c_int), intent(inout)    :: box_lo(*)        ! [3, capacity]; 0-based grid indices
      integer(kind=c_int), intent(inout)    :: box_hi(*)        ! [3, capacity]; 0-based grid indices
      integer(kind=c_int), intent(out)      :: err_stat
      character(kind=c_char), intent(out)   :: err_msg(*)
      integer(kind=c_int), intent(in)       :: err_msg_len
   end subroutine

   subroutine amrex_header_text_c(dir_path, t, dims, dx, origin, ok) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      real(kind=c_double), intent(out)      :: t
      integer(kind=c_int), intent(out)      :: dims(3)
      real(kind=c_double), intent(out)      :: dx(3)
      real(kind=c_double), intent(out)      :: origin(3)
      integer(kind=c_int), intent(out)      :: ok
   end subroutine

   subroutine amrex_find_subvols_c(dir_path, subvol, dt, num_step, start_index, dir_indices, &
                                   err_stat, err_msg, err_msg_len) bind(c)
      import
      implicit none
      character(kind=c_char), intent(in)    :: dir_path(*)
      integer(kind=c_int), intent(in)       :: subvol
      character(kind=c_char), intent(in)    :: start_index(*)
      real(kind=c_double), intent(in)       :: dt
      integer(kind=c_int), intent(in)       :: num_step
      integer(kind=c_int), intent(out)      :: dir_indices(*)
      integer(kind=c_int), intent(out)      :: err_stat
      character(kind=c_char), intent(out)   :: err_msg(*)
      integer(kind=c_int), intent(in)       :: err_msg_len
   end subroutine
end interface

public :: amrex_init, amrex_finalize
public :: amrex_read_header, amrex_read_data, amrex_read_data_masked, amrex_find_subvols, amrex_parse_header_text
public :: amrex_box_layout

contains

#ifndef ENABLE_AMREX_LIB

subroutine amrex_init(arg_parmparse)
   logical, optional, intent(in) :: arg_parmparse
end subroutine

subroutine amrex_finalize()
end subroutine

#endif

! Read the header information for the AMReX grid and return it.
subroutine amrex_read_header(DirPath, time, nXYZ, dXYZ, oXYZ, ErrStat, ErrMsg)
   character(*), intent(in)      :: DirPath
   real(DbKi), intent(out)       :: Time
   Integer(IntKi), intent(out)   :: nXYZ(3)
   real(ReKi), intent(out)       :: dXYZ(3)
   real(ReKi), intent(out)       :: oXYZ(3)
   integer(IntKi), intent(out)   :: ErrStat
   character(*), intent(out)     :: ErrMsg

   character(c_char), allocatable :: dir_path(:)
   integer(c_int)    :: err_stat_c
   character(c_char) :: err_msg_c(ErrMsgLen)
   integer(c_int)    :: dims(3)
   real(c_double)    :: t, origin(3), gridSpacing(3)
   integer(IntKi)    :: i

   ErrStat = ErrID_None
   ErrMsg  = ""

#ifdef ENABLE_AMREX_LIB

   ! Convert directory path to C type
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path) 

   ! Call C++ function to read header
   call amrex_read_header_c(dir_path, t, dims, gridSpacing, origin, err_stat_c, err_msg_c, ErrMsgLen)

   ! Transfer outputs back to fortran types
   time = real(t, DbKi)
   nXYZ = int(dims, IntKi)
   dXYZ = real(gridSpacing, ReKi)
   oXYZ = real(origin, ReKi)
   ErrStat = int(err_stat_c, IntKi)
   ErrMsg = transfer(err_msg_c, ErrMsg)
   i = index(ErrMsg, c_null_char)
   if (i > 0) ErrMsg = ErrMsg(:i-1)
   
#else
   call SetErrStat(ErrID_Fatal, "AMReX library unavailable. Enable with -DAMREX_READER during compile with cmake on Linux, or change FAST.Farm Mod_AmbWind type", ErrStat, ErrMsg, "amrex_read_header")
#endif
end subroutine

! Read the XYZ velocity grid data into the FAST.Farm ambient wind data array [XYZ,NX,NY,NZ].
! This function cannot be called in parallel due to internal restrictions of the AMReX library.
subroutine amrex_read_data(DirPath, gridData, ErrStat, ErrMsg)
   character(*), intent(in)      :: DirPath
   real(SiKi), intent(out)       :: gridData(:,:,:,:)
   integer(IntKi), intent(out)   :: ErrStat
   character(*), intent(out)     :: ErrMsg

   character(*), parameter        :: RoutineName = 'amrex_read_data'
   character(c_char), allocatable :: dir_path(:)
   integer(c_int)    :: err_stat_c
   integer(c_int)    :: dims_expected(3)
   character(c_char) :: err_msg_c(ErrMsgLen)
   integer(IntKi)    :: i

   ErrStat = ErrID_None
   ErrMsg  = ""

#ifdef ENABLE_AMREX_LIB

   ! The C routine writes gridData by grid index, so it needs the extent of the destination to
   ! stay inside it. The first dimension is the three velocity components.
   if (size(gridData, 1) /= 3) then
      call SetErrStat(ErrID_Fatal, "gridData must have 3 velocity components, got "// &
                      trim(Num2LStr(size(gridData, 1))), ErrStat, ErrMsg, RoutineName)
      return
   end if
   dims_expected = int([size(gridData, 2), size(gridData, 3), size(gridData, 4)], c_int)

   ! Convert directory path to C type
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path) 

   ! Call C++ function to read the grid data
   call amrex_read_data_c(dir_path, gridData, dims_expected, err_stat_c, err_msg_c, ErrMsgLen)

   ! Transfer outputs back to fortran types
   ErrStat = int(err_stat_c, IntKi)
   ErrMsg = transfer(err_msg_c, ErrMsg)
   i = index(ErrMsg, c_null_char)
   if (i > 0) ErrMsg = ErrMsg(:i-1)

#else
   call SetErrStat(ErrID_Fatal, "AMReX library unavailable. Enable with -DAMREX_READER during compile with cmake on Linux, or change FAST.Farm Mod_AmbWind type", ErrStat, ErrMsg, "amrex_read_data")
#endif
end subroutine

! Read the AMReX boxes whose X-Y footprint touches a cell marked in ReadMask into the FAST.Farm ambient wind data array
! [XYZ,NX,NY,NZ]. ReadMask is [NX,NY] (nonzero = needed); Z is not masked. Boxes that are read are copied whole, so cells
! next to the marked ones may also receive data; cells of boxes that are not read are not modified.
! NumBoxesRead and NumBoxes (optional) return the number of boxes read and the total number of boxes in the plotfile.
! This function cannot be called in parallel due to internal restrictions of the AMReX library.
subroutine amrex_read_data_masked(DirPath, gridData, ReadMask, ErrStat, ErrMsg, NumBoxesRead, NumBoxes)
   character(*), intent(in)                :: DirPath
   real(SiKi), intent(inout)               :: gridData(:,:,:,:)
   integer(IntKi), intent(in)              :: ReadMask(:,:)
   integer(IntKi), intent(out)             :: ErrStat
   character(*), intent(out)               :: ErrMsg
   integer(IntKi), optional, intent(out)   :: NumBoxesRead
   integer(IntKi), optional, intent(out)   :: NumBoxes

   character(*), parameter        :: RoutineName = 'amrex_read_data_masked'
   character(c_char), allocatable :: dir_path(:)
   integer(c_int)    :: err_stat_c
   integer(c_int)    :: dims_expected(3)
   integer(c_int)    :: n_boxes_read_c, n_boxes_c
   integer(c_int), allocatable :: read_mask_c(:,:)
   character(c_char) :: err_msg_c(ErrMsgLen)
   integer(IntKi)    :: i

   ErrStat = ErrID_None
   ErrMsg  = ""
   if (present(NumBoxesRead)) NumBoxesRead = 0
   if (present(NumBoxes))     NumBoxes     = 0

#ifdef ENABLE_AMREX_LIB

   ! The C routine writes gridData by grid index, so it needs the extent of the destination to
   ! stay inside it. The first dimension is the three velocity components.
   if (size(gridData, 1) /= 3) then
      call SetErrStat(ErrID_Fatal, "gridData must have 3 velocity components, got "// &
                      trim(Num2LStr(size(gridData, 1))), ErrStat, ErrMsg, RoutineName)
      return
   end if
   dims_expected = int([size(gridData, 2), size(gridData, 3), size(gridData, 4)], c_int)

   ! The mask must cover the X-Y extent of the grid
   if (size(ReadMask, 1) /= dims_expected(1) .or. size(ReadMask, 2) /= dims_expected(2)) then
      call SetErrStat(ErrID_Fatal, "read mask is ("//trim(Num2LStr(size(ReadMask, 1)))//", "// &
                      trim(Num2LStr(size(ReadMask, 2)))//") but the grid is ("//trim(Num2LStr(dims_expected(1)))// &
                      ", "//trim(Num2LStr(dims_expected(2)))//") points in X and Y", ErrStat, ErrMsg, RoutineName)
      return
   end if
   read_mask_c = int(ReadMask, c_int)

   ! Convert directory path to C type
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path)

   ! Call C++ function to read the boxes
   call amrex_read_data_masked_c(dir_path, gridData, dims_expected, read_mask_c, &
                                 n_boxes_read_c, n_boxes_c, err_stat_c, err_msg_c, ErrMsgLen)

   ! Transfer outputs back to fortran types
   if (present(NumBoxesRead)) NumBoxesRead = int(n_boxes_read_c, IntKi)
   if (present(NumBoxes))     NumBoxes     = int(n_boxes_c, IntKi)
   ErrStat = int(err_stat_c, IntKi)
   ErrMsg = transfer(err_msg_c, ErrMsg)
   i = index(ErrMsg, c_null_char)
   if (i > 0) ErrMsg = ErrMsg(:i-1)

#else
   call SetErrStat(ErrID_Fatal, "AMReX library unavailable. Enable with -DAMREX_READER during compile with cmake on Linux, or change FAST.Farm Mod_AmbWind type", ErrStat, ErrMsg, RoutineName)
#endif
end subroutine

! Return the box layout of an AMReX plotfile: BoxLo(:,i) and BoxHi(:,i) are the lower and upper corner cells of box i, as
! 0-based grid indices (X, Y, Z) of the grid with dimensions DimsExpected, in the order of the boxes in Level_0/Cell_H.
subroutine amrex_box_layout(DirPath, DimsExpected, BoxLo, BoxHi, ErrStat, ErrMsg)
   character(*), intent(in)                   :: DirPath
   integer(IntKi), intent(in)                 :: DimsExpected(3)
   integer(IntKi), allocatable, intent(out)   :: BoxLo(:,:)    ! (3, nBoxes)
   integer(IntKi), allocatable, intent(out)   :: BoxHi(:,:)    ! (3, nBoxes)
   integer(IntKi), intent(out)                :: ErrStat
   character(*), intent(out)                  :: ErrMsg

   character(*), parameter        :: RoutineName = 'amrex_box_layout'
   character(c_char), allocatable :: dir_path(:)
   integer(c_int)    :: err_stat_c
   integer(c_int)    :: dims_expected_c(3)
   integer(c_int)    :: n_boxes_c, n_boxes_chk
   integer(c_int)    :: dummy(3)
   integer(c_int), allocatable :: box_lo_c(:,:), box_hi_c(:,:)
   character(c_char) :: err_msg_c(ErrMsgLen)
   integer(IntKi)    :: i

   ErrStat = ErrID_None
   ErrMsg  = ""
   allocate(BoxLo(3,0), BoxHi(3,0))

#ifdef ENABLE_AMREX_LIB

   dims_expected_c = int(DimsExpected, c_int)
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path)

   ! Count the boxes
   dummy = 0_c_int
   call amrex_box_layout_c(dir_path, dims_expected_c, 0_c_int, n_boxes_c, dummy, dummy, &
                           err_stat_c, err_msg_c, ErrMsgLen)
   if (err_stat_c == ErrID_None) then
      ! Fill the layout
      allocate(box_lo_c(3, max(n_boxes_c, 1)), box_hi_c(3, max(n_boxes_c, 1)))
      box_lo_c = 0_c_int
      box_hi_c = 0_c_int
      call amrex_box_layout_c(dir_path, dims_expected_c, n_boxes_c, n_boxes_chk, box_lo_c, box_hi_c, &
                              err_stat_c, err_msg_c, ErrMsgLen)
      if (err_stat_c == ErrID_None) then
         deallocate(BoxLo, BoxHi)
         allocate(BoxLo(3, n_boxes_c), BoxHi(3, n_boxes_c))
         BoxLo = int(box_lo_c(:, 1:n_boxes_c), IntKi)
         BoxHi = int(box_hi_c(:, 1:n_boxes_c), IntKi)
      end if
   end if

   ErrStat = int(err_stat_c, IntKi)
   ErrMsg = transfer(err_msg_c, ErrMsg)
   i = index(ErrMsg, c_null_char)
   if (i > 0) ErrMsg = ErrMsg(:i-1)

#else
   call SetErrStat(ErrID_Fatal, "AMReX library unavailable. Enable with -DAMREX_READER during compile with cmake on Linux, or change FAST.Farm Mod_AmbWind type", ErrStat, ErrMsg, RoutineName)
#endif
end subroutine

! Search for AMReX directories based on given directory prefix, sub-volume
! number, time step, total number of steps, and the starting index string
! (e.g. `00000`). Returns DirIndices(0:NumStep-1), the directory index suffix
! to use for each time step. Directories are matched to time steps by the
! simulation time recorded in their Header; no constant stride between
! successive directory indices is assumed, so LES output written with a varying
! solver time step is supported. Also checks that every requested step is
! represented -- and, among the directories scanned, represented only once --
! and that the grid properties are consistent (size, origin, spacing).
subroutine amrex_find_subvols(DirPath, SubVol, DT, NumStep, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
   character(*), intent(in)                   :: DirPath
   integer(IntKi), intent(in)                 :: SubVol
   real(DbKi), intent(in)                     :: DT          ! Time step
   integer(IntKi), intent(in)                 :: NumStep     ! Number of steps
   character(*), intent(in)                   :: StartIndex
   integer(IntKi), allocatable, intent(out)   :: DirIndices(:)  ! (0:NumStep-1)
   integer(IntKi), intent(out)                :: ErrStat
   character(*), intent(out)                  :: ErrMsg

   character(*), parameter        :: RoutineName = 'amrex_find_subvols'
   character(c_char), allocatable :: dir_path(:)
   character(c_char), allocatable :: start_index(:)
   integer(c_int), allocatable    :: dir_indices_c(:)
   real(c_double)                 :: dt_c
   integer(c_int)                 :: num_step, subvol_c
   integer(c_int)                 :: err_stat_c
   character(c_char)              :: err_msg_c(ErrMsgLen)
   integer(IntKi)                 :: i, stat

   ErrStat = ErrID_None
   ErrMsg  = ""

#ifdef ENABLE_AMREX_LIB

   if (NumStep < 1) then
      call SetErrStat(ErrID_Fatal, "number of time steps must be at least 1", ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! Convert directory path to C type
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path) 

   ! Convert start directory to C type
   allocate(start_index(len_trim(StartIndex) + 1))
   start_index = transfer(trim(StartIndex) // c_null_char, start_index) 
   
   ! Transfer inputs to C types
   subvol_c = int(SubVol, c_int)
   num_step = int(NumStep, c_int)
   dt_c = real(DT, c_double)

   ! Receive buffer for the C call. Allocated 1-based here and rebased to 0 on the way out,
   ! since callers index the result with the (0-based) FAST.Farm time step number.
   allocate(dir_indices_c(NumStep), stat=stat)
   if (stat /= 0) then
      call SetErrStat(ErrID_Fatal, "error allocating dir_indices_c", ErrStat, ErrMsg, RoutineName)
      return
   end if
   dir_indices_c = -1_c_int

   ! Call C++ routine to build the time step -> directory index table
   call amrex_find_subvols_c(dir_path, subvol_c, dt_c, num_step, start_index, dir_indices_c, &
                             err_stat_c, err_msg_c, ErrMsgLen)

   ! Transfer outputs to fortran types
   ErrStat = int(err_stat_c, IntKi)
   ErrMsg = transfer(err_msg_c, ErrMsg)
   i = index(ErrMsg, c_null_char)
   if (i > 0) ErrMsg = ErrMsg(:i-1)

   ! Leave DirIndices unallocated on failure so a caller that ignores ErrStat trips the
   ! allocated() guard in ReadWindAMReX rather than silently reading zeros.
   if (ErrStat >= AbortErrLev) return

   allocate(DirIndices(0:NumStep-1), stat=stat)
   if (stat /= 0) then
      call SetErrStat(ErrID_Fatal, "error allocating DirIndices", ErrStat, ErrMsg, RoutineName)
      return
   end if
   DirIndices = int(dir_indices_c, IntKi)

#else
   call SetErrStat(ErrID_Fatal, "AMReX library unavailable. Enable with -DAMREX_READER during compile with cmake on Linux, or change FAST.Farm Mod_AmbWind type", ErrStat, ErrMsg, RoutineName)
#endif
end subroutine

! Parse a plotfile Header directly, without AMReX, and return the grid information it holds.
! This is the fast path the sub-volume search uses once it has verified, on the starting
! directory, that the text agrees with amrex_read_header. Exposed so that agreement can be
! tested on real plotfiles. Ok is .false. if the header could not be parsed or describes a
! plotfile this reader does not accept.
subroutine amrex_parse_header_text(DirPath, Ok, Time, nXYZ, dXYZ, oXYZ)
   character(*), intent(in)      :: DirPath
   logical, intent(out)          :: Ok
   real(DbKi), intent(out)       :: Time
   integer(IntKi), intent(out)   :: nXYZ(3)
   real(ReKi), intent(out)       :: dXYZ(3)
   real(ReKi), intent(out)       :: oXYZ(3)

   character(c_char), allocatable :: dir_path(:)
   integer(c_int)    :: ok_c, dims(3)
   real(c_double)    :: t, origin(3), gridSpacing(3)

   Ok = .false.; Time = 0.0_DbKi; nXYZ = 0; dXYZ = 0.0_ReKi; oXYZ = 0.0_ReKi

#ifdef ENABLE_AMREX_LIB
   allocate(dir_path(len_trim(DirPath) + 1))
   dir_path = transfer(trim(DirPath) // c_null_char, dir_path)
   call amrex_header_text_c(dir_path, t, dims, gridSpacing, origin, ok_c)
   Ok = (ok_c /= 0)
   if (Ok) then
      Time = real(t, DbKi)
      nXYZ = int(dims, IntKi)
      dXYZ = real(gridSpacing, ReKi)
      oXYZ = real(origin, ReKi)
   end if
#endif
end subroutine

end module
