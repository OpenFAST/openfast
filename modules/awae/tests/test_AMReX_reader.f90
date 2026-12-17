!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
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
module test_AMReX_reader
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use NWTC_Library
   use amrex_utils
   use AWAE_Types, only: AWAE_ParameterType
   use AWAE_IO, only: ReadWindAMReX, ReadWindAMReX_Partial, AMReXBoxLayout, AMReXStartTimesDiffer
 
   implicit none

contains

   subroutine run_test_AMReX_reader(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [ &
                  new_unittest("AMReX_test_read_subvol_0", AMReX_test_read_subvol_0), &
                  new_unittest("AMReX_test_read_subvol_1", AMReX_test_read_subvol_1), &
                  new_unittest("AMReX_test_amrex_find_subvols_1", AMReX_test_amrex_find_subvols_1), &
                  new_unittest("AMReX_test_amrex_find_subvols_2", AMReX_test_amrex_find_subvols_2), &
                  new_unittest("AMReX_test_amrex_find_subvols_3", AMReX_test_amrex_find_subvols_3), &
                  new_unittest("AMReX_test_find_subvols_variable_stride", AMReX_test_find_subvols_variable_stride), &
                  new_unittest("AMReX_test_find_subvols_missing_step", AMReX_test_find_subvols_missing_step), &
                  new_unittest("AMReX_test_find_subvols_duplicate_step", AMReX_test_find_subvols_duplicate_step), &
                  new_unittest("AMReX_test_find_subvols_out_of_tolerance", AMReX_test_find_subvols_out_of_tolerance), &
                  new_unittest("AMReX_test_find_subvols_wide_index", AMReX_test_find_subvols_wide_index), &
                  new_unittest("AMReX_test_ReadWindAMReX_lookup", AMReX_test_ReadWindAMReX_lookup), &
                  new_unittest("AMReX_test_ReadWindAMReX_out_of_range", AMReX_test_ReadWindAMReX_out_of_range), &
                  new_unittest("AMReX_test_ReadWindAMReX_wide_index", AMReX_test_ReadWindAMReX_wide_index), &
                  new_unittest("AMReX_test_ReadWindAMReX_no_table", AMReX_test_ReadWindAMReX_no_table), &
                  new_unittest("AMReX_test_find_subvols_stale_beyond_window", AMReX_test_find_subvols_stale_beyond_window), &
                  new_unittest("AMReX_test_find_subvols_real_tiled", AMReX_test_find_subvols_real_tiled), &
                  new_unittest("AMReX_test_read_real_tiled", AMReX_test_read_real_tiled), &
                  new_unittest("AMReX_test_header_text_agrees_on_tiled", AMReX_test_header_text_agrees_on_tiled), &
                  new_unittest("AMReX_test_header_text_disagrees_on_subset", AMReX_test_header_text_disagrees_on_subset), &
                  new_unittest("AMReX_test_find_subvols_prefix_form", AMReX_test_find_subvols_prefix_form), &
                  new_unittest("AMReX_test_find_subvols_fast_verify", AMReX_test_find_subvols_fast_verify), &
                  new_unittest("AMReX_test_find_subvols_fast_verify_missing", AMReX_test_find_subvols_fast_verify_missing), &
                  new_unittest("AMReX_test_read_data_wrong_dims", AMReX_test_read_data_wrong_dims), &
                  new_unittest("AMReX_test_read_xytiled_full", AMReX_test_read_xytiled_full), &
                  new_unittest("AMReX_test_read_masked_one_cell", AMReX_test_read_masked_one_cell), &
                  new_unittest("AMReX_test_read_masked_L_shape", AMReX_test_read_masked_L_shape), &
                  new_unittest("AMReX_test_read_masked_all", AMReX_test_read_masked_all), &
                  new_unittest("AMReX_test_read_masked_none", AMReX_test_read_masked_none), &
                  new_unittest("AMReX_test_read_masked_bad_mask", AMReX_test_read_masked_bad_mask), &
                  new_unittest("AMReX_test_read_masked_wrong_dims", AMReX_test_read_masked_wrong_dims), &
                  new_unittest("AMReX_test_ReadWindAMReX_Partial_lookup", AMReX_test_ReadWindAMReX_Partial_lookup), &
                  new_unittest("AMReX_test_box_layout", AMReX_test_box_layout), &
                  new_unittest("AMReX_test_box_layout_wrong_dims", AMReX_test_box_layout_wrong_dims), &
                  new_unittest("AMReX_test_AMReXBoxLayout_lookup", AMReX_test_AMReXBoxLayout_lookup), &
                  new_unittest("AMReX_test_start_times_differ", AMReX_test_start_times_differ) &
                  ]
   end subroutine

   subroutine AMReX_test_read_subvol_0(error)
      
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvolmultiple_0_00006"
      real(SiKi), allocatable :: data(:,:,:,:)
      integer(IntKi)          :: ErrStat
      character(ErrMsgLen)    :: ErrMsg
      integer(IntKi)          :: i, j, k
      integer(IntKi)          :: dims(3)
      real(DbKi)              :: time
      real(ReKi)              :: origin(3), gridSpacing(3), gridSize(3), bounds(2,3)

      ! Read header
      call amrex_read_header(trim(DirPath), time, dims, gridSpacing, origin, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return
      if (ErrStat /= ErrID_None) print*, "ErrMsg = ", ErrMsg

      ! Calculate grid size
      gridSize = gridSpacing*real(dims - 1, ReKi)

      ! Calculate the grid bounds
      bounds(1,:) = origin
      bounds(2,:) = origin + gridSize

      ! Check time
      call check(error, time, 0.6_DbKi); if (allocated(error)) return

      ! Check dimensions
      call check(error, dims(1), 3_c_int, more="dims(1)"); if (allocated(error)) return
      call check(error, dims(2), 4_c_int, more="dims(2)"); if (allocated(error)) return
      call check(error, dims(3), 5_c_int, more="dims(3)"); if (allocated(error)) return

      ! Check spacing
      call check(error, gridSpacing(1), 1.0_ReKi, more="gridSpacing(1)"); if (allocated(error)) return
      call check(error, gridSpacing(2), 1.0_ReKi, more="gridSpacing(2)"); if (allocated(error)) return
      call check(error, gridSpacing(3), 1.0_ReKi, more="gridSpacing(3)"); if (allocated(error)) return

      ! Check grid size
      call check(error, gridSize(1), 2.0_ReKi, more="gridSize(1)"); if (allocated(error)) return
      call check(error, gridSize(2), 3.0_ReKi, more="gridSize(2)"); if (allocated(error)) return
      call check(error, gridSize(3), 4.0_ReKi, more="gridSize(3)"); if (allocated(error)) return

      ! Check lower bounds
      call check(error, bounds(1,1), 6.5_ReKi, more="origin(1)"); if (allocated(error)) return
      call check(error, bounds(1,2), 6.5_ReKi, more="origin(2)"); if (allocated(error)) return
      call check(error, bounds(1,3), 6.5_ReKi, more="origin(3)"); if (allocated(error)) return

      ! Check upper bounds
      call check(error, bounds(2,1), 8.5_ReKi, more="ub(1)"); if (allocated(error)) return
      call check(error, bounds(2,2), 9.5_ReKi, more="ub(2)"); if (allocated(error)) return
      call check(error, bounds(2,3), 10.5_ReKi, more="ub(3)"); if (allocated(error)) return

      ! Display grid properties
      print*, "dir         = ", trim(DirPath)
      print*, "time        = ", time
      print*, "dims        = ", dims
      print*, "origin      = ", origin
      print*, "gridSpacing = ", gridSpacing
      print*, "gridSize    = ", gridSize
      print*, "lb          = ", bounds(1,:)
      print*, "ub          = ", bounds(2,:)
      print*, "nPoints     = ", product(dims)

      ! Allocate data array and fill with value
      call AllocAry(data, 3, dims(1), dims(2), dims(3), "data", ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return
      data = 9999.0_c_float

      ! Read grid data
      call amrex_read_data(trim(DirPath), data, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return

      ! Print the grid data
      do k = 1, dims(3)
         do j = 1, dims(2)
            do i = 1, dims(1)
               print*, i,j,k, data(1,i,j,k), data(2,i,j,k), data(3,i,j,k)
            end do
         end do
      end do

   end subroutine

   subroutine AMReX_test_read_subvol_1(error)
      
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvolmultiple_1_00016"
      real(SiKi), allocatable :: data(:,:,:,:)
      integer(IntKi)          :: ErrStat
      character(ErrMsgLen)    :: ErrMsg
      integer(IntKi)          :: i, j, k
      integer(IntKi)          :: dims(3)
      real(DbKi)              :: time
      real(ReKi)              :: origin(3), gridSpacing(3), gridSize(3), bounds(2,3)

      ! Read header
      call amrex_read_header(trim(DirPath), time, dims, gridSpacing, origin, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return
      if (ErrStat /= ErrID_None) print*, "ErrMsg = ", ErrMsg

      ! Calculate grid size
      gridSize = gridSpacing*real(dims - 1, ReKi)

      ! Calculate the grid bounds
      bounds(1,:) = origin
      bounds(2,:) = origin + gridSize

      ! Check time
      call check(error, time, 1.6_DbKi); if (allocated(error)) return

      ! Check dimensions
      call check(error, dims(1), 2_c_int, more="dims(1)"); if (allocated(error)) return
      call check(error, dims(2), 3_c_int, more="dims(2)"); if (allocated(error)) return
      call check(error, dims(3), 5_c_int, more="dims(3)"); if (allocated(error)) return

      ! Check spacing
      call check(error, gridSpacing(1), 1.0_ReKi, more="gridSpacing(1)"); if (allocated(error)) return
      call check(error, gridSpacing(2), 1.0_ReKi, more="gridSpacing(2)"); if (allocated(error)) return
      call check(error, gridSpacing(3), 1.0_ReKi, more="gridSpacing(3)"); if (allocated(error)) return

      ! Check grid size
      call check(error, gridSize(1), 1.0_ReKi, more="gridSize(1)"); if (allocated(error)) return
      call check(error, gridSize(2), 2.0_ReKi, more="gridSize(2)"); if (allocated(error)) return
      call check(error, gridSize(3), 4.0_ReKi, more="gridSize(3)"); if (allocated(error)) return

      ! Check lower bounds
      call check(error, bounds(1,1), 6.5_ReKi, more="origin(1)"); if (allocated(error)) return
      call check(error, bounds(1,2), 6.5_ReKi, more="origin(2)"); if (allocated(error)) return
      call check(error, bounds(1,3), 6.5_ReKi, more="origin(3)"); if (allocated(error)) return

      ! Check upper bounds
      call check(error, bounds(2,1), 7.5_ReKi, more="ub(1)"); if (allocated(error)) return
      call check(error, bounds(2,2), 8.5_ReKi, more="ub(2)"); if (allocated(error)) return
      call check(error, bounds(2,3), 10.5_ReKi, more="ub(3)"); if (allocated(error)) return

      ! Display grid properties
      print*, "dir         = ", trim(DirPath)
      print*, "time        = ", time
      print*, "dims        = ", dims
      print*, "origin      = ", origin
      print*, "gridSpacing = ", gridSpacing
      print*, "gridSize    = ", gridSize
      print*, "lb          = ", bounds(1,:)
      print*, "ub          = ", bounds(2,:)
      print*, "nPoints     = ", product(dims)

      ! Allocate data array and fill with value
      call AllocAry(data, 3, dims(1), dims(2), dims(3), "data", ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return
      data = 9999.0_c_float

      ! Read grid data
      call amrex_read_data(trim(DirPath), data, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None); if (allocated(error)) return

      ! Print the grid data
      do k = 1, dims(3)
         do j = 1, dims(2)
            do i = 1, dims(1)
               print*, i,j,k, data(1,i,j,k), data(2,i,j,k), data(3,i,j,k)
            end do
         end do
      end do

   end subroutine

   ! Test finding sub-volumes with start index of 0 and actual DT
   subroutine AMReX_test_amrex_find_subvols_1(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolmultiple"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.6_DbKi
      integer(IntKi), parameter  :: NumSteps = 5
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [0, 6, 12, 18, 24]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return

      call check(error, lbound(DirIndices,1), 0, more="lbound"); if (allocated(error)) return
      call check(error, ubound(DirIndices,1), NumSteps-1, more="ubound"); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Test finding sub-volumes with nonzero start index and actual DT
   ! Sub-volume 1 has DT = 0.8 so this finds every directory starting at index 16
   subroutine AMReX_test_amrex_find_subvols_2(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolmultiple"
      integer(IntKi), parameter  :: SubVol = 1
      real(DbKi), parameter      :: DT = 0.8_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "00016"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [16, 24, 32]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return

      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Test finding sub-volumes with nonzero start index and larger DT
   ! Sub-volume 0 actual DT = 0.6 so this test skips every other directory
   ! starting at index 6
   subroutine AMReX_test_amrex_find_subvols_3(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolmultiple"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 1.2_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "00006"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [6, 18, 30]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return

      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Sub-volume directories written with a varying solver time step: the output interval is a
   ! uniform 0.1 s but the step index stride changes from 4 to 2 part way through, as happens when
   ! AMR-Wind transitions from time.initial_dt to fixed_dt. Header times carry the floating-point
   ! drift observed in real data. Before directories were matched by time this failed with
   ! "inconsistent delta between indices '00008' and '00010'".
   subroutine AMReX_test_find_subvols_variable_stride(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolvardt"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 5
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [0, 4, 8, 10, 12]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return

      call check(error, lbound(DirIndices,1), 0, more="lbound"); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Asking for one step more than exists must name the missing step, not report a bare count
   subroutine AMReX_test_find_subvols_missing_step(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolvardt"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 6
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "time step 5") > 0, .true., &
                 more="message should name the missing step: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! Two directories whose header times land on the same step is ambiguous and must be rejected
   subroutine AMReX_test_find_subvols_duplicate_step(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolvardt"
      integer(IntKi), parameter  :: SubVol = 1
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 2
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "claim time step 1") > 0, .true., &
                 more="message should report the duplicated step: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! A directory sitting off the step grid by more than the tolerance should be reported as a
   ! near miss, so the user is pointed at the file rather than left with a bare count mismatch
   subroutine AMReX_test_find_subvols_out_of_tolerance(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolvardt"
      integer(IntKi), parameter  :: SubVol = 2
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 2
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "outside") > 0, .true., &
                 more="message should flag the near miss: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! Directory indices that grow past the width of DirStartIndex. AMReX pads to a minimum width and
   ! widens beyond it, so a six-digit index follows a five-digit one. Comparing the suffixes as text
   ! silently drops those directories, because "100000" sorts before "99998".
   subroutine AMReX_test_find_subvols_wide_index(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolwide"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "99998"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [99998, 100000, 100002]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return

      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! ---------------------------------------------------------------------------------------
   ! ReadWindAMReX: resolving a time step to a directory
   !
   ! These cover the contract between the index table built during initialization and the
   ! read itself: the table is indexed by the 0-based FAST.Farm time step, and the directory
   ! suffix is zero-padded to at least DirIndexLen characters and widened beyond it when the
   ! index needs more digits.
   ! ---------------------------------------------------------------------------------------

   ! Step n must resolve to the directory the table names for it, not to a computed index.
   ! Table [0, 6, 12] means step 1 is directory 00006; read it and compare against reading
   ! that directory directly.
   subroutine AMReX_test_ReadWindAMReX_lookup(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType)   :: p
      real(SiKi), allocatable    :: viaTable(:,:,:,:), direct(:,:,:,:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      ! Sub-volume 0 of the subvolmultiple fixture set is a 3x4x5 grid
      allocate(viaTable(3,3,4,5)); allocate(direct(3,3,4,5))

      p%WindFilePath = "data/subvolmultiple"
      p%DirIndexLen  = 5
      allocate(p%DirIndexLow(0:2))
      p%DirIndexLow = [0, 6, 12]

      call ReadWindAMReX(0, 1, p, viaTable, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="ReadWindAMReX: "//trim(ErrMsg)); if (allocated(error)) return

      call amrex_read_data("data/subvolmultiple_0_00006", direct, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data: "//trim(ErrMsg)); if (allocated(error)) return

      call check(error, all(viaTable == direct), .true., &
                 more="step 1 did not resolve to directory 00006"); if (allocated(error)) return

   end subroutine

   ! A step outside the table is a hard error. It must never be clamped to the nearest
   ! entry, which would silently freeze the inflow for the rest of the run.
   subroutine AMReX_test_ReadWindAMReX_out_of_range(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType)   :: p
      real(SiKi), allocatable    :: dat(:,:,:,:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      allocate(dat(3,3,4,5))
      p%WindFilePath = "data/subvolmultiple"
      p%DirIndexLen  = 5
      allocate(p%DirIndexLow(0:2))
      p%DirIndexLow = [0, 6, 12]

      call ReadWindAMReX(0, 3, p, dat, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "only steps 0 through 2") > 0, .true., &
                 more="message should report the available range: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! An index needing more digits than DirIndexLen must widen the field rather than overflow
   ! it. The subvolwide fixtures run 99998 -> 100000 -> 100002 with a five-character start
   ! index, so step 1 can only be read if the suffix widened to six digits; a fixed-width
   ! write would have produced '*****' and failed to open anything.
   subroutine AMReX_test_ReadWindAMReX_wide_index(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType)   :: p
      real(SiKi), allocatable    :: viaTable(:,:,:,:), direct(:,:,:,:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      allocate(viaTable(3,3,4,5)); allocate(direct(3,3,4,5))

      p%WindFilePath = "data/subvolwide"
      p%DirIndexLen  = 5
      allocate(p%DirIndexLow(0:2))
      p%DirIndexLow = [99998, 100000, 100002]

      call ReadWindAMReX(0, 1, p, viaTable, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="ReadWindAMReX: "//trim(ErrMsg)); if (allocated(error)) return

      call amrex_read_data("data/subvolwide_0_100000", direct, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data: "//trim(ErrMsg)); if (allocated(error)) return

      call check(error, all(viaTable == direct), .true., &
                 more="six-digit index did not resolve to directory 100000"); if (allocated(error)) return

   end subroutine

   ! If initialization never populated the table, say so instead of reading whatever a
   ! zero-filled lookup would point at.
   subroutine AMReX_test_ReadWindAMReX_no_table(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType)   :: p
      real(SiKi), allocatable    :: dat(:,:,:,:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      allocate(dat(3,3,4,5))
      p%WindFilePath = "data/subvolmultiple"
      p%DirIndexLen  = 5

      call ReadWindAMReX(0, 0, p, dat, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "never populated") > 0, .true., &
                 more="message should name the cause: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! ---------------------------------------------------------------------------------------
   ! Scan robustness and the fast header path
   ! ---------------------------------------------------------------------------------------

   ! A leftover directory from an earlier run can carry a time far past the window on a LOWER
   ! index than valid data (different time step, same index base). The ascending-index walk
   ! must not stop there while steps are still unclaimed: 00002 has t = 5.0 but 00004 and
   ! 00008 hold steps 1 and 2.
   subroutine AMReX_test_find_subvols_stale_beyond_window(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolstale"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [0, 4, 8]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Real Kynema/AMR-Wind sub-volume output layout: one FAB tiling the domain box, three masked
   ! velocity components, headers exactly as written by the sampler. Unlike the hand-built
   ! subvolmultiple fixtures, the Header domain box equals the Cell_H box union here, so the
   ! text-parse fast path engages. The FAB payloads were replaced by a known field
   ! (u = 1+i, v = 2+j, w = 3+k in 0-based cell indices) so the read can be checked exactly.
   subroutine AMReX_test_find_subvols_real_tiled(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvoltiled"
      integer(IntKi), parameter  :: SubVol = 1
      real(DbKi), parameter      :: DT = 0.1_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "31220"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [31220, 31224, 31228]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   subroutine AMReX_test_read_real_tiled(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvoltiled_1_31220"
      real(SiKi), allocatable :: data(:,:,:,:)
      integer(IntKi)          :: ErrStat, dims(3)
      character(ErrMsgLen)    :: ErrMsg
      real(DbKi)              :: time
      real(ReKi)              :: origin(3), gridSpacing(3)

      call amrex_read_header(DirPath, time, dims, gridSpacing, origin, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_header: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, dims(1), 18, more="dims(1)"); if (allocated(error)) return
      call check(error, dims(2), 18, more="dims(2)"); if (allocated(error)) return
      call check(error, dims(3), 19, more="dims(3)"); if (allocated(error)) return
      call check(error, gridSpacing(1), 8.0_ReKi, thr=1.0e-6_ReKi, more="dx"); if (allocated(error)) return

      allocate(data(3, dims(1), dims(2), dims(3)))
      call amrex_read_data(DirPath, data, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data: "//trim(ErrMsg)); if (allocated(error)) return
      ! Known payload: u = 1+i, v = 2+j, w = 3+k with 0-based cell indices, checked at the corners
      ! and an interior point. This also pins the component order and the x-fastest layout.
      call check(error, data(1,1,1,1),    1.0_SiKi, thr=1.0e-6_SiKi, more="u(0,0,0)");    if (allocated(error)) return
      call check(error, data(2,1,1,1),    2.0_SiKi, thr=1.0e-6_SiKi, more="v(0,0,0)");    if (allocated(error)) return
      call check(error, data(3,1,1,1),    3.0_SiKi, thr=1.0e-6_SiKi, more="w(0,0,0)");    if (allocated(error)) return
      call check(error, data(1,18,1,1),  18.0_SiKi, thr=1.0e-6_SiKi, more="u(17,0,0)");   if (allocated(error)) return
      call check(error, data(2,1,18,1),  19.0_SiKi, thr=1.0e-6_SiKi, more="v(0,17,0)");   if (allocated(error)) return
      call check(error, data(3,1,1,19),  21.0_SiKi, thr=1.0e-6_SiKi, more="w(0,0,18)");   if (allocated(error)) return
      call check(error, data(1,5,7,9),    5.0_SiKi, thr=1.0e-6_SiKi, more="u(4,6,8)");    if (allocated(error)) return
      call check(error, data(2,5,7,9),    8.0_SiKi, thr=1.0e-6_SiKi, more="v(4,6,8)");    if (allocated(error)) return
      call check(error, data(3,5,7,9),   11.0_SiKi, thr=1.0e-6_SiKi, more="w(4,6,8)");    if (allocated(error)) return

   end subroutine

   ! The fast path is only trusted after the text parse agrees with amrex_read_header on the
   ! starting directory. On real sub-volume output it must agree exactly.
   subroutine AMReX_test_header_text_agrees_on_tiled(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvoltiled_1_31220"
      logical                 :: ok
      integer(IntKi)          :: ErrStat, dimsA(3), dimsT(3), i
      character(ErrMsgLen)    :: ErrMsg
      real(DbKi)              :: timeA, timeT
      real(ReKi)              :: originA(3), dxA(3), originT(3), dxT(3)

      call amrex_read_header(DirPath, timeA, dimsA, dxA, originA, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_header: "//trim(ErrMsg)); if (allocated(error)) return
      call amrex_parse_header_text(DirPath, ok, timeT, dimsT, dxT, originT)
      call check(error, ok, .true., more="text parse should succeed on real output"); if (allocated(error)) return
      call check(error, timeT, timeA, thr=1.0e-9_DbKi, more="time"); if (allocated(error)) return
      do i = 1, 3
         call check(error, dimsT(i), dimsA(i), more="dims"); if (allocated(error)) return
         call check(error, dxT(i), dxA(i), thr=1.0e-6_ReKi, more="dx"); if (allocated(error)) return
         call check(error, originT(i), originA(i), thr=1.0e-3_ReKi, more="origin"); if (allocated(error)) return
      end do

   end subroutine

   ! The hand-built fixtures store a small box array inside a much larger domain box, so the
   ! text parse (domain) and amrex_read_header (box union) disagree on dims. That disagreement
   ! is exactly what makes the search fall back to the slow path for them -- record it.
   subroutine AMReX_test_header_text_disagrees_on_subset(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvolmultiple_0_00006"
      logical                 :: ok
      integer(IntKi)          :: ErrStat, dimsA(3), dimsT(3)
      character(ErrMsgLen)    :: ErrMsg
      real(DbKi)              :: timeA, timeT
      real(ReKi)              :: originA(3), dxA(3), originT(3), dxT(3)

      call amrex_read_header(DirPath, timeA, dimsA, dxA, originA, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_header: "//trim(ErrMsg)); if (allocated(error)) return
      call amrex_parse_header_text(DirPath, ok, timeT, dimsT, dxT, originT)
      call check(error, ok, .true., more="text parse should succeed"); if (allocated(error)) return
      call check(error, timeT, timeA, thr=1.0e-9_DbKi, more="time agrees"); if (allocated(error)) return
      call check(error, dimsT(1), 256, more="text dims are the domain box"); if (allocated(error)) return
      call check(error, dimsA(1), 3, more="reader dims are the box union"); if (allocated(error)) return

   end subroutine

   ! The scan lists the parent directory and matches its entries against the prefix. The entry
   ! paths the iterator hands back are not textually the prefix the caller passed -- a prefix with
   ! no directory of its own comes back as "./name", and a redundant separator is normalized away
   ! -- so the comparison has to be made on the final path component. Matching the whole path
   ! instead finds nothing beyond the starting directory even though every directory is present.
   subroutine AMReX_test_find_subvols_prefix_form(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data//subvolmultiple"
      integer(IntKi), parameter  :: SubVol = 0
      real(DbKi), parameter      :: DT = 0.6_DbKi
      integer(IntKi), parameter  :: NumSteps = 5
      character(*), parameter    :: StartIndex = "00000"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [0, 6, 12, 18, 24]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      call amrex_find_subvols(DirPath, SubVol, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_find_subvols: "//trim(ErrMsg)); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! amrex_read_data writes the destination by grid index, so a plotfile describing a different
   ! grid must be rejected rather than written past the end of the caller's array. The fixture
   ! grid is 3x4x5; ask for it into a 3x4x4 array.
   subroutine AMReX_test_read_data_wrong_dims(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter :: DirPath = "data/subvolmultiple_0_00006"
      real(SiKi), allocatable :: dat(:,:,:,:)
      integer(IntKi)          :: ErrStat
      character(ErrMsgLen)    :: ErrMsg

      allocate(dat(3,3,4,4))
      call amrex_read_data(DirPath, dat, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "do not match") > 0, .true., &
                 more="message should report the dimension mismatch: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   !-------------------------------------------------------------------------------------------------------------------------------
   ! Masked (partial) reads. The fixture data/subvolxytiled_0_00000 (made by data/gen_subvolxytiled.py) is a 6x6x4 grid split
   ! into 2x2x2 boxes: X cells 0-2 | 3-5, Y cells 0-3 | 4-5, Z cells 0-1 | 2-3, with box indices starting at (10,20,5).
   ! Each value is 1000*c + 100*i + 10*j + k (c = component 0-2; i, j, k = 0-based grid-relative cell index).
   ! The read mask is X-Y only, so each of the four X-Y box footprints is read over both Z boxes, or not at all.
   !-------------------------------------------------------------------------------------------------------------------------------

   ! Expected value of the xytiled fixture
   pure real(SiKi) function xytiled_value(c, i, j, k)
      integer(IntKi), intent(in) :: c, i, j, k
      xytiled_value = real(1000*c + 100*i + 10*j + k, SiKi)
   end function

   ! Check that every cell in a read footprint holds the fixture value and every other cell still holds Sentinel.
   ! Footprint f = iX + 2*(iY-1) for X box iX (1: cells 0-2, 2: 3-5) and Y box iY (1: cells 0-3, 2: 4-5).
   ! dat is indexed (1:3, 1:6, 1:6, 1:4).
   subroutine check_xytiled_footprints(error, dat, FootprintRead, Sentinel, label)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi),                    intent(in)  :: dat(:,:,:,:)
      logical,                       intent(in)  :: FootprintRead(4)
      real(SiKi),                    intent(in)  :: Sentinel
      character(*),                  intent(in)  :: label
      integer(IntKi) :: c, i, j, k, f
      do k = 0, 3
         do j = 0, 5
            do i = 0, 5
               f = merge(1, 2, i <= 2) + 2*merge(0, 1, j <= 3)
               do c = 0, 2
                  if (FootprintRead(f)) then
                     call check(error, dat(c+1,i+1,j+1,k+1), xytiled_value(c, i, j, k), &
                                more=label//": wrong value in a read box at (c,i,j,k) = ("//trim(Num2LStr(c))//","// &
                                trim(Num2LStr(i))//","//trim(Num2LStr(j))//","//trim(Num2LStr(k))//")")
                  else
                     call check(error, dat(c+1,i+1,j+1,k+1), Sentinel, &
                                more=label//": cell of a box that should not be read was modified at (c,i,j,k) = ("// &
                                trim(Num2LStr(c))//","//trim(Num2LStr(i))//","//trim(Num2LStr(j))//","//trim(Num2LStr(k))//")")
                  end if
                  if (allocated(error)) return
               end do
            end do
         end do
      end do
   end subroutine

   ! The full reader reads the fixture correctly, which validates the fixture itself
   subroutine AMReX_test_read_xytiled_full(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,4)
      integer(IntKi)       :: ErrStat
      character(ErrMsgLen) :: ErrMsg
      call amrex_read_data("data/subvolxytiled_0_00000", dat, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data: "//trim(ErrMsg)); if (allocated(error)) return
      call check_xytiled_footprints(error, dat, [.true., .true., .true., .true.], -1.0_SiKi, "full read")
   end subroutine

   ! One marked cell (X 4, Y 5) is in footprint 4 (X 3-5, Y 4-5): its two boxes are read whole, nothing else
   subroutine AMReX_test_read_masked_one_cell(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,4)
      integer(IntKi)       :: mask(0:5,0:5)
      integer(IntKi)       :: ErrStat, nRead, nBoxes
      character(ErrMsgLen) :: ErrMsg
      dat = -1.0_SiKi
      mask = 0;  mask(4,5) = 1
      call amrex_read_data_masked("data/subvolxytiled_0_00000", dat, mask, ErrStat, ErrMsg, nRead, nBoxes)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data_masked: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, nBoxes, 8, more="total number of boxes"); if (allocated(error)) return
      call check(error, nRead, 2, more="one footprint, two Z boxes"); if (allocated(error)) return
      call check_xytiled_footprints(error, dat, [.false., .false., .false., .true.], -1.0_SiKi, "one cell")
   end subroutine

   ! An L-shaped mask (footprints 1, 2 and 3; not 4) that no single box can represent: 6 boxes
   subroutine AMReX_test_read_masked_L_shape(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,4)
      integer(IntKi)       :: mask(0:5,0:5)
      integer(IntKi)       :: ErrStat, nRead, nBoxes
      character(ErrMsgLen) :: ErrMsg
      dat = -1.0_SiKi
      mask = 0
      mask(0:1, 0:5) = 1        ! X 0-1, all Y: footprints 1 and 3
      mask(3:5, 2:3) = 1        ! X 3-5, Y 2-3: footprint 2
      call amrex_read_data_masked("data/subvolxytiled_0_00000", dat, mask, ErrStat, ErrMsg, nRead, nBoxes)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data_masked: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, nRead, 6, more="three footprints, two Z boxes each"); if (allocated(error)) return
      call check_xytiled_footprints(error, dat, [.true., .true., .true., .false.], -1.0_SiKi, "L shape")
   end subroutine

   ! A mask marking every cell gives exactly the full read
   subroutine AMReX_test_read_masked_all(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: part(3,6,6,4), full(3,6,6,4)
      integer(IntKi)       :: mask(6,6)
      integer(IntKi)       :: ErrStat, nRead, nBoxes
      character(ErrMsgLen) :: ErrMsg
      part = -1.0_SiKi
      mask = 1
      call amrex_read_data_masked("data/subvolxytiled_0_00000", part, mask, ErrStat, ErrMsg, nRead, nBoxes)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data_masked: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, nRead, nBoxes, more="all boxes are read"); if (allocated(error)) return
      call amrex_read_data("data/subvolxytiled_0_00000", full, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, all(part == full), .true., more="masked read of every cell differs from the full read")
   end subroutine

   ! An empty mask reads nothing and is not an error
   subroutine AMReX_test_read_masked_none(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,4)
      integer(IntKi)       :: mask(6,6)
      integer(IntKi)       :: ErrStat, nRead, nBoxes
      character(ErrMsgLen) :: ErrMsg
      dat = -1.0_SiKi
      mask = 0
      call amrex_read_data_masked("data/subvolxytiled_0_00000", dat, mask, ErrStat, ErrMsg, nRead, nBoxes)
      call check(error, ErrStat, ErrID_None, more="amrex_read_data_masked: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, nRead, 0, more="no boxes are read"); if (allocated(error)) return
      call check(error, all(dat == -1.0_SiKi), .true., more="data was modified")
   end subroutine

   ! A mask that does not match the X-Y extent of the grid is a fatal error, and nothing is written
   subroutine AMReX_test_read_masked_bad_mask(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,4)
      integer(IntKi)       :: mask(6,5)
      integer(IntKi)       :: ErrStat
      character(ErrMsgLen) :: ErrMsg
      dat = -1.0_SiKi
      mask = 1
      call amrex_read_data_masked("data/subvolxytiled_0_00000", dat, mask, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "read mask") > 0, .true., more=trim(ErrMsg)); if (allocated(error)) return
      call check(error, all(dat == -1.0_SiKi), .true., more="data was modified")
   end subroutine

   ! The plotfile is validated like the full reader: a destination of the wrong size is a fatal error
   subroutine AMReX_test_read_masked_wrong_dims(error)
      type(error_type), allocatable, intent(out) :: error
      real(SiKi)           :: dat(3,6,6,5)
      integer(IntKi)       :: mask(6,6)
      integer(IntKi)       :: ErrStat
      character(ErrMsgLen) :: ErrMsg
      dat = -1.0_SiKi
      mask = 1
      call amrex_read_data_masked("data/subvolxytiled_0_00000", dat, mask, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "do not match") > 0, .true., &
                 more="message should report the dimension mismatch: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, all(dat == -1.0_SiKi), .true., more="data was modified")
   end subroutine

   ! ReadWindAMReX_Partial resolves the directory through the index table, like ReadWindAMReX
   subroutine AMReX_test_ReadWindAMReX_Partial_lookup(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType) :: p
      real(SiKi)               :: dat(3,6,6,4)
      integer(IntKi)           :: mask(0:5,0:5)
      integer(IntKi)           :: ErrStat, nRead, nBoxes
      character(ErrMsgLen)     :: ErrMsg
      p%WindFilePath = "data/subvolxytiled"
      p%DirIndexLen  = 5
      allocate(p%DirIndexLow(0:0))
      p%DirIndexLow = [0]
      dat = -1.0_SiKi
      mask = 0;  mask(0:2, 0:3) = 1   ! footprint 1
      call ReadWindAMReX_Partial(0, 0, p, dat, mask, ErrStat, ErrMsg, nRead, nBoxes)
      call check(error, ErrStat, ErrID_None, more="ReadWindAMReX_Partial: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, nRead, 2, more="boxes read"); if (allocated(error)) return
      call check_xytiled_footprints(error, dat, [.true., .false., .false., .false.], -1.0_SiKi, "via table")
      if (allocated(error)) return

      ! Out-of-range step: same error as ReadWindAMReX
      call ReadWindAMReX_Partial(0, 1, p, dat, mask, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error for a step outside the table")
   end subroutine

   ! Box layout of the tiled test plotfile: 2 x 2 x 2 boxes, X fastest then Y then Z, with the grid's lower corner
   ! (10, 20, 5) removed. Splits in 0-based grid indices as in gen_subvolxytiled.py.
   subroutine AMReX_test_box_layout(error)
      type(error_type), allocatable, intent(out) :: error
      integer(IntKi), parameter :: xs(2,2) = reshape([0,2, 3,5], [2,2])
      integer(IntKi), parameter :: ys(2,2) = reshape([0,3, 4,5], [2,2])
      integer(IntKi), parameter :: zs(2,2) = reshape([0,1, 2,3], [2,2])
      integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
      integer(IntKi)       :: ErrStat, ib, ix, iy, iz
      character(ErrMsgLen) :: ErrMsg
      call amrex_box_layout("data/subvolxytiled_0_00000", [6, 6, 4], BoxLo, BoxHi, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="amrex_box_layout: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, size(BoxLo, 1), 3, more="BoxLo first dimension"); if (allocated(error)) return
      call check(error, size(BoxLo, 2), 8, more="number of boxes"); if (allocated(error)) return
      call check(error, size(BoxHi, 2), 8, more="number of boxes in BoxHi"); if (allocated(error)) return
      ib = 0
      do iz = 1, 2
         do iy = 1, 2
            do ix = 1, 2
               ib = ib + 1
               call check(error, all(BoxLo(:,ib) == [xs(1,ix), ys(1,iy), zs(1,iz)]), .true., &
                          more="lower corner of box "//trim(Num2LStr(ib-1))); if (allocated(error)) return
               call check(error, all(BoxHi(:,ib) == [xs(2,ix), ys(2,iy), zs(2,iz)]), .true., &
                          more="upper corner of box "//trim(Num2LStr(ib-1))); if (allocated(error)) return
            end do
         end do
      end do
   end subroutine

   ! Grid dimensions that disagree with the plotfile are fatal
   subroutine AMReX_test_box_layout_wrong_dims(error)
      type(error_type), allocatable, intent(out) :: error
      integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
      integer(IntKi)       :: ErrStat
      character(ErrMsgLen) :: ErrMsg
      call amrex_box_layout("data/subvolxytiled_0_00000", [6, 6, 5], BoxLo, BoxHi, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "do not match") > 0, .true., &
                 more="message should report the dimension mismatch: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, size(BoxLo, 2), 0, more="no boxes returned on error")
   end subroutine

   ! AMReXBoxLayout resolves the directory through the index table
   subroutine AMReX_test_AMReXBoxLayout_lookup(error)
      type(error_type), allocatable, intent(out) :: error
      type(AWAE_ParameterType) :: p
      integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
      integer(IntKi)           :: ErrStat
      character(ErrMsgLen)     :: ErrMsg
      p%WindFilePath = "data/subvolxytiled"
      p%DirIndexLen  = 5
      allocate(p%DirIndexLow(0:0))
      p%DirIndexLow = [0]
      call AMReXBoxLayout(0, 0, p, [6, 6, 4], BoxLo, BoxHi, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="AMReXBoxLayout: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, size(BoxLo, 2), 8, more="number of boxes"); if (allocated(error)) return
      call AMReXBoxLayout(0, 1, p, [6, 6, 4], BoxLo, BoxHi, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error for a step outside the table")
   end subroutine

   ! Fast verification: once one high-resolution sub-volume has been fully scanned, later
   ! sub-volumes with the same (directory, dt, step count, start index) are verified by directory
   ! NAME against its table, without reading their per-step headers. Sub-volume 2's middle
   ! directory deliberately carries a bogus header time (9999 s): a full header scan would reject
   ! it, so this test passing proves the fast name-only path handled the sub-volume -- which is
   ! the documented trade-off of fast verification. Its start directory IS still read: a wrong
   ! start time is caught. Set FF_AMREX_FULL_VERIFY=1 at run time to force full scans instead.
   ! NOTE: the suite must run WITHOUT FF_AMREX_FULL_VERIFY in the environment -- that variable
   ! forces full scans, and this test (and the next) then fails by design.
   subroutine AMReX_test_find_subvols_fast_verify(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolmultiple"
      real(DbKi), parameter      :: DT = 0.8_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "00016"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi), parameter  :: Expected(0:NumSteps-1) = [16, 24, 32]
      integer(IntKi)             :: ErrStat, i
      character(ErrMsgLen)       :: ErrMsg

      ! Establish the reference table with a full scan of sub-volume 1
      call amrex_find_subvols(DirPath, 1_IntKi, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="reference scan: "//trim(ErrMsg)); if (allocated(error)) return

      ! Sub-volume 2 is fast-verified against it and returns the identical table
      call amrex_find_subvols(DirPath, 2_IntKi, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="fast verify: "//trim(ErrMsg)); if (allocated(error)) return

      call check(error, lbound(DirIndices,1), 0, more="lbound"); if (allocated(error)) return
      do i = 0, NumSteps-1
         call check(error, DirIndices(i), Expected(i), more="step "//trim(Num2LStr(i))); if (allocated(error)) return
      end do

   end subroutine

   ! Fast verification must still fail loudly when a later sub-volume has no directory for an
   ! index the reference table requires (sub-volume 3 is missing index 24)
   subroutine AMReX_test_find_subvols_fast_verify_missing(error)
      type(error_type), allocatable, intent(out) :: error
      character(*), parameter    :: DirPath = "data/subvolmultiple"
      real(DbKi), parameter      :: DT = 0.8_DbKi
      integer(IntKi), parameter  :: NumSteps = 3
      character(*), parameter    :: StartIndex = "00016"

      integer(IntKi), allocatable :: DirIndices(:)
      integer(IntKi)             :: ErrStat
      character(ErrMsgLen)       :: ErrMsg

      ! Establish the reference table with a full scan of sub-volume 1
      call amrex_find_subvols(DirPath, 1_IntKi, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_None, more="reference scan: "//trim(ErrMsg)); if (allocated(error)) return

      call amrex_find_subvols(DirPath, 3_IntKi, DT, NumSteps, StartIndex, &
                              DirIndices, ErrStat, ErrMsg)
      call check(error, ErrStat, ErrID_Fatal, more="expected a fatal error"); if (allocated(error)) return
      call check(error, index(ErrMsg, "index 24") > 0, .true., &
                 more="message should name the missing index: "//trim(ErrMsg)); if (allocated(error)) return
      call check(error, index(ErrMsg, "time step 1") > 0, .true., &
                 more="message should name the missing step: "//trim(ErrMsg)); if (allocated(error)) return

   end subroutine

   ! Starting times of the low- and high-resolution sub-volumes must agree: sub-volumes offset by a constant
   ! (0 s and 10 s) have matching relative tables and would otherwise be combined
   subroutine AMReX_test_start_times_differ(error)
      type(error_type), allocatable, intent(out) :: error
      call check(error, AMReXStartTimesDiffer(0.0_DbKi, 10.0_DbKi), .true., more="0 s and 10 s"); if (allocated(error)) return
      call check(error, AMReXStartTimesDiffer(15000.0_DbKi, 15000.1_DbKi), .true., more="0.1 s apart"); if (allocated(error)) return
      call check(error, AMReXStartTimesDiffer(0.0_DbKi, 0.0_DbKi), .false., more="equal times"); if (allocated(error)) return
      ! round-off in the plotfile header time is not a difference
      call check(error, AMReXStartTimesDiffer(15000.0_DbKi, 15000.0_DbKi + 1.0e-7_DbKi), .false., more="round-off")
   end subroutine

end module
