module test_wd_maxplanes_warning

use testdrive, only: new_unittest, unittest_type, error_type, check
use WakeDynamics
use WakeDynamics_Types
use NWTC_Library

implicit none
private
public :: test_wd_maxplanes_warning_suite

contains

!> Collect all exported unit tests
subroutine test_wd_maxplanes_warning_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
               new_unittest("test_warning_issued_only_once", test_warning_issued_only_once), &
               new_unittest("test_first_warning_content", test_first_warning_content), &
               new_unittest("test_cap_counters", test_cap_counters), &
               new_unittest("test_cap_summary_none", test_cap_summary_none), &
               new_unittest("test_cap_summary_all_downstream", test_cap_summary_all_downstream), &
               new_unittest("test_cap_summary_mixed", test_cap_summary_mixed), &
               new_unittest("test_classify_plus_x_flow", test_classify_plus_x_flow), &
               new_unittest("test_classify_minus_x_flow", test_classify_minus_x_flow), &
               new_unittest("test_classify_y_dominant_flow", test_classify_y_dominant_flow), &
               new_unittest("test_classify_zero_ufarm_fallback", test_classify_zero_ufarm_fallback), &
               new_unittest("test_classify_outside_face", test_classify_outside_face) &
               ]
end subroutine

!> Regression test: once the number of tracked wake planes exceeds p%MaxNumPlanes,
!! WD_UpdateStates clamps the count and issues an ErrID_Warn. With a small
!! MaxNumPlanes and no removal (merging/buffer-exit) happening, this condition
!! recurs on every subsequent call. OtherState%MaxPlanesWarned should ensure the
!! warning is only issued on the first occurrence, not on every following call.
subroutine test_warning_issued_only_once(error)
   type(error_type), allocatable, intent(out) :: error

   type(WD_InitInputType)       :: InitInp
   type(WD_InputType)           :: u
   type(WD_ParameterType)       :: p
   type(WD_ContinuousStateType) :: x
   type(WD_DiscreteStateType)   :: xd
   type(WD_ConstraintStateType) :: z
   type(WD_OtherStateType)      :: OtherState
   type(WD_OutputType)          :: y
   type(WD_MiscVarType)         :: m
   type(WD_InitOutputType)      :: InitOut
   integer(IntKi)               :: errStat
   character(ErrMsgLen)         :: errMsg
   real(DbKi), parameter        :: DT_low = 1.0_DbKi
   integer(IntKi), parameter    :: MaxNumPlanes = 3
   integer(IntKi)               :: n
   integer(IntKi)               :: warnCount

   errStat = ErrID_None
   errMsg = ''

   ! --- Minimal, valid WakeDynamics (Polar model) initialization input
   InitInp%TurbNum = 1
   InitInp%OutFileRoot = 'test_wd_maxplanes_warning'
   InitInp%MaxNumPlanes = MaxNumPlanes
   ! Generous low-res domain bounds: planes are never dropped via OOB merging,
   ! so the only thing keeping NumPlanes at the cap is the clamp itself.
   InitInp%LowResBounds(:, 1) = -1.0e6_ReKi
   InitInp%LowResBounds(:, 2) = 1.0e6_ReKi

   InitInp%InputFileData%Mod_Wake = Mod_Wake_Polar
   InitInp%InputFileData%RotorDiamRef = 20.0_ReKi
   InitInp%InputFileData%dr = 5.0_ReKi
   InitInp%InputFileData%NumRadii = 3
   InitInp%InputFileData%NumDFull = 15.0_ReKi
   InitInp%InputFileData%NumDBuff = 5.0_ReKi
   InitInp%InputFileData%f_c = 0.17_ReKi
   InitInp%InputFileData%C_NearWake = 1.8_ReKi
   InitInp%InputFileData%k_vAmb = 0.05_ReKi
   InitInp%InputFileData%C_vAmb_FMin = 1.0_ReKi
   InitInp%InputFileData%C_vAmb_DMin = 0.0_ReKi
   InitInp%InputFileData%C_vAmb_DMax = 1.0_ReKi
   InitInp%InputFileData%C_vAmb_Exp = 0.01_ReKi
   InitInp%InputFileData%k_vShr = 0.016_ReKi
   InitInp%InputFileData%C_vShr_FMin = 0.2_ReKi
   InitInp%InputFileData%C_vShr_DMin = 3.0_ReKi
   InitInp%InputFileData%C_vShr_DMax = 25.0_ReKi
   InitInp%InputFileData%C_vShr_Exp = 0.1_ReKi
   InitInp%InputFileData%Mod_WakeDiam = 1

   call WD_Init(InitInp, u, p, x, xd, z, OtherState, y, m, DT_low, InitOut, errStat, errMsg)
   call check(error, errStat < AbortErrLev, "WD_Init failed: "//trim(errMsg))
   if (allocated(error)) return

   ! --- Steady, uniform axial inflow so plane advection is simple and predictable
   u%xhat_disk = (/1.0_ReKi, 0.0_ReKi, 0.0_ReKi/)
   u%YawErr = 0.0_ReKi
   u%psi_skew = 0.0_ReKi
   u%chi_skew = 0.0_ReKi
   u%p_hub = (/0.0_ReKi, 0.0_ReKi, 90.0_ReKi/)
   u%Vx_wind_disk = 8.0_ReKi
   u%TI_amb = 0.1_ReKi
   u%D_rotor = 20.0_ReKi
   u%Vx_rel_disk = 8.0_ReKi
   u%Ct_azavg = 0.0_ReKi
   u%Cq_azavg = 0.0_ReKi
   u%V_plane(1, :) = 8.0_ReKi
   u%V_plane(2, :) = 0.0_ReKi
   u%V_plane(3, :) = 0.0_ReKi
   u%Ufarm = (/8.0_ReKi, 0.0_ReKi, 0.0_ReKi/)

   ! --- Advance well past MaxNumPlanes so the exceeded-cap clamp is hit repeatedly.
   warnCount = 0
   do n = 0, 4*MaxNumPlanes
      errStat = ErrID_None
      errMsg = ''
      call WD_UpdateStates(real(n, DbKi)*DT_low, n, u, p, x, xd, z, OtherState, m, errStat, errMsg)
      call check(error, errStat < AbortErrLev, "WD_UpdateStates failed: "//trim(errMsg))
      if (allocated(error)) return
      if (index(errMsg, 'exceeded the allowed number') > 0) warnCount = warnCount + 1
      call check(error, NINT(xd%NumPlanes) <= p%MaxNumPlanes, "NumPlanes exceeded MaxNumPlanes despite clamp")
      if (allocated(error)) return
   end do

   call check(error, warnCount == 1, "Expected the MaxNumPlanes-exceeded warning exactly once")
   if (allocated(error)) return

end subroutine

!> Initialize a WakeDynamics instance with MaxNumPlanes = 3 and steady axial inflow along +X
subroutine init_wd(turbNum, u, p, x, xd, z, OtherState, y, m, errStat, errMsg)
   integer(IntKi),               intent(in   ) :: turbNum
   type(WD_InputType),           intent(  out) :: u
   type(WD_ParameterType),       intent(  out) :: p
   type(WD_ContinuousStateType), intent(  out) :: x
   type(WD_DiscreteStateType),   intent(  out) :: xd
   type(WD_ConstraintStateType), intent(  out) :: z
   type(WD_OtherStateType),      intent(  out) :: OtherState
   type(WD_OutputType),          intent(  out) :: y
   type(WD_MiscVarType),         intent(  out) :: m
   integer(IntKi),               intent(  out) :: errStat
   character(*),                 intent(  out) :: errMsg
   type(WD_InitInputType)       :: InitInp
   type(WD_InitOutputType)      :: InitOut

   InitInp%TurbNum = turbNum
   InitInp%OutFileRoot = 'test_wd_maxplanes_warning'
   InitInp%MaxNumPlanes = 3
   InitInp%LowResBounds(:, 1) = -1.0e6_ReKi
   InitInp%LowResBounds(:, 2) = 1.0e6_ReKi
   InitInp%InputFileData%Mod_Wake = Mod_Wake_Polar
   InitInp%InputFileData%RotorDiamRef = 20.0_ReKi
   InitInp%InputFileData%dr = 5.0_ReKi
   InitInp%InputFileData%NumRadii = 3
   InitInp%InputFileData%NumDFull = 15.0_ReKi
   InitInp%InputFileData%NumDBuff = 5.0_ReKi
   InitInp%InputFileData%f_c = 0.17_ReKi
   InitInp%InputFileData%C_NearWake = 1.8_ReKi
   InitInp%InputFileData%k_vAmb = 0.05_ReKi
   InitInp%InputFileData%C_vAmb_FMin = 1.0_ReKi
   InitInp%InputFileData%C_vAmb_DMin = 0.0_ReKi
   InitInp%InputFileData%C_vAmb_DMax = 1.0_ReKi
   InitInp%InputFileData%C_vAmb_Exp = 0.01_ReKi
   InitInp%InputFileData%k_vShr = 0.016_ReKi
   InitInp%InputFileData%C_vShr_FMin = 0.2_ReKi
   InitInp%InputFileData%C_vShr_DMin = 3.0_ReKi
   InitInp%InputFileData%C_vShr_DMax = 25.0_ReKi
   InitInp%InputFileData%C_vShr_Exp = 0.1_ReKi
   InitInp%InputFileData%Mod_WakeDiam = 1
   call WD_Init(InitInp, u, p, x, xd, z, OtherState, y, m, 1.0_DbKi, InitOut, errStat, errMsg)
   if (errStat >= AbortErrLev) return

   u%xhat_disk = (/1.0_ReKi, 0.0_ReKi, 0.0_ReKi/)
   u%YawErr = 0.0_ReKi
   u%psi_skew = 0.0_ReKi
   u%chi_skew = 0.0_ReKi
   u%p_hub = (/0.0_ReKi, 0.0_ReKi, 90.0_ReKi/)
   u%Vx_wind_disk = 8.0_ReKi
   u%TI_amb = 0.1_ReKi
   u%D_rotor = 20.0_ReKi
   u%Vx_rel_disk = 8.0_ReKi
   u%Ct_azavg = 0.0_ReKi
   u%Cq_azavg = 0.0_ReKi
   u%V_plane(1, :) = 8.0_ReKi
   u%V_plane(2, :) = 0.0_ReKi
   u%V_plane(3, :) = 0.0_ReKi
   u%Ufarm = (/8.0_ReKi, 0.0_ReKi, 0.0_ReKi/)
end subroutine

!> The first cap warning names the turbine, the time, the distance downstream and the global position
subroutine test_first_warning_content(error)
   type(error_type), allocatable, intent(out) :: error
   type(WD_InputType)           :: u
   type(WD_ParameterType)       :: p
   type(WD_ContinuousStateType) :: x
   type(WD_DiscreteStateType)   :: xd
   type(WD_ConstraintStateType) :: z
   type(WD_OtherStateType)      :: OtherState
   type(WD_OutputType)          :: y
   type(WD_MiscVarType)         :: m
   integer(IntKi)               :: errStat, n
   character(ErrMsgLen)         :: errMsg, firstMsg
   real(ReKi)                   :: x0, p0(3)
   logical                      :: found

   call init_wd(7, u, p, x, xd, z, OtherState, y, m, errStat, errMsg)
   call check(error, errStat < AbortErrLev, "WD_Init failed: "//trim(errMsg))
   if (allocated(error)) return

   found = .false.
   do n = 0, 12
      if (NINT(xd%NumPlanes) >= p%MaxNumPlanes .and. .not. found) then
         x0 = xd%x_plane(p%MaxNumPlanes-1)
         p0 = xd%p_plane(:, p%MaxNumPlanes-1)
      end if
      errStat = ErrID_None
      errMsg = ''
      call WD_UpdateStates(real(n, DbKi), n, u, p, x, xd, z, OtherState, m, errStat, errMsg)
      call check(error, errStat < AbortErrLev, "WD_UpdateStates failed: "//trim(errMsg))
      if (allocated(error)) return
      if (index(errMsg, 'exceeded the allowed number') > 0 .and. .not. found) then
         found = .true.
         firstMsg = errMsg
         call check(error, index(firstMsg, 'turbine 7') > 0, "Warning lacks turbine number: "//trim(firstMsg))
         if (allocated(error)) return
         call check(error, index(firstMsg, 'T = '//trim(adjustl(f1(real(n, ReKi))))//' s') > 0, "Warning lacks time: "//trim(firstMsg))
         if (allocated(error)) return
         call check(error, index(firstMsg, trim(adjustl(f1(x0)))//' m downstream') > 0, "Warning lacks x_plane: "//trim(firstMsg))
         if (allocated(error)) return
         call check(error, index(firstMsg, 'global position ('//trim(adjustl(f1(p0(1))))//', '//trim(adjustl(f1(p0(2))))//', '//trim(adjustl(f1(p0(3))))//')') > 0, &
                    "Warning lacks global position: "//trim(firstMsg))
         if (allocated(error)) return
         call check(error, index(firstMsg, 'inside the low-resolution domain') > 0, "Warning lacks classification: "//trim(firstMsg))
         if (allocated(error)) return
      end if
   end do
   call check(error, found, "No cap warning was issued")
end subroutine

!> NumCapRemoved counts the capped steps, and CapMinX keeps the minimum x_plane among removed planes
subroutine test_cap_counters(error)
   type(error_type), allocatable, intent(out) :: error
   type(WD_InputType)           :: u
   type(WD_ParameterType)       :: p
   type(WD_ContinuousStateType) :: x
   type(WD_DiscreteStateType)   :: xd
   type(WD_ConstraintStateType) :: z
   type(WD_OtherStateType)      :: OtherState
   type(WD_OutputType)          :: y
   type(WD_MiscVarType)         :: m
   integer(IntKi)               :: errStat, n, nCapped
   character(ErrMsgLen)         :: errMsg
   real(ReKi)                   :: minX, xSlot

   call init_wd(1, u, p, x, xd, z, OtherState, y, m, errStat, errMsg)
   call check(error, errStat < AbortErrLev, "WD_Init failed: "//trim(errMsg))
   if (allocated(error)) return
   call check(error, OtherState%NumCapRemoved == 0, "NumCapRemoved should start at 0")
   if (allocated(error)) return

   nCapped = 0
   minX = huge(1.0_ReKi)
   do n = 0, 14
      if (NINT(xd%NumPlanes) >= p%MaxNumPlanes) then
         nCapped = nCapped + 1
         xSlot = xd%x_plane(p%MaxNumPlanes-1)
         minX = min(minX, xSlot)
      end if
      call WD_UpdateStates(real(n, DbKi), n, u, p, x, xd, z, OtherState, m, errStat, errMsg)
      call check(error, errStat < AbortErrLev, "WD_UpdateStates failed: "//trim(errMsg))
      if (allocated(error)) return
   end do
   call check(error, nCapped > 1, "Test did not reach the cap repeatedly")
   if (allocated(error)) return
   call check(error, OtherState%NumCapRemoved == nCapped, "NumCapRemoved does not match the number of capped steps")
   if (allocated(error)) return
   call check(error, OtherState%CapMinX == minX, "CapMinX is not the minimum removed x_plane")
   if (allocated(error)) return
   call check(error, OtherState%NumCapRemovedDownstream == 0, "No removal should be beyond the downstream end")
   if (allocated(error)) return
   call check(error, len_trim(WD_CapSummary(p, OtherState)) > 0, "Summary should not be empty after removals")
end subroutine

!> Left-justified one-decimal string (same format as the warning text)
function f1(v) result(str)
   real(ReKi), intent(in) :: v
   character(32)          :: str
   write(str,'(F0.1)') v
   if (str(1:1) == '.') str = '0'//trim(str)
   if (str(1:2) == '-.') str = '-0'//trim(str(2:))
end function

subroutine test_cap_summary_none(error)
   type(error_type), allocatable, intent(out) :: error
   type(WD_ParameterType)  :: p
   type(WD_OtherStateType) :: os
   p%TurbNum = 3; p%MaxNumPlanes = 79
   os%NumCapRemoved = 0
   call check(error, len_trim(WD_CapSummary(p, os)) == 0, "Summary should be empty when nothing was removed")
end subroutine

subroutine test_cap_summary_all_downstream(error)
   type(error_type), allocatable, intent(out) :: error
   type(WD_ParameterType)  :: p
   type(WD_OtherStateType) :: os
   character(1024)         :: msg
   p%TurbNum = 3; p%MaxNumPlanes = 79
   os%NumCapRemoved = 19; os%NumCapRemovedDownstream = 19; os%CapDownstreamFace = '+X'
   msg = WD_CapSummary(p, os)
   call check(error, index(msg, 'Turbine 3') > 0, "Missing turbine number: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, '19 wake planes') > 0, "Missing count: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, 'all beyond the +X end of the low-resolution domain') > 0, "Missing all-downstream text: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, 'The wake may end slightly short of that boundary.') > 0, "Missing 'short of that boundary' text: "//trim(msg)); if (allocated(error)) return
   call check(error, index(msg, 'not affected') == 0, "Message must not claim the wake was unaffected: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, 'Closest removal') == 0, "All-downstream message should not report the closest removal")
end subroutine

subroutine test_cap_summary_mixed(error)
   type(error_type), allocatable, intent(out) :: error
   type(WD_ParameterType)  :: p
   type(WD_OtherStateType) :: os
   character(1024)         :: msg
   p%TurbNum = 3; p%MaxNumPlanes = 79
   os%NumCapRemoved = 19; os%NumCapRemovedDownstream = 7; os%CapDownstreamFace = '-Y'
   os%CapMinX = 702.6_ReKi; os%CapMinT = 1530.0_DbKi
   os%CapMinP = (/1220.4_ReKi, 498.1_ReKi, 91.0_ReKi/)
   msg = WD_CapSummary(p, os)
   call check(error, index(msg, '7 beyond the -Y end of the low-resolution domain, 12 elsewhere') > 0, "Missing counts: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, '702.6 m downstream at T = 1530.0 s') > 0, "Missing closest removal: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, 'global position (1220.4, 498.1, 91.0)') > 0, "Missing closest position: "//trim(msg))
   if (allocated(error)) return
   call check(error, index(msg, 'not affected') == 0, "Mixed message must not claim the wake was unaffected")
end subroutine

!> Common bounds for classification tests: X in [0,1000], Y in [-200,200], Z in [0,300]
subroutine set_bounds(b)
   real(ReKi), intent(out) :: b(3,2)
   b(:,1) = (/0.0_ReKi, -200.0_ReKi, 0.0_ReKi/)
   b(:,2) = (/1000.0_ReKi, 200.0_ReKi, 300.0_ReKi/)
end subroutine

subroutine test_classify_plus_x_flow(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)   :: b(3,2)
   logical      :: down
   character(2) :: dirF, outF
   call set_bounds(b)
   call WD_ClassifyPlaneRemoval((/1100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/8.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, down, "Beyond +X with +X flow should be downstream-end")
   if (allocated(error)) return
   call check(error, dirF == '+X', "Face label should be +X")
   if (allocated(error)) return
   call WD_ClassifyPlaneRemoval((/500.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/8.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, .not. down, "Inside the domain should not be downstream-end")
   if (allocated(error)) return
   call check(error, len_trim(outF) == 0, "Inside the domain should have no outside face")
end subroutine

subroutine test_classify_minus_x_flow(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)   :: b(3,2)
   logical      :: down
   character(2) :: dirF, outF
   call set_bounds(b)
   call WD_ClassifyPlaneRemoval((/-100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/-1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/-8.0_ReKi,0.5_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, down, "Beyond -X with -X flow should be downstream-end")
   if (allocated(error)) return
   call check(error, dirF == '-X', "Face label should be -X")
   if (allocated(error)) return
   call WD_ClassifyPlaneRemoval((/1100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/-1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/-8.0_ReKi,0.5_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, .not. down, "Beyond +X with -X flow should not be downstream-end")
   if (allocated(error)) return
   call check(error, outF == '+X', "Outside face should be +X")
end subroutine

subroutine test_classify_y_dominant_flow(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)   :: b(3,2)
   logical      :: down
   character(2) :: dirF, outF
   call set_bounds(b)
   call WD_ClassifyPlaneRemoval((/500.0_ReKi, -250.0_ReKi, 90.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/2.0_ReKi,-7.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, down, "Beyond -Y with Y-dominant negative flow should be downstream-end")
   if (allocated(error)) return
   call check(error, dirF == '-Y', "Face label should be -Y")
   if (allocated(error)) return
   ! Beyond +X is not downstream-end when the flow is Y-dominant
   call WD_ClassifyPlaneRemoval((/1100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/2.0_ReKi,-7.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, .not. down, "Beyond +X with Y-dominant flow should not be downstream-end")
end subroutine

subroutine test_classify_zero_ufarm_fallback(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)   :: b(3,2)
   logical      :: down
   character(2) :: dirF, outF
   call set_bounds(b)
   ! Ufarm = 0: use the plane's own xhat
   call WD_ClassifyPlaneRemoval((/1100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/0.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, down .and. dirF == '+X', "Fallback to +X xhat should classify beyond +X as downstream-end")
   if (allocated(error)) return
   call WD_ClassifyPlaneRemoval((/500.0_ReKi, -250.0_ReKi, 90.0_ReKi/), (/0.1_ReKi,-1.0_ReKi,0.0_ReKi/), (/0.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, down .and. dirF == '-Y', "Fallback to -Y xhat should classify beyond -Y as downstream-end")
   if (allocated(error)) return
   call WD_ClassifyPlaneRemoval((/1100.0_ReKi, 0.0_ReKi, 90.0_ReKi/), (/-1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/0.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, .not. down, "Fallback to -X xhat: beyond +X is not downstream-end")
end subroutine

subroutine test_classify_outside_face(error)
   type(error_type), allocatable, intent(out) :: error
   real(ReKi)   :: b(3,2)
   logical      :: down
   character(2) :: dirF, outF
   call set_bounds(b)
   call WD_ClassifyPlaneRemoval((/500.0_ReKi, 0.0_ReKi, -5.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/8.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, (.not. down) .and. outF == '-Z', "Below Z should report the -Z face")
   if (allocated(error)) return
   call WD_ClassifyPlaneRemoval((/500.0_ReKi, 0.0_ReKi, 350.0_ReKi/), (/1.0_ReKi,0.0_ReKi,0.0_ReKi/), (/8.0_ReKi,0.0_ReKi,0.0_ReKi/), b, down, dirF, outF)
   call check(error, (.not. down) .and. outF == '+Z', "Above Z should report the +Z face")
end subroutine

end module
