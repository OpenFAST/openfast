!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2019-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of AeroDyn.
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
module FVW_SUBS

   use NWTC_LIBRARY
   use FVW_TYPES
   use FVW_VortexTools
   use FVW_BiotSavart

   implicit none
   type :: T_Panl
     type(T_SrcPanlParam), pointer :: p_Src =>null()
     type(T_SrcPanlMisc) , pointer :: m_Src =>null()
     type(T_SrcPanlVar)  , pointer :: z_Src =>null()
   endtype

   ! --- Module parameters
   ! Circulation solving methods
   integer(IntKi), parameter :: idCircPolarData     = 1
   integer(IntKi), parameter :: idCircNoFlowThrough = 2
   integer(IntKi), parameter :: idCircPrescribed    = 3
   integer(IntKi), parameter, dimension(2) :: idCircVALID = (/idCircPolarData, idCircPrescribed /)
   ! Integration method
   integer(IntKi), parameter :: idRK4      = 1
   integer(IntKi), parameter :: idAB4      = 2
   integer(IntKi), parameter :: idABM4     = 3
   integer(IntKi), parameter :: idPredictor= 4
   integer(IntKi), parameter :: idEuler1   = 5
   integer(IntKi), parameter, dimension(2) :: idIntMethodVALID      = (/idEuler1, idRK4 /)
   ! Diffusion method
   integer(IntKi), parameter :: idDiffusionNone       = 0
   integer(IntKi), parameter :: idDiffusionCoreSpread = 1
   integer(IntKi), parameter :: idDiffusionPSE        = 2
   integer(IntKi), parameter, dimension(1) :: idDiffusionVALID      = (/idDiffusionNone /)
   ! Regularization Method
   integer(IntKi), parameter :: idRegConstant   = 1
   integer(IntKi), parameter :: idRegStretching = 2
   integer(IntKi), parameter :: idRegAge        = 3
   integer(IntKi), parameter, dimension(2) :: idRegMethodVALID      = (/idRegConstant,idRegAge/)
   ! Regularization determination method
   integer(IntKi), parameter :: idRegDeterConstant  = 0
   integer(IntKi), parameter :: idRegDeterAuto      = 1
   integer(IntKi), parameter :: idRegDeterChord     = 2
   integer(IntKi), parameter :: idRegDeterSpan      = 3
   integer(IntKi), parameter, dimension(4) :: idRegDeterVALID      = (/idRegDeterConstant, idRegDeterAuto, idRegDeterChord, idRegDeterSpan /)
   ! Shear model
   integer(IntKi), parameter :: idShearNone   = 0
   integer(IntKi), parameter :: idShearMirror = 1
   integer(IntKi), parameter, dimension(2) :: idShearVALID         = (/idShearNone, idShearMirror /)
   ! Velocity calculation method
   integer(IntKi), parameter :: idVelocityBasic    = 1
   integer(IntKi), parameter :: idVelocityTreePart = 2
   integer(IntKi), parameter :: idVelocityPart     = 3
   integer(IntKi), parameter :: idVelocityTreeSeg  = 4
   integer(IntKi), parameter, dimension(4) :: idVelocityVALID      = (/idVelocityBasic, idVelocityTreePart, idVelocityPart,&
                                                                       idVelocityTreeSeg/)

   real(ReKi), parameter :: CoreSpreadAlpha = 1.25643

   ! Implementation
   integer(IntKi), parameter :: FWnSpan=1  !< Number of spanwise far wake panels ! TODO make it an input later
   logical       , parameter :: DEV_VERSION=.False.
   logical       , parameter :: OLAF_PROFILING=.False.
contains

!==========================================================================
!> Helper function for 1d interpolation (interp1d)
function interpolation_array( xvals, yvals, xi, nOut, nIn )
   integer nOut, nIn, arindx, ilo
   real(ReKi), dimension( nOut ) :: interpolation_array, xi
   real(ReKi), dimension( nIn ) :: xvals, yvals, tmp2, tmp3
   real(ReKi)                         :: tmp1
   ilo = 1
   DO arindx = 1, nOut
      IF ( xi( arindx ) .LT. xvals( 1 )) THEN
         interpolation_array( arindx ) = yvals( 1 ) + ( xi( arindx ) - xvals( 1 )) / &
            & ( xvals( 2 ) - xvals( 1 )) * ( yvals( 2 ) - yvals( 1 ))
      ELSE IF ( xi( arindx ) .GT. xvals( nIn )) THEN
         interpolation_array( arindx ) = yvals( nIn - 1 ) + ( xi( arindx ) - &
            & xvals( nIn - 1 )) / ( xvals( nIn ) - xvals( nIn - 1 )) * &
            & ( yvals( nIn ) - yvals( nIn - 1 ))
      ELSE
         tmp1 = real( xi( arindx ), ReKi)
         tmp2 = real( xvals , ReKi)
         tmp3 = real( yvals , ReKi)
         interpolation_array( arindx ) = InterpBinReal( tmp1, tmp2, tmp3, ilo, nIn )
      END IF
   END DO
END FUNCTION interpolation_array
!==========================================================================

! =====================================================================================
!> Output blade circulation
subroutine Output_Gamma(CP, Gamma_LL, iW, iStep, iLabel, iIter)
   real( ReKi ), dimension( :, : ), intent(in   ) :: CP       !< Control Points
   real( ReKi ), dimension( : ),    intent(in   ) :: Gamma_LL !< Circulation on the lifting line
   integer( IntKi ),                intent(in   ) :: iW    !< Wing index
   integer( IntKi ),                intent(in   ) :: iStep    !< Call ID
   integer( IntKi ),                intent(in   ) :: iLabel    !< Call ID
   integer( IntKi ),                intent(in   ) :: iIter    !< Call ID
   character(len=255) :: filename
   integer :: i
   integer :: iUnit
   real(ReKi) :: norm
   call GetNewUnit(iUnit)
   ! TODO output folder
   CALL MKDIR('Gamma')
   write(filename,'(A,I0,A,I0,A,I0,A,I0,A)')'Gamma/Gamma_step',int(iStep),'_lab',iLabel,'_it',iIter,'_Wing',int(iW),'.txt'
   OPEN(unit = iUnit, file = trim(filename), status="unknown", action="write")
   write(iUnit,'(A)') 'norm_[m],x_[m],y_[m],z_[m], Gamma_[m^2/s]'
   do i=1,size(Gamma_LL)
      norm=sqrt(CP(1,i)**2+CP(2,i)**2+CP(3,i)**2)
      write(iUnit,'(E14.7,A,E14.7,A,E14.7,A,E14.7,A,E14.7)') norm,',', CP(1,i),',',CP(2,i),',',CP(3,i),',', Gamma_LL(i)
   enddo
   if (iUnit>0) close(iUnit)
endsubroutine Output_Gamma
! =====================================================================================
!> Read a delimited file  containing a circulation and interpolate it on the requested Control Points
!! The input file is a delimited file with one line of header.
!! Each following line consists of two columns: r/R_[-] and Gamma_[m^2/s]
subroutine ReadAndInterpGamma(CirculationFileName, s_CP_LL, L, Gamma_CP_LL, ErrStat, ErrMsg)
   character(len=*),           intent(in   ) :: CirculationFileName !< Input file to read
   real(ReKi), dimension(:),   intent(in   ) :: s_CP_LL             !< Spanwise location of the lifting CP [m]
   real(ReKi),                 intent(in   ) :: L                   !< Full span of lifting line
   real(ReKi), dimension(:),   intent(out  ) :: Gamma_CP_LL         !< Interpolated circulation of the LL CP
   integer(IntKi),             intent(  out) :: ErrStat             !< Error status of the operation
   character(*),               intent(  out) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   ! Local
   integer(IntKi)       :: nLines
   integer(IntKi)       :: i
   integer(IntKi)       :: iStat
   integer(IntKi)       :: iUnit
   character(len=1054)  :: line
   integer(IntKi)       :: ErrStat2                                                           ! temporary Error status
   character(ErrMsgLen) :: ErrMsg2                                                            ! temporary Error message
   real(ReKi), dimension(:), allocatable :: sPrescr, GammaPrescr !< Radius
   real(ReKi), parameter :: ReNaN = huge(1.0_ReKi)
   ErrStat = ErrID_None
   ErrMsg  = ''
   ! TODO Poentially use ReadDelimFile Instead
   ! ---
   call GetNewUnit(iUnit)
   call OpenFInpFile(iUnit, CirculationFileName, errStat2, errMsg2); if(Failed()) return
   nLines=line_count(iUnit, errStat2, errMsg2)-1
   ! Read Header
   read(iUnit,*, iostat=errStat2) line ; if(Failed()) return
   ! Read table:  s/L [-], GammaPresc [m^2/s]
   call AllocAry(sPrescr    , nLines, 'sPrecr'    , errStat2, errMsg2); if(Failed()) return
   call AllocAry(GammaPrescr, nLines, 'GammaPrecr', errStat2, errMsg2); if(Failed()) return
   sPrescr     = ReNaN
   GammaPrescr = ReNaN
   do i=1,nLines
      read(iUnit,*, iostat=istat) sPrescr(i), GammaPrescr(i)
      if (istat/=0) then
         errStat2=ErrID_Fatal
         errMsg2='Error occurred while reading line '//num2lstr(i+1)//' of circulation file: '//trim(CirculationFileName)
         if(Failed()) return
      endif
   enddo
   if (any(GammaPrescr>=ReNaN).or.any(sPrescr>=ReNaN)) then
      errStat2=ErrID_Fatal
      errMsg2='Not all values were read properly (check the format) while reading the circulation file: '//trim(CirculationFileName)
      if(Failed()) return
   endif
   sPrescr = sPrescr * L
   ! NOTE: TODO TODO TODO THIS ROUTINE PERFORMS NASTY EXTRAPOLATION, SHOULD BE PLATEAUED
   Gamma_CP_LL =  interpolation_array(sPrescr, GammaPrescr, s_CP_LL, size(s_CP_LL), nLines)

   call CleanUp()
contains
   subroutine CleanUp()
      if(allocated(sPrescr)) deallocate(sPrescr)
      if(allocated(GammaPrescr)) deallocate(GammaPrescr)
      if (iUnit>0) close(iUnit)
   end subroutine

   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'ReadAndInterpGamma')
      Failed =  ErrStat >= AbortErrLev
      if (Failed) call CleanUp()
   end function Failed

endsubroutine ReadAndInterpGamma
! =====================================================================================

! --------------------------------------------------------------------------------
! --- Mapping functions
! --------------------------------------------------------------------------------

!> Make sure the First panel of the NW match the last panel of the Trailing edge
!!  - Same position of points
!!  - Same circulation
subroutine Map_LL_NW(p, m, z, x, ShedScale, ErrStat, ErrMsg )
   type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
   type(FVW_MiscVarType),           intent(in   )  :: m              !< Initial misc/optimization variables
   type(FVW_ConstraintStateType),   intent(in   )  :: z              !< Constraints states
   type(FVW_ContinuousStateType),   intent(inout)  :: x              !< Continuous states
   real(ReKi),                      intent(in)     :: ShedScale      !< Time scaling of shed vorticity
   integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
   character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   real(ReKi) :: Gamma_Prev, Gamma_new
   ! Local
   integer(IntKi) :: iSpan , iW
   ErrStat = ErrID_None
   ErrMsg  = ""

   if (p%WakeAtTE) then
      ! First panel of NW is the last lifting line panel
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan+1
            x%W(iW)%r_NW(1:3, iSpan, p%iNWStart-1) = m%W(iW)%r_LL(1:3, iSpan, 1)  ! iAge=1 (LL)
            x%W(iW)%r_NW(1:3, iSpan, p%iNWStart  ) = m%W(iW)%r_LL(1:3, iSpan, 2)  ! iAge=2 (TE)
         enddo
      enddo
      ! First panel of NW is the last lifting line panel
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan
            x%W(iW)%Gamma_NW(iSpan, p%iNWStart-1) = z%W(iW)%Gamma_LL(iSpan)  ! iAge=1
         enddo
      enddo
   else
      ! First panel of NW is the last lifting line panel
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan+1
            x%W(iW)%r_NW(1:3, iSpan, p%iNWStart  ) = m%W(iW)%r_LL(1:3, iSpan, 1)  ! iAge=1 (LL)
         enddo
      enddo
   endif

   ! Circulations are the same on both side of the TE
   if (p%nNWMax>p%iNWStart-1) then
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan
            x%W(iW)%Gamma_NW(iSpan, p%iNWStart  ) = z%W(iW)%Gamma_LL(iSpan)  ! iAge=2
         enddo
      enddo
   endif
   ! When subcycling, we make sure the new circulation progressively ramps up from the old one
   ! NOTE: subcycling needs improvement.
   !       Frequencies are introduced, even for prescribed circulation, when wake roll up is included
   !       If the wake is not free, the convection velocity is constant and there is no issue.
   !       As a test case, the elliptical wing with constant circulation can be used, with roll up
   !       The error seems to be bigger near the tip/root for this case.
   if(.false.) then
      if ((ShedScale<1.0_ReKi) .and. (m%nNW>=3)) then
         print*,'Scaling'
         do iW = 1,p%nWings
            do iSpan = 1,p%W(iW)%nSpan
               Gamma_Prev =  x%W(iW)%Gamma_NW(iSpan, p%iNWStart+1) ! Previous circulation
               Gamma_New  =  x%W(iW)%Gamma_NW(iSpan, p%iNWStart  )
               x%W(iW)%Gamma_NW(iSpan, p%iNWStart  )  = Gamma_New*ShedScale + (1.0_ReKi-ShedScale) * Gamma_Prev
            enddo
         enddo
      endif
   endif
end subroutine Map_LL_NW

!>  Map the last NW panel with the first FW panel
subroutine Map_NW_FW(p, m, z, x, ErrStat, ErrMsg)
   type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
   type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
   type(FVW_ConstraintStateType),   intent(in   )  :: z              !< Constraints states
   type(FVW_ContinuousStateType),   intent(inout)  :: x              !< Continuous states
   integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
   character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   integer(IntKi)            :: iW, iRoot, iTip
   real(ReKi), dimension(p%nWings) :: FWGamma
   real(ReKi), dimension(:),allocatable :: Gamma_t
   real(ReKi), dimension(:),allocatable :: sCoord
!    real(ReKi), dimension(p%W(iW)%nSpan+1) :: Gamma_t
!    real(ReKi), dimension(p%W(iW)%nSpan) :: sCoord
   real(ReKi) :: FWEpsTip, FWEpsRoot

   integer(IntKi), parameter :: iAgeFW=1   !< we update the first FW panel
   ErrStat = ErrID_None
   ErrMsg  = ""

   ! First Panel of Farwake has coordinates of last panel of near wake always
   if (p%nFWMax>0) then
      if (m%nNW==p%nNWMax) then
         ! First circulation of Farwake is taken as the max circulation of last NW column
         FWGamma(:)=0.0_ReKi
         do iW=1,p%nWings
            allocate(Gamma_t(p%W(iW)%nSpan+1)) ! TODO TODO TODO, store as misc
            allocate(sCoord(p%W(iW)%nSpan))
            if (p%FullCircStart>0 .and. m%nFW<3) then
               ! we might run into the issue that the circulation is 0
               m%W(iW)%iTip =-1
               m%W(iW)%iRoot=-1
            endif
            ! NOTE: on the first pass, m%iTip and m%iRoot are computed
            ! MirrorRotor: the reduction inside PlaceTipRoot takes maxval of the panel
            ! circulation, which on a mirrored wing's all-negative distribution would pick
            ! the weakest panel instead of the strongest; reduce in the clockwise
            ! convention and restore the wing's sign, leaving a clockwise rotor untouched.
            call PlaceTipRoot(p%W(iW)%nSpan, p%W(iW)%RotDir*x%W(iW)%Gamma_NW(:,m%nNW), x%W(iW)%r_NW(1:3,:,m%nNW), x%W(iW)%Eps_NW(1:3,:,m%nNW),& ! inputs
               m%W(iW)%iRoot, m%W(iW)%iTip, FWGamma(iW), FWEpsTip, FWEpsRoot) ! outputs
            x%W(iW)%Gamma_FW(1:FWnSpan,iAgeFW) = p%W(iW)%RotDir*FWGamma(iW)
            x%W(iW)%Eps_FW(3,1:FWnSpan,iAgeFW) = FWEpsTip  ! HACK tip put in third
            x%W(iW)%Eps_FW(2,1:FWnSpan,iAgeFW) = FWEpsRoot ! HACK root put in second
            x%W(iW)%Eps_FW(1,1:FWnSpan,iAgeFW) = FWEpsTip  ! For shed vorticity..
            deallocate(Gamma_t)
            deallocate(sCoord)
         enddo
      endif
      ! Far wake point always mapped to last near wake
      do iW=1,p%nWings
         if (m%nNW==p%nNWMax) then
            iTip  = m%W(iW)%iTip
            iRoot = m%W(iW)%iRoot
         else
            iRoot = 1
            iTip  = p%W(iW)%nSpan+1
         endif
         x%W(iW)%r_FW(1:3,1        ,iAgeFW) =  x%W(iW)%r_NW(1:3,iRoot,p%nNWMax+1) ! Point 1 (root)
         x%W(iW)%r_FW(1:3,FWnSpan+1,iAgeFW) =  x%W(iW)%r_NW(1:3,iTip ,p%nNWMax+1) ! Point FWnSpan (tip)
         !if ((FWnSpan==2)) then
         !   ! in between point
         !   x%W(iW)%r_FW(1:3,2,iAgeFW) =  x%W(iW)%r_NW(1:3,int(p%W(iW)%nSpan+1)/4 ,p%nNWMax+1) ! Point (mid)
         !else if ((FWnSpan>2)) then
         !   ErrMsg='Error: FWnSpan>2 not implemented.'
         !   ErrStat=ErrID_Fatal
         !   return
         !endif
      enddo
   endif
   if (.false.) print*,z%W(iW)%Gamma_LL(1) ! Just to avoid unused var warning
endsubroutine Map_NW_FW

!> Propagate the positions and circulation one index forward (loop from end to start)
subroutine PropagateWake(p, m, z, x, ErrStat, ErrMsg)
   type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
   type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
   type(FVW_ConstraintStateType),   intent(in   )  :: z              !< Constraints states
   type(FVW_ContinuousStateType),   intent(inout)  :: x              !< Continuous states
   integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
   character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   integer(IntKi) :: iSpan, iAge, iW
   ErrStat = ErrID_None
   ErrMsg  = ""

   ! -- Propagate far wake
      do iW=1,p%nWings
         do iAge=p%nFWMax+1,2,-1 !
            do iSpan=1,FWnSpan+1
               x%W(iW)%r_FW(1:3,iSpan,iAge) = x%W(iW)%r_FW(1:3,iSpan,iAge-1)
            enddo
         enddo
         x%W(iW)%r_FW(1:3,1:FWnSpan+1,1) = -999.9_ReKi ! Nullified
      enddo
   if (p%nFWMax>0) then
      do iW=1,p%nWings
         do iAge=p%nFWMax,2,-1
            do iSpan=1,FWnSpan
               x%W(iW)%Gamma_FW(iSpan,iAge) = x%W(iW)%Gamma_FW(iSpan,iAge-1)
               x%W(iW)%Eps_FW(:,iSpan,iAge) = x%W(iW)%Eps_FW(:,iSpan,iAge-1)
            enddo
         enddo
         x%W(iW)%Gamma_FW(1,1:FWnSpan-1) = -999.9_ReKi ! Nullified
         !x%W(iW)%Gamma_FW(:,1) = -999.9_ReKi ! Nullified  ! TODO TODO TODO FIX BUG
      enddo
   endif
   ! --- Propagate near wake
   do iW=1,p%nWings
      do iAge=p%nNWMax+1,p%iNWStart+1,-1
         do iSpan=1,p%W(iW)%nSpan+1
            x%W(iW)%r_NW(1:3,iSpan,iAge) = x%W(iW)%r_NW(1:3,iSpan,iAge-1)
         enddo
      enddo
      x%W(iW)%r_NW(1:3,:,1:p%iNWStart) = -999.9_ReKi ! Nullified
   enddo
   if (p%nNWMax>1) then
      do iW=1,p%nWings
         do iAge=p%nNWMax,p%iNWStart+1,-1
            do iSpan=1,p%W(iW)%nSpan
               x%W(iW)%Gamma_NW(iSpan,iAge) = x%W(iW)%Gamma_NW(iSpan,iAge-1)
               x%W(iW)%Eps_NW(:,iSpan,iAge) = x%W(iW)%Eps_NW(:,iSpan,iAge-1)
            enddo
         enddo
         x%W(iW)%Gamma_NW(:,1:p%iNWStart) = -999.9_ReKi ! Nullified
      enddo
   endif

   ! Temporary hack for sub-cycling since straight after wkae computation, the wake size will increase
   ! So we do a "fake" propagation here
   do iW=1,p%nWings
      do iAge=p%nFWMax+1,2,-1 !
         do iSpan=1,FWnSpan+1
            m%dxdt%W(iW)%r_FW(1:3,iSpan,iAge) = m%dxdt%W(iW)%r_FW(1:3,iSpan,iAge-1)
         enddo
      enddo
      !m%dxdt_FW(1:3,1:FWnSpan+1,1) = -999999_ReKi ! Important not nullified. The best would be to map the last NW convection velocity for this first row.
   enddo
   do iW=1,p%nWings
      do iAge=p%nNWMax+1,p%iNWStart+1,-1
         do iSpan=1,p%W(iW)%nSpan+1
            m%dxdt%W(iW)%r_NW(1:3,iSpan,iAge) = m%dxdt%W(iW)%r_NW(1:3,iSpan,iAge-1)
         enddo
      enddo
      m%dxdt%W(iW)%r_NW(1:3,:,1:p%iNWStart) = 0.0_ReKi ! Nullified, wing do no convect, handled by LL,NW mapping
   enddo

   if (.false.) print*,m%nNW,z%W(iW)%Gamma_LL(1) ! Just to avoid unused var warning
end subroutine PropagateWake


!> Print the states, useful for debugging
subroutine print_x_NW_FW(p, m, x, label, nSteps_in)
   type(FVW_ParameterType),         intent(in)  :: p              !< Parameters
   type(FVW_MiscVarType),           intent(in)  :: m              !< Initial misc/optimization variables
   type(FVW_ContinuousStateType),   intent(in)  :: x              !< Continuous states
   integer(IntKi),   optional,      intent(in)  :: nSteps_in      !< number of steps to limit to
   character(len=*),intent(in) :: label
   integer(IntKi) :: iAge, iW, nSteps
   character(len=1):: flag
   nSteps=99999999   ! big number
   if (present(nSteps_in)) nSteps = nSteps_in
   print*,'------------------------------------------------------------------'
   print'(A,I0,A,I0)',' NW .....................iNWStart:',p%iNWStart,' nNW:',m%nNW
   iW=1
   do iAge=1,min(p%nNWMax+1,nSteps)
      flag='X'
      if ((iAge)<= m%nNW+1) flag='.'
      print'(A,A,I0,A)',flag,'iAge ',iAge,'      Root              Tip'
      print*,trim(label)//'x', x%W(iW)%r_NW(1, 1, iAge), x%W(iW)%r_NW(1, p%W(iW)%nSpan+1, iAge)
      print*,trim(label)//'y', x%W(iW)%r_NW(2, 1, iAge), x%W(iW)%r_NW(2, p%W(iW)%nSpan+1, iAge)
      print*,trim(label)//'z', x%W(iW)%r_NW(3, 1, iAge), x%W(iW)%r_NW(3, p%W(iW)%nSpan+1, iAge)
      if (iAge<p%nNWMax+1) then
         print*,trim(label)//'g', x%W(iW)%Gamma_NW(1, iAge), x%W(iW)%Gamma_NW(p%W(iW)%nSpan, iAge)
         print*,trim(label)//'e', x%W(iW)%Eps_NW(1,1, iAge), x%W(iW)%Eps_NW(1,p%W(iW)%nSpan, iAge)
      endif
   enddo
   print'(A,I0)','FW <<<<<<<<<<<<<<<<<<<< nFW:',m%nFW
   do iAge=1,min(p%nFWMax+1,nSteps)
      flag='X'
      if ((iAge)<= m%nFW+1) flag='.'
      print'(A,A,I0,A)',flag,'iAge ',iAge,'      Root              Tip'
      print*,trim(label)//'x', x%W(iW)%r_FW(1, 1, iAge), x%W(iW)%r_FW(1, FWnSpan+1, iAge)
      print*,trim(label)//'y', x%W(iW)%r_FW(2, 1, iAge), x%W(iW)%r_FW(2, FWnSpan+1, iAge)
      print*,trim(label)//'z', x%W(iW)%r_FW(3, 1, iAge), x%W(iW)%r_FW(3, FWnSpan+1, iAge)
      if (iAge<p%nFWMax+1) then
         print*,trim(label)//'g', x%W(iW)%Gamma_FW(1,iAge), x%W(iW)%Gamma_FW(FWnSpan, iAge)
         print*,trim(label)//'e', x%W(iW)%Eps_FW(1,1, iAge), x%W(iW)%Eps_FW(1,FWnSpan, iAge)
      endif
   enddo
endsubroutine

!> Debug function to figure out if data have nan
logical function have_nan(p, m, x, z, u, label)
   type(FVW_ParameterType),         intent(in) :: p !< Parameters
   type(FVW_MiscVarType),           intent(in) :: m !< Initial misc/optimization variables
   type(FVW_ContinuousStateType),   intent(in) :: x !< Continuous states
   type(FVW_ConstraintStateType),   intent(in) :: z !< ConstrStates
   type(FVW_InputType),             intent(in) :: u(:) !< Input states
   character(len=*),                intent(in) :: label !< label for print
   integer :: iW
   have_nan=.False.
   do iW = 1,size(p%W)
      if (any(isnan(x%W(iW)%r_NW))) then
         print*,trim(label),'NaN in W(iW)%r_NW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(x%W(iW)%r_FW))) then
         print*,trim(label),'NaN in W(iW)%r_FW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(x%W(iW)%Gamma_NW))) then
         print*,trim(label),'NaN in G_NW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(x%W(iW)%Gamma_FW))) then
         print*,trim(label),'NaN in G_FW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(x%W(iW)%Eps_NW))) then
         print*,trim(label),'NaN in E_NW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(x%W(iW)%Eps_FW))) then
         print*,trim(label),'NaN in E_FW'//trim(num2lstr(iW))
         have_nan=.True.
      endif
      if (any(isnan(z%W(iW)%Gamma_LL))) then
         print*,trim(label),'NaN in G_LL'//trim(num2lstr(iW))
         have_nan=.True.
      endif
   enddo
   do iW=1,size(u)
      if (any(isnan(u(iW)%V_wind))) then
         print*,trim(label),'NaN in Vwind'//trim(num2lstr(iW))
         have_nan=.True.
      endif
   enddo
   if(.false.)print*,m%iStep ! unused var
endfunction
subroutine find_nan_1D(array, varname)
   real(ReKi), dimension(:), intent(in) :: array
   character(len=*), intent(in) :: varname
   logical :: found
   integer :: i, n, tot
   n = size(array)
   found=.false.
   tot=0
   do i =1, n
      if (isnan(array(i)))  then
         if (tot<10) then
            print*,'Position i',i
         endif
         found=.true.
         tot=tot+1
      endif
   enddo
   if (found) then
      print*,'OLAF NAN ',trim(varname),tot,n
      STOP
   endif
end subroutine
subroutine find_nan_2D(array, varname)
   real(ReKi), dimension(:,:), intent(in) :: array
   character(len=*), intent(in) :: varname
   logical :: found
   integer :: i, n, tot
   n = size(array,2)
   found=.false.
   tot=0
   do i =1, n
      if (any(isnan(array(:,i))))  then
         if (tot<10) then
            print*,'Position i',i
         endif
         found=.true.
         tot=tot+1
      endif
   enddo
   if (found) then
      print*,'OLAF NAN ',trim(varname),tot,n
      STOP
   endif
end subroutine
subroutine find_nan_3D(array, varname)
   real(ReKi), dimension(:,:,:), intent(in) :: array
   character(len=*), intent(in) :: varname
   logical :: found
   integer :: i, j, n,m,tot
   n = size(array,2)
   m = size(array,3)
   found=.false.
   tot=0
   do i =1, n
      do j =1, m
         if (any(isnan(array(:,i,j))))  then
            if (tot<10) then
               print*,'Position i,j',i,j
            endif
            found=.true.
            tot=tot+1
         endif
      enddo
   enddo
   if (found) then
      print*,'OLAF: NAN ',trim(varname), tot,n*m
      STOP
   endif
end subroutine


! --------------------------------------------------------------------------------
! --- PACKING/UNPACKING FUNCTIONS
! --------------------------------------------------------------------------------
!> Establish the list of points where we will need the free stream
!! The r_wind array is allocated at initialization to the largest size possible.  This is to
!! ensure that we do not violate requirements in the framework later for changing the size
!! of input and output arrays.
subroutine SetRequestedWindPoints(r_wind, x, p, m)
   real(ReKi), dimension(:,:),      intent(inout) :: r_wind  !< Position where wind is requested
   type(FVW_ContinuousStateType),   intent(inout)              :: x       !< States
   type(FVW_ParameterType),         intent(in   )              :: p       !< Parameters
   type(FVW_MiscVarType),           intent(in   ), target      :: m       !< Initial misc/optimization variables
   integer(IntKi) :: iP_start,iP_end   ! Current index of point, start and end of range
   integer(IntKi) :: iGrid,i,j,k,iW
   real(ReKi) :: xP,yP,zP
   type(GridOutType), pointer :: g

   ! Using array reshaping to ensure a given near or far wake point is always at the same location in the array.
   ! NOTE: Maximum number of points are passed, whether they "exist" or not.
   ! NOTE: InflowWind ignores points at (0,0,0)
   !if (DEV_VERSION) then
   !   r_wind = -99999_ReKi
   !endif

   iP_end=0
   ! --- LL CP
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1 + p%W(iW)%nSpan
      r_wind(1:3,iP_start:iP_end) = m%W(iW)%CP(1:3,1:p%W(iW)%nSpan)
   enddo
   ! --- NW points
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1+(p%W(iW)%nSpan+1)*(p%nNWMax+1)
      r_wind(1:3,iP_start:iP_end) = reshape( x%W(iW)%r_NW(1:3,1:p%W(iW)%nSpan+1,1:p%nNWMax+1) , (/ 3, (p%W(iW)%nSpan+1)*(p%nNWMax+1)/))
   enddo
   ! --- FW points
   if (p%nFWMax>0) then
      do iW=1,p%nWings
         iP_start = iP_end+1
         iP_end   = iP_start-1+(FWnSpan+1)*(p%nFWMax+1)
         r_wind(1:3,iP_start:iP_end) = reshape( x%W(iW)%r_FW(1:3,1:FWnSpan+1,1:p%nFWMax+1) , (/ 3, (FWnSpan+1)*(p%nFWMax+1) /))
      enddo
   endif
   ! --- VTK points
   ! TODO optimize this, and do it only once
   iP_start=iP_end+1
   do iGrid=1,p%nGridOut
      g => m%GridOutputs(iGrid)
      do k=1,g%nz
         zP = g%zPts(k)
         do j=1,g%ny
            yP = g%yPts(j)
            do i=1,g%nx
               xP = g%xPts(i)
               r_wind(1:3,iP_start) = (/xP,yP,zP/)
               iP_start=iP_start+1
            enddo
         enddo
      enddo ! Loop on z
   enddo ! Loop on grids

   ! --- Panels
   if (p%SrcPnl%n>0) then
      r_wind(1:3,iP_start:iP_start-1+p%SrcPnl%n) = p%SrcPnl%Pcent(1:3,1:p%SrcPnl%n)
   endif

   !if (DEV_VERSION) then
   !   ! Additional checks
   !  if (any(r_wind(3,:)<=-99999_ReKi)) then
   !     call print_x_NW_FW(p,m,x,'wind after')
   !     print*,'Error in wind'
   !     STOP
   !  endif
   !endif

end subroutine SetRequestedWindPoints


!> Set the requested wind into the correponding misc variables
subroutine DistributeRequestedWind_LL(V_wind, p, m)
   real(ReKi), dimension(:,:),      intent(in   ) :: V_wind  !< Requested wind, packed
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_MiscVarType),           intent(inout) :: m       !< Misc
   !real(ReKi), dimension(:,:,:),    intent(inout) :: Vwnd_LL !< Wind on lifting line
   integer(IntKi) :: iW, iP_start,iP_end   ! Current index of point, start and end of range
   ! Using array reshaping to ensure a given near or far wake point is always at the same location in the array.
   ! NOTE: Maximum number of points are passed, whether they "exist" or not.
   iP_end=0
   ! --- LL CP
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1 + p%W(iW)%nSpan
      m%W(iW)%Vwnd_CP(1:3,1:p%W(iW)%nSpan) = V_wind(1:3,iP_start:iP_end)
   enddo

   ! TODO TODO LL NODES
   !print*,'TODO transfer of Wind at LL'
   !do iW=1,p%nWings
   !   m%W(iW)%Vwnd_LL(1:3,1:p%W(iW)%nSpan) = m%W(iW)%Vwnd_LL(1:3,1:p%W(iW)%nSpan)
   !   m%W(iW)%Vwnd_LL(1:3,p%W(iW)%nSpan+1) = m%W(iW)%Vwnd_LL(1:3,p%W(iW)%nSpan) ! Last point copy...
   !enddo
end subroutine DistributeRequestedWind_LL

!> Distribute wind onto NW and FW
!! Modifies m%W(:)%Vwind_NW,  m%W(:)%Vwind_FW
subroutine DistributeRequestedWind_NWFW(V_wind, p, m)
   real(ReKi), dimension(:,:),      intent(in   ) :: V_wind  !< Requested wind, packed
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_MiscVarType),           intent(inout) :: m       !< Misc
   !real(ReKi), dimension(:,:,:,:),  intent(inout) :: Vwnd_NW !< Wind on near wake panels
   !real(ReKi), dimension(:,:,:,:),  intent(inout) :: Vwnd_FW !< Wind on near wake panels
   integer(IntKi) :: iW,iP_start,iP_end   ! Current index of point, start and end of range

   iP_end=0
   ! --- LL CP
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1 + p%W(iW)%nSpan
   enddo
   ! --- NW points
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1+(p%W(iW)%nSpan+1)*(p%nNWMax+1)
      m%W(iW)%Vwnd_NW(1:3,1:p%W(iW)%nSpan+1,1:p%nNWMax+1) = reshape( V_wind(1:3,iP_start:iP_end),(/ 3, p%W(iW)%nSpan+1, p%nNWMax+1/))
   enddo
   ! --- FW points
   if (p%nFWMax>0) then
      do iW=1,p%nWings
         iP_start = iP_end+1
         iP_end   = iP_start-1+(FWnSpan+1)*(p%nFWMax+1)
         m%W(iW)%Vwnd_FW(1:3,1:FWnSpan+1,1:p%nFWMax+1) = reshape( V_wind(1:3,iP_start:iP_end), (/ 3, FWnSpan+1, p%nFWMax+1 /))
      enddo
   endif
end subroutine DistributeRequestedWind_NWFW

!> Set the requested wind into the correponding misc variables
subroutine DistributeRequestedWind_Grid(V_wind, p, m)
   real(ReKi), dimension(:,:),      intent(in   ) :: V_wind  !< Requested wind, packed
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_MiscVarType), target,   intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi)          :: iP_start,iP_end   ! Current index of point, start and end of range
   integer(IntKi) :: iGrid,i,j,k,iW
   type(GridOutType), pointer :: g
   iP_end=0
   ! --- LL CP
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1 + p%W(iW)%nSpan
   enddo
   ! --- NW points
   do iW=1,p%nWings
      iP_start = iP_end+1
      iP_end   = iP_start-1+(p%W(iW)%nSpan+1)*(p%nNWMax+1)
   enddo
   ! --- FW points
   if (p%nFWMax>0) then
      do iW=1,p%nWings
         iP_start = iP_end+1
         iP_end   = iP_start-1+(FWnSpan+1)*(p%nFWMax+1)
      enddo
   endif
   ! --- VTK points
   ! TODO optimize this
   iP_start=iP_end+1
   do iGrid=1,p%nGridOut
      g => m%GridOutputs(iGrid)
      do k=1,g%nz
         do j=1,g%ny
            do i=1,g%nx
               g%uGrid(1:3,i,j,k) = V_wind(1:3,iP_start)
               iP_start=iP_start+1
            enddo
         enddo
      enddo ! Loop on x
   enddo ! Loop on grids
end subroutine DistributeRequestedWind_Grid

subroutine DistributeRequestedWind_Panels(V_wind, p, m)
   real(ReKi), dimension(:,:),      intent(in   ) :: V_wind  !< Requested wind, packed
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_MiscVarType), target,   intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi)          :: iP_start,iP_end   ! Current index of point, start and end of range
   integer(IntKi) :: iGrid,i,j,k,iW
   type(GridOutType), pointer :: g
   iP_end=0
   ! --- LL/NW/FW
   do iW=1,p%nWings; iP_end = iP_end + p%W(iW)%nSpan; enddo
   do iW=1,p%nWings; iP_end = iP_end+(p%W(iW)%nSpan+1)*(p%nNWMax+1) ; enddo
   if (p%nFWMax>0) then
      do iW=1,p%nWings; iP_end = iP_end+(FWnSpan+1)*(p%nFWMax+1); enddo
   endif
   ! --- VTK points
   iP_end=iP_end+1
   do iGrid=1,p%nGridOut
      g => m%GridOutputs(iGrid)
      do k=1,g%nz
         do j=1,g%ny
            do i=1,g%nx
               iP_end=iP_end+1
            enddo
         enddo
      enddo ! Loop on x
   enddo ! Loop on grids
   iP_start=iP_end
   m%SrcPnl%Uwnd(:,1:p%SrcPnl%n) = V_wind(:,iP_start:iP_start+p%SrcPnl%n-1)
end subroutine DistributeRequestedWind_Panels


!> Init States
subroutine FVW_InitStates( x, p, ErrStat, ErrMsg )
   type(FVW_ContinuousStateType),   intent(  out)  :: x              !< States
   type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
   integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
   character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   integer(IntKi)          :: ErrStat2       ! temporary error status of the operation
   character(ErrMsgLen)    :: ErrMsg2        ! temporary error message
   character(*), parameter :: RoutineName = 'FVW_InitMiscVars'
   integer :: iW
   ! Initialize ErrStat
   ErrStat = ErrID_None
   ErrMsg  = ""

   allocate(x%W(p%nWings))
   do iW=1,p%nWings
      call AllocAry( x%W(iW)%Gamma_NW,    p%W(iW)%nSpan   , p%nNWMax  , 'NW Panels Circulation', ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      call AllocAry( x%W(iW)%Gamma_FW,    FWnSpan   , p%nFWMax  , 'FW Panels Circulation', ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      call AllocAry( x%W(iW)%Eps_NW  , 3, p%W(iW)%nSpan   , p%nNWMax  , 'NW Panels Reg Param'  , ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      call AllocAry( x%W(iW)%Eps_FW  , 3, FWnSpan   , p%nFWMax  , 'FW Panels Reg Param'  , ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      ! set x%W(iW)%r_NW and x%W(iW)%r_FW to (0,0,0) so that InflowWind can shortcut the calculations
      call AllocAry( x%W(iW)%r_NW    , 3, p%W(iW)%nSpan+1 , p%nNWMax+1, 'NW Panels Points'     , ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      call AllocAry( x%W(iW)%r_FW    , 3, FWnSpan+1 , p%nFWMax+1, 'FW Panels Points'     , ErrStat2, ErrMsg2 );call SetErrStat ( ErrStat2, ErrMsg2, ErrStat,ErrMsg,'FVW_InitStates' );
      if (ErrStat >= AbortErrLev) return
      x%W(iW)%r_NW     = 0.0_ReKi
      x%W(iW)%r_FW     = 0.0_ReKi
      x%W(iW)%Gamma_NW = 0.0_ReKi ! First call of calcoutput, states might not be set
      x%W(iW)%Gamma_FW = 0.0_ReKi ! NOTE, these values might be mapped from z%W(iW)%Gamma_LL at init
      x%W(iW)%Eps_NW   = 0.001_ReKi
      x%W(iW)%Eps_FW   = 0.001_ReKi
   enddo
end subroutine FVW_InitStates

subroutine FVW_InitMiscVarsPostParam( p, m, ErrStat, ErrMsg )
   type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
   type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
   character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   integer(IntKi)          :: ErrStat2       ! temporary error status of the operation
   character(ErrMsgLen)    :: ErrMsg2        ! temporary error message
   character(*), parameter :: RoutineName = 'FVW_InitMiscVarsPostParam'
   integer(IntKi) :: nSeg, nSegP, nSegNW  !< Total number of segments after packing
   integer(IntKi) :: nPart                !< Total number of particles after packing
   integer(IntKi) :: nCPs                 !< Total number of control points
   logical :: bMirror
   logical :: bLLNeedsPart, bWakeNeedsPart
   ErrStat = ErrID_None
   ErrMsg  = ""
   ! --- Counting maximum number of segments and Control Points expected for the whole simulation
   call CountSegments(p, p%nNWMax, p%nFWMax, 1, nSeg, nSegP, nSegNW)
   nCPs = CountCPs(p, p%nNWMax, p%nFWFree)

   bMirror = p%ShearModel==idShearMirror ! Whether or not we mirror the vorticity wrt ground
   if (bMirror) then
      nSeg  = nSeg*2
      nSegP = nSegP*2
   endif
   call AllocAry( m%Sgmt%Connct, 4, nSeg , 'SegConnct' , ErrStat2, ErrMsg2 ); if(Failed())return; m%Sgmt%Connct = -999;
   call AllocAry( m%Sgmt%Points, 3, nSegP, 'SegPoints' , ErrStat2, ErrMsg2 ); if(Failed())return; m%Sgmt%Points = -999999_ReKi;
   call AllocAry( m%Sgmt%Gamma ,    nSeg,  'SegGamma'  , ErrStat2, ErrMsg2 ); if(Failed())return; m%Sgmt%Gamma  = -999999_ReKi;
   call AllocAry( m%Sgmt%Epsilon,   nSeg,  'SegEpsilon', ErrStat2, ErrMsg2 ); if(Failed())return; m%Sgmt%Epsilon= -999999_ReKi;
   m%Sgmt%nAct        = -1  ! Active segments
   m%Sgmt%nActP       = -1
   m%Sgmt%RegFunction = p%RegFunction

   bWakeNeedsPart = p%VelocityMethod(1)==idVelocityPart .or. p%VelocityMethod(1)==idVelocityTreePart
   bLLNeedsPart   = p%VelocityMethod(2)==idVelocityPart .or. p%VelocityMethod(2)==idVelocityTreePart
   if (bLLNeedsPart .or. bWakeNeedsPart) then
      nPart = 0
      if (bWakeNeedsPart) nPart = max(nPart, nSeg * p%PartPerSegment(1))
      if (bLLNeedsPart)   nPart = max(nPart, nSeg * p%PartPerSegment(2))
      call AllocAry( m%Part%P     , 3, nPart, 'PartP'      , ErrStat2, ErrMsg2 ); if(Failed())return; m%Part%P = -999999_ReKi;
      call AllocAry( m%Part%Alpha , 3, nPart, 'PartAlpha'  , ErrStat2, ErrMsg2 ); if(Failed())return; m%Part%Alpha  = -999999_ReKi;
      call AllocAry( m%Part%RegParam,  nPart, 'PartEpsilon', ErrStat2, ErrMsg2 ); if(Failed())return; m%Part%RegParam= -999999_ReKi;
      m%Part%nAct        = -1  ! Active particles
      m%Part%RegFunction = p%RegFunctionPart
   endif

   ! TODO Figure out Uind, CPs needed for grid
   call AllocAry( m%CPs      , 3,  nCPs, 'CPs'       , ErrStat2, ErrMsg2 ); if(Failed())return; m%CPs= -999999_ReKi;
   call AllocAry( m%Uind     , 3,  nCPs, 'Uind'      , ErrStat2, ErrMsg2 ); if(Failed())return; m%Uind= -999999_ReKi;
contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'FVW_InitMiscVarsPostParam')
      Failed =  ErrStat >= AbortErrLev
   end function Failed
end subroutine FVW_InitMiscVarsPostParam

!> Count how many segments are needed to represent the Near wake and far wakes, starting at a given depth
subroutine CountSegments(p, nNW, nFW, iDepthStart, nSeg, nSegP, nSegNW)
   type(FVW_ParameterType), intent(in   ) :: p    !< Parameters
   integer(IntKi),          intent(in   ) :: nNW  !< Number of NW panels
   integer(IntKi),          intent(in   ) :: nFW  !< Number of FW panels
   integer(IntKi),          intent(in   ) :: iDepthStart !< Index where we start packing for NW panels
   integer(IntKi),          intent(  out) :: nSeg   !< Total number of segments after packing
   integer(IntKi),          intent(  out) :: nSegP  !< Total number of segments points after packing
   integer(IntKi),          intent(  out) :: nSegNW !< Total number of segments points for the near wake only
   logical        :: LastNWShed
   integer :: iW
   ! If the FW contains Shed vorticity, we include the last shed vorticity from the NW, otherwise, we don't!
   ! It's important not to include it, otherwise a strong vortex will be present there with no compensating vorticity from the FW
   LastNWShed = (p%FWShedVorticity ) .or. ((.not.p%FWShedVorticity) .and. (nNW<p%nNWMax))
   ! --- Counting total number of segments
   nSegP=0; nSeg=0; nSegNW=0
   ! NW segments
   if ((nNW-iDepthStart)>=0) then
      do iW=1,p%nWings
         nSegP  = nSegP +         (  (p%W(iW)%nSpan+1)*(nNW-iDepthStart+2)            )
         nSegNW = nSegNW +        (2*(p%W(iW)%nSpan+1)*(nNW-iDepthStart+2)-(p%W(iW)%nSpan+1)-(nNW-iDepthStart+1+1))
         if (.not.LastNWShed) then
            nSegNW =   nSegNW -            (p%W(iW)%nSpan) ! Removing last set of shed segments
         endif
      enddo
   endif
   nSeg=nSegNW
   ! FW segments
   if (nFW>0) then
      do iW=1,p%nWings
         nSegP  = nSegP +            (  (FWnSpan+1)*(nFW+1) )
         if (p%FWShedVorticity) then
            nSeg = nSeg +            (2*(FWnSpan+1)*(nFW+1)-(FWnSpan+1)-(nFW+1))
         else
            nSeg = nSeg +            (  (FWnSpan+1)*(nFW)                    )   ! No Shed vorticity
         endif
      enddo
   endif
end subroutine CountSegments

!> Count how many control points are convecting (needed to compute the wake convection)
pure integer(IntKi) function CountCPs(p, nNW, nFWEff) result(nCPs)
   type(FVW_ParameterType), intent(in   ) :: p       !< Parameters
   integer(IntKi),          intent(in   ) :: nNW     !< Number of NW panels
   integer(IntKi),          intent(in   ) :: nFWEff  !< Number of effective (ie. convecting) FW panels
   integer :: iW
   nCPs=0
   do iW=1,p%nWings
      nCPs = nCPs + (p%W(iW)%nSpan+1)*(nNW+1)
      if (nFWEff>0)  nCPs = nCPs + (FWnSpan+1)*(nFWEff+1)
   enddo
end function CountCPs


subroutine PackPanelsToSegments(p, x, iDepthStart, bMirror, nNW, nFW, SegConnct, SegPoints, SegGamma, SegEpsilon, nSeg, nSegP)
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(in   ) :: x       !< States
   integer(IntKi),                  intent(in   ) :: iDepthStart !< Index where we start packing for NW panels
   logical,                         intent(in   ) :: bMirror !< Mirror the vorticity wrt the ground
   integer(IntKi),                  intent(in   ) :: nNW, NFW !< Number of near/far wake panels
   integer(IntKi),dimension(:,:), intent(inout) :: SegConnct !< Segment connectivity
   real(ReKi),    dimension(:,:), intent(inout) :: SegPoints !< Segment Points
   real(ReKi),    dimension(:)  , intent(inout) :: SegGamma  !< Segment Circulation
   real(ReKi),    dimension(:)  , intent(inout) :: SegEpsilon  !< Segment Circulation
   integer(IntKi), intent(out)                :: nSeg      !< Total number of segments after packing
   integer(IntKi), intent(out)                :: nSegP     !< Total number of segments points after packing
   ! Local
   integer(IntKi) :: iHeadC, iHeadP, nC, nCNW, nP, iW, iHeadC_bkp, i, iMirror
   logical        :: LastNWShed

   ! If the FW contains Shed vorticity, we include the last shed vorticity form the NW, orhtwerise, we don't!
   ! It's important not to include it, otherwise a strong vortex will be present there with no compensating vorticity from the FW
   LastNWShed = (p%FWShedVorticity ) .or. ((.not.p%FWShedVorticity) .and. (nNW<p%nNWMax))

   ! Counting total number of segments
   ! Returns nC, nP, nCNW, number of segments (without accounting for mirroring)
   call CountSegments(p, nNW, nFW, iDepthStart, nC, nP, nCNW)

   if (nP>0) then
      ! Nullifying for safety
      SegConnct=-1
      SegPoints=-1
      SegGamma =-1
      !
      iHeadP=1
      iHeadC=1
      if (nCNW>0) then
         do iW=1,p%nWings
            call LatticeToSegments(x%W(iW)%r_NW(1:3,:,1:nNW+1), x%W(iW)%Gamma_NW(:,1:nNW), x%W(iW)%Eps_NW(1:3,:,1:nNW), iDepthStart, SegPoints, SegConnct, SegGamma, SegEpsilon, iHeadP, iHeadC, .True., LastNWShed, .false.)
         enddo
      endif
      if (nFW>0) then
         iHeadC_bkp = iHeadC
         do iW=1,p%nWings
            call LatticeToSegments(x%W(iW)%r_FW(1:3,:,1:nFW+1), x%W(iW)%Gamma_FW(:,1:nFW), x%W(iW)%Eps_FW(1:3,:,1:nFW), 1, SegPoints, SegConnct, SegGamma, SegEpsilon, iHeadP, iHeadC , p%FWShedVorticity, p%FWShedVorticity, .true.)
         enddo
         SegConnct(3,iHeadC_bkp:) = SegConnct(3,iHeadC_bkp:) + nNW ! Increasing iDepth (or age) to account for NW
      endif
      if (DEV_VERSION) then
         ! Safety checks
         if ((iHeadP-1)/=nP) then
            print*,'PackPanelsToSegments: Number of points wrongly estimated',nP, iHeadP-1
            STOP ! Keep me. The check will be removed once the code is well established
         endif
         if ((iHeadC-1)/=nC) then
            print*,'PackPanelsToSegments: Number of segments wrongly estimated',nC, iHeadC-1
            STOP ! Keep me. The check will be removed once the code is well established
         endif
         if (any(SegPoints(3,:)<-999._ReKi)) then
            print*,'PackPanelsToSegments: some segments are NAN'
            STOP ! Keep me. The check will be removed once the code is well established
         endif
      endif
      nSeg  = iHeadC-1
      nSegP = iHeadP-1

      if (bMirror) then
         ! Mirroring the segments directly
         ! NOTE: an alternative is to handle this in the Biot-Savart law directly...
         do i=1,nSeg
            iMirror = i + nSeg
            SegConnct(1:2, iMirror) =  SegConnct(1:2, i) + nSegP ! Increased point indices
            SegConnct(3:4, iMirror) =  SegConnct(3:4, i) ! Span and age is copied
            SegGamma(iMirror)       = -SegGamma(i)       ! Vorticity needs mirroring
            SegEpsilon(iMirror)     =  SegEpsilon(i)     ! Regularization (core size) is copied
         enddo
         do i=1,nSegP
            iMirror = i + nSegP
            SegPoints(1:2, iMirror) =   SegPoints(1:2, i) ! Same x and y
            SegPoints(3  , iMirror) = - SegPoints(3  , i) ! Mirror with respect to z=0
         enddo
         ! We now have double the amount of segments and points
         nSeg  = nSeg*2
         nSegP = nSegP*2
      endif

      if (DEV_VERSION) then
         call find_nan_2D(SegPoints(:,1:nSegP), 'PackPanelsToSegments SegPoints')
      endif

   else
      nSeg  = 0
      nSegP = 0
   endif
end subroutine PackPanelsToSegments

!> Set up regularization parameter based on diffusion method and regularization method
!! NOTE: - reg param is now stored at panel level
!!       - continuous variables are used, only the LL and NW panel needs to be set at t=0
subroutine FVW_InitRegularization(x, p, m, ErrStat, ErrMsg)
   type(FVW_ContinuousStateType),   intent(inout) :: x       !< States
   type(FVW_ParameterType),         intent(inout) :: p       !< Parameters
   type(FVW_MiscVarType),           intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out) :: ErrStat    !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg     !< Error message if ErrStat /= ErrID_None
   ! Local variables
   real(ReKi) :: ds_min, ds_max, ds_mean, ds !< min,max and mean of spanwise sections
   real(ReKi) :: c_min, c_max, c_mean !< min,max and mean of chord
   real(ReKi) :: d_min, d_max, d_mean !< min,max and mean of panel diagonal
   real(ReKi) :: RegParam
   real(ReKi) :: Span !< Wing "span"/length (taken as curvilinear coordinate)
   integer :: iW, iSpan
   ErrStat = ErrID_None
   ErrMsg  = ""
   do iW=1,size(p%W)
      ! --- Compute min max and mean spanwise section lengths
      ds_min  = minval(p%W(iW)%s_LL(2:p%W(iW)%nSpan+1)-p%W(iW)%s_LL(1:p%W(iW)%nSpan))
      ds_max  = maxval(p%W(iW)%s_LL(2:p%W(iW)%nSpan+1)-p%W(iW)%s_LL(1:p%W(iW)%nSpan))
      ds_mean = sum(p%W(iW)%s_LL(2:p%W(iW)%nSpan+1)-p%W(iW)%s_LL(1:p%W(iW)%nSpan))/(p%W(iW)%nSpan+1)
      c_min  = minval(p%W(iW)%chord_LL(:))
      c_max  = maxval(p%W(iW)%chord_LL(:))
      c_mean = sum   (p%W(iW)%chord_LL(:))/(p%W(iW)%nSpan+1)
      d_min  = minval(m%W(iW)%diag_LL(:))
      d_max  = maxval(m%W(iW)%diag_LL(:))
      d_mean = sum   (m%W(iW)%diag_LL(:))/(p%W(iW)%nSpan+1)
      Span    = p%W(iW)%s_LL(p%W(iW)%nSpan+1)-p%W(iW)%s_LL(1)
      RegParam = ds_mean*2

      ! Default init of reg param
      x%W(iW)%Eps_NW(1:3,:,:) = 0.001_ReKi
      x%W(iW)%Eps_FW(1:3,:,:) = 0.001_ReKi
      if (DEV_VERSION) then
         write(*,'(A)')'-----------------------------------------------------------------------------------------'
         write(*,'(A)')'Regularization Info'
         write(*,'(A,1F8.4,A)') 'Span                   : ',Span
         write(*,'(A,3F8.4,A)') 'Chord                  : ',c_min,c_mean,c_max,' (min, mean, max)'
         write(*,'(A,3F8.4,A)') 'Spanwise discretization: ',ds_min,ds_mean,ds_max,' (min, mean, max)'
         write(*,'(A,3F8.4,A)') 'Diagonal discretization: ',d_min,d_mean,d_max,' (min, mean, max)'
         write(*,'(A,1F8.4)')   'RegParam (Recommended) : ',RegParam
         write(*,'(A,1F8.4)')   'RegParam (Input      ) : ',p%WakeRegParam
      endif

      select case (p%RegDeterMethod)
      case (idRegDeterConstant)
         ! Constant reg param throughout the wake
         if (p%WakeRegMethod==idRegAge) then ! NOTE: age method implies a division by rc
            p%WingRegParam=max(0.01_ReKi, p%WingRegParam)
            p%WakeRegParam=max(0.01_ReKi, p%WakeRegParam)
         endif

         ! Set reg param on wing and first NW
         ! NOTE: setting the same in all three directions for now, TODO!
         x%W(iW)%Eps_NW(1:3,:,1) = p%WingRegParam ! First age is always WingRegParam (LL)
         if (p%nNWMax>1) then
            x%W(iW)%Eps_NW(1:3,:,2) = p%WakeRegParam ! Second age is always WakeRegParam
         endif

      case (idRegDeterAuto)
         ! TODO this is beta
         print*,'!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
         print*,'!!! NOTE: using optimized wake regularization parameters is still a beta feature!'
         print*,'!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
         p%WakeRegMethod      = idRegAge
         p%RegFunction        = idRegVatistas
         p%WakeRegParam       = RegParam
         p%WingRegParam       = RegParam
         p%CoreSpreadEddyVisc = 1000
         m%Sgmt%RegFunction    = p%RegFunction
         write(*,'(A)'   )   'The following regularization parameters will be used:'
         write(*,'(A,I0)'   )   'WakeRegMethod     : ', p%WakeRegMethod
         write(*,'(A,I0)'   )   'RegFunction       : ', p%RegFunction
         write(*,'(A,1F8.4)')   'WakeRegParam      : ', p%WakeRegParam
         write(*,'(A,1F8.4)')   'WingRegParam      : ', p%WingRegParam
         write(*,'(A,1F9.4)')   'CoreSpreadEddyVisc: ', p%CoreSpreadEddyVisc
         ! Set reg param on wing and first NW
         ! NOTE: setting the same in all three directions for now, TODO!
         x%W(iW)%Eps_NW(1:3,:,1) = p%WingRegParam ! First age is always WingRegParam (LL)
         if (p%nNWMax>1) then
            x%W(iW)%Eps_NW(1:3,:,2) = p%WakeRegParam ! Second age is always WakeRegParam
         endif

      case (idRegDeterChord)
         ! Using chord to scale the reg param
         do iSpan=1,p%W(iW)%nSpan
            x%W(iW)%Eps_NW(1:3, iSpan, 1) = p%WingRegParam * p%W(iW)%chord_CP(iSpan)
            if (p%nNWMax>1) then
               x%W(iW)%Eps_NW(1:3, iSpan, 2) = p%WakeRegParam * p%W(iW)%chord_CP(iSpan)
            endif
         enddo

      case (idRegDeterSpan)
         ! Using dr to scale the reg param
         do iSpan=1,p%W(iW)%nSpan
            ds = p%W(iW)%s_LL(iSpan+1)-p%W(iW)%s_LL(iSpan)
            x%W(iW)%Eps_NW(1:3, iSpan, 1) = p%WingRegParam * ds
            if (p%nNWMax>1) then
               x%W(iW)%Eps_NW(1:3, iSpan, 2) = p%WakeRegParam * ds
            endif
         enddo

      case default ! Should never happen (caught earlier)
         ErrStat = ErrID_Fatal
         ErrMsg ='Regularization determination method not implemented'
      end select

      if (iW==1) then
      call WrScr(' - OLAF regularization parameters (for wing 1):')
         write(*,'(A,2F8.4)') '    WingReg (min/max) : ', minval(x%W(iW)%Eps_NW(:, :, 1)), maxval(x%W(iW)%Eps_NW(:, :, 1))
         if (p%nNWMax>1) then
            write(*,'(A,2F8.4)')    '    WakeReg (min/max) : ', minval(x%W(iW)%Eps_NW(:,:, 2)), maxval(x%W(iW)%Eps_NW(:,:, 2))
         endif
         if (p%WakeRegMethod==idRegAge) then
            write(*,'(A,F9.6)') '    k = alpha delta nu: ', CoreSpreadAlpha * p%CoreSpreadEddyVisc * p%KinVisc
         endif
      endif
   enddo ! Loop on wings

end subroutine FVW_InitRegularization



!> Compute induced velocities from all vortex elements onto nPoints,
!! reusing a wake Tree/Panl built once by InducedVelocitiesAll_Init
!! for all grids at a given output step.
!! In : Tree, Panl (already built from current wake state)
!! Out: Vind
subroutine InducedVelocitiesAll_OnGrid_Calc(g, p, Sgmt, Part, Tree, Panl, ErrStat, ErrMsg)
   type(GridOutType),               intent(inout) :: g       !< Grid on whcih to compute the velocity
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(T_Sgmt),                    intent(in   ) :: Sgmt    !< Segments, already built by InducedVelocitiesAll_Init
   type(T_Part),                    intent(in   ) :: Part    !< Particle storage, already built by InducedVelocitiesAll_Init
   type(T_Tree),                    intent(inout) :: Tree    !< Wake tree, already built by InducedVelocitiesAll_Init
   type(T_Panl),                    intent(in   ) :: Panl    !< Panel storage, already set by InducedVelocitiesAll_Init
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   ! Local variables
   integer(IntKi) :: nCPs, iHeadP
   integer(IntKi) :: i,j,k
   real(ReKi) :: xP,yP,zP
   real(ReKi), dimension(:,:), allocatable :: CPs  ! TODO get rid of me with dedicated functions
   real(ReKi), dimension(:,:), allocatable :: Uind ! TODO get rid of me with dedicated functions
   ErrStat= ErrID_None
   ErrMsg =''
   if (OLAF_PROFILING) call tic('InducedVelocitiesAll_OnGrid_Calc')

   ! --- Packing control points
   nCPs = g%nx * g%ny * g%nz
   allocate(CPs(3, nCPs), stat=ErrStat)
   iHeadP=1
   do k=1,g%nz
      zP = g%zPts(k)
      do j=1,g%ny
         yP = g%yPts(j)
         do i=1,g%nx
            xP = g%xPts(i)
            CPs(1:3,iHeadP) = (/xP,yP,zP/)
            iHeadP=iHeadP+1
         enddo
      enddo
   enddo ! Loop on z

   ! --- Packing Uind points
   allocate(Uind(3, nCPs), stat=ErrStat); Uind=0.0_ReKi
   iHeadP=1
   call FlattenValues(g%uGrid, Uind, iHeadP); ! NOTE: Uind contains uGrid now (Uwnd)

   ! --- Compute induced velocity using the wake Sgmt/Part/Tree/Panl built once
   call InducedVelocitiesAll_Calc(CPs, nCPs, Uind, p, Sgmt, Part, Tree, Panl, ErrStat, ErrMsg)

   ! --- Unpacking induced velocity points
   iHeadP=1
   call DeflateValues(Uind, g%uGrid, iHeadP)

   if(allocated(CPs )) deallocate(CPs , stat=ErrStat)
   if(allocated(Uind)) deallocate(Uind, stat=ErrStat)

   if (OLAF_PROFILING) call toc()

end subroutine InducedVelocitiesAll_OnGrid_Calc

!> Wrapper to setup part from set of segments
subroutine SegmentsToPartWrap(Sgmt, nSeg, PartPerSegment, RegFunctionPart, Part, allocPart)
   type(T_Sgmt),                    intent(in   ) :: Sgmt  !< Segments
   integer(IntKi),                  intent(in   ) :: nSeg  !< Number of segments to use (might not use all of them)
   integer(IntKi),                  intent(in   ) :: PartPerSegment !< Number of particles per segment
   integer(IntKi),                  intent(in   ) :: RegFunctionPart !< Particle regularization function (None, Exp, Compact)
   type(T_Part),                    intent(inout) :: Part  !< Particles
   logical,                         intent(in   ) :: allocPart !< allocate particles
   integer(IntKi) :: iHeadP
   integer(IntKi) :: nPart
   logical, parameter :: alloc  =.true.  !< Should we allocate the particles?
   iHeadP=1
   nPart = PartPerSegment * nSeg
   ! --- Allocate
   if (allocPart)  then
      if (allocated(Part%P))        deallocate(Part%P)
      if (allocated(Part%Alpha))    deallocate(Part%Alpha)
      if (allocated(Part%RegParam)) deallocate(Part%RegParam)
      allocate(Part%P(3,nPart), Part%Alpha(3,nPart), Part%RegParam(nPart)) ! NOTE: remember to deallocate
   else
      ! check that we have enough space
      if (.not. allocated(Part%P)) then
          print*,'>>> PartP not allocated';
          STOP
      endif
      if (size(Part%P,2)<nPart) then
           print*,'>>> PartP storage too small';
           STOP
      endif
   endif
   Part%P(:,:)      = -99999.99_ReKi
   Part%Alpha(:,:)  = -99999.99_ReKi
   Part%RegParam(:) = -99999.99_ReKi
   Part%nAct = nPart ! TODO add iHeadPart  if particles already present

   call SegmentsToPart(Sgmt%Points, Sgmt%Connct, Sgmt%Gamma, Sgmt%Epsilon, 1, nSeg, PartPerSegment, Part%P, Part%Alpha, Part%RegParam, iHeadP)
   Part%RegFunction = RegFunctionPart ! TODO Epsilon equivalence between segment and particle cores may still need tuning in SegmentsToPart
   if (DEV_VERSION) then
      call find_nan_2D(Part%P(:,1:nPart)    , 'SegmentsToPartWrap Part%P')
      call find_nan_2D(Part%Alpha(:,1:nPart), 'SegmentsToPartWrap Part%Alpha')
      if (any(Part%RegParam(1:nPart)<-9999.99_ReKi)) then ! Only the active particles are filled; the preallocated tail keeps its sentinel
         print*,'Error in Segment to part conversion'
         STOP
      endif
   endif
end subroutine SegmentsToPartWrap

!> Perform initialization steps before requesting induced velocities from All vortex elements
!! In : x%W(iW)%r_NW, x%W(iW)%r_FW, x%W(iW)%Gamma_NW, x%W(iW)%Gamma_FW
!! Out: Tree, Part, m
subroutine InducedVelocitiesAll_Init(p, x, m, Sgmt, Part, Tree, Panl, ErrStat, ErrMsg, allocPart)
   type(FVW_ParameterType),         intent(in   ), target :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(in   ) :: x       !< States
   type(FVW_MiscVarType),           intent(in   ), target :: m       !< Misc
   type(T_Sgmt),                    intent(inout) :: Sgmt    !< Segments
   type(T_Part),                    intent(inout) :: Part    !< Particle storage if needed
   type(T_Tree),                    intent(out)   :: Tree    !< Tree of particles if needed
   type(T_Panl),                    intent(out  ) :: Panl    !< Panel storage if needed
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   logical,                         intent(in   ) :: allocPart !< allocate particles
   integer, parameter :: iVel = 1
   ! Local variables
   integer(IntKi) :: nSeg, nSegP
   logical        :: bMirror ! True if we mirror the vorticity wrt ground
   ErrStat= ErrID_None
   ErrMsg =''

   bMirror = p%ShearModel==idShearMirror ! Whether or not we mirror the vorticity wrt ground

   ! --- Packing all vortex elements into a list of segments
   call PackPanelsToSegments(p, x, 1, bMirror, m%nNW, m%nFW, Sgmt%Connct, Sgmt%Points, Sgmt%Gamma, Sgmt%Epsilon, nSeg, nSegP)
   Sgmt%RegFunction=p%RegFunction
   Sgmt%nAct  = nSeg
   Sgmt%nActP = nSegP

   select case (p%VelocityMethod(iVel))
   case (idVelocityPart)
      ! --- Convert segments to particles
      call SegmentsToPartWrap(Sgmt, nSeg, p%PartPerSegment(iVel), p%RegFunctionPart, Part, allocPart=allocPart)
   case (idVelocityTreePart)
      ! --- Convert segments to particles
      call SegmentsToPartWrap(Sgmt, nSeg, p%PartPerSegment(iVel), p%RegFunctionPart, Part, allocPart=allocPart)
      ! --- Grow particle tree
      call grow_tree_part(Tree, Part%nAct, Part%P, Part%Alpha, Part%RegFunction, Part%RegParam, 0)
   case (idVelocityTreeSeg)
      ! --- Grow segment tree
      call grow_tree_segment(Tree, nSeg, Sgmt%Points, Sgmt%Connct(:,1:nSeg), Sgmt%Gamma(1:nSeg), p%RegFunction, Sgmt%Epsilon(1:nSeg), 0)
   end select

   ! --- Src
   Panl%p_Src => p%SrcPnl
   Panl%m_Src => m%SrcPnl
   !Panl%z_Src => z%SrcPanel !we will use RHS for sigmas..

end subroutine InducedVelocitiesAll_Init

!> Compute induced velocity on flat CPs
subroutine InducedVelocitiesAll_Calc(CPs, nCPs, Uind, p, Sgmt, Part, Tree, Panl, ErrStat, ErrMsg)
   real(ReKi), dimension(:,:),      intent(in)    :: CPs     !< Control points (3 x nCPs++)
   integer(IntKi)                 , intent(in)    :: nCPs    !< Number of control points on which to compute (nCPs <= size(CPs,2))
   real(ReKi), dimension(:,: )    , intent(inout) :: Uind    !< Induced velocity vector - Side effects!!! (3 x nCPs++)
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(T_Sgmt),                    intent(in   ) :: Sgmt    !< Segments
   type(T_Part),                    intent(in   ) :: Part    !< Particle storage if needed
   type(T_Panl),                    intent(in   ) :: Panl    !< Panel storage if needed
   type(T_Tree),                    intent(inout) :: Tree    !< Tree of particles if needed
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   integer, parameter :: iVel = 1
   ! Local variables
   ErrStat= ErrID_None
   ErrMsg =''

   select case (p%VelocityMethod(iVel))
   case (idVelocityBasic)
      call ui_seg( 1, nCPs, CPs, 1, Sgmt%nAct, Sgmt%Points, Sgmt%Connct, Sgmt%Gamma, Sgmt%RegFunction, Sgmt%Epsilon, Uind)

   case (idVelocityTreePart)
      ! Tree has already been grown with InducedVelocitiesAll_Init
      !call print_tree(Tree)
      call ui_tree_part(Tree, nCPs, CPs, p%TreeBranchFactor(iVel), 0.0_ReKi, Uind, ErrStat, ErrMsg)

   case (idVelocityPart)
      call ui_part_nograd(nCPs, CPs, Part%nAct, Part%P, Part%Alpha, Part%RegFunction, Part%RegParam, Uind)

   case (idVelocityTreeSeg)
      call ui_tree_segment(Tree, CPs, nCPs, p%TreeBranchFactor(iVel), 0.0_ReKi, Uind, ErrStat, ErrMsg)

   case default
      ErrStat = ErrID_Fatal
      ErrMsg  = 'Velocity method not implemented'

   end select

   ! --- Src Panels
   if (associated(Panl%p_Src)) then
      if (Panl%p_Src%n>0) then
         call ui_quad_src_nn(CPs, Panl%m_Src%RHS, Panl%p_Src%xi, Panl%p_Src%eta, Panl%p_Src%Pcent, Panl%p_Src%R_g2p, Uind, nCPs, Panl%p_Src%n)
         !call ui_quad_src_11(Panl%Pcent(:,icp), UnitIntensity, Panl%xi(1:4,ip), Panl%eta(1:4,ip), Panl%Pcent(1:3,ip), Panl%R_g2p(1:3,1:3,ip), Uind_tmp)
      endif
   endif
end subroutine InducedVelocitiesAll_Calc


!> Perform termination steps after velocity was requested from all vortex elements
!! InOut: Tree, Part, m
subroutine InducedVelocitiesAll_End(p, Tree, Part, Panl, ErrStat, ErrMsg, deallocPart)
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(T_Tree),                    intent(inout) :: Tree    !< Tree of particles if needed
   type(T_Part),                    intent(inout) :: Part    !< Particle storage if needed
   type(T_Panl),                    intent(inout) :: Panl    !< Panel storage if needed
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   logical,                         intent(in   ) :: deallocPart
   integer, parameter :: iVel = 1
   ! Local variables
   ErrStat= ErrID_None
   ErrMsg =''

   select case (p%VelocityMethod(iVel))
   case (idVelocityBasic)
      ! Nothing

   case (idVelocityTreePart)
      if (deallocPart) deallocate(Part%P, Part%Alpha, Part%RegParam)
      call cut_tree(Tree)

   case (idVelocityPart)
      if (deallocPart) deallocate(Part%P, Part%Alpha, Part%RegParam)

   case (idVelocityTreeSeg)
      call cut_tree(Tree) ! We do not deallocate segment

   case default
      ErrStat = ErrID_Fatal
      ErrMsg  = 'Velocity method not implemented'

   end select

   ! Src Panels (we nullify only)
   nullify(Panl%p_Src)
   nullify(Panl%m_Src)
   nullify(Panl%z_Src)
end subroutine InducedVelocitiesAll_End




!> Compute induced velocities from all vortex elements onto all the vortex elements
!! In : x%W(iW)%r_NW, x%W(iW)%r_FW, x%W(iW)%Gamma_NW, x%W(iW)%Gamma_FW
!! Out: m%W(iW)%Vind_NW, m%Vind_FW
subroutine WakeInducedVelocities(p, x, m, ErrStat, ErrMsg)
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(in   ) :: x       !< States
   type(FVW_MiscVarType),           intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   ! Local variables
   integer(IntKi) :: iW, nCPs, iHeadP
   integer(IntKi) :: nFWEff  ! Number of farwake panels that are free at current time step
   integer(IntKi) :: nNWEff  ! Number of nearwake panels that are free at current time step
   type(T_Tree)   :: Tree
   type(T_Panl)   :: Panl
   if (OLAF_PROFILING) call tic('WakeInduced Calc')
   ErrStat= ErrID_None
   ErrMsg =''

   nFWEff = min(m%nFW, p%nFWFree)
   nNWEff = min(m%nNW, p%nNWFree)

   ! --- Pack control points
   call PackConvectingPoints() ! m%CPs

   ! --- Compute induced velocity
   ! Convert Panels to segments, segments to particles, particles to tree
   m%Uind=0.0_ReKi ! very important due to side effects of ui_* methods
   m%Uind(:,nCPs+1:)=1000.0_ReKi ! TODO For debugging only
   call InducedVelocitiesAll_Init(p, x, m, m%Sgmt, m%Part, Tree, Panl, ErrStat, ErrMsg, allocPart=.false.)
   call InducedVelocitiesAll_Calc(m%CPs, nCPs, m%Uind, p, m%Sgmt, m%Part, Tree, Panl, ErrStat, ErrMsg)
   call InducedVelocitiesAll_End(p, Tree, m%Part, Panl, ErrStat, ErrMsg, deallocPart=.false.)
   call UnPackInducedVelocity()

   if (DEV_VERSION) then
      print'(A,I0,A,I0,A,I0)','Convection - nSeg:',m%Sgmt%nAct,' - nSegP:',m%Sgmt%nActP, ' - nCPs:',nCPs
   endif
   if (OLAF_PROFILING) call toc()
contains
   !> Pack all the points that convect
   subroutine PackConvectingPoints()
      ! Counting total number of control points that convects
      nCPs = CountCPs(p, nNWEff, nFWEff)
      m%CPs=-999.9_ReKi
      ! Packing
      iHeadP=1
      do iW=1,p%nWings
         CALL LatticeToPoints(x%W(iW)%r_NW(1:3,:,1:nNWEff+1), 1, m%CPs, iHeadP)
      enddo
      if (nFWEff>0) then
         do iW=1,p%nWings
            CALL LatticeToPoints(x%W(iW)%r_FW(1:3,:,1:nFWEff+1), 1, m%CPs, iHeadP)
         enddo
      endif
      if (DEV_VERSION) then
         ! Additional checks
         if (any(m%CPs(1,1:nCPs)<=-99)) then
            call print_x_NW_FW(p,m,x,'pack')
            ErrMsg='PackConvectingPoints: Problem in Control points'; ErrStat=ErrID_Fatal; return
         endif
         if (p%nNWMax==p%nNWFree) then
            ! Number of CP should be number of SegP
            if ((iHeadP-1)/=nCPs) then
               print*,'PackConvectingPoints: Number of points wrongly estimated',nCPs, iHeadP-1
               STOP ! Keep me. The check will be removed once the code is well established
               ErrMsg='PackConvectingPoints: Number of points wrongly estimated '; ErrStat=ErrID_Fatal; return
            endif
         endif
         call find_nan_2D(m%CPs(:,1:nCPs), 'WakeInducedVel CPs')
      endif
   end subroutine
   !> Distribute the induced velocity to the proper location
   subroutine UnPackInducedVelocity()
      do iW=1,p%nWings
         m%W(iW)%Vind_NW = -9999._ReKi !< Safety
         m%W(iW)%Vind_FW = -9999._ReKi !< Safety
         m%W(iW)%Vind_NW(:,:,p%nNWFree+1:) = 2222._ReKi !< Safety
      enddo
      iHeadP=1
      do iW=1,p%nWings
         CALL VecToLattice(m%Uind, 1, m%W(iW)%Vind_NW(:,:,1:nNWEff+1), iHeadP)
      enddo
      if (nFWEff>0) then
         do iW=1,p%nWings
            CALL VecToLattice(m%Uind, 1, m%W(iW)%Vind_FW(1:3,1:FWnSpan+1,1:nFWEff+1), iHeadP)
         enddo
         if (DEV_VERSION) then
            do iW=1,p%nWings
               if (any(m%W(iW)%Vind_FW(1:3,1:FWnSpan+1,1:nFWEff+1)<-99)) then
                  ErrMsg='UnPackInducedVelocity: Problem in FW induced velocity on FW points'; ErrStat=ErrID_Fatal; return
               endif
            enddo
         endif
      endif
      if (DEV_VERSION) then
         if (p%nNWMax==p%nNWFree) then
            ! Number of CP should be number of SegP
            if ((iHeadP-1)/=nCPs) then
               print*,'UnPackInducedVelocity: Number of points wrongly estimated',nCPs, iHeadP-1
               STOP ! Keep me. The check will be removed once the code is well established
               ErrMsg='UnPackInducedVelocity: Number of points wrongly estimated'; ErrStat=ErrID_Fatal; return
            endif
         endif
         call find_nan_2D(m%Uind(:,:), 'WakeInducedVel Uind')
      endif
   end subroutine

end subroutine WakeInducedVelocities

!> Compute induced velocities from all vortex elements onto the lifting line control points
!! In : x%W(iW)%r_NW, x%W(iW)%r_FW, x%W(iW)%Gamma_NW, x%W(iW)%Gamma_FW
!! Out: m%W(iW)%Vind_CP
subroutine LiftingLineInducedVelocities(p, x, InductionAtCP, iDepthStart, m, ErrStat, ErrMsg)
   !real(ReKi), dimension(:,:,:),    intent(in   ) :: CP   !< Control points where velocity is to be evaluated
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(in   ) :: x       !< States
   logical,                         intent(in   ) :: InductionAtCP !< Compute induction at CP or on LL nodes
   integer(IntKi),                  intent(in   ) :: iDepthStart !< Index where we start packing for NW panels
   type(FVW_MiscVarType),           intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out) :: ErrStat    !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg     !< Error message if ErrStat /= ErrID_None
   ! Local variables
   integer(IntKi) :: iW, nSeg, nSegP, nCPs, iHeadP
   real(ReKi) :: MaxWingLength, DistanceDirect !< Maximum wing length, used to determined distance for direct evaluation of tree
   real(ReKi),    dimension(:,:), allocatable :: CPs   !< ControlPoints
   real(ReKi),    dimension(:,:), allocatable :: Uind  !< Induced velocity
   type(T_Tree) :: Tree !< Tree of particles/segment if needed
   integer, parameter :: iVel = 2
   logical      :: bMirror
   if (OLAF_PROFILING) call tic('LiftingLine UI Calc')
   ErrStat = ErrID_None
   ErrMsg  = ""

   do iW=1,p%nWings
      m%W(iW)%Vind_CP = -9999._ReKi !< Safety
      m%W(iW)%Vind_LL = -9999._ReKi !< Safety
   enddo
   bMirror = p%ShearModel==idShearMirror ! Whether or not we mirror the vorticity wrt ground

   ! --- Packing all vortex elements into a list of segments
   call PackPanelsToSegments(p, x, iDepthStart, bMirror, m%nNW, m%nFW, m%Sgmt%Connct, m%Sgmt%Points, m%Sgmt%Gamma, m%Sgmt%Epsilon, nSeg, nSegP)
   m%Sgmt%RegFunction=p%RegFunction
   m%Sgmt%nAct  = nSeg
   m%Sgmt%nActP = nSegP

   ! --- Computing induced velocity
   if (nSegP==0) then
      nCPs=0
      do iW=1,p%nWings
         m%W(iW)%Vind_CP = 0.0_ReKi !< Safety
         m%W(iW)%Vind_LL = 0.0_ReKi !< Safety
      enddo
      if (DEV_VERSION) then
         print'(A,I0,A,I0,A,I0,A)','Induction -  nSeg:',nSeg,' - nSegP:',nSegP, ' - nCPs:',nCPs, ' -> No induction'
      endif
   else
      nCPs=0
      if (InductionAtCP) then
         do iW=1,p%nWings
            nCPs = nCPs + p%W(iW)%nSpan
         enddo
      else
         do iW=1,p%nWings
            nCPs = nCPs + p%W(iW)%nSpan+1
         enddo
      endif

      allocate(CPs (1:3,1:nCPs)) ! NOTE: here we do allocate CPs and Uind insteadof using Misc
      allocate(Uind(1:3,1:nCPs)) !       The size is reasonably small, and m%Uind then stay filled with "rollup velocities" (for export)
      Uind=0.0_ReKi !< important due to side effects of ui_seg

      ! --- Pack
      call PackLiftingLinePoints()
      if (DEV_VERSION) then
         print'(A,I0,A,I0,A,I0)','Induction -  nSeg:',nSeg,' - nSegP:',nSegP, ' - nCPs:',nCPs
      endif

      ! --- Compute maximum wing length
      MaxWingLength = 0.0_ReKi
      do iW=1,p%nWings
         MaxWingLength = max(MaxWingLength,  p%W(iW)%s_LL(p%W(iW)%nSpan+1)-p%W(iW)%s_LL(1)) ! Using curvilinear variable for length...
      enddo
      DistanceDirect = MaxWingLength*2.2_ReKi ! Using ~2*R+margin so that an entire rotor will be part of a direct evaluation

      ! --- Compute velocity on LL
      ! TreeSeg is faster but introduce some noise, so we keep this open for the user to choose
      select case (p%VelocityMethod(iVel))
      case (idVelocityBasic)
         call ui_seg( 1, nCPs, CPs, 1, nSeg, m%Sgmt%Points, m%Sgmt%Connct, m%Sgmt%Gamma, m%Sgmt%RegFunction, m%Sgmt%Epsilon, Uind)

      case (idVelocityPart)
         call SegmentsToPartWrap(m%Sgmt, nSeg, p%PartPerSegment(iVel), p%RegFunctionPart, m%Part, allocPart=.false.)
         call ui_part_nograd(nCPs, CPs, m%Part%nAct, m%Part%P, m%Part%Alpha, m%Part%RegFunction, m%Part%RegParam, Uind)
         !deallocate(Part%P, Part%Alpha, Part%RegParam)

      case (idVelocityTreeSeg)
         call grow_tree_segment(Tree, nSeg, m%Sgmt%Points, m%Sgmt%Connct(:,1:nSeg), m%Sgmt%Gamma(1:nSeg), m%Sgmt%RegFunction, m%Sgmt%Epsilon(1:nSeg), 0)
         call ui_tree_segment(Tree, CPs, nCPs, p%TreeBranchFactor(iVel), DistanceDirect, Uind, ErrStat, ErrMsg)
         call cut_tree(Tree)

      case (idVelocityTreePart)
         call SegmentsToPartWrap(m%Sgmt, nSeg, p%PartPerSegment(iVel), p%RegFunctionPart, m%Part, allocPart=.false.)
         call grow_tree_part(Tree, m%Part%nAct, m%Part%P, m%Part%Alpha, m%Part%RegFunction, m%Part%RegParam, 0)
         call ui_tree_part(Tree, nCPs, CPs, p%TreeBranchFactor(iVel), DistanceDirect, Uind, ErrStat, ErrMsg)
         !deallocate(Part%P, Part%Alpha, Part%RegParam)
         call cut_tree(Tree)

      case default
         ErrStat = ErrID_Fatal
         ErrMsg  = 'Velocity method not implemented'
      end select
      ! --- Src Panel contribution
      if (p%SrcPnl%n>0) then
         call ui_quad_src_nn(CPs, m%SrcPnl%RHS, p%SrcPnl%xi, p%SrcPnl%eta, p%SrcPnl%Pcent, p%SrcPnl%R_g2p, Uind, nCPs, p%SrcPnl%n)
      endif

      ! --- Unpack
      call UnPackLiftingLineVelocities()

      deallocate(Uind)
      deallocate(CPs)
   endif
   if (OLAF_PROFILING) call toc()
contains
   !> Pack all the control points
   subroutine PackLiftingLinePoints()
      iHeadP=1
      if (InductionAtCP) then
         do iW=1,p%nWings
            call LatticeToPoints2D(m%W(iW)%CP(1:3,:), CPs, iHeadP)
         enddo
      else
         do iW=1,p%nWings
            call LatticeToPoints2D(m%W(iW)%r_LL(1:3,:,1), CPs, iHeadP)
         enddo
      endif
      if (DEV_VERSION) then
         if ((iHeadP-1)/=size(CPs,2)) then
            print*,'PackLLPoints: Number of points wrongly estimated',size(CPs,2), iHeadP-1
            STOP ! Keep me. The check will be removed once the code is well established
         endif
         call find_nan_2D(CPs, 'LiftingLineInducedVel CPs')
      endif
      nCPs=iHeadP-1
   end subroutine

   !> Distribute the induced velocity to the proper location
   subroutine UnPackLiftingLineVelocities()
      integer :: iSpan
      iHeadP=1
      if (InductionAtCP) then
         do iW=1,p%nWings
            call VecToLattice2D(Uind, m%W(iW)%Vind_CP(1:3,:), iHeadP)
         enddo
         ! --- Transfer CP to LL (Linear interpolation for interior points and extrapolations at boundaries)
         do iW=1,p%nWings
            call interpextrap_cp2node(p%W(iW)%s_CP(:), m%W(iW)%Vind_CP(1,:), p%W(iW)%s_LL(:), m%W(iW)%Vind_LL(1,:))
            call interpextrap_cp2node(p%W(iW)%s_CP(:), m%W(iW)%Vind_CP(2,:), p%W(iW)%s_LL(:), m%W(iW)%Vind_LL(2,:))
            call interpextrap_cp2node(p%W(iW)%s_CP(:), m%W(iW)%Vind_CP(3,:), p%W(iW)%s_LL(:), m%W(iW)%Vind_LL(3,:))
         enddo
      else
         do iW=1,p%nWings
            call VecToLattice2D(Uind, m%W(iW)%Vind_LL(1:3,:), iHeadP)
         enddo
         ! --- Transfer LL to CP. TODO instead of mean should use weigthed average based on distance to nodes
         do iW=1,p%nWings
            do iSpan=1,p%W(iW)%nSpan
               m%W(iW)%Vind_CP(1:3,iSpan)= (m%W(iW)%Vind_LL(1:3,iSpan)+m%W(iW)%Vind_LL(1:3,iSpan+1))*0.5_ReKi
            enddo
         enddo
      endif
      if (DEV_VERSION) then
         if ((iHeadP-1)/=size(Uind,2)) then
            print*,'UnPackLiftingLineVelocities: Number of points wrongly estimated',size(Uind,2), iHeadP-1
            STOP ! Keep me. The check will be removed once the code is well established
         endif
         call find_nan_2D(Uind, 'LiftingLineInducedVel Uind')
      endif
   end subroutine
end subroutine

!> Fake ground effect handling to prevents vortices to enter the ground
!! For now a crude bounding is done, engineering models may follow
!! True account of the ground effect (using mirroring or panels) should be done elsewhere
!! This assumes that the ground is at z=0, in harmony with inflow wind
subroutine FakeGroundEffect(p, x, m, ErrStat, ErrMsg)
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(inout) :: x       !< States
   type(FVW_MiscVarType),           intent(in   ) :: m       !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out) :: ErrStat !< Error status of the operation
   character(*),                    intent(  out) :: ErrMsg  !< Error message if ErrStat /= ErrID_None
   integer(IntKi) :: iAge, iW, iSpan
   integer(IntKi) :: nBelow
   integer(IntKi) :: nBelowFW
   real(ReKi) :: GROUND
   real(ReKi) :: ABOVE_GROUND
   ErrStat = ErrID_None
   ErrMsg  = ""

   GROUND  = 1.e-4_ReKi + p%zGround
   if ( p%MHK /= MHK_None ) then
      GROUND  = GROUND - p%WtrDpth
   endif
   ABOVE_GROUND = GROUND + p%zGroundPush ! Typically 0.1m above ground

   nBelow=0
   nBelowFW=0
   do iW = 1,p%nWings
      do iAge = 1,m%nNW+1
         do iSpan = 1,p%W(iW)%nSpan+1
            if (x%W(iW)%r_NW(3, iSpan, iAge) < GROUND) then
               x%W(iW)%r_NW(3, iSpan, iAge) = ABOVE_GROUND ! could use m%dxdt
               nBelow=nBelow+1
            endif
         enddo
      enddo
   enddo
   if (m%nFW>0) then
      do iW = 1,p%nWings
         do iAge = 1,m%nFW+1
            do iSpan = 1,FWnSpan+1
               if (x%W(iW)%r_FW(3, iSpan, iAge) < GROUND) then
                  x%W(iW)%r_FW(3, iSpan, iAge) = ABOVE_GROUND ! could use m%dxdt
                  nBelow=nBelow+1
                  nBelowFW=nBelowFW+1
               endif
            enddo
         enddo
      enddo
   endif
   if (nBelow>0) then
      print*,'[WARN] Check the simulation, some vortices were found below the ground: ',nBelow
   endif
   if (nBelowFW>0) then
      print*,'[WARN] Check the simulation, some far-wake vortices were found below the ground: ',nBelowFW
   endif
end subroutine FakeGroundEffect

!> Compute typical aerodynamic outputs based on:
!! - the lifting line velocities in global coordinates
!! - some transformation matrices
!!      - M_ag : from global to airfoil (this is well defined, also called "n-t" system in AeroDyn)
!!      - M_sg : from global to section (this is ill-defined), this coordinate is used to define the "axial" and "tangential" inductions
subroutine FVW_AeroOuts( M_sg, M_ag, PitchAndTwist, RotDir, Vstr_g,  Vind_g, Vwnd_g, KinVisc, Chord, &
                         AxInd, TanInd, Vrel_norm, phi, alpha, Re, Urel_s, ErrStat, ErrMsg )
   real(R8Ki),             intent(in   )  :: M_sg(3,3)               ! m%WithoutSweepPitchTwist                               global  coord to "section" coord
   real(R8Ki),             intent(in   )  :: M_ag(3,3)               ! u%BladeMotion(k)%Orientation(1:3,1:3,j)                global  coord to airfoil coord
   real(ReKi),             intent(in   )  :: PitchAndTwist           ! Pitch and twist of section
   real(ReKi),             intent(in   )  :: RotDir                  ! +1 clockwise rotor, -1 mirrored (counter-clockwise)
   real(ReKi),             intent(in   )  :: Vstr_g(3)               ! Structural velocity                                    global  coord
   real(ReKi),             intent(in   )  :: Vind_g(3)               ! Induced wind velocity                                  global  coord
   real(ReKi),             intent(in   )  :: Vwnd_g(3)               ! Disturbed inflow                                       global  coord
   real(ReKi),             intent(in   )  :: KinVisc                 ! Viscosity
   real(ReKi),             intent(in   )  :: Chord                   ! chord length
   real(ReKi),             intent(  out)  :: AxInd                   ! axial induction
   real(ReKi),             intent(  out)  :: TanInd                  ! Tangential induction
   real(ReKi),             intent(  out)  :: Vrel_norm               ! Relative velocity norm
   real(Reki),             intent(  out)  :: phi                     ! Flow angle
   real(Reki),             intent(  out)  :: alpha                   ! angle of attack
   real(ReKi),             intent(  out)  :: Re                      ! Reynolds number
   real(ReKi),             intent(  out)  :: Urel_s(3)               ! Relative wind of the airfoil (Vwnd - Vstr)             section coord
   integer(IntKi),         intent(  out)  :: ErrStat
   character(ErrMsgLen),   intent(  out)  :: ErrMsg

   ! Local vars
   real(ReKi)                             :: Vstr_s(3)               ! Struct Velocity,                                       section coord
   real(ReKi)                             :: Vind_s(3)               ! Induced Velocity,                                      section coord
   real(ReKi)                             :: Vwnd_s(3)               ! Disturbed wind velocity,                               section coord
   real(ReKi)                             :: Vtot_g(3)               ! Vector of total relative velocity                      section coord
   real(ReKi)                             :: Vtot_a(3)               ! Vector of total relative velocity                      global  coord
   real(ReKi)                             :: Vtot_s(3)               ! Vector of total relative velocity                      global  coord
   ErrStat = ErrID_None
   ErrMsg  = ""
   !real(DbKi), dimension(3,3)             :: M_sa                    !< Transformation matrix from airfoil to section  coord
   !real(DbKi), dimension(3,3)             :: M_sg2                   !< Transformation matrix from global  to section  coord
   ! --- Transformation from airfoil to section (KEEP ME)
   !M_sa(1,1:3) = (/  cos(PitchAndTwist*1._DbKi), sin(PitchAndTwist*1._DbKi), 0.0_DbKi /)
   !M_sa(2,1:3) = (/ -sin(PitchAndTwist*1._DbKi), cos(PitchAndTwist*1._DbKi), 0.0_DbKi /)
   !M_sa(3,1:3) = (/                   0.0_DbKi,                  0.0_DbKi, 1.0_DbKi /)
   !M_sg= matmul(M_sa, M_ag )

   ! --- Airfoil coordinates: used to define alpha, and Vrel, also called "n-t" system
   Vtot_g    = Vwnd_g - Vstr_g + Vind_g
   Vtot_a    = matmul(M_ag, Vtot_g)
   ! MirrorRotor: the airfoil tables describe the clockwise section, so the angles are
   ! taken in the clockwise-equivalent frame. Reflecting about the rotor xz plane sends
   ! a true vector's components in the airfoil and section frames to (v1, -v2, v3), so
   ! RotDir applies to the chordwise and tangential components and to nothing else.
   Vtot_a(2) = RotDir * Vtot_a(2)
   alpha     = atan2( Vtot_a(1), Vtot_a(2) )
   Vrel_norm = sqrt(Vtot_a(1)**2 + Vtot_a(2)**2) ! NOTE: z component shoudn't be used
   Re        = Chord * Vrel_norm / KinVisc       ! Reynolds number (not in million)

   ! Section coordinates: used to define axial induction andflow angle
   Vstr_s = matmul(M_sg, Vstr_g); Vstr_s(2) = RotDir * Vstr_s(2)
   Vind_s = matmul(M_sg, Vind_g); Vind_s(2) = RotDir * Vind_s(2)
   Vwnd_s = matmul(M_sg, Vwnd_g); Vwnd_s(2) = RotDir * Vwnd_s(2)
   Urel_s = Vwnd_s - Vstr_s          ! relative wind
   Vtot_s = Vwnd_s - Vstr_s + Vind_s
   if (EqualRealNos(Urel_s(1),0.0_ReKi)) then
      AxInd = 0.0_ReKi
   else
      AxInd  = -Vind_s(1)/Urel_s(1)
   endif
   if (EqualRealNos(Urel_s(2),0.0_ReKi)) then
      TanInd = 0.0_ReKi
   else
      TanInd =  Vind_s(2)/Urel_s(2)
   end if
   phi    = atan2( Vtot_s(1), Vtot_s(2) )        ! flow angle

   if(.false.) print*,PitchAndTwist ! just to avoid unused var for now
end subroutine FVW_AeroOuts

!> Generic function to compute alpha, Vrel and Re based on global data
subroutine AlphaVrel_Generic(M_ag, RotDir, Vstr_g,  Vind_g, Vwnd_g, KinVisc, Chord, Vrel_norm, alpha, Re)
   real(R8Ki),             intent(in   )  :: M_ag(3,3)               ! u%BladeMotion(k)%Orientation(1:3,1:3,j)                global  coord to airfoil coord
   real(ReKi),             intent(in   )  :: RotDir                  ! +1 clockwise rotor, -1 mirrored (counter-clockwise)
   real(ReKi),             intent(in   )  :: Vstr_g(3)               ! Structural velocity                                    global  coord
   real(ReKi),             intent(in   )  :: Vind_g(3)               ! Induced wind velocity                                  global  coord
   real(ReKi),             intent(in   )  :: Vwnd_g(3)               ! Disturbed inflow                                       global  coord
   real(ReKi),             intent(in   )  :: KinVisc                 ! Viscosity
   real(ReKi),             intent(in   )  :: Chord                   ! chord length
   real(ReKi),             intent(  out)  :: Vrel_norm               ! Relative velocity norm
   real(Reki),             intent(  out)  :: alpha                   ! angle of attack
   real(ReKi),             intent(  out)  :: Re                      ! Reynolds number
   ! Local vars
   real(ReKi)                             :: Vtot_g(3)               ! Vector of total relative velocity                      section coord
   real(ReKi)                             :: Vtot_a(3)               ! Vector of total relative velocity                      global  coord
   ! --- Airfoil coordinates: used to define alpha, and Vrel, also called "n-t" system
   Vtot_g    = Vwnd_g - Vstr_g + Vind_g
   Vtot_a    = matmul(M_ag, Vtot_g)
   Vtot_a(2) = RotDir * Vtot_a(2)                ! MirrorRotor: see FVW_AeroOuts
   alpha     = atan2( Vtot_a(1), Vtot_a(2) )
   Vrel_norm = sqrt(Vtot_a(1)**2 + Vtot_a(2)**2) ! NOTE: z component shoudn't be used
   Re        = Chord * Vrel_norm / KinVisc       ! Reynolds number NOTE: not in million
end subroutine AlphaVrel_Generic


!> Initialize / allocated main variables for source panels.
!! If an non empty input file is provided, the panels points and connectivity are read
!! Otherwise, Points and IDs should be provided in "p"
!!
!! Acknowledgements:
!!   The original implementation of the source panel method was funded by Accelerate Wind,
!!   and implemented by E. Branlard.
!!   For more acknowledgements, visit: https://openfast.readthedocs.io/en/main/source/acknowledgements.html
!!
subroutine srcPnl_init(p, m, z, errStat, errMsg, filename)
   use VTK !, only: ReadVTK_PD_info, ReadVTK_PD_fields
   type(T_SrcPanlParam), intent(inout)        :: p
   type(T_SrcPanlMisc) , intent(inout)        :: m
   type(T_SrcPanlVar)  , intent(inout)        :: z
   integer(IntKi)      , intent(out)          :: errStat !< Error status of the operation
   character(errMsgLen), intent(out)          :: errMsg  !< Error message if errStat /= ErrID_None
   character(len=*),     intent(in), optional :: filename
   integer(IntKi)       :: fid      !< Unit number for file reading
   character(ErrMsgLen) :: descr    !< Description in input file
   integer(IntKi)       :: errStat2 !< temporary Error status
   character(ErrMsgLen) :: errMsg2  !< temporary Error message
   type(vtk_field), pointer :: fields
   type(vtk_field), pointer :: bodyID
   integer :: nPanels
   nullify(fields)
   nullify(bodyID)
   fid = 0

   errStat = ErrID_None
   errMsg  = ""
   fid = 0
   ! --- Read points and connectivity
   if (present(filename)) then
      if (len_trim(filename)>0) then
         !call EllipsoidPanels(17, 15, 1., 1., 1., p%P, p%IDs)
         ! --- Read Source Panels
         call WrScr(' - Source panel file: '//trim(filename))
         call ReadVTK_PD_info(filename, descr, p%P, p%IDs, fid, errStat2, errMsg2); if(Failed()) return
         call ReadVTK_CD_fields(filename, fid, size(p%IDs, 2), fields, errStat2, errMsg2); if(Failed()) return
         if (errStat2==ErrID_Warn) then
            call WrScr('[WARN] Fields not found in VTK file, see '//trim(errMsg))
            errMsg=''
         endif
         if (fid>0) close(fid)

         ! --- Extract Body ID
         !call VTK_printFields(fields)
         call VTK_getField(fields, 'BODYID', bodyID) ! If not found, we'll replace by dummy ID
         nPanels = size(p%IDs, 2)
         call AllocAry(p%BodyIDs, nPanels, 'BodyIDs', errStat2, errMsg2); if(Failed()) return
         if (associated(bodyID)) then
            p%BodyIDs(1:nPanels) = bodyID%values(1,1:nPanels)
         else
            call WrScr('[WARN] Body IDs not found in source panel input file')
            p%BodyIDs(:) = 1
         endif
         call VTK_destroyFields(fields)
         print'(A,I0,A,I0)','  - Number of panels: ', nPanels, ' , Points per panels: ',size(p%IDs,1)
         p%IDs = p%IDs+1 ! VTK index starts at 0

      else
         errStat2 = ErrID_Fatal
         errMsg2  = 'Filename should not be of length zero if provided.'
         if (Failed()) return
      endif
   endif
   if (.not. allocated(p%P) .or. .not.allocated(p%IDs)) then
      errStat2 = ErrID_Fatal
      errMsg2  = 'Points and connectivity (`IDs`) should be allocated (when an input file for source panels is not provided).'
      if (Failed()) return
   endif

   ! --- geometrical parameters (Area, normal vector, transformation matrices, etc)
   p%Comment = ''
   p%n       = 0
   call srcPnl_geometry(p, errStat2, errMsg2); if(Failed()) return

   if (p%n>0) then
      ! --- Allocations
      call AllocAry(m%AI          , p%n, p%n, 'AI  ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%UUI      , 3, p%n, p%n, 'UUI ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%Uwnd     , 3     , p%n, 'Uwnd', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%Uext     , 3     , p%n, 'Uext', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%Uind     , 3     , p%n, 'Uind', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%Utot     , 3     , p%n, 'Utot', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%F       ,  3      ,p%n, 'Fs  ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%FpA     ,  3      ,p%n, 'FpA ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%Cp                ,p%n, 'Cps ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%p                 ,p%n, 'ps  ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%RHS               ,p%n, 'RHS ', errStat2, errMsg2); if(Failed())return
      call AllocAry(m%IPIV              ,p%n, 'IPIV', errStat2, errMsg2); if(Failed())return
      call AllocAry(z%Sigma             ,p%n, 'Sigm', errStat2, errMsg2); if(Failed())return
      m%AI   = -999999_ReKi
      m%UUI  = -999999_ReKi
      m%Uwnd =       0_ReKi
      m%Uext =       0_ReKi
      m%Uind = -999999_ReKi
      m%Utot = -999999_ReKi
      m%F    =       0_ReKi
      m%Cp   =       0_ReKi
      m%p    =       0_ReKi
      m%RHS  =       0_ReKi
      m%IPIV = -999999_ReKi
      z%Sigma=       0_ReKi

      ! --- Compute influence matrix
      ! For now, panels don't move so we compute this only once, otherwise, put this in FVW_CalcConstrStateResidual
      call srcPnl_build_mat(p, m%AI, m%UUI)

      ! --- Factorization
      call linalg_factor(m%AI, m%IPIV, errStat2, errMsg2); if(Failed()) return
   endif
contains
   logical function Failed()
      call SeterrStat(errStat2, errMsg2, errStat, errMsg, 'srcPnl_init')
      Failed =  errStat >= AbortErrLev
      if (Failed .and. fid>0) close(fid)
   end function
end subroutine srcPnl_init

!> Geometrical parameters (Area, normal vector, transformation matrices, etc)
subroutine srcPnl_geometry(Panl, errStat, errMsg)
   type(T_SrcPanlParam), intent(inout) :: Panl
   integer(IntKi)      , intent(out)   :: errStat !< Error status of the operation
   character(errMsgLen), intent(out)   :: errMsg  !< Error message if errStat /= ErrID_None
   real(ReKi)                   :: alpha       !<
   real(ReKi)                   :: d1          !<
   real(ReKi)                   :: DLastRingTE !<
   real(ReKi)                   :: eta0        !<
   integer(IntKi), dimension(4) :: IDs         !<
   real(ReKi), dimension(3)     :: P1          !<
   real(ReKi), dimension(3)     :: P1e         !<
   real(ReKi), dimension(3)     :: P1es        !<
   real(ReKi), dimension(3)     :: P1p         !<
   real(ReKi), dimension(3)     :: P2          !<
   real(ReKi), dimension(3)     :: P2e         !<
   real(ReKi), dimension(3)     :: P2es        !<
   real(ReKi), dimension(3)     :: P2p         !<
   real(ReKi), dimension(3)     :: P3          !<
   real(ReKi), dimension(3)     :: P3e         !<
   real(ReKi), dimension(3)     :: P3es        !<
   real(ReKi), dimension(3)     :: P3p         !<
   real(ReKi), dimension(3)     :: P4          !<
   real(ReKi), dimension(3)     :: P4e         !<
   real(ReKi), dimension(3)     :: P4es        !<
   real(ReKi), dimension(3)     :: P4p         !<
   real(ReKi), dimension(3)     :: T1
   real(ReKi), dimension(3)     :: T2
   real(ReKi), dimension(3)     :: Ptmp        !< temp for computing norm of delta points
   real(ReKi), dimension(3,3)   :: Mat
   real(ReKi)                   :: norm_1
   real(ReKi)                   :: norm_T1
   real(ReKi)                   :: norm_T2
   integer                      :: ip
   real(ReKi)                   :: xi0         !<
   integer(IntKi)               :: errStat2    !< temporary Error status
   character(ErrMsgLen)         :: errMsg2     !< temporary Error message
   errStat = ErrID_None
   errMsg  = ""
   Panl%n = size(Panl%IDs, 2) ! Number of panels

   ! --- Allocate storage for geometrical variables
   if (allocated(Panl%R_g2p)) deallocate(Panl%R_g2p)
   if (allocated(Panl%Pmid))  deallocate(Panl%Pmid)
   if (allocated(Panl%Pcent)) deallocate(Panl%Pcent)
   if (allocated(Panl%Normal))deallocate(Panl%Normal)
   if (allocated(Panl%eta))   deallocate(Panl%eta)
   if (allocated(Panl%xi))    deallocate(Panl%xi)
   if (allocated(Panl%Area))  deallocate(Panl%Area)

   call AllocAry(Panl%R_g2p,  3, 3 ,Panl%n,'Normal',errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%Pmid  , 3,    Panl%n,'Pmid ' ,errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%Pcent , 3,    Panl%n,'Pcent' ,errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%Normal, 3,    Panl%n,'Normal',errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%eta   , 4,    Panl%n,'eta  ' ,errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%xi    , 4,    Panl%n,'xi   ' ,errStat2,errMsg2); if(Failed())return
   call AllocAry(Panl%Area  ,       Panl%n,'Area ' ,errStat2,errMsg2); if(Failed())return

   do ip = 1, Panl%n
      IDs = Panl%IDs(:,ip)
      P1  = Panl%P(:,IDs(1))
      P2  = Panl%P(:,IDs(2))
      P3  = Panl%P(:,IDs(3))
      P4  = Panl%P(:,IDs(4))
      Panl%Pmid(1:3,ip) = (P1+P2+P3+p4)/4 ! that's hess's barred coordinates
      T1 = P3-P1
      T2 = P4-P2
      ! maximum diagonal
      norm_T1  = sqrt(T1(1)**2+ T1(2)**2+ T1(3)**2)
      norm_T2  = sqrt(T2(1)**2+ T2(2)**2+ T2(3)**2)
      ! flat panel coordinate system
      Ptmp(1) = T2(2) * T1(3) - T2(3) * T1(2)
      Ptmp(2) = T2(3) * T1(1) - T2(1) * T1(3)
      Ptmp(3) = T2(1) * T1(2) - T2(2) * T1(1)
      norm_1=sqrt(Ptmp(1)**2+ Ptmp(2)**2+ Ptmp(3)**2)
      Panl%Normal(1:3,ip) = Ptmp/norm_1 !z or zeta axis
      ! CP will be centroid ref (at the end, the middle) for Source panels
      T1 = T1/norm_T1 ! x or xi axis
      ! T2 = cross(N,T1)
      T2(1) = Panl%Normal(2,ip) * T1(3) - Panl%Normal(3,ip) * T1(2)
      T2(2) = Panl%Normal(3,ip) * T1(1) - Panl%Normal(1,ip) * T1(3)
      T2(3) = Panl%Normal(1,ip) * T1(2) - Panl%Normal(2,ip) * T1(1)
      norm_T2 = sqrt(T2(1)**2+ T2(2)**2+ T2(3)**2)
      T2      = T2/norm_T2                         ! y or eta axis
      Panl%R_g2p(1, 1:3, ip) = T1
      Panl%R_g2p(2, 1:3, ip) = T2
      Panl%R_g2p(3, 1:3, ip) = Panl%Normal(:,ip)
      Mat = Panl%R_g2p(:,:,ip)
      ! Projection of the surface into a flat panel - Hess primed coordinates
      d1  = dot_product(Panl%Normal(:,ip),Panl%Pmid(:,ip)-P1)
      P1p = P1+Panl%Normal(:,ip)*(-1)**(1-1)*d1
      P2p = P2+Panl%Normal(:,ip)*(-1)**(2-1)*d1
      P3p = P3+Panl%Normal(:,ip)*(-1)**(3-1)*d1
      P4p = P4+Panl%Normal(:,ip)*(-1)**(4-1)*d1
      !Coordinates of flat panel points in panel coordinate system - Hess starred coordinates with greek letters
      ! the transformation is such that the zeta coordinate will always be zero
      P1es = matmul(Mat,(P1p-Panl%Pmid(:,ip)))
      P2es = matmul(Mat,(P2p-Panl%Pmid(:,ip)))
      P3es = matmul(Mat,(P3p-Panl%Pmid(:,ip)))
      P4es = matmul(Mat,(P4p-Panl%Pmid(:,ip)))
      ! Coordinates of the centroid
      xi0  = 1._ReKi/3._ReKi*1.0_ReKi/(P2es(2)-P4es(2)) * (P4es(1)*(P1es(2)-P2es(2))+P2es(1)*(P4es(2)-P1es(2) ))
      eta0 = -1._ReKi/3._ReKi * P1es(2)
      ! Coordinates based on centroid - Hess greek letters coordinates
      P1e = P1es-(/ xi0,eta0,0.0_ReKi /)
      P2e = P2es-(/ xi0,eta0,0.0_ReKi /)
      P3e = P3es-(/ xi0,eta0,0.0_ReKi /)
      P4e = P4es-(/ xi0,eta0,0.0_ReKi /)
      Panl%xi(:,ip)  = (/ P1e(1), P2e(1), P3e(1), P4e(1)/)
      Panl%eta(:,ip) = (/ P1e(2), P2e(2), P3e(2), P4e(2)/)
      ! Centroid in reference frame
      Panl%Pcent(:,ip) = Panl%Pmid(:,ip) + matmul( (/ xi0,eta0,0.0_ReKi /),Mat)
      ! Area
      Panl%Area(ip) = 0.5_ReKi*(Panl%xi(3,ip)-Panl%xi(1,ip))*(Panl%eta(2,ip)-Panl%eta(4,ip))
   end do ! Loop on panels
contains
   logical function Failed()
      call SeterrStat(errStat2, errMsg2, errStat, errMsg, 'srcPnl_geometry')
      Failed =  errStat >= AbortErrLev
   end function
end subroutine srcPnl_geometry

subroutine srcPnl_build_mat(Panl, AI, UUI)
   ! Arguments
   type(T_SrcPanlParam),         intent(in)  :: Panl
   real(ReKi), dimension(:,:),   intent(out) :: AI   !< (nCPs x nPanels) Self Induced Velocities matrix along normal
   real(ReKi), dimension(:,:,:), intent(out) :: UUI   !< (3 x nCPs x nPanels) Unit induced velocity
   ! Variables
   real(ReKi), parameter    :: UnitIntensity=1.0_ReKi !<
   real(ReKi), dimension(3) :: Uind_tmp               !<
   integer :: icp, ip !< loop variables
   if (OLAF_PROFILING) call tic('SrcPanel build matrix')
   !$OMP PARALLEL DEFAULT(shared)
   !$OMP DO PRIVATE(icp, ip, Uind_tmp) schedule(runtime)
   ! Loop on control points
   do icp = 1, Panl%n
      ! Control Point (for a given panel)
      ! ---- loop on all panls
      do ip = 1, Panl%n
         call ui_quad_src_11(Panl%Pcent(:,icp), UnitIntensity, Panl%xi(1:4,ip), Panl%eta(1:4,ip), Panl%Pcent(1:3,ip), Panl%R_g2p(1:3,1:3,ip), Uind_tmp)
         ! AI= Vi . N
         AI(icp, ip) = dot_product(Uind_tmp, Panl%Normal(1:3,icp))
         UUI(:, icp, ip) = Uind_tmp
      end do
   end do
   !$OMP END DO
   !$OMP END PARALLEL
   if (OLAF_PROFILING) call toc()
end subroutine srcPnl_build_mat


!> Compute Wind + induced velocities from all vortex elements except panels on panel points
!! In : Control points   p%SrcPnl%Pcent
!! Out: induced velocity m%SrcPnl%Uext
subroutine srcPnl_ExtVelocities_OnPanels(u, p, x, m, errStat, errMsg)
   type(FVW_InputType),             intent(in   ) :: u       !< Inputs
   type(FVW_ParameterType),         intent(in   ) :: p       !< Parameters
   type(FVW_ContinuousStateType),   intent(in   ) :: x       !< States
   type(FVW_MiscVarType),           intent(inout) :: m       !< Initial misc/optimization variables
   integer(IntKi),                  intent(  out) :: errStat !< Error status of the operation
   character(*),                    intent(  out) :: errMsg  !< Error message if ErrStat /= ErrID_None
   integer :: icpp
   ! TODO new options
   type(T_Tree)   :: Tree
   type(T_Panl)   :: Panl
   errStat= ErrID_None
   errMsg =''
   if (OLAF_PROFILING) call tic('SrcPanel ExtVelocities')
   ! --- Induced velocities from all but panels
   m%SrcPnl%Uext(1:3,:) = 0.0_ReKi ! Due to side effects of ui_ functions
   ! Convert Panels to segments, segments to particles, particles to tree
   call InducedVelocitiesAll_Init(p, x, m, m%Sgmt, m%Part, Tree, Panl, errStat, errMsg, allocPart=.false.)
   ! We don't want the influence of panels so we nullify
   nullify(Panl%p_Src); nullify(Panl%m_Src)
   call InducedVelocitiesAll_Calc(p%SrcPnl%Pcent(1:3,:), p%SrcPnl%n, m%SrcPnl%Uext, p, m%Sgmt, m%Part, Tree, Panl, errStat, errMsg)
   call InducedVelocitiesAll_End(p, Tree, m%Part, Panl, errStat, errMsg, deallocPart=.false.)

   ! Compute external inflow m%SrcPnl%Uwnd
   CALL DistributeRequestedWind_Panels(u%V_wind, p, m)
   ! Combine Free stream and external velocity
   m%SrcPnl%Uext = m%SrcPnl%Uext + m%SrcPnl%Uwnd

   if (OLAF_PROFILING) call toc()
end subroutine srcPnl_ExtVelocities_OnPanels

!> Compute the value of the source panel (sigma)
!! assumes that Uext and AI were computed before
subroutine srcPnl_solve(p, m, z, errStat, errMsg)
   type(T_SrcPanlParam), intent(in   ) :: p
   type(T_SrcPanlMisc) , intent(inout) :: m
   type(T_SrcPanlVar)  , intent(inout) :: z
   integer(IntKi)      , intent(out)   :: errStat ! < Error status of the operation
   character(errMsgLen), intent(out)   :: errMsg  ! < Error message if errStat /    = ErrID_None
   integer :: icpp
   if (OLAF_PROFILING) call tic('SrcPanel Solve')
   ! Compute RHS
   do icpp = 1, p%n
      m%RHS(icpp) =  -dot_product(m%Uext(1:3,icpp), p%Normal(1:3,icpp))
   enddo
   ! Solve for source intensities Sigma
   call linalg_solve(m%AI, m%RHS, m%IPIV, errStat, errMsg)
   z%Sigma = m%RHS
   if (OLAF_PROFILING) call toc()
end subroutine srcPnl_solve


!> Compute velocity, pressure, loads on the source panels
subroutine srcPnl_calcOutput(p, m, z, rho) !, errStat, errMsg
   type(T_SrcPanlParam), intent(in   ) :: p
   type(T_SrcPanlMisc) , intent(inout) :: m
   type(T_SrcPanlVar)  , intent(in   ) :: z
   real(ReKi)          , intent(in   ) :: rho
!   integer(IntKi)      , intent(out)          :: errStat ! < Error status of the operation
!   character(errMsgLen), intent(out)          :: errMsg  ! < Error message if errStat /    = ErrID_None
   integer    :: ip
   real(ReKi) :: Uwnd_norm2
   real(ReKi) :: Cp, qinf
   if (OLAF_PROFILING) call tic('SrcPanel CalcOutput')

   ! --- Compute induced and total velocity
   m%Uind(1,:) = matmul(m%UUI(1,:,:), m%RHS)
   m%Uind(2,:) = matmul(m%UUI(2,:,:), m%RHS)
   m%Uind(3,:) = matmul(m%UUI(3,:,:), m%RHS)
   m%Utot = m%Uind + m%Uext

   ! --- Compute loads
   do ip = 1, p%n
      Uwnd_norm2 = norm2(m%Uwnd(1:3,ip))**2
      qinf = (0.5_ReKi * rho * Uwnd_norm2) ! TODO use Vinfty...
      ! Static    pressure  ps  = 1/2 rho Utot**2
      ! Reference pressure  qinf  = 1/2 rho Uwnd**2
      ! Pressure Coefficient Cp = ps-pinf/qinf (by convention)
      ! Pressure force        F = (ps-p0) A e_n
      if (Uwnd_norm2>0) then
         Cp = max( 1-(norm2(m%Utot(1:3,ip))**2)/Uwnd_norm2, -10._ReKi)  ! Bernoulli.
      else
         Cp = -10._ReKi !!!
      endif
      !m%p (ip)     =   (1.0_ReKi - Cp) * qinf
      m%p (ip)     =   Cp * qinf ! Delta p
      m%F (1:3,ip) = - Cp * p%Area(ip) * qinf * p%Normal(1:3,ip)
      m%FpA(1:3,ip)= m%F (1:3,ip)/p%Area(ip)
      m%Cp(ip)     = Cp
   enddo
   if (OLAF_PROFILING) call toc()
endsubroutine srcPnl_calcOutput

! --- Linear Solve module
subroutine linalg_factor(AA, IPIV, errStat, errMsg)
   use NWTC_LAPACK, only : LAPACK_GETRF
   real(ReKi), dimension(:, :), intent(inout) :: AA
   integer(IntKi),dimension(:), intent(inout) :: IPIV
   integer(IntKi),              intent(out)   :: errStat   !< Error status of the operation
   character(*),                intent(out)   :: errMsg    !< Error message if ErrStat /= ErrID_None
   integer :: m, n
   errStat = ErrID_None
   errMsg  = ''
   n = size(AA,1)
   m = n
   call LAPACK_GETRF(m, n, AA, IPIV, errStat, errMsg)
endsubroutine

subroutine linalg_solve(AFact, RHS, IPIV, errStat, errMsg)
   use NWTC_LAPACK, only : LAPACK_GETRS
   real(ReKi), dimension(:, :), intent(in)    :: AFact
   real(ReKi), dimension(:),    intent(inout) :: RHS
   integer(IntKi),dimension(:), intent(inout) :: IPIV
   integer(IntKi),              intent(out)   :: errStat !< Error status of the operation
   character(*),                intent(out)   :: errMsg  !< Error message if ErrStat /= ErrID_None
   integer :: n
   n = size(AFact,1)
   call LAPACK_GETRS('N', n, AFact, IPIV, RHS, errStat, errMsg)
end subroutine

!> Solve A x = B
subroutine linalg_solveWrap(AA, B, X, errStat, errMsg)
   real(ReKi), dimension(:, :), intent(in)  :: AA   !<
   real(ReKi), dimension(:),    intent(in)  :: B    !<
   real(ReKi), dimension(:),    intent(out) :: X    !<
   integer(IntKi),              intent(out) :: errStat !< Error status of the operation
   character(*),                intent(out) :: errMsg  !< Error message if ErrStat /= ErrID_None
   real(ReKi), dimension(:, :), allocatable  :: AA2
   real(ReKi), dimension(:), allocatable     :: B2
   integer(IntKi), dimension(:), allocatable :: IPIV
   allocate(AA2(size(AA,1), size(AA,2)))
   allocate(B2  (size(B,1)))
   allocate(IPIV(size(B,1)))
   AA2 = AA
   B2 = B
   call linalg_factor(AA2, IPIV, errStat, errMsg)
   call linalg_solve (AA2, B2, IPIV, errStat, errMsg)
   X(:) = B2(:)
   deallocate(AA2)
   deallocate(B2)
   deallocate(IPIV)
endsubroutine

end module FVW_Subs
