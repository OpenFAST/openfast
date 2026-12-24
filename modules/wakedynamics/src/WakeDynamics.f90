!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2015-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of WakeDynamics.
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
!
!**********************************************************************************************************************************
! File last committed: $Date$
! (File) Revision #: $Rev$
! URL: $HeadURL$
!**********************************************************************************************************************************
!> WakeDynamics is a time-domain module for modeling wake dynamics of one or more horizontal-axis wind turbines.
module WakeDynamics
    
   use NWTC_Library
   use VTK
   use WakeDynamics_Types
     
   implicit none

   private
   
   type(ProgDesc), parameter  :: WD_Ver = ProgDesc( 'WakeDynamics', '', '' )
   character(*),   parameter  :: WD_Nickname = 'WD'      

   ! ..... Public Subroutines ...................................................................................................

   public :: WD_Init                           ! Initialization routine
   public :: WD_End                            ! Ending routine (includes clean up)
   public :: WD_UpdateStates                   ! Loose coupling routine for solving for constraint states, integrating
                                               !   continuous states, and updating discrete states
   public :: WD_CalcOutput                     ! Routine for computing outputs
   public :: WD_WritePlaneOutputs              ! Routine for IO Operation
   public :: WD_CalcConstrStateResidual        ! Tight coupling routine for returning the constraint state residual

   public :: AddVelocityCurl                  ! Exposed for unit testing
   public :: Axisymmetric2CartesianVel         ! Exposed for unit testing
   public :: WD_ClassifyPlaneRemoval          ! Exposed for unit testing
   public :: WD_CapSummary                    ! Exposed for unit testing
   contains  

function  WD_Interp ( yVal, xArr, yArr )
   real(ReKi)                     :: WD_Interp
   real(ReKi),      intent(in   ) :: yVal
   real(ReKi),      intent(in   ) :: xArr(:) 
   real(ReKi),      intent(in   ) :: yArr(:)
   
   integer(IntKi)  :: i, nPts
   real(ReKi)      :: y1,y2,x1,x2,dy
   
   
   nPts = size(xArr)
   WD_Interp = 0.0_ReKi
   y2 = yArr(nPts) - yVal
   x2 = xArr(nPts)
   do i=nPts-1,1,-1
      y1 = yArr(i) - yVal 
      x1 = xArr(i)
      if( nint( sign(1.0_ReKi, y1) ) /= nint( sign(1.0_ReKi, y2) ) ) then
                 
         dy = y2-y1
         if (EqualRealNos(dy,0.0_ReKi) ) then
            WD_Interp =  x2
         else
            WD_Interp = (x2-x1)*(yVal-y1)/(dy) + x1  
         end if
         exit
         
      end if
      
      y2 = y1
      x2 = x1
   end do
   
end function WD_Interp
!----------------------------------------------------------------------------------------------------------------------------------   
!> This function sets the nacelle-yaw-related directional term for the yaw correction deflection calculations
!!   
function GetYawCorrection(yawErr, xhat_disk, dx, p, errStat, errMsg)
   real(ReKi), dimension(3) :: GetYawCorrection
   real(ReKi),                    intent(in   )  :: yawErr           !< Nacelle-yaw error at the wake planes
   real(ReKi),                    intent(in   )  :: xhat_disk(3)     !< Orientation of rotor centerline, normal to disk
   real(ReKi),                    intent(in   )  :: dx               !< Dot_product(xhat_plane,V_plane)*DT_low
   type(WD_ParameterType),        intent(in   )  :: p                !< Parameters
   integer(IntKi),                intent(  out)  :: errStat          !< Error status of the operation
   character(*),                  intent(  out)  :: errMsg           !< Error message if errStat /= ErrID_None
   
   real(ReKi) :: xydisk(3),yxdisk(3),yydisk(3),xxdisk(3),xydisknorm
   
   errStat = ErrID_None
   errMsg  = ''
   
   xydisk = (/0.0_ReKi, xhat_disk(1), 0.0_ReKi/)
   yxdisk = (/xhat_disk(2), 0.0_ReKi, 0.0_ReKi/)
   yydisk = (/0.0_ReKi, xhat_disk(2), 0.0_ReKi/)
   xxdisk = (/xhat_disk(1), 0.0_ReKi, 0.0_ReKi/)
   xydisknorm = TwoNorm(xxdisk + yydisk)
   
   if (EqualRealNos(xydisknorm,0.0_ReKi)) then
      ! TEST: E3
      call SetErrStat( ErrID_Fatal, 'Orientation of the rotor centerline at the rotor plane is directed vertically upward or downward, whereby the nacelle-yaw error and horizontal wake-deflection correction is undefined.', errStat, errMsg, 'GetYawCorrectionTermA' )
      return
   end if
 
   if (EqualRealNos(dx,0.0_ReKi)) then
      GetYawCorrection = ( p%C_HWkDfl_O + p%C_HWkDfl_OY*YawErr ) *      ( ( xydisk - yxdisk ) / (xydisknorm) )
   else
      GetYawCorrection = ( p%C_HWkDfl_x + p%C_HWkDfl_xY*yawErr ) * dx * ( ( xydisk - yxdisk ) / (xydisknorm) )
   end if
      
end function GetYawCorrection

!----------------------------------------------------------------------------------------------------------------------------------   
!> This subroutine calculates the eddy viscosity filter functions, prepresenting the delay in the turbulent stress generated by 
!! ambient turbulence or the development of turbulent stresses generated by the shear layer
real(ReKi) function EddyFilter(x_plane, D_rotor, C_Dmin, C_Dmax, C_Fmin, C_Exp)

   real(ReKi),          intent(in   ) :: x_plane         !< Downwind distance from rotor to each wake plane (m)
   real(ReKi),          intent(in   ) :: D_rotor         !< Rotor diameter (m)
   real(ReKi),          intent(in   ) :: C_Dmin          !< Calibrated parameter defining the transitional diameter fraction between the minimum and exponential regions
   real(ReKi),          intent(in   ) :: C_Dmax          !< Calibrated parameter defining the transitional diameter fraction between the exponential and maximum regions
   real(ReKi),          intent(in   ) :: C_Fmin          !< Calibrated parameter defining the functional value in the minimum region
   real(ReKi),          intent(in   ) :: C_Exp           !< Calibrated parameter defining the exponent in the exponential region


      ! Any errors due to invalid choices of the calibrated parameters have been raised when this module was initialized
   
   if ( x_plane <= C_Dmin*D_rotor ) then
      EddyFilter = C_Fmin
   else if (x_plane >= C_Dmax*D_rotor) then
      EddyFilter = 1_ReKi
   else
      EddyFilter = C_Fmin + (1_ReKi-C_Fmin)*( ( (x_plane/D_rotor) - C_DMin ) / (C_Dmax-C_Dmin) )**C_Exp
   end if


end function EddyFilter

!----------------------------------------------------------------------------------------------------------------------------------   
!> This subroutine calculates the wake diameter at a wake plane, based on one of four models
real(ReKi) function WakeDiam( Mod_WakeDiam, nr, dr, rArr, Vx_wake, Vx_wind_disk, D_rotor, C_WakeDiam)

   integer(intKi),      intent(in   ) :: Mod_WakeDiam       !< Wake diameter calculation model [ 1=Rotor diameter, 2=Velocity, 3=Mass flux, 4=Momentum flux]
   integer(intKi),      intent(in   ) :: nr                 !< Number of radii in the radial finite-difference grid
   real(ReKi),          intent(in   ) :: dr                 !< Radial increment of radial finite-difference grid (m)
   real(ReKi),          intent(in   ) :: rArr(0:)           !< Discretization of radial finite-difference grid (m)
   real(ReKi),          intent(in   ) :: Vx_wake(0:)        !< Axial wake velocity deficit at a wake plane, distributed radially (m/s)
   real(ReKi),          intent(in   ) :: Vx_wind_disk       !< Rotor-disk-averaged ambient wind speed, normal to planes (m/s)
   real(ReKi),          intent(in   ) :: D_rotor            !< Rotor diameter (m)
   real(ReKi),          intent(in   ) :: C_WakeDiam         !< Calibrated parameter for wake diameter calculation

   integer(IntKi) :: ILo
   real(ReKi) :: m(0:nr-1)
   integer(IntKi) :: i
   ILo = 0
    
   ! Any errors due to invalid values of dr and C_WakeDiam have been raised when this module was initialized
   
   select case ( Mod_WakeDiam )
      case (WakeDiamMod_RotDiam) 
      
         WakeDiam = D_rotor
         
      case (WakeDiamMod_Velocity)  
         
            ! Ensure the wake diameter is at least as large as the rotor diameter   
         
         WakeDiam = max(D_rotor, 2.0_ReKi*WD_Interp( (C_WakeDiam-1_ReKi)*Vx_wind_disk, rArr, Vx_wake ) )
         
      case (WakeDiamMod_MassFlux) 
         
         m(0) = 0.0
         do i = 1,nr-1
            m(i) = m(i-1) + pi*dr*(Vx_wake(i)*rArr(i) + Vx_wake(i-1)*rArr(i-1))
         end do
         
         WakeDiam = max(D_rotor, 2.0_ReKi*WD_Interp( C_WakeDiam*m(nr-1), rArr, m ) )
         
      case (WakeDiamMod_MtmFlux)
         
         m(0) = 0.0
         do i = 1,nr-1
            m(i) = m(i-1) + pi*dr*( (Vx_wake(i)**2)*rArr(i) + (Vx_wake(i-1)**2)*rArr(i-1))
         end do
         
         WakeDiam = max(D_rotor, 2.0_ReKi*WD_Interp( C_WakeDiam*m(nr-1), rArr, m ) )
   
   end select

      
end function WakeDiam

real(ReKi) function get_Ctavg(r, Ct, D_rotor) result(Ct_avg)
   real(ReKi), intent(in   ) :: r(:)  ! radial positions
   real(ReKi), intent(in   ) :: Ct(:) ! Thrust coefficient Ct(r)
   real(ReKi), intent(in   ) :: D_rotor
   real(ReKi) :: dr
   integer :: j
   ! Computing average Ct = \int r Ct dr / \int r dr = 2/R^2 \int r Ct dr using trapz
   ! NOTE: r goes beyond the rotor (works since Ct=0 beyond that)
   ! NOTE: the formula can be improved, assumes equispacing of r
   Ct_avg = 0.0_ReKi
   do j=2,size(r)
      dr = r(j) - r(j-1)
      Ct_avg = Ct_avg + 0.5_ReKi * (r(j) * Ct(j) + r(j-1) * Ct(j-1)) * dr
   enddo
   Ct_avg = 8.0_ReKi*Ct_avg/(D_rotor*D_rotor)
end function get_Ctavg

!----------------------------------------------------------------------------------------------------------------------------------   
!> This subroutine computes the near wake correction : Vx_wake  
subroutine NearWakeCorrection( Ct_azavg_filt, Cq_azavg_filt, Vx_rel_disk_filt, p, m, Vx_wake, Vt_wake, D_rotor, errStat, errMsg )
   real(ReKi),                   intent(in   ) :: Ct_azavg_filt(0:) !< Time-filtered azimuthally averaged thrust force coefficient (normal to disk), distributed radially
   real(ReKi),                   intent(in   ) :: Cq_azavg_filt(0:) !< Time-filtered azimuthally averaged tangential force coefficient (normal to disk), distributed radially
   real(ReKi),                   intent(in   ) :: D_rotor           !< Rotor diameter
   real(ReKi),                   intent(in   ) :: Vx_rel_disk_filt  !< Time-filtered rotor-disk-averaged relative wind speed (ambient + deficits + motion), normal to disk
   type(WD_ParameterType),       intent(in   ) :: p                 !< Parameters
   type(WD_MiscVarType),         intent(inout) :: m                 !< Initial misc/optimization variables
   real(ReKi),                   intent(inout) :: Vx_wake(0:)       !< Axial wake velocity deficit at first plane
   real(ReKi),                   intent(inout) :: Vt_wake(0:)       !< Tangential wake velocity deficit at first plane
   integer(IntKi),               intent(  out) :: errStat           !< Error status of the operation
   character(*),                 intent(  out) :: errMsg            !< Error message if errStat /= ErrID_None
   real(ReKi) :: alpha
   real(ReKi) :: Ct_avg            ! Rotor-disk averaged Ct
   integer(IntKi) :: j, errStat2
   character(*), parameter  :: RoutineName = 'NearWakeCorrection'
   real(ReKi), parameter    :: Ct_low = 0.96_ReKi, Ct_high = 1.10_ReKi ! Limits for blending
   
   errStat = ErrID_None
   errMsg  = ''

   ! Computing average Ct = \int r Ct dr / \int r dr = 2/R^2 \int r Ct dr using trapz
   ! NOTE: r goes beyond the rotor (works since Ct=0 beyond that)
   Ct_avg = get_Ctavg(p%r, Ct_azavg_filt, D_rotor)

   if (Ct_avg > 2.0_ReKi ) then
      ! THROW ERROR because we are in the prop-brake region
      ! TEST: E5
      call SetErrStat(ErrID_FATAL, 'Wake model is not valid in the propeller-brake region, i.e., Ct > 2.0.', errStat, errMsg, RoutineName)
      return

   else if ( Ct_avg < Ct_low ) then
      ! Low Ct region
      call Vx_low_Ct(Vx_wake, p%r) ! Compute Vx_wake at p%r

   else if ( Ct_avg > Ct_high ) then
      ! high Ct region
      call Vx_high_Ct(Vx_wake, p%r, Ct_avg) ! Compute Vx_wake at p%r
      ! m%r_wake = p%r ! No distinction between r_wake and r, r_wake is just a temp variable anyway
      Vt_wake = 0.0_ReKi
   else
      ! Blending Ct region between Ct_low and Ct_high
      call Vx_low_Ct (Vx_wake, p%r)         ! Evaluate Vx_wake (Ct_low)  at p%r
      call Vx_high_Ct(m%Vx_high, p%r, Ct_avg) ! Evaluate Vx_high (Ct_high) at p%r

      alpha = 1.0_ReKi - (Ct_avg - Ct_low) / (Ct_high-Ct_low) ! linear blending coefficient
      do j=0,p%NumRadii-1
         Vx_wake(j) = alpha*Vx_wake(j)+(1.0_ReKi-alpha)*m%Vx_high(j)  ! Blended CT velocity
         Vt_wake(j) = alpha*Vt_wake(j)
      end do
   end if   

contains

   !> Compute the induced velocity distribution in the wake for low thrust region 
   subroutine Vx_low_Ct(Vx, r_eval)
      real(ReKi), dimension(0:), intent(out) :: Vx     !< Wake induced velocity (<0)
      real(ReKi), dimension(0:), intent(in ) :: r_eval !< Radial position where velocity is to be evaluated
      integer(IntKi) :: ILo ! index for interpolation
      real(ReKi) :: a_interp
      real(ReKi) :: Cq_interp

      ! compute r_wake and m%a using Ct_azavg_filt
      m%r_wake(0) = 0.0_ReKi
      do j=0,p%NumRadii-1
         ! NOTE: Ct clipped instead of (2.0_ReKi + 3.0_ReKi*sqrt(14.0_ReKi*Ct_azavg_filt(j)-12.0_ReKi))/14.0_ReKi
         m%a(j) =  0.5_ReKi - 0.5_ReKi*sqrt( 1.0_ReKi-min(Ct_azavg_filt(j),24.0_ReKi/25.0_ReKi))
         if (j > 0) then
            m%r_wake(j)  = sqrt(m%r_wake(j-1)**2.0_ReKi + p%dr*( ((1.0_ReKi - m%a(j))*p%r(j)) / (1.0_ReKi-p%C_NearWake*m%a(j)) + ((1.0_ReKi - m%a(j-1))*p%r(j-1)) / (1.0_ReKi-p%C_NearWake*m%a(j-1)) ) )
         end if
      end do
      ! Use a and rw to determine Vx
      Vx(0) = -Vx_rel_disk_filt*p%C_Nearwake*m%a(0)
      Vt_wake(0) = 0.0_ReKi
      ILo = 0
      do j=1,p%NumRadii-1
         ! given r_wake and m%a at p%dr increments, find value of m%a(r_wake) using interpolation 
         a_interp = InterpBin( r_eval(j), m%r_wake, m%a, ILo, p%NumRadii ) !( XVal, XAry, YAry, ILo, AryLen )
         Cq_interp = InterpBin( r_eval(j), m%r_wake, Cq_azavg_filt, ILo, p%NumRadii ) !( XVal, XAry, YAry, ILo, AryLen )
         Vx(j) = -Vx_rel_disk_filt*p%C_NearWake*a_interp !! Low CT velocity
         Vt_wake(j) = p%C_NearWake * Cq_interp * Vx_rel_disk_filt / (4._ReKi*(1._ReKi-a_interp))
                  
      end do

   end subroutine Vx_low_Ct

   !> Compute the induced velocity distribution in the wake for high thrust region 
   subroutine Vx_high_Ct(Vx, r_eval, Ct_avg)
      real(ReKi), dimension(0:), intent(out) :: Vx     !< Wake induced velocity (<0)
      real(ReKi), dimension(0:), intent(in ) :: r_eval !< Wake radial coordinate 
      real(ReKi),                intent(in ) :: Ct_avg !< Rotor-disk averaged Ct
      real(ReKi) :: mu, sigma ! Gaussian shape parameters for high thrust region
      real(ReKi), parameter :: x_bar=4._ReKi ! dimensionless downstream distance used to tune the model
      mu    = (3._ReKi/(2._ReKi*Ct_avg*Ct_avg-1._ReKi)  + 4._ReKi -0.5_ReKi*x_bar) /10._ReKi
      sigma = D_rotor*  (0.5_ReKi*Ct_avg + x_bar/(25._ReKi))
      do j=0,p%NumRadii-1
         Vx(j) = -Vx_rel_disk_filt*mu*exp(-r_eval(j)*r_eval(j)/(sigma*sigma)) !! High CT Velocity
      end do
   end subroutine Vx_high_Ct
   
end subroutine NearWakeCorrection



!----------------------------------------------------------------------------------------------------------------------------------   
!> This subroutine solves the tridiagonal linear system for x() using the Thomas algorithm   
subroutine ThomasAlgorithm(nr, a, b, c, d, x, errStat, errMsg)

   integer(IntKi),      intent(in   ) :: nr                 !< Number of radii in the radial finite-difference grid
   real(ReKi),          intent(inout) :: a(0:)              !< Sub diagonal
   real(ReKi),          intent(inout) :: b(0:)              !< Main diagonal
   real(ReKi),          intent(inout) :: c(0:)              !< Super diagonal
   real(ReKi),          intent(inout) :: d(0:)              !< Right-hand side
   real(ReKi),          intent(inout) :: x(0:)              !< Solution of the linear solve
   integer(IntKi),      intent(  out) :: errStat            !< Error status of the operation
   character(*),        intent(  out) :: errMsg             !< Error message if errStat /= ErrID_None
   real(ReKi)     :: m
   integer(IntKi) :: i
   character(*), parameter            :: RoutineName = 'ThomasAlgorithm'
   
   errStat = ErrID_None
   errMsg  = ''
   
   ! Assumes all arrays are the same length
   
      ! Check that tridiagonal matrix is not diagonally dominant
   if ( abs(b(0)) <= abs(c(0)) ) then
      ! TEST: E16
       call SetErrStat( ErrID_Fatal, 'Tridiagonal matrix is not diagonally dominant, i.e., abs(b(0)) <= abs(c(0)). Try reducing the FAST.Farm timestep.', errStat, errMsg, RoutineName )
       return
   end if
   do i = 1,nr-2
      if ( abs(b(i)) <= ( abs(a(i))+abs(c(i)) ) ) then
         ! TEST: E17
          print *,'Found error:',i,a(i),b(i),c(i)
          call SetErrStat( ErrID_Fatal, 'Tridiagonal matrix is not diagonally dominant, i.e., abs(b(i)) <= ( abs(a(i))+abs(c(i)) ). Try reducing the FAST.Farm timestep.', errStat, errMsg, RoutineName )
          return
      end if
   end do
   if ( abs(b(nr-1)) <= abs(a(nr-1)) ) then
      ! TEST: E18
       call SetErrStat( ErrID_Fatal, 'Tridiagonal matrix is not diagonally dominant, i.e., abs(b(nr-1)) <= abs(a(nr-1)). Try reducing the FAST.Farm timestep.', errStat, errMsg, RoutineName )
       return
   end if
   
   do i = 1,nr-1 
      m = -a(i)/b(i-1)
      b(i) = b(i) +  m*c(i-1)
      d(i) = d(i) +  m*d(i-1)
   end do
   
   x(nr-1) = d(nr-1)/b(nr-1)
   do i = nr-2,0, -1
      x(i) = ( d(i) - c(i)*x(i+1) ) / b(i)
   end do

end subroutine ThomasAlgorithm

!----------------------------------------------------------------------------------------------------------------------------------   
!> This routine is called at the start of the simulation to perform initialization steps.
!! The parameters are set here and not changed during the simulation.
!! The initial states and initial guess for the input are defined.
subroutine WD_Init( InitInp, u, p, x, xd, z, OtherState, y, m, Interval, InitOut, errStat, errMsg )
   type(WD_InitInputType),       intent(in   ) :: InitInp       !< Input data for initialization routine
   type(WD_InputType),           intent(  out) :: u             !< An initial guess for the input; input mesh must be defined
   type(WD_ParameterType),       intent(  out) :: p             !< Parameters
   type(WD_ContinuousStateType), intent(  out) :: x             !< Initial continuous states
   type(WD_DiscreteStateType),   intent(  out) :: xd            !< Initial discrete states
   type(WD_ConstraintStateType), intent(  out) :: z             !< Initial guess of the constraint states
   type(WD_OtherStateType),      intent(  out) :: OtherState    !< Initial other states
   type(WD_OutputType),          intent(  out) :: y             !< Initial system outputs (outputs are not calculated;
                                                                !!   only the output mesh is initialized)
   type(WD_MiscVarType),         intent(  out) :: m             !< Initial misc/optimization variables
   real(DbKi),                   intent(in   ) :: interval      !< Coupling interval in seconds: the rate that
                                                                !!   (1) WD_UpdateStates() is called in loose coupling &
                                                                !!   (2) WD_UpdateDiscState() is called in tight coupling.
                                                                !!   Input is the suggested time from the glue code;
                                                                !!   Output is the actual coupling interval that will be used
                                                                !!   by the glue code.
   type(WD_InitOutputType),      intent(  out) :: InitOut       !< Output for initialization routine
   integer(IntKi),               intent(  out) :: errStat       !< Error status of the operation
   character(*),                 intent(  out) :: errMsg        !< Error message if errStat /= ErrID_None
      ! Local variables
   integer(IntKi)                              :: i             ! loop counter
   character(1024)                             :: rootDir
   character(1024)                             :: basename
   integer(IntKi)                              :: errStat2      ! temporary error status of the operation
   character(ErrMsgLen)                        :: errMsg2       ! temporary error message 
   character(*), parameter                     :: RoutineName = 'WD_Init'
   
      ! Initialize variables for this routine
   errStat = ErrID_None
   errMsg  = ""
  
      ! Initialize the NWTC Subroutine Library
   call NWTC_Init( EchoLibVer=.FALSE. )

      ! Display the module information
   if (InitInp%TurbNum <= 1) call DispNVD( WD_Ver )       
      
      ! Validate the initialization inputs
   call ValidateInitInputData( interval, InitInp, InitInp%InputFileData, ErrStat2, ErrMsg2 );   if (Failed()) return;
      
   !............................................................................................
   ! Define parameters
   !............................................................................................
   p%TurbNum     = InitInp%TurbNum
   p%DT_low      = interval
   p%LowResBounds = InitInp%LowResBounds
   ! Parameters from input file
   p%Mod_Wake      = InitInp%InputFileData%Mod_Wake
   p%MaxNumPlanes  = InitInp%MaxNumPlanes
   p%NumRadii      = InitInp%InputFileData%NumRadii    
   p%x_Full        = InitInp%InputFileData%NumDFull * InitInp%InputFileData%RotorDiamRef
   p%d_Buff        = InitInp%InputFileData%NumDBuff * InitInp%InputFileData%RotorDiamRef
   p%x_Buff        = p%x_Full + p%d_Buff
   p%dr            = InitInp%InputFileData%dr  
   p%C_HWkDfl_O    = InitInp%InputFileData%C_HWkDfl_O 
   p%C_HWkDfl_OY   = InitInp%InputFileData%C_HWkDfl_OY
   p%C_HWkDfl_x    = InitInp%InputFileData%C_HWkDfl_x 
   p%C_HWkDfl_xY   = InitInp%InputFileData%C_HWkDfl_xY
   p%C_NearWake    = InitInp%InputFileData%C_NearWake  
   p%k_vAmb        = InitInp%InputFileData%k_vAmb
   p%C_vAmb_FMin   = InitInp%InputFileData%C_vAmb_FMin
   p%C_vAmb_DMin   = InitInp%InputFileData%C_vAmb_DMin 
   p%C_vAmb_DMax   = InitInp%InputFileData%C_vAmb_DMax 
   p%C_vAmb_Exp    = InitInp%InputFileData%C_vAmb_Exp  
   p%k_vShr        = InitInp%InputFileData%k_vShr
   p%C_vShr_FMin   = InitInp%InputFileData%C_vShr_FMin
   p%C_vShr_DMin   = InitInp%InputFileData%C_vShr_DMin 
   p%C_vShr_DMax   = InitInp%InputFileData%C_vShr_DMax 
   p%C_vShr_Exp    = InitInp%InputFileData%C_vShr_Exp  
   p%Mod_WakeDiam  = InitInp%InputFileData%Mod_WakeDiam
   p%C_WakeDiam    = InitInp%InputFileData%C_WakeDiam  
   ! Curl variables
   p%Swirl         = InitInp%InputFileData%Swirl  
   p%k_VortexDecay = InitInp%InputFileData%k_VortexDecay 
   p%NumVortices   = InitInp%InputFileData%NumVortices 
   p%sigma_D       = InitInp%InputFileData%sigma_D 
   p%FilterInit    = InitInp%InputFileData%FilterInit  
   p%k_vCurl       = InitInp%InputFileData%k_vCurl  
   p%OutAllPlanes  = InitInp%InputFileData%OutAllPlanes  
   ! Wake-Added Turbulence (WAT) variables
   p%WAT             = InitInp%InputFileData%WAT
   p%WAT_k_Def_k_c   = InitInp%InputFileData%WAT_k_Def_k_c
   p%WAT_k_Def_FMin  = InitInp%InputFileData%WAT_k_Def_FMin
   p%WAT_k_Def_DMin  = InitInp%InputFileData%WAT_k_Def_DMin
   p%WAT_k_Def_DMax  = InitInp%InputFileData%WAT_k_Def_DMax
   p%WAT_k_Def_Exp   = InitInp%InputFileData%WAT_k_Def_Exp
   p%WAT_k_Grad_k_c  = InitInp%InputFileData%WAT_k_Grad_k_c
   p%WAT_k_Grad_FMin = InitInp%InputFileData%WAT_k_Grad_FMin
   p%WAT_k_Grad_DMin = InitInp%InputFileData%WAT_k_Grad_DMin
   p%WAT_k_Grad_DMax = InitInp%InputFileData%WAT_k_Grad_DMax
   p%WAT_k_Grad_Exp  = InitInp%InputFileData%WAT_k_Grad_Exp

   ! Finite difference grid coordinates r, y, z
   allocate(p%r(0:p%NumRadii-1),             stat=errStat2);  if (Failed0('p%r.')) return;
   allocate(p%y(-p%NumRadii+1:p%NumRadii-1), stat=errStat2);  if (Failed0('p%y.')) return;
   allocate(p%z(-p%NumRadii+1:p%NumRadii-1), stat=errStat2);  if (Failed0('p%z.')) return;
   if (errStat /= ErrID_None) return
   do i = 0,p%NumRadii-1
      p%r(i)       = p%dr*i     
   end do
   do i = -p%NumRadii+1,p%NumRadii-1
      p%y(i)       = p%dr*i     
      p%z(i)       = p%dr*i     
   end do

   ! Path for VTK outputs
   call GetPath( InitInp%OutFileRoot, rootDir, baseName ) 
   p%OutFileRoot = baseName
   p%OutFileVTKDir = trim(rootDir) // 'vtk_ff_planes'
   
   p%filtParam         = exp(-2.0_ReKi*pi*p%dt_low*InitInp%InputFileData%f_c)
   p%oneMinusFiltParam = 1.0_ReKi - p%filtParam
      !............................................................................................
      ! Define and initialize inputs here 
      !............................................................................................
   
   allocate( u%V_plane       (3,0:p%MaxNumPlanes-1),stat=errStat2);  if (Failed0('u%V_plane.' )) return;
   allocate( u%Ct_azavg      (  0:p%NumRadii-1 ),stat=errStat2);  if (Failed0('u%Ct_azavg.')) return;
   allocate( u%Cq_azavg      (  0:p%NumRadii-1 ),stat=errStat2);  if (Failed0('u%Cq_azavg.')) return;
   if (errStat /= ErrID_None) return
   u%V_plane  = 0.0_ReKi
   u%Ct_azavg = 0.0_ReKi
   u%Cq_azavg = 0.0_ReKi

         
      
      !............................................................................................
      ! Define outputs here
      !............................................................................................

   
   
      !............................................................................................
      ! Initialize states and misc vars : Note these are not the correct initializations because
      ! that would require valid input data, which we do not have here.  Instead we will check for
      ! an firstPass flag on the miscVars and if it is false we will properly initialize these state
      ! in CalcOutput or UpdateStates, as necessary.
      !............................................................................................
   x%DummyContState   = 0.0_ReKi
   z%DummyConstrState = 0.0_ReKi
      
   allocate ( xd%xhat_plane       (3, 0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%xhat_plane.'       )) return;
   allocate ( xd%p_plane          (3, 0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%p_plane.'          )) return;
   allocate ( xd%V_plane_filt     (3, 0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%V_plane_filt.'     )) return;
   allocate ( xd%Vx_wind_disk_filt(   0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vx_wind_disk_filt.')) return;
   allocate ( xd%x_plane          (   0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%x_plane.'          )) return;
   allocate ( xd%YawErr_filt      (   0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%YawErr_filt.'      )) return;
   allocate ( xd%TI_amb_filt      (   0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%TI_amb_filt.'      )) return;
   allocate ( xd%D_rotor_filt     (   0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%D_rotor_filt.'     )) return;
   allocate ( xd%Ct_azavg_filt    (   0:p%NumRadii-1 ), STAT=ErrStat2 );  if (Failed0('xd%Ct_azavg_filt.'    )) return;
   allocate ( xd%Cq_azavg_filt    (   0:p%NumRadii-1 ), STAT=ErrStat2 );  if (Failed0('xd%Cq_azavg_filt.'    )) return;
   allocate ( xd%Vx_wake     (0:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vx_wake.'   )) return;
   allocate ( xd%Vr_wake     (0:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vr_wake.'   )) return;
   allocate ( xd%Vx_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vx_wake.')) return;

   ! Curl
   allocate ( xd%Vy_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vy_wake.')) return;
   allocate ( xd%Vz_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('xd%Vz_wake.')) return;

   xd%YawErr_filt         = 0.0_ReKi !NOTE: initialized in InitStatesWithInputs
   xd%psi_skew_filt       = 0.0_ReKi !NOTE: initialized in InitStatesWithInputs
   xd%chi_skew_filt       = 0.0_ReKi !NOTE: initialized in InitStatesWithInputs

   xd%NumPlanes           = 2.0_ReKi
   xd%xhat_plane          = 0.0_ReKi
   xd%p_plane             = 0.0_ReKi
   xd%x_plane             = 0.0_ReKi
   xd%Vx_wake             = 0.0_ReKi
   xd%Vr_wake             = 0.0_ReKi
   xd%Vx_wake2            = 0.0_ReKi
   xd%Vy_wake2            = 0.0_ReKi
   xd%Vz_wake2            = 0.0_ReKi
   xd%V_plane_filt        = 0.0_ReKi
   xd%Vx_wind_disk_filt   = 0.0_ReKi
   xd%TI_amb_filt         = 0.0_ReKi
   xd%D_rotor_filt        = 0.0_ReKi
   xd%Vx_rel_disk_filt    = 0.0_ReKi
   xd%Ct_azavg_filt       = 0.0_ReKi
   xd%Cq_azavg_filt       = 0.0_ReKi
   OtherState%firstPass   = .true.     
   OtherState%MaxPlanesWarned = .false.
   OtherState%NumCapRemoved           = 0
   OtherState%NumCapRemovedDownstream = 0
   OtherState%CapMinX                 = huge(1.0_ReKi)
   OtherState%CapMinP                 = 0.0_ReKi
   OtherState%CapMinT                 = 0.0_DbKi
   OtherState%CapDownstreamFace       = ''
   u%Ufarm                            = 0.0_ReKi
   
      ! miscvars to avoid the allocation per timestep
      ! Cartesian eddy viscosity (allocated even for polar if plane outputs are requested)
   allocate (   m%vt_tot2(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%vt_tot2.')) return;
   allocate (   m%vt_amb2(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%vt_amb2.')) return;
   allocate (   m%vt_shr2(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%vt_shr2.')) return;
   allocate (   m%dvx_dy (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%dvx_dy.')) return;
   allocate (   m%dvx_dz (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%dvx_dz.')) return;
   m%vt_tot2   = 0.0_ReKi
   m%vt_amb2   = 0.0_ReKi
   m%vt_shr2   = 0.0_ReKi
   m%dvx_dy    = 0.0_ReKi
   m%dvx_dz    = 0.0_ReKi
   if (p%Mod_Wake == Mod_Wake_Polar) then
      allocate (   m%dvtdr  (0:p%NumRadii-1 ) , STAT=ErrStat2 );  if (Failed0('m%dvtdr.')) return;
      allocate (   m%vt_tot (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_tot.')) return;
      allocate (   m%vt_amb (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_amb.')) return;
      allocate (   m%vt_shr (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_shr.')) return;
      m%dvtdr  = 0.0_ReKi
      m%vt_tot = 0.0_ReKi
      m%vt_amb = 0.0_ReKi
      m%vt_shr = 0.0_ReKi
   else if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
      allocate (   m%nu_dvx_dy(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%nu_dvx_dy.')) return;
      allocate (   m%nu_dvx_dz(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%nu_dvx_dz.')) return;
      allocate (   m%dnuvx_dy (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%dnuvx_dy.' )) return;
      allocate (   m%dnuvx_dz (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%dnuvx_dz.' )) return;
      m%nu_dvx_dy = 0.0_ReKi
      m%nu_dvx_dz = 0.0_ReKi
      m%dnuvx_dy  = 0.0_ReKi
      m%dnuvx_dz  = 0.0_ReKi
   else
      STOP ! should never happen
   endif


   allocate (    m%a(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%a.')) return;
   allocate (    m%b(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%b.')) return;
   allocate (    m%c(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%c.')) return;
   allocate (    m%d(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%d.')) return;
   allocate (    m%r_wake(0:p%NumRadii-1 ),   STAT=ErrStat2 );  if (Failed0('m%r_wake.'  )) return;
   allocate (    m%Vx_high(0:p%NumRadii-1 ),  STAT=ErrStat2 );  if (Failed0('m%Vx_high.' )) return;
   allocate (    m%Vt_wake(0:p%NumRadii-1 ),  STAT=ErrStat2 );  if (Failed0('m%Vt_wake.' )) return;
   allocate (    m%Vx_polar(0:p%NumRadii-1 ), STAT=ErrStat2 );  if (Failed0('m%Vx_polar.')) return;

   m%a        = 0.0_ReKi
   m%b        = 0.0_ReKi
   m%c        = 0.0_ReKi
   m%d        = 0.0_ReKi
   m%r_wake   = 0.0_ReKi
   m%Vx_high  = 0.0_ReKi
   m%Vx_polar = 0.0_ReKi
   m%Vt_wake  = 0.0_ReKi

      !............................................................................................
      ! Define initialization output here
      !............................................................................................
   
   InitOut%Ver = WD_Ver
   
   allocate ( y%xhat_plane(3,0:p%MaxNumPlanes-1), STAT=ErrStat2 );               if (Failed0('y%xhat_plane.')) return;
   allocate ( y%p_plane   (3,0:p%MaxNumPlanes-1), STAT=ErrStat2 );               if (Failed0('y%p_plane.'   )) return;
   allocate ( y%Vx_wake   (0:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%Vx_wake.'   )) return;
   allocate ( y%Vr_wake   (0:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%Vr_wake.'   )) return;

   allocate ( y%Vx_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%Vx_wake.')) return;
   allocate ( y%Vy_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%Vy_wake.')) return;
   allocate ( y%Vz_wake2   (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%Vz_wake.')) return;

   allocate ( y%D_wake    (0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%D_wake.' )) return;
   allocate ( y%x_plane   (0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%x_plane.')) return;
   allocate ( y%WAT_k    (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('y%WAT_k.')) return;
   
   y%xhat_plane = 0.0_Reki
   y%p_plane    = 0.0_Reki
   y%Vx_wake    = 0.0_Reki
   y%Vr_wake    = 0.0_Reki
   y%Vx_wake2   = 0.0_Reki
   y%Vy_wake2   = 0.0_Reki
   y%Vz_wake2   = 0.0_Reki
   y%D_wake     = 0.0_Reki
   y%x_plane    = 0.0_Reki
   y%WAT_k      = 0.0_Reki

contains
   logical function Failed()
      call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed =  ErrStat >= AbortErrLev
   end function Failed

   ! check for failed where /= 0 is fatal
   logical function Failed0(txt)
      character(*), intent(in) :: txt
      if (ErrStat2 /= 0) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2  = "Could not allocate memory for "//trim(txt)
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      endif
      Failed0 = errStat >= AbortErrLev
   end function Failed0
end subroutine WD_Init

!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is called at the end of the simulation.
subroutine WD_End( u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
      type(WD_InputType),           intent(inout)  :: u           !< System inputs
      type(WD_ParameterType),       intent(inout)  :: p           !< Parameters
      type(WD_ContinuousStateType), intent(inout)  :: x           !< Continuous states
      type(WD_DiscreteStateType),   intent(inout)  :: xd          !< Discrete states
      type(WD_ConstraintStateType), intent(inout)  :: z           !< Constraint states
      type(WD_OtherStateType),      intent(inout)  :: OtherState  !< Other states
      type(WD_OutputType),          intent(inout)  :: y           !< System outputs
      type(WD_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
      integer(IntKi),               intent(  out)  :: errStat     !< Error status of the operation
      character(*),                 intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

      character(1024)                              :: capMsg      ! End-of-run summary of planes removed at the MaxNumPlanes cap

         ! Initialize errStat
      errStat = ErrID_None
      errMsg  = ""

         ! Report planes removed at the MaxNumPlanes cap (before the data are destroyed; errStat is overwritten by the destroy calls)
      capMsg = WD_CapSummary(p, OtherState)
      if (len_trim(capMsg) > 0) then
         call WrScr('')      ! start on a new line: the progress line before this has no line ending
         call WrScr(trim(capMsg))
      end if

         ! Destroy the input data:
      call WD_DestroyInput( u, errStat, errMsg )

         ! Destroy the parameter data:
      call WD_DestroyParam( p, errStat, errMsg )

         ! Destroy the state data:
      call WD_DestroyContState(   x,           errStat, errMsg )
      call WD_DestroyDiscState(   xd,          errStat, errMsg )
      call WD_DestroyConstrState( z,           errStat, errMsg )
      call WD_DestroyOtherState(  OtherState,  errStat, errMsg )
      call WD_DestroyMisc(        m,           errStat, errMsg ) 

         ! Destroy the output data:
      call WD_DestroyOutput( y, errStat, errMsg )
end subroutine WD_End
!----------------------------------------------------------------------------------------------------------------------------------
!----------------------------------------------------------------------------------------------------------------------------------
!> Format a real with one decimal place, left-justified
pure function Real1Str(x) result(str)
   real(ReKi), intent(in) :: x
   character(32)          :: str
   write(str,'(F0.1)') x
   if (str(1:1) == '.') str = '0'//trim(str)
   if (str(1:2) == '-.') str = '-0'//trim(str(2:))
end function Real1Str
!----------------------------------------------------------------------------------------------------------------------------------
!> Text describing where a removed plane is, for the cap warning
pure function RemovalLocationStr(isDownstream, dirFace, outFace) result(str)
   logical,      intent(in) :: isDownstream
   character(2), intent(in) :: dirFace
   character(2), intent(in) :: outFace
   character(128)           :: str
   if (isDownstream) then
      str = 'beyond the '//dirFace//' end of the low-resolution domain'
   else if (len_trim(outFace) > 0) then
      str = 'outside the '//outFace//' boundary of the low-resolution domain'
   else
      str = 'inside the low-resolution domain'
   end if
end function RemovalLocationStr
!----------------------------------------------------------------------------------------------------------------------------------
!> Classify a wake plane removed at the MaxNumPlanes cap.
!! The dominant horizontal flow direction is taken from Ufarm (the larger of the X and Y components); if Ufarm is
!! effectively zero, the plane's own propagation direction xhat is used instead.
!! isDownstream is true if the plane is beyond the low-res domain face in the dominant flow direction.
!! dirFace is that face's label ('+X','-X','+Y','-Y'). outFace is the label of the first face (X, Y, then Z) the plane
!! is beyond, or blank if the plane is inside the low-res domain.
pure subroutine WD_ClassifyPlaneRemoval(P, xhat, Ufarm, LowResBounds, isDownstream, dirFace, outFace)
   real(ReKi),   intent(in   ) :: P(3)                !< Global position of the removed plane, m
   real(ReKi),   intent(in   ) :: xhat(3)             !< Propagation direction of the removed plane (fallback)
   real(ReKi),   intent(in   ) :: Ufarm(3)            !< Farm-average ambient velocity, m/s
   real(ReKi),   intent(in   ) :: LowResBounds(3,2)   !< Low-res domain bounds (min, max) in each dimension, m
   logical,      intent(  out) :: isDownstream
   character(2), intent(  out) :: dirFace
   character(2), intent(  out) :: outFace
   real(ReKi)                  :: Vdir(2), s
   integer(IntKi)              :: k, d
   character(1), parameter     :: dimLabel(3) = (/'X','Y','Z'/)

   Vdir = Ufarm(1:2)
   if (norm2(Vdir) <= epsilon(1.0_ReKi)) Vdir = xhat(1:2)    ! Ufarm not yet populated: use the plane's own direction
   ! Ufarm is the mean ambient velocity over all rotor disks at the current step. In principle it can change direction
   ! during a simulation, but in practice this is almost never done (wind precursor generation does not support it),
   ! so the direction at the time of each removal is a good proxy for the dominant flow direction of the whole simulation.
   k = maxloc(abs(Vdir), 1)
   s = sign(1.0_ReKi, Vdir(k))
   if (s > 0.0_ReKi) then
      dirFace = '+'//dimLabel(k)
      isDownstream = P(k) > LowResBounds(k,2)
   else
      dirFace = '-'//dimLabel(k)
      isDownstream = P(k) < LowResBounds(k,1)
   end if

   outFace = ''
   do d = 1, 3
      if (P(d) < LowResBounds(d,1)) then
         outFace = '-'//dimLabel(d)
         exit
      else if (P(d) > LowResBounds(d,2)) then
         outFace = '+'//dimLabel(d)
         exit
      end if
   end do
end subroutine WD_ClassifyPlaneRemoval
!----------------------------------------------------------------------------------------------------------------------------------
!> End-of-run summary of the wake planes removed at the MaxNumPlanes cap. Returns an empty string if none were removed.
function WD_CapSummary(p, OtherState) result(msg)
   type(WD_ParameterType),  intent(in) :: p
   type(WD_OtherStateType), intent(in) :: OtherState
   character(1024)                     :: msg
   character(:), allocatable           :: head

   msg = ''
   if (OtherState%NumCapRemoved <= 0) return
   head = 'Turbine '//trim(num2lstr(p%TurbNum))//': '//trim(num2lstr(OtherState%NumCapRemoved))// &
          ' wake planes were removed at the MaxNumPlanes limit ('//trim(num2lstr(p%MaxNumPlanes))//')'
   if (OtherState%NumCapRemovedDownstream == OtherState%NumCapRemoved) then
      ! Do not claim the wake inside the domain is unaffected: the removed plane also bounded the wake volume between it
      ! and the last plane kept, so the wake can end slightly short of the boundary.
      msg = head//', all beyond the '//OtherState%CapDownstreamFace//' end of the low-resolution domain (dominant flow direction). '// &
            'The wake may end slightly short of that boundary.'
   else
      if (OtherState%NumCapRemovedDownstream > 0) then
         msg = head//'; '//trim(num2lstr(OtherState%NumCapRemovedDownstream))//' beyond the '//OtherState%CapDownstreamFace// &
               ' end of the low-resolution domain, '//trim(num2lstr(OtherState%NumCapRemoved-OtherState%NumCapRemovedDownstream))//' elsewhere.'
      else
         msg = head//'; none beyond the downstream end of the low-resolution domain.'
      end if
      msg = trim(msg)//' Closest removal to the turbine: '//trim(Real1Str(OtherState%CapMinX))//' m downstream at T = '// &
            trim(Real1Str(real(OtherState%CapMinT,ReKi)))//' s, global position ('//trim(Real1Str(OtherState%CapMinP(1)))//', '// &
            trim(Real1Str(OtherState%CapMinP(2)))//', '//trim(Real1Str(OtherState%CapMinP(3)))//') m.'// &
            ' Consider increasing the wake extent (NumDFull/NumDBuff) or reviewing the domain size.'
   end if
end function WD_CapSummary
!> Loose coupling routine for solving for constraint states, integrating continuous states, and updating discrete and other states.
!! Continuous, constraint, discrete, and other states are updated for t + Interval
subroutine WD_UpdateStates( t, n, u, p, x, xd, z, OtherState, m, errStat, errMsg )
!..................................................................................................................................

   real(DbKi),                     intent(in   ) :: t          !< Current simulation time in seconds
   integer(IntKi),                 intent(in   ) :: n          !< Current simulation time step n = 0,1,...
   type(WD_InputType),             intent(in   ) :: u          !< Inputs at utimes (out only for mesh record-keeping in ExtrapInterp routine)
  ! real(DbKi),                     intent(in   ) :: utimes   !< Times associated with u(:), in seconds
   type(WD_ParameterType),         intent(in   ) :: p          !< Parameters
   type(WD_ContinuousStateType),   intent(inout) :: x          !< Input: Continuous states at t;
                                                               !!   Output: Continuous states at t + Interval
   type(WD_DiscreteStateType),     intent(inout) :: xd         !< Input: Discrete states at t;
                                                               !!   Output: Discrete states at t  + Interval
   type(WD_ConstraintStateType),   intent(inout) :: z          !< Input: Constraint states at t;
                                                               !!   Output: Constraint states at t+dt
   type(WD_OtherStateType),        intent(inout) :: OtherState !< Input: Other states at t;
                                                               !!   Output: Other states at t+dt
   type(WD_MiscVarType),           intent(inout) :: m          !< Misc/optimization variables
   integer(IntKi),                 intent(  out) :: errStat    !< Error status of the operation
   character(*),                   intent(  out) :: errMsg     !< Error message if errStat /= ErrID_None

   ! local variables
   type(WD_InputType)                           :: uInterp           ! Interpolated/Extrapolated input
   integer(intKi)                               :: errStat2          ! temporary Error status
   character(ErrMsgLen)                         :: errMsg2           ! temporary Error message
   character(*), parameter                      :: RoutineName = 'WD_UpdateStates'
   real(ReKi)                                   :: dx, norm2_xhat_plane  
   real(ReKi)                                   :: dy_HWkDfl(3), EddyTermA, EddyTermB, lstar, Vx_wake_min
   real(ReKi)                                   :: dvdr, r_tmp, C, S, dvdtheta_r
   integer(intKi)                               :: i,j, maxPln
   integer(intKi)                               :: iy, iz            ! indices on y and z
   real(ReKi)                                   :: vt_min            ! Minimum Eddy viscosity
   integer(IntKi)                               :: oobIdx(0:p%MaxNumPlanes)  ! One extra slot: allows all p%MaxNumPlanes planes can be simultaneously out-of-bounds (corner case)
   integer(IntKi)                               :: nOOB, iOOB, jOOB
   logical                                      :: merged
   logical                                      :: CapDrop           ! A plane in slot MaxNumPlanes-1 will be lost to the MaxNumPlanes cap this step
   real(ReKi)                                   :: CapX              ! x_plane of the plane lost to the cap
   real(ReKi)                                   :: CapP(3), CapXh(3) ! Position and propagation direction of the plane lost to the cap
   logical                                      :: CapIsDownstream
   character(2)                                 :: CapDirFace, CapOutFace

   errStat = ErrID_None
   errMsg  = ""
   
   if ( EqualRealNos(u%D_Rotor,0.0_ReKi) .or. u%D_Rotor < 0.0_ReKi ) then
      ! TEST: E7
      call SetErrStat(ErrID_Fatal, 'Rotor diameter must be greater than zero.', errStat, errMsg, RoutineName)
      return
   end if
   
      ! Check if we are fully initialized
   if ( OtherState%firstPass ) then
      call InitStatesWithInputs(p%MaxNumPlanes, p%NumRadii, u, p, xd, m, errStat2, errMsg2)
         call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)
      OtherState%firstPass = .false.        
      if (errStat >= AbortErrLev) then
         ! TEST: E3 
         return
      end if
      
   end if         
   

   ! --------------------------------------------------------------------------------
   ! --- Update states for all planes except disk plane
   ! --------------------------------------------------------------------------------
   ! --- Update V_plane_filt to [n+1]:
   maxPln = NINT(xd%NumPlanes)-2
   do i = 0,maxPln 
      xd%V_plane_filt(:,i       ) = xd%V_plane_filt(:,i)*p%filtParam + u%V_plane(:,i       )*p%oneMinusFiltParam
   end do
   xd%V_plane_filt   (:,maxPln+1) =                                    u%V_plane(:,maxPln+1)

   maxPln = min( NINT(xd%NumPlanes) , p%MaxNumPlanes-1 )

   ! If the plane count is already at the cap, the plane in the last slot is overwritten by the advection below
   ! and then lost to the cap. Capture it first so its location can be reported.
   CapDrop = NINT(xd%NumPlanes) >= p%MaxNumPlanes
   if (CapDrop) then
      CapX  = xd%x_plane(p%MaxNumPlanes-1)
      CapP  = xd%p_plane(:,p%MaxNumPlanes-1)
      CapXh = xd%xhat_plane(:,p%MaxNumPlanes-1)
   end if


   ! --- Compute eddy viscosity terms
   ! compute eddy-viscosity terms for all planes, NOTE: starting from maxPln+1 here
   do i = maxPln+1, 1, -1  
      lstar = WakeDiam( p%Mod_WakeDiam, p%numRadii, p%dr, p%r, xd%Vx_wake(:,i-1), xd%Vx_wind_disk_filt(i-1), xd%D_rotor_filt(i-1), p%C_WakeDiam) / 2.0_ReKi     

      Vx_wake_min = huge(ReKi)
      if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
         Vx_wake_min = minval(xd%Vx_wake2(:,:,i-1))
      else
         do j = 0,p%NumRadii-1
            Vx_wake_min = min(Vx_wake_min, xd%Vx_wake(j,i-1))
         end do
      endif

      EddyTermA = EddyFilter(xd%x_plane(i-1),xd%D_rotor_filt(i-1), p%C_vAmb_DMin, p%C_vAmb_DMax, p%C_vAmb_FMin, p%C_vAmb_Exp) * p%k_vAmb * xd%TI_amb_filt(i-1) * xd%Vx_wind_disk_filt(i-1) * xd%D_rotor_filt(i-1)/2.0_ReKi
      EddyTermB = EddyFilter(xd%x_plane(i-1),xd%D_rotor_filt(i-1), p%C_vShr_DMin, p%C_vShr_DMax, p%C_vShr_FMin, p%C_vShr_Exp) * p%k_vShr
      vt_min    = abs(1.e-4_ReKi * xd%D_Rotor_filt(i-1) * xd%Vx_rel_disk_filt) ! Miminum eddy viscosity
      if (p%Mod_Wake == Mod_Wake_Polar) then
         ! Polar grid
         do j = 0,p%NumRadii-1      
            if ( j == 0 ) then
             dvdr =   0.0_ReKi
            elseif (j <= p%NumRadii-2) then
               dvdr = ( xd%Vx_wake(j+1,i-1) - xd%Vx_wake(j-1,i-1) ) / (2_ReKi*p%dr)
            else
               dvdr = - xd%Vx_wake(j-1,i-1)  / (2_ReKi*p%dr)
            end if
               ! All of the following states are at [n] 
            m%vt_amb(j,i-1) = max(EddyTermA, vt_min)
            m%vt_shr(j,i-1) = EddyTermB * max( (lstar**2)*abs(dvdr) , lstar*(xd%Vx_wind_disk_filt(i-1) + Vx_wake_min ) )
            m%vt_tot(j,i-1) = m%vt_amb(j,i-1) + m%vt_shr(j,i-1) 

         end do
      else if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
         ! First compute gradients of dVx/dy and dVx/dz
         call gradient_y(xd%Vx_wake2(:,:,i-1), p%dr, m%dvx_dy(:,:,i-1))
         call gradient_z(xd%Vx_wake2(:,:,i-1), p%dr, m%dvx_dz(:,:,i-1))

         ! Eddy viscosity
         do iz = -p%NumRadii+1, p%NumRadii-1
            do iy = -p%NumRadii+1, p%NumRadii-1

               r_tmp =  sqrt(p%y(iy)**2 + p%z(iz)**2) 
               if (EqualRealNos(r_tmp,0.0_ReKi) ) then
                  S = 0.0_ReKi 
                  C = 0.0_ReKi
                  dvdtheta_r = 0.0_ReKi
               else
                  S=p%z(iz)/r_tmp
                  C=p%y(iy)/r_tmp
                  dvdtheta_r = (m%dvx_dy(iy,iz,i-1) * (-p%z(iz)) + m%dvx_dz(iy,iz,i-1) * p%y(iy)) / r_tmp
               endif
            
               dvdr = m%dvx_dy(iy,iz,i-1) * C  + m%dvx_dz(iy,iz,i-1) * S
               m%vt_amb2(iy,iz,i-1) = max(EddyTermA, vt_min)
               m%vt_shr2(iy,iz,i-1) = EddyTermB * max( (lstar**2)* (abs(dvdr) + abs(dvdtheta_r)) , lstar*(xd%Vx_wind_disk_filt(i-1) + Vx_wake_min ) )
               m%vt_tot2(iy,iz,i-1) = m%vt_amb2(iy,iz,i-1) + p%k_vCurl*m%vt_shr2(iy,iz,i-1)

            enddo
         enddo
      endif
   end do ! loop on planes i = maxPln+1, 1, -1
   ! --- Update Vx and Vr
   if (p%Mod_Wake == Mod_Wake_Polar) then
      call updateVelocityPolar()
   else if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
      call updateVelocityCartesian()
   else
      ! Should never happen
   endif
   if (errStat >= AbortErrLev) then
      call CleanUp()
      return
   endif
 
   ! --- Update plane positions and filtered states
   do i = maxPln, 1, -1  
      ! dx  = xd%x_plane(i) - xd%x_plane(i-1)
      
      ! NEW which one for dx? 
!~       dx = dot_product(xd%xhat_plane(:,i-1),xd%V_plane_filt(:,i-1))*p%DT_low
      dx = dot_product(xd%xhat_plane(:,i-1),u%V_plane(:,i-1))*p%DT_low

      ! Update these states to [n+1]
      xd%x_plane     (i) = xd%x_plane     (i-1) + abs(dx)   ! dx = dot_product(xd%xhat_plane(:,i-1),xd%V_plane_filt(:,i-1))*p%DT_low ; don't use absdx here
      xd%YawErr_filt (i) = xd%YawErr_filt (i-1)
      xd%xhat_plane(:,i) = xd%xhat_plane(:,i-1)
      
      ! The function state-related arguments must be at time [n+1], so we must update YawErr_filt and xhat_plane before computing the deflection
      dy_HWkDfl = GetYawCorrection(xd%YawErr_filt(i), xd%xhat_plane(:,i), dx, p, errStat2, errMsg2)
         call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)   
         if (errStat >= AbortErrLev) then
            ! TEST: E3          
            call Cleanup()
            return
         end if
      ! Old convection
      !xd%p_plane        (:,i) =  xd%p_plane(:,i-1) + xd%xhat_plane(:,i-1)*dx + dy_HWkDfl &
      !                        + ( u%V_plane(:,i-1) - xd%xhat_plane(:,i-1)*dot_product(xd%xhat_plane(:,i-1),u%V_plane(:,i-1)) )*p%DT_low
      ! New convection model (dx = V * dt)
      xd%p_plane        (:,i) =  xd%p_plane(:,i-1) + u%V_Plane(:,i-1) * p%DT_low + dy_HWkDfl 
      
      xd%Vx_wind_disk_filt(i) = xd%Vx_wind_disk_filt(i-1)
      xd%TI_amb_filt      (i) = xd%TI_amb_filt(i-1)
      xd%D_rotor_filt     (i) = xd%D_rotor_filt(i-1)

   end do ! loop on planes i = maxPln, 1, -1

   ! --------------------------------------------------------------------------------
   ! --- Update states at disk-plane (0) to time [n+1] 
   ! --------------------------------------------------------------------------------
   !xd%x_plane         (0) = 0.0_ReKi ! already initialized to zero
   xd%xhat_plane     (:,0) =  xd%xhat_plane(:,0)*p%filtParam + u%xhat_disk(:)*p%oneMinusFiltParam  ! 2-step calculation for xhat_plane at disk
   norm2_xhat_plane        =  TwoNorm( xd%xhat_plane(:,0) ) 
   if ( EqualRealNos(norm2_xhat_plane, 0.0_ReKi) ) then
      ! TEST: E1
      call SetErrStat(ErrID_FATAL, 'The nacelle-yaw has rotated 180 degrees between time steps, i.e., the L2 norm of xd%xhat_plane(:,0)*p%filtParam + u%xhat_disk(:)*(1-p%filtParam) is zero.', errStat, errMsg, RoutineName) 
      call Cleanup()
      return
   end if
   xd%xhat_plane     (:,0) =  xd%xhat_plane(:,0) / norm2_xhat_plane
   
   call filter_angles2(xd%psi_skew_filt, xd%chi_skew_filt, u%psi_skew, u%chi_skew, p%filtParam, p%oneMinusFiltParam)
   
   xd%YawErr_filt      (0) =  xd%YawErr_filt(0)*p%filtParam + u%YawErr  *p%oneMinusFiltParam
  
   if ( EqualRealNos(abs(xd%YawErr_filt(0)), pi/2) .or. abs(xd%YawErr_filt(0)) > pi/2 ) then
      ! TEST: E4
      call SetErrStat(ErrID_FATAL, 'The time-filtered nacelle-yaw error has reached +/- pi/2.', errStat, errMsg, RoutineName) 
      call Cleanup()
      return
   end if
   
   ! The function state-related arguments must be at time [n+1], so we must update YawErr_filt and xhat_plane before computing the deflection
   dx = 0.0_ReKi
   dy_HWkDfl = GetYawCorrection(xd%YawErr_filt(0), xd%xhat_plane(:,0), dx, p, errStat2, errMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, errStat, errMsg, RoutineName)   
   if (errStat >= AbortErrLev) then
      ! TEST: E3
      call Cleanup()
      return
   end if

   ! Disk plane states filtered based on inputs
   xd%p_plane        (:,0) =  xd%p_plane(:,0)        *p%filtParam + ( u%p_hub(:) + dy_HWkDfl(:) )*p%oneMinusFiltParam
   xd%Vx_wind_disk_filt(0) =  xd%Vx_wind_disk_filt(0)*p%filtParam + u%Vx_wind_disk               *p%oneMinusFiltParam
   xd%TI_amb_filt      (0) =  xd%TI_amb_filt(0)      *p%filtParam + u%TI_amb                     *p%oneMinusFiltParam
   xd%D_rotor_filt     (0) =  xd%D_rotor_filt(0)     *p%filtParam + u%D_rotor                    *p%oneMinusFiltParam  
   xd%Vx_rel_disk_filt     =  xd%Vx_rel_disk_filt    *p%filtParam + u%Vx_rel_disk                *p%oneMinusFiltParam 
   
   !  filtered, azimuthally-averaged Ct values at each radial station
   xd%Ct_azavg_filt (:) = xd%Ct_azavg_filt(:)*p%filtParam + u%Ct_azavg(:)*p%oneMinusFiltParam
   xd%Cq_azavg_filt (:) = xd%Cq_azavg_filt(:)*p%filtParam + u%Cq_azavg(:)*p%oneMinusFiltParam
   
   ! --- Set velocity at disk plane
   m%GammaCurl = 0.0_ReKi ! Storing for outputs
   m%Ct_avg    = 0.0_ReKi ! Storing for outputs
   if (p%Mod_Wake == Mod_Wake_Polar) then

      ! Compute wake deficit of first plane based on rotor loading, outputs: Vx_Wake, m
      call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, xd%Vx_wake(:,0), m%Vt_wake, xd%D_rotor_filt(0), errStat2, errMsg2 )
      call SetErrStat(ErrStat2, ErrMsg2, errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) then
         call Cleanup()
         return
      end if
      m%Ct_avg =  get_Ctavg(p%r, xd%Ct_azavg_filt, xd%D_rotor_filt(0))

   else if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then

      ! Initialize the spanwise velocities to zero.
      ! Thses will be changed by AddSwirl and/or AddVelocityCurl
      xd%Vy_wake2(:,:,0) = 0._ReKi 
      xd%Vz_wake2(:,:,0) = 0._ReKi

      ! --- Compute Vx
      ! Compute Vx(r)
      call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, m%Vx_polar(:), m%Vt_wake, xd%D_rotor_filt(0), errStat2, errMsg2 )
      call SetErrStat(ErrStat2, ErrMsg2, errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) then
         call Cleanup()
         return
      end if
      ! Convert to Cartesian
      call Axisymmetric2CartesianVx(m%Vx_polar, p%r, p%y, p%z, xd%Vx_wake2(:,:,0))
      call FilterVx(xd%Vx_wake2(:,:,0), p%FilterInit) ! don't filter if FilterInit is 0
      m%Ct_avg =  get_Ctavg(p%r, xd%Ct_azavg_filt, xd%D_rotor_filt(0))
      ! --- Add V/W from vorticies 
      if (p%Mod_Wake == Mod_Wake_Curl) then
         call AddVelocityCurl(xd%Vx_wind_disk_filt(0), xd%chi_skew_filt, p%NumVortices, xd%D_Rotor_filt(0)/2., &
                           xd%psi_skew_filt, p%y, p%z, m%Ct_avg, p%sigma_D, xd%Vy_wake2(:,:,0), xd%Vz_wake2(:,:,0), m%GammaCurl)

      endif
      ! --- Add Swirl
      if (p%Swirl) then
         call AddSwirl(p%r, m%Vt_wake, p%y, p%z, xd%Vy_wake2(:,:,0), xd%Vz_wake2(:,:,0))
      endif
   endif


   ! --------------------------------------------------------------------------------
   ! Drop planes that exit the allocated memory buffer
   ! --------------------------------------------------------------------------------

   xd%NumPlanes = xd%NumPlanes + 1.0
   if ( NINT(xd%NumPlanes) > p%MaxNumPlanes ) then
      xd%NumPlanes = real(p%MaxNumPlanes,ReKi)
      if (CapDrop) then
         ! Ufarm is the mean ambient velocity over all rotor disks at the current step. In principle it can change direction
         ! during a simulation, but in practice this is almost never done (wind precursor generation does not support it),
         ! so the direction at the time of each removal is a good proxy for the dominant flow direction of the whole simulation.
         call WD_ClassifyPlaneRemoval(CapP, CapXh, u%Ufarm, p%LowResBounds, CapIsDownstream, CapDirFace, CapOutFace)

         ! Bookkeeping for the end-of-run summary
         OtherState%NumCapRemoved = OtherState%NumCapRemoved + 1
         if (CapIsDownstream) then
            if (OtherState%NumCapRemovedDownstream == 0) OtherState%CapDownstreamFace = CapDirFace
            OtherState%NumCapRemovedDownstream = OtherState%NumCapRemovedDownstream + 1
         end if
         if (CapX < OtherState%CapMinX) then
            OtherState%CapMinX = CapX
            OtherState%CapMinP = CapP
            OtherState%CapMinT = t
         end if

         if (.not. OtherState%MaxPlanesWarned) then
            call SetErrStat(ErrID_Warn, ' The number of wake planes of turbine '//trim(num2lstr(p%TurbNum))//' exceeded the allowed number ('//trim(num2lstr(p%MaxNumPlanes))//'). First plane removed at T = '// &
               trim(Real1Str(real(t,ReKi)))//' s: '//trim(Real1Str(CapX))//' m downstream of the rotor, global position ('//trim(Real1Str(CapP(1)))//', '//trim(Real1Str(CapP(2)))//', '//trim(Real1Str(CapP(3)))//') m, '// &
               trim(RemovalLocationStr(CapIsDownstream, CapDirFace, CapOutFace))//'. Further removals are counted and summarized at the end of the simulation. ', errStat, errMsg, RoutineName)
            OtherState%MaxPlanesWarned = .true.
         end if
      else if (.not. OtherState%MaxPlanesWarned) then
         call SetErrStat(ErrID_Warn, ' The number of wake planes of turbine '//trim(num2lstr(p%TurbNum))//' exceeded the allowed number ('//trim(num2lstr(p%MaxNumPlanes))//'). Excess plane(s) removed. ', errStat, errMsg, RoutineName)
         OtherState%MaxPlanesWarned = .true.
      end if
   end if
   if ( NINT(xd%NumPlanes) < 2 ) then
      ! Check just in case following implementation plan; however, this should never happen. Consider removing in the future.
      call SetErrStat(ErrID_Fatal, ' The number of wake planes of turbine '//trim(num2lstr(p%TurbNum))//' has dropped below 2. ', errStat, errMsg, RoutineName)
      call Cleanup()
      return
   end if

   ! --------------------------------------------------------------------------------
   ! Merge any out-of-bounds planes within 2*dr of each other (non-sequential)
   ! --------------------------------------------------------------------------------
   maxPln = NINT(xd%NumPlanes) - 1

   ! Collect indices of all OOB planes. The rotor plane (0) is never a candidate: it is the anchor of the wake
   ! (x_plane(0) = 0 at the rotor) and is refreshed from the rotor every step, so it must not be averaged with,
   ! or dropped in favor of, another plane.
   nOOB = 0
   do i = 1, maxPln
      if (PlaneOutOfBounds(xd%p_plane(:,i))) then
         nOOB = nOOB + 1
         oobIdx(nOOB) = i
      end if
   end do

   ! Check all OOB pairs for proximity; work backwards so shifts don't invalidate lower indices
   iOOB = nOOB
   do while (iOOB >= 2 .and. NINT(xd%NumPlanes) > 2)   ! always keep at least two planes
      merged = .false.
      do jOOB = iOOB - 1, 1, -1
         if (TwoNorm(xd%p_plane(:,oobIdx(iOOB)) - xd%p_plane(:,oobIdx(jOOB))) <= 2.0_ReKi * p%dr) then
            call MergeWakePlanes(oobIdx(jOOB), oobIdx(iOOB))
            ! Remove entry iOOB and adjust indices above the dropped plane
            call AdjustOobIndices(oobIdx, nOOB, iOOB)
            ! nOOB has shrunk; clamp iOOB so it still refers to a valid, populated entry
            iOOB = min(iOOB, nOOB)
            merged = .true.
            exit
         end if
      end do
      if (.not. merged) iOOB = iOOB - 1
   end do

   ! --------------------------------------------------------------------------------
   ! Drop individual planes that have gone beyond the buffer.
   ! Each out-of-buffer plane is removed and higher-indexed planes are shifted down,
   ! so this works even when the furthest-travelled plane is not the last index
   ! (e.g. for drones).
   ! --------------------------------------------------------------------------------
   i = NINT(xd%NumPlanes) - 1
   do while (i >= 0 .and. NINT(xd%NumPlanes) > 2)
      if ( xd%x_plane(i) > p%x_Buff ) then
         call ShiftWakePlanesDown(i)
         xd%NumPlanes = max( xd%NumPlanes - 1.0, 2.0 )
      endif
      ! Always move on to the next-lower plane. Every plane above i has already been checked and kept, so whatever shifted into
      ! slot i is known to be inside the buffer; and when the removed plane was the LAST one nothing shifted into slot i at all
      ! (ShiftWakePlanesDown runs an empty loop), so re-testing its stale x_plane (> x_Buff) removed every remaining plane and
      ! wiped the whole wake to 2 planes in a single step.
      i = i - 1
   end do

   call Cleanup()
   
contains

   !> Merge two adjacent wake planes by averaging their states into iKeep,
   !! then shift all planes above iDrop down by one and decrement NumPlanes.
   !! iKeep is the plane that survives (receives the average), iDrop is removed.
   !! Typically iKeep = min(iA,iB) and iDrop = max(iA,iB).
   subroutine MergeWakePlanes(iKeep, iDrop)
      integer(IntKi), intent(in) :: iKeep  !< Index of plane to keep (receives averaged values)
      integer(IntKi), intent(in) :: iDrop  !< Index of plane to remove (shifted out)
      integer(IntKi) :: j

      ! Average the two planes into iKeep
      xd%Vx_wind_disk_filt(iKeep) = (xd%Vx_wind_disk_filt(iKeep) + xd%Vx_wind_disk_filt(iDrop)) / 2.0_ReKi
      xd%x_plane      (    iKeep) = (xd%x_plane      (    iKeep) + xd%x_plane      (    iDrop)) / 2.0_ReKi
      xd%TI_amb_filt  (    iKeep) = (xd%TI_amb_filt  (    iKeep) + xd%TI_amb_filt  (    iDrop)) / 2.0_ReKi
      xd%D_rotor_filt (    iKeep) = (xd%D_rotor_filt (    iKeep) + xd%D_rotor_filt (    iDrop)) / 2.0_ReKi
      xd%YawErr_filt  (    iKeep) = (xd%YawErr_filt  (    iKeep) + xd%YawErr_filt  (    iDrop)) / 2.0_ReKi
      xd%p_plane      (  :,iKeep) = (xd%p_plane      (  :,iKeep) + xd%p_plane      (  :,iDrop)) / 2.0_ReKi
      xd%xhat_plane   (  :,iKeep) = (xd%xhat_plane   (  :,iKeep) + xd%xhat_plane   (  :,iDrop)) / 2.0_ReKi
      xd%xhat_plane   (  :,iKeep) =  xd%xhat_plane   (  :,iKeep) / TwoNorm(xd%xhat_plane(:,iKeep))
      xd%V_plane_filt (  :,iKeep) = (xd%V_plane_filt (  :,iKeep) + xd%V_plane_filt (  :,iDrop)) / 2.0_ReKi
      xd%Vx_wake      (  :,iKeep) = (xd%Vx_wake      (  :,iKeep) + xd%Vx_wake      (  :,iDrop)) / 2.0_ReKi
      xd%Vr_wake      (  :,iKeep) = (xd%Vr_wake      (  :,iKeep) + xd%Vr_wake      (  :,iDrop)) / 2.0_ReKi
      xd%Vx_wake2     (:,:,iKeep) = (xd%Vx_wake2     (:,:,iKeep) + xd%Vx_wake2     (:,:,iDrop)) / 2.0_ReKi
      xd%Vy_wake2     (:,:,iKeep) = (xd%Vy_wake2     (:,:,iKeep) + xd%Vy_wake2     (:,:,iDrop)) / 2.0_ReKi
      xd%Vz_wake2     (:,:,iKeep) = (xd%Vz_wake2     (:,:,iKeep) + xd%Vz_wake2     (:,:,iDrop)) / 2.0_ReKi

      ! Shift all planes above iDrop down by one and decrement plane count
      call ShiftWakePlanesDown(iDrop)
      xd%NumPlanes = xd%NumPlanes - 1.0
   end subroutine MergeWakePlanes

   !> Shift all wake-plane state arrays above index iDrop down by one.
   !! This removes the plane at iDrop; the caller must also decrement xd%NumPlanes.
   subroutine ShiftWakePlanesDown(iDrop)
      integer(IntKi), intent(in) :: iDrop  !< Index of plane to remove
      integer(IntKi) :: j
      do j = iDrop, NINT(xd%NumPlanes)-2
         xd%Vx_wind_disk_filt(j) = xd%Vx_wind_disk_filt(j+1)
         xd%x_plane      (    j) = xd%x_plane      (    j+1)
         xd%TI_amb_filt  (    j) = xd%TI_amb_filt  (    j+1)
         xd%D_rotor_filt (    j) = xd%D_rotor_filt (    j+1)
         xd%YawErr_filt  (    j) = xd%YawErr_filt  (    j+1)
         xd%p_plane      (  :,j) = xd%p_plane      (  :,j+1)
         xd%xhat_plane   (  :,j) = xd%xhat_plane   (  :,j+1)
         xd%V_plane_filt (  :,j) = xd%V_plane_filt (  :,j+1)
         xd%Vx_wake      (  :,j) = xd%Vx_wake      (  :,j+1)
         xd%Vr_wake      (  :,j) = xd%Vr_wake      (  :,j+1)
         xd%Vx_wake2     (:,:,j) = xd%Vx_wake2     (:,:,j+1)
         xd%Vy_wake2     (:,:,j) = xd%Vy_wake2     (:,:,j+1)
         xd%Vz_wake2     (:,:,j) = xd%Vz_wake2     (:,:,j+1)
      end do
   end subroutine ShiftWakePlanesDown

   !> Check whether a wake plane center is outside the low-resolution domain bounds.
   pure function PlaneOutOfBounds(p_pos) result(outOfBounds)
      real(ReKi), intent(in) :: p_pos(3) !< Plane center position (XYZ)
      logical                :: outOfBounds
      outOfBounds = any(p_pos < p%LowResBounds(:,1)) .or. any(p_pos > p%LowResBounds(:,2))
   end function PlaneOutOfBounds

   !> Remove entry iRemoved from oobIdx and decrement stored indices above the dropped plane.
   subroutine AdjustOobIndices(oobIdx, nOOB, iRemoved)
      integer(IntKi), intent(inout) :: oobIdx(0:), nOOB
      integer(IntKi), intent(in)    :: iRemoved
      integer(IntKi) :: droppedPlane, k
      droppedPlane = oobIdx(iRemoved)
      do k = iRemoved, nOOB - 1
         oobIdx(k) = oobIdx(k+1)
      end do
      nOOB = nOOB - 1
      do k = 1, nOOB
         if (oobIdx(k) > droppedPlane) oobIdx(k) = oobIdx(k) - 1
      end do
   end subroutine AdjustOobIndices

   subroutine updateVelocityPolar()
      integer(intKi) :: i,j
      real(ReKi)  :: dx, absdx
      ! The quantities in these loops are all at time [n], so we need to compute prior to updating the states to [n+1] (loop in reversed)
      do i = maxPln, 1, -1  
         ! dx is used instead of delta t since plane are updated based on their indices
         !           [n+1]             [n]
         ! dx      = xd%x_plane(i) - xd%x_plane(i-1)
         dx = dot_product(xd%xhat_plane(:,i-1),xd%V_plane_filt(:,i-1))*p%DT_low
         absdx = abs(dx)
         if ( EqualRealNos( dx, 0.0_ReKi ) ) absdx = 1.0_ReKi  ! This is to avoid division by zero problems in the formation of m%b and m%d below, which are not used when dx=0; the value of unity is arbitrary
         
            ! All of the m%a,m%b,m%c,m%d vectors use states at time increment [n]
            ! These need to be inside another radial loop because m%dvtdr depends on the j+1 and j-1 indices of m%vt()
         
         m%dvtdr(0) = 0.0_ReKi
         m%a(0)     = 0.0_ReKi
         m%b(0)     = p%dr * ( xd%Vx_wind_disk_filt(i-1) + xd%Vx_wake(0,i-1)) / absdx + m%vt_tot(0,i-1)/p%dr
         m%c(0)     = -m%vt_tot(0,i-1)/p%dr
         m%c(p%NumRadii-1) = 0.0_ReKi
         m%d(0)     = (p%dr * (xd%Vx_wind_disk_filt(i-1) + xd%Vx_wake(0,i-1)) / absdx - m%vt_tot(0,i-1)/p%dr  ) * xd%Vx_wake(0,i-1) + ( m%vt_tot(0,i-1)/p%dr ) * xd%Vx_wake(1,i-1) 
         
         do j = p%NumRadii-1, 1, -1 
            
            if (j <= p%NumRadii-2) then
               m%dvtdr(j) = ( m%vt_tot(j+1,i-1) - m%vt_tot(j-1,i-1) ) / (2_ReKi*p%dr)
               m%c(j) = real(j,ReKi)*xd%Vr_wake(j,i-1)/4.0_ReKi - (1_ReKi+2_ReKi*real(j,ReKi))*m%vt_tot(j,i-1)/(4.0_ReKi*p%dr) - real(j,ReKi)*m%dvtdr(j)/4.0_ReKi
               m%d(j) =    ( real(j,ReKi)*xd%Vr_wake(j,i-1)/4.0_ReKi - (1_ReKi-2_ReKi*real(j,ReKi))*m%vt_tot(j,i-1)/(4.0_ReKi*p%dr) - real(j,ReKi)*m%dvtdr(j)/4.0_ReKi) * xd%Vx_wake(j-1,i-1) &
                       + ( p%r(j)*( xd%Vx_wind_disk_filt(i-1) + xd%Vx_wake(j,i-1)  )/absdx -  real(j,ReKi)*m%vt_tot(j,i-1)/p%dr  ) * xd%Vx_wake(j,i-1) &
                       + (-real(j,ReKi)*xd%Vr_wake(j,i-1)/4.0_ReKi + (1_ReKi+2_ReKi*real(j,ReKi))*m%vt_tot(j,i-1)/(4.0_ReKi*p%dr) + real(j,ReKi)*m%dvtdr(j)/4.0_ReKi ) * xd%Vx_wake(j+1,i-1)
                
            else
               m%dvtdr(j) = 0.0_ReKi
               m%d(j) = ( real(j,ReKi)*xd%Vr_wake(j,i-1)/4.0_ReKi - (1_ReKi-2_ReKi*real(j,ReKi))*m%vt_tot(j,i-1)/(4.0_ReKi*p%dr) - real(j,ReKi)*m%dvtdr(j)/4.0_ReKi) * xd%Vx_wake(j-1,i-1) &
                       + ( p%r(j)*( xd%Vx_wind_disk_filt(i-1) + xd%Vx_wake(j,i-1)  )/absdx -  real(j,ReKi)*m%vt_tot(j,i-1)/p%dr  ) * xd%Vx_wake(j,i-1) 
                       
            end if  
            
            m%a(j) = -real(j,ReKi)*xd%Vr_wake(j,i-1)/4.0_ReKi + (1.0_ReKi-2.0_ReKi*real(j,ReKi))*m%vt_tot(j,i-1)/(4.0_ReKi*p%dr) + real(j,ReKi)*m%dvtdr(j)/4.0_ReKi 
            m%b(j) = p%r(j) * ( xd%Vx_wind_disk_filt(i-1) + xd%Vx_wake(j,i-1)  ) / absdx + real(j,ReKi)*m%vt_tot(j,i-1)/p%dr
           
         end do ! j = 1,p%NumRadii-1
      
         ! Update Vx_wake and Vr_wake to [n+1]
         if ( EqualRealNos( dx, 0.0_ReKi ) ) then
            xd%Vx_wake(:,i) = xd%Vx_wake(:,i-1)
            xd%Vr_wake(:,i) = xd%Vr_wake(:,i-1)
         else
            call ThomasAlgorithm(p%NumRadii, m%a, m%b, m%c, m%d, xd%Vx_wake(:,i), errStat2, errMsg2)
               call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName) 
               if (errStat >= AbortErrLev) then
                  ! TEST: E16, E17, or E18
                  return
               end if  
            do j = 1,p%NumRadii-1
               ! NOTE: xd%Vr_wake(0,:) was initialized to 0 and remains 0.
               xd%Vr_wake(j,i) = real(  j-1,ReKi)*(  xd%Vr_wake(j-1,i)  )/real(j,ReKi) &
               !  Vx_wake is for the                           [n+1]       ,      [n+1]        ,      [n]          , and    [n]        increments             
                               - real(2*j-1,ReKi)*p%dr * (  xd%Vx_wake(j,i) + xd%Vx_wake(j-1,i) - xd%Vx_wake(j,i-1) - xd%Vx_wake(j-1,i-1)  ) / ( real(4*j,ReKi) * absdx )
            end do  
         end if
      end do ! i = maxPln, 1, -1
   end subroutine updateVelocityPolar

   !> 
   subroutine updateVelocityCartesian()
      integer(intKi) :: iy,iz,i
      real(ReKi)  :: dx
      real(ReKi)  :: xp !< x position of the plane
      real(ReKi)  :: divTau  
      divTau =0.0_ReKi

      ! This is the formulation of curled wake algorithm (Martinez et al WES 2019)
      ! The quantities in these loops are all at time [n], so we need to compute prior to updating the states to [n+1] (loop in reversed)
      do i = maxPln, 1, -1  

         ! NOTE: we cannot use data at i here since positions of planes have not been updated yet
         dx = abs(dot_product(xd%xhat_plane(:,i-1),xd%V_plane_filt(:,i-1))*p%DT_low)
         !xp = xd%p_plane(1,i-1)/u%D_rotor ! Current plane downstream x position in D
         xp = (xd%x_plane(i-1) + abs(dx))/u%D_rotor 

         ! Gradients for eddy viscosity term 
         ! NOTE: the gradient of Vx have been computed for the eddy viscosity already
         m%nu_dvx_dy(:,:) = m%vt_tot2(:,:,i-1) * m%dvx_dy(:,:,i-1)
         m%nu_dvx_dz(:,:) = m%vt_tot2(:,:,i-1) * m%dvx_dz(:,:,i-1)
         call gradient_y(m%nu_dvx_dy, p%dr, m%dnuvx_dy )
         call gradient_z(m%nu_dvx_dz, p%dr, m%dnuvx_dz )

         ! Loop through all the points on the plane (y, z)
         do iz = -p%NumRadii+1, p%NumRadii-1
            do iy = -p%NumRadii+1, p%NumRadii-1

               ! Eddy viscosity term
               divTau = m%dnuvx_dy(iy,iz) + m%dnuvx_dz(iy,iz)
               ! Update state of Vx
               xd%Vx_wake2(iy,iz,i) = xd%Vx_wake2(iy,iz,i-1) -  &
                      p%DT_low * ( & 
                                         ( (xd%Vy_wake2(iy,iz,i-1) ) * m%dvx_dy(iy,iz,i-1) + &
                                           (xd%Vz_wake2(iy,iz,i-1) ) * m%dvx_dz(iy,iz,i-1) &
                                         - divTau) &
                                         ) 
               ! Update state (decay) of Vy and Vz
               xd%Vy_wake2(iy,iz,i)  = xd%Vy_wake2(iy,iz,i-1) * exp( - p%k_VortexDecay * dx)
               xd%Vz_wake2(iy,iz,i)  = xd%Vz_wake2(iy,iz,i-1) * exp( - p%k_VortexDecay * dx)

            enddo ! iy
         enddo ! iz     
      enddo ! i, planes

   end subroutine updateVelocityCartesian

   subroutine Cleanup()
   end subroutine Cleanup
   
end subroutine WD_UpdateStates

! A subroutine to compute 2D gradient in y
subroutine gradient_y(field, dy, gradient)
    real(ReKi), intent(in), dimension(:,:)    :: field       ! The field to compute the gradient
    real(ReKi), intent(in)                    :: dy          ! The finite difference
    real(ReKi), intent(inout), dimension(:,:) :: gradient ! The field to compute the gradient
    integer :: iy,iz
    gradient=0.0_ReKi
    do iz=2,size(field,2)-1
       do iy=2,size(field,1)-1
          gradient(iy,iz) = (field(iy+1,iz) - field(iy-1,iz)) / (2 * dy)
       enddo
    enddo
end subroutine gradient_y

! A subroutine to compute 2D gradient in z
subroutine gradient_z(field, dz, gradient)
    real(ReKi), intent(in), dimension(:,:)    :: field       ! The field to compute the gradient
    real(ReKi), intent(in)                    :: dz          ! The finite difference
    real(ReKi), intent(inout), dimension(:,:) :: gradient ! The field to compute the gradient
    integer :: iy,iz
    gradient=0.0_ReKi
    do iz=2,size(field,2)-1
       do iy=2,size(field,1)-1
          gradient(iy,iz) = (field(iy,iz+1) - field(iy,iz-1)) / (2 * dz)
       enddo
    enddo
end subroutine gradient_z

    
    

! The velocities from a lamboseen vortex
subroutine lamb_oseen_2d(y, z, Gamma, sigma, v, w)
   real(ReKi), intent(in) :: y     ! The spanwise coordinate [m]
   real(ReKi), intent(in) :: z     ! The wallnormal coordinate [m]
   real(ReKi), intent(in) :: sigma ! The width of the vortex [m]
   real(ReKi), intent(in) :: Gamma ! The circulation strength [kg / (m s)]
   real(ReKi), intent(inout) :: v  ! The spanwise velocity
   real(ReKi), intent(inout) :: w  ! The wall-normal velocity
   
   ! Compute the velocities from the lamb-oseen vortex
   v =  Gamma / (2. * pi) * z / (y**2 + z**2 + 1.e-5) * (1. - exp(-(y**2 + z**2)/(sigma**2) ))
   w = -Gamma / (2. * pi) * y / (y**2 + z**2 + 1.e-5) * (1. - exp(-(y**2 + z**2)/(sigma**2) ))

end subroutine lamb_oseen_2d

! A subroutine to compute the spanwise velocities from curl
subroutine AddVelocityCurl(Vx, yaw_angle, nVortex, R, psi_skew, y, z, Ct_avg, sigma_d, Vy_curl, Vz_curl, Gamma0)
 
   real(ReKi), intent(in) :: Vx                         ! The inflow velocity
   real(ReKi), intent(in) :: yaw_angle                  ! The yaw angle (rad)
   integer(intKi), intent(in) :: nVortex                ! The number of vortices (-)
   real(ReKi), intent(in) :: R                          ! The turbine radius (m)
   real(ReKi), intent(in) :: psi_skew                   ! The angle of tilt + yaw (rad)
   real(ReKi), dimension(:),   intent(in)    :: y       ! Spanwise Cartesian coordinate (m)
   real(ReKi), dimension(:),   intent(in)    :: z       ! Wall-normal Cartesian coordinate (m)
   real(ReKi),                 intent(in)    :: Ct_avg  ! Average thrust coefficient
   real(ReKi),                 intent(in)    :: sigma_d ! The width of Gaussian kernel for the vortices divided by diameter (-)
   real(ReKi), dimension(:,:), intent(inout) :: Vy_curl ! Curl velocity in the y direction (m/s)
   real(ReKi), dimension(:,:), intent(inout) :: Vz_curl ! Curl velocity in the z direction (m/s)
   real(ReKi)                , intent(  out) :: Gamma0  ! Circulation used
   real(ReKi) dR, G, zp, y0, z0, v, w, sigma, w_mean, v_mean
   integer(intKi) ir, iy, iz, iIn
   
   ! The width of the Guassian vortices
   sigma = sigma_d * 2 * R
   
   ! The separation between vortices
   dR = 2 * R / nVortex
     
   ! Compute the Ct
   ! Add another cosine term to project the vortices
   Gamma0 =  R * Vx * Ct_avg * sin(yaw_angle) * cos(yaw_angle) 

   ! Loop through all the points
   do ir = 2, nVortex-1

      ! The vertical location of the vortices along a line in z
      zp = -R + dR * ir
      
      ! The center location of the vortex
      ! This projection is used to change from only yaw to combination of
      !   yaw and tilt
      y0 = -zp * sin(psi_skew)
      z0 =  zp * cos(psi_skew)
      
      ! Scale the circulation based on location 
      G = Gamma0 * zp * dR / (R * sqrt(R**2 - zp**2))

      ! Loop through all planes 
      w_mean = 0.0_ReKi
      v_mean = 0.0_ReKi
      iIn = 0 !  number of points inside rotor area
      do iz = 1,size(z)
         do iy = 1,size(y)
           
      
            call lamb_oseen_2d(y(iy) - y0, z(iz) - z0, G, sigma, v, w)
            
            if (sqrt(y(iy)**2 + z(iz)**2)<=R ) then
               v_mean = v_mean + v
               w_mean = w_mean + w
               iIn = iIn +1
            endif
             
            Vy_curl(iy, iz) = Vy_curl(iy, iz) + v
            Vz_curl(iy, iz) = Vz_curl(iy, iz) + w

         enddo          
      enddo
   enddo
   if (.false.) then
      v_mean = v_mean / (iIn)
      w_mean = w_mean / (iIn)
      Vy_curl(:, :) = Vy_curl(:, :) - v_mean
      Vz_curl(:, :) = Vz_curl(:, :) - w_mean
   endif

end subroutine AddVelocityCurl


!> This subroutine computes the near wake correction : Vx_wake  
subroutine AddSwirl(r, Vt_wake, y, z, Vy_curl, Vz_curl)
   real(ReKi),                   intent(in) :: r(:)       !< Tangential wake velocity deficit at first plane
   real(ReKi),                   intent(in) :: Vt_wake(:)       !< Tangential wake velocity deficit at first plane
   real(ReKi), dimension(:),   intent(in)      :: y                 !< Spanwise Cartesian coordinate (m)
   real(ReKi), dimension(:),   intent(in)      :: z                 !< Wall-normal Cartesian coordinate (m)
   real(ReKi), dimension(:,:), intent(inout)   :: Vy_curl           !< Curl velocity in the y direction (m/s)
   real(ReKi), dimension(:,:), intent(inout)   :: Vz_curl           !< Curl velocity in the z direction (m/s)

   integer(IntKi) :: iz, iy, iLow, nr
   real(ReKi) :: r_tmp, r_max
   real(ReKi) :: Vt, S, C ! Sine and cosine
   nr = size(r)
   r_max = r(nr)
   iLow=0
   ! Loop through all plane points
   do iz = 1,size(z)
      do iy = 1,size(y)
         ! Project into cartesian
         r_tmp =  sqrt(y(iy)**2 + z(iz)**2) 
         if (r_tmp<=r_max) then
            if (EqualRealNos(r_tmp, 0.0_ReKi) ) then
               S = 0.0_ReKi 
               C = 0.0_ReKi
            else
               S=z(iz)/r_tmp
               C=y(iy)/r_tmp
            endif
            Vt = InterpBin(r_tmp, r, Vt_wake, iLow, nr) !( XVal, XAry, YAry, ILo, AryLen )
            Vy_curl(iy, iz) = Vy_curl(iy, iz) + Vt * S
            Vz_curl(iy, iz) = Vz_curl(iy, iz) - Vt * C
         endif
      enddo
   enddo
   
end subroutine AddSwirl



!> Weighted average of two angles
subroutine filter_angles2(psi_filt, chi_filt, psi, chi, alpha, alpha_bar)
   real(ReKi), intent(inout) :: psi_filt !< filtered azimuth, input at n, output at n+1
   real(ReKi), intent(inout) :: chi_filt !< filtered skew angle
   real(ReKi), intent(in) :: psi !< azimuth
   real(ReKi), intent(in) :: chi !< skew angle
   real(ReKi), intent(in) :: alpha     !< filter weight
   real(ReKi), intent(in) :: alpha_bar !< 1-alpha
   real(ReKi) :: x,y
   real(ReKi) :: lambda(3,2)  
   real(ReKi) :: theta_out(3)  
   real(ReKi) :: lambda_interp(3)  
   real(ReKi) :: DCM1(3,3)
   real(ReKi) :: DCM2(3,3)
   real(ReKi) :: DCM_interp(3,3)
   integer(intKi)                               :: errStat          ! temporary Error status
   character(ErrMsgLen)                         :: errMsg           ! temporary Error message
   errStat = ErrID_None
   errMsg  = ""
   
   !print*,'Input     ', psi_filt, chi_filt
   ! Compute the DCMs of the skew-related inputs and filtered states:
   DCM1 = EulerConstruct( (/ psi_filt, 0.0_ReKi, chi_filt /) )
   DCM2 = EulerConstruct( (/ psi, 0.0_ReKi, chi /) )
   ! Compute the logarithmic map of the DCMs:
   CALL DCM_logMap(DCM1, lambda(:,1))
   CALL DCM_logMap(DCM2, lambda(:,2))
   !Make sure we don't cross a 2pi boundary:
   CALL DCM_SetLogMapForInterp( lambda )
   !Interpolate the logarithmic map:
   lambda_interp = lambda(:,1)*alpha + lambda(:,2)*alpha_bar
   !Convert back to DCM:
   DCM_interp = DCM_exp( lambda_interp )
   !Convert back to angles:
   theta_out = EulerExtract( DCM_interp )
   !print*,'Output Old',filter_angles(psi_filt, psi, alpha, alpha_bar),filter_angles(chi_filt, chi, alpha, alpha_bar)
   psi_filt = theta_out(1)
   chi_filt = theta_out(3)
   !print*,'Output    ', psi_filt, chi_filt, theta_out(2)
end subroutine filter_angles2


!> Converts velocity vectors from an axisymmetric system in radial coordinates to a Cartesian system in Cartesian coordinates
subroutine Axisymmetric2CartesianVel(Vx_axi, Vr_axi, r, y, z, Vx, Vy, Vz)
   real(ReKi), dimension(:),   intent(in)    :: Vx_axi !< Axial velocity, distributed radially (m/s)
   real(ReKi), dimension(:),   intent(in)    :: Vr_axi !< Radial velocity deficit, distributed radially (m/s)
   real(ReKi), dimension(:),   intent(in)    :: r      !< Discretization of radial finite-difference grid (m
   real(ReKi), dimension(:),   intent(in)    :: y      !< Horizontal discretization of Cartesian grid (m)
   real(ReKi), dimension(:),   intent(in)    :: z      !< Nominally vertical discretization of Cartesian grid (m)
   real(ReKi), dimension(:,:), intent(inout) :: Vx     !< Axial velocity, distributed across the plane (m/s)
   real(ReKi), dimension(:,:), intent(inout) :: Vy     !< Transverse horizontal velocity, distributed across the plane (m/s)
   real(ReKi), dimension(:,:), intent(inout) :: Vz     !< Transverse nominally vertical velocity, distributed across the plane (m/s)
   integer(IntKi) :: iz, iy, nr, iLow
   real(ReKi) :: r_tmp, r_max
   real(ReKi) :: Vr, S, C ! Sine and cosine
   nr = size(r)
   r_max = r(nr)
   do iz = 1,size(z)
      do iy = 1,size(y)
         r_tmp =  sqrt(y(iy)**2 + z(iz)**2) 
         if (EqualRealNos(r_tmp,0.0_ReKi) ) then
            S = 0.0_ReKi 
            C = 0.0_ReKi
         else
            S=z(iz)/r_tmp
            C=y(iy)/r_tmp
         endif
         r_tmp = min(r_tmp, r_max) ! we can't interpolate beyond r_max
         iLow=0
         Vx(iy,iz) = InterpBin(r_tmp, r, Vx_axi, iLow, nr) !( XVal, XAry, YAry, ILo, AryLen )
         Vr        = InterpBin(r_tmp, r, Vr_axi, iLow, nr)
         Vy(iy,iz) = Vr * C
         Vz(iy,iz) = Vr * S
      enddo
   enddo
end subroutine Axisymmetric2CartesianVel

!> Converts scalar polar field from an axisymmetric system in radial coordinates to a Cartesian system in Cartesian coordinates
!! Values outside of the max radius are set to 0
subroutine Axisymmetric2Cartesian(f_axi, r, y, z, f_cart)
   real(ReKi), dimension(:),   intent(in)    :: f_axi  !< Polar field, f(r), distributed radially (misc)
   real(ReKi), dimension(:),   intent(in)    :: r      !< Discretization of radial finite-difference grid (m
   real(ReKi), dimension(:),   intent(in)    :: y      !< Horizontal discretization of Cartesian grid (m)
   real(ReKi), dimension(:),   intent(in)    :: z      !< Nominally vertical discretization of Cartesian grid (m)
   real(ReKi), dimension(:,:), intent(inout) :: f_cart !< Cartesian field, f(x,y)  (misc)
   integer(IntKi) :: iz, iy, nr, iLow
   real(ReKi) :: r_tmp, r_max
   nr = size(r)
   r_max = r(nr)
   do iz = 1,size(z)
      do iy = 1,size(y)
         r_tmp =  sqrt(y(iy)**2 + z(iz)**2) 
         if (r_tmp<=r_max) then
            iLow=0
            f_cart(iy,iz) = InterpBin(r_tmp, r, f_axi, iLow, nr) !( XVal, XAry, YAry, ILo, AryLen )
         else
            f_cart(iy,iz) = 0.0_ReKi
         endif
      enddo
   enddo
end subroutine Axisymmetric2Cartesian

!> Converts velocity vector Vx from an axisymmetric system in radial coordinates to a Cartesian system in Cartesian coordinates
subroutine Axisymmetric2CartesianVx(Vx_axi, r, y, z, Vx)
   real(ReKi), dimension(:),   intent(in)    :: Vx_axi !< Axial velocity, distributed radially (m/s)
   real(ReKi), dimension(:),   intent(in)    :: r      !< Discretization of radial finite-difference grid (m
   real(ReKi), dimension(:),   intent(in)    :: y      !< Horizontal discretization of Cartesian grid (m)
   real(ReKi), dimension(:),   intent(in)    :: z      !< Nominally vertical discretization of Cartesian grid (m)
   real(ReKi), dimension(:,:), intent(inout) :: Vx     !< Axial velocity, distributed across the plane (m/s)
   integer(IntKi) :: iz, iy, nr, iLow
   real(ReKi) :: r_tmp, r_max
   nr = size(r)
   r_max = r(nr)
   do iz = 1,size(z)
      do iy = 1,size(y)
         r_tmp =  sqrt(y(iy)**2 + z(iz)**2) 
         r_tmp = min(r_tmp, r_max) ! we can't interpolate beyond r_max
         iLow=0
         Vx(iy,iz) = InterpBin(r_tmp, r, Vx_axi, iLow, nr) !( XVal, XAry, YAry, ILo, AryLen )
      enddo
   enddo
end subroutine Axisymmetric2CartesianVx

!> Filters the velocity using a box filter
subroutine FilterVx(Vx, nf)
   real(ReKi), dimension(:,:), intent(inout) :: Vx     !< Axial velocity, distributed across the plane (m/s)
   integer(IntKi), intent(in) :: nf     ! The filter width (number of grid points)
   real(ReKi), dimension(size(Vx,1),size(Vx,2)) :: Vx_filt     !< Axial velocity, distributed across the plane (m/s)
   integer(IntKi) :: iz, iy, n1, n2
   
   ! No filter if filter width is 0
   if(nf==0) return

   ! Initialize the filtered vars
   Vx_filt = 0.0_ReKi 

   do iz = 1+nf, size(Vx,2) - nf
      do iy = 1+nf, size(Vx,1) - nf
      
         do n1=-nf,nf

            do n2=-nf,nf

               Vx_filt(iy,iz) = Vx_filt(iy,iz) + Vx(iy + n1, iz + n2)

            enddo

         enddo
      enddo
   enddo

   Vx = Vx_filt / ((2. * nf +1)**2 )

end subroutine FilterVx


!> Compute exp(k*x) avoiding underflow and overflow
!! Note: the small and large limits were set arbitrarily..
!! exp(-20) = 2.0e-9
!! exp( 20) = 4.9e8
function exp_safe(x)
   real(ReKi) :: exp_safe
   real(ReKi), intent(in) :: x
   real(ReKi) :: exp_term
   if (x<-20) then
      exp_safe = 0.0_ReKi 
   elseif (x>20) then
      exp_safe = exp(20._ReKi)
   else
      exp_safe = exp(x)
   endif
end function exp_safe


!----------------------------------------------------------------------------------------------------------------------------------
!> Routine for computing outputs, used in both loose and tight coupling.
!! This subroutine is used to compute the output channels (motions and loads) and place them in the WriteOutput() array.
!! The descriptions of the output channels are not given here. Please see the included OutListParameters.xlsx sheet for
!! for a complete description of each output parameter.
subroutine WD_CalcOutput( t, u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
! NOTE: no matter how many channels are selected for output, all of the outputs are calcalated
! All of the calculated output channels are placed into the m%AllOuts(:), while the channels selected for outputs are
! placed in the y%WriteOutput(:) array.
!..................................................................................................................................
   REAL(DbKi),                   INTENT(IN   )  :: t           !< Current simulation time in seconds
   TYPE(WD_InputType),           INTENT(IN   )  :: u           !< Inputs at Time t
   TYPE(WD_ParameterType),       INTENT(IN   )  :: p           !< Parameters
   TYPE(WD_ContinuousStateType), INTENT(IN   )  :: x           !< Continuous states at t
   TYPE(WD_DiscreteStateType),   INTENT(IN   )  :: xd          !< Discrete states at t
   TYPE(WD_ConstraintStateType), INTENT(IN   )  :: z           !< Constraint states at t
   TYPE(WD_OtherStateType),      INTENT(IN   )  :: OtherState  !< Other states at t
   TYPE(WD_OutputType),          INTENT(INOUT)  :: y           !< Outputs computed at t (Input only so that mesh con-
                                                               !!   nectivity information does not have to be recalculated)
   type(WD_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
   INTEGER(IntKi),               INTENT(  OUT)  :: errStat     !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT)  :: errMsg      !< Error message if errStat /= ErrID_None
   integer(intKi)                               :: n, i, iy, iz, maxPln, j 
   integer(intKi)                               :: ErrStat2
   character(ErrMsgLen)                         :: ErrMsg2
   character(*), parameter                      :: RoutineName = 'WD_CalcOutput'
   real(ReKi)                                   :: correction(3)
   real(ReKi)                                   :: C, S, dvdr, dvdtheta_r, R, r_tmp, ScBuff
   real(ReKi)                                   :: dx          ! signed plane displacement along xhat_disk at startup
   errStat = ErrID_None
   errMsg  = ""
   
   n = nint(t/p%DT_low)
   maxPln = NINT(xd%NumPlanes) - 1
   
      ! Check if we are fully initialized
   if ( OtherState%firstPass ) then
                        
      correction = 0.0_ReKi
      do i = 0, 1
         ! as in WD_UpdateStates: the distance is abs(dx); the signed dx gives the yaw correction and plane position
         dx = u%Vx_rel_disk*real(i,ReKi)*real(p%DT_low,ReKi)
         y%x_plane(i) = abs(dx)
       
         correction = correction + GetYawCorrection(u%YawErr, u%xhat_disk, dx, p,  errStat2, errMsg2)
            call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)
            if (errStat >= AbortErrLev) then
               ! TEST: E3
               return
            end if
      
         y%p_plane   (:,i) = u%p_hub(:) + dx*u%xhat_disk(:) + correction
         y%xhat_plane(:,i) = u%xhat_disk(:)
         
            ! NOTE: Since we are in firstPass=T, then xd%Vx_wake is already set to zero, so just pass that into WakeDiam
         y%D_wake(i)  =  WakeDiam( p%Mod_WakeDiam, p%NumRadii, p%dr, p%r, xd%Vx_wake(:,i), u%Vx_wind_disk, u%D_rotor, p%C_WakeDiam)

         y%NumPlanes = 2.0
      end do
     
         ! Initialze Vx_wake; Vr_wake is already initialized to zero, so, we don't need to do that here.
      call NearWakeCorrection( u%Ct_azavg, u%Cq_azavg, u%Vx_rel_disk, p, m, y%Vx_wake(:,0), m%Vt_wake, u%D_rotor, errStat, errMsg )
         if (errStat > AbortErrLev)  return
      y%Vx_wake(:,1) = y%Vx_wake(:,0) 

      ! States approx
      ! NOTE: can't modify xd
      !xd%psi_skew_filt     = u%psi_skew
      !xd%chi_skew_filt     = u%chi_skew
      !xd%Vx_wind_disk_filt(0) = u%Vx_wind_disk
      !xd%D_rotor_filt  (0) = u%D_rotor
      !xd%Ct_azavg_filt (:) = u%Ct_azavg(:)
      ! Misc approx
      m%Ct_avg    = get_Ctavg(p%r, u%Ct_azavg, u%D_rotor)
      m%GammaCurl = u%D_Rotor/2. * u%Vx_wind_disk * m%Ct_avg * sin(u%chi_skew) * cos(u%chi_skew)

      if ( p%OutAllPlanes ) then
         call mkdir(p%OutFileVTKDir)
      endif

      ! set initial outputs for Cartesian/Curl wake models from the polar info.
      if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
         call Axisymmetric2CartesianVx(y%Vx_wake(:,0), p%r, p%y, p%z, y%Vx_wake2(:,:,0))
         y%Vy_wake2(:,:,0) = 0.0_ReKi
         y%Vz_wake2(:,:,0) = 0.0_ReKi
         y%Vx_wake2(:,:,1) = y%Vx_wake2(:,:,0)
         y%Vy_wake2(:,:,1) = 0.0_ReKi
         y%Vz_wake2(:,:,1) = 0.0_ReKi
      end if

   else
      y%x_plane    = xd%x_plane
      y%p_plane    = xd%p_plane
      y%xhat_plane = xd%xhat_plane
      y%Vx_wake    = xd%Vx_wake
      y%Vr_wake    = xd%Vr_wake
      do i = 0, maxPln
         
         y%D_wake(i)  =  WakeDiam( p%Mod_WakeDiam, p%NumRadii, p%dr, p%r, xd%Vx_wake(:,i), xd%Vx_wind_disk_filt(i), xd%D_rotor_filt(i), p%C_WakeDiam)

      end do
      y%NumPlanes  = xd%NumPlanes
   end if

   ! --- Linearly decay wake deficits in the buffer region based on distance.
   !     Polar arrays are tapered first; for the Polar wake model these tapered values
   !     are then converted to the Cartesian output below, so the taper carries through.
   do i = 0,maxPln
      ScBuff = BufferScale(xd%x_plane(i))
      if ( ScBuff < 1.0_ReKi ) then
         y%Vx_wake(:,i) = y%Vx_wake(:,i) * ScBuff
         y%Vr_wake(:,i) = y%Vr_wake(:,i) * ScBuff
      end if
   end do

   ! --- Velocity deficits on Cartesian grid
   if (p%Mod_Wake == Mod_Wake_Polar) then
      ! Convert to Cartesian
      do i = 0, maxPln
         call Axisymmetric2CartesianVel(y%Vx_wake(:,i), y%Vr_wake(:,i), p%r, p%y, p%z, y%Vx_wake2(:,:,i), y%Vy_wake2(:,:,i), y%Vz_wake2(:,:,i))
      enddo
      if ( p%WAT ) then
         ! Compute gradients of dVx/dy and dVx/dz on Cartesian grid
         do i = 0, maxPln
            call gradient_y(y%Vx_wake2(:,:,i), p%dr, m%dvx_dy(:,:,i))
            call gradient_z(y%Vx_wake2(:,:,i), p%dr, m%dvx_dz(:,:,i))
         end do
      endif
      if (p%OutAllPlanes) then 
         do i = 0, maxPln
            call Axisymmetric2Cartesian(m%vt_amb(:,i), p%r, p%y, p%z, m%vt_amb2(:,:,i))
            call Axisymmetric2Cartesian(m%vt_shr(:,i), p%r, p%y, p%z, m%vt_shr2(:,:,i))
            call Axisymmetric2Cartesian(m%vt_tot(:,i), p%r, p%y, p%z, m%vt_tot2(:,:,i))
         enddo
      endif
   else if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
      ! For Cartesian/Curl, the Cartesian output arrays are copied from the (untapered)
      ! discrete state. Apply the buffer-region taper here so that the wake deficit
      ! handed to AWAE fades linearly from x_Full to x_Buff. Do NOT modify xd%*_wake2:
      ! tapering the state would compound the scaling at every time step.
      ! Skip on firstPass: y%Vx_wake2 was already set from NearWakeCorrection above,
      ! and xd%Vx_wake2 has not yet been initialized (still zero).
      if (.not. OtherState%firstPass) then
         do i = 0, maxPln
            ScBuff = BufferScale(xd%x_plane(i))
            y%Vx_wake2(:,:,i) = xd%Vx_wake2(:,:,i) * ScBuff
            y%Vy_wake2(:,:,i) = xd%Vy_wake2(:,:,i) * ScBuff
            y%Vz_wake2(:,:,i) = xd%Vz_wake2(:,:,i) * ScBuff
         enddo
         ! Recompute Cartesian gradients from the tapered output field so that the WAT
         ! gradient term in Calc_k_WAT and the dvx_dy/dz VTK diagnostics fade consistently
         ! with the velocity deficit in the buffer region.
         if ( p%WAT .or. p%OutAllPlanes ) then
            do i = 0, maxPln
               call gradient_y(y%Vx_wake2(:,:,i), p%dr, m%dvx_dy(:,:,i))
               call gradient_z(y%Vx_wake2(:,:,i), p%dr, m%dvx_dz(:,:,i))
            end do
         endif
      end if
   endif ! Curl or Polar

   ! --- WAT - Compute k_mt and add turbulence
   if ( p%WAT ) then
      call Calc_k_WAT()
   end if

contains
   !> Linear buffer-region taper applied to the output wake fields.
   !! Returns 1 for x_plane <= x_Full, fades linearly to 0 at x_Buff, and is
   !! clamped to 0 beyond x_Buff (or whenever d_Buff <= 0, which avoids a
   !! divide-by-zero when the user sets NumDBuff = 0).
   pure function BufferScale(x_plane) result(ScBuff_loc)
      real(ReKi), intent(in) :: x_plane
      real(ReKi)             :: ScBuff_loc
      if ( x_plane <= p%x_Full ) then
         ScBuff_loc = 1.0_ReKi
      else if ( p%d_Buff > 0.0_ReKi ) then
         ScBuff_loc = max( ( p%x_Buff - x_plane ) / p%d_Buff , 0.0_ReKi )
      else
         ScBuff_loc = 0.0_ReKi
      end if
   end function BufferScale

   subroutine Calc_k_WAT()
      integer(intKi) :: i, iy, iz
      real(ReKi)     :: C, S, dvdr, dvdtheta_r, R, r_tmp
      real(ReKi)     :: x_over_D, U0, k_Def, k_Grad
      character(1024):: tmpStr
      logical, parameter :: verbose =.False.

      ! We use the same method for all Mod_Wake (everything on the Cartesian grid)
      R = u%D_Rotor /2
      do i = 0,maxPln  
         U0 = xd%Vx_wind_disk_filt(i)
         if ( EqualRealNos( U0, 0.0_ReKi ) ) then
            y%WAT_k(:,:,i) = 0.0_ReKi
            if(verbose) write(tmpStr,'(A,I3,A)') 'Plane:',i,' Velocity zero'
            if(verbose) call WrScr(trim(tmpStr))
         else
            ! calculate k_Def and k_Grad with EddyFilter (see Torque 2024, E. Branlard for derivation)
            k_Def  = p%WAT_k_Def_k_c  * EddyFilter(xd%x_plane(i), u%D_rotor, p%WAT_k_Def_Dmin,  p%WAT_k_Def_Dmax,  p%WAT_k_Def_Fmin,  p%WAT_k_Def_Exp  )
            k_Grad = p%WAT_k_Grad_k_c * EddyFilter(xd%x_plane(i), u%D_rotor, p%WAT_k_Grad_Dmin, p%WAT_k_Grad_Dmax, p%WAT_k_Grad_Fmin, p%WAT_k_Grad_Exp )
            do iz = -p%NumRadii+1, p%NumRadii-1
               do iy = -p%NumRadii+1, p%NumRadii-1
                  ! Polar gradients
                  r_tmp =  sqrt(p%y(iy)**2 + p%z(iz)**2) 
                  if (EqualRealNos(r_tmp,0.0_ReKi) ) then
                     S = 0.0_ReKi 
                     C = 0.0_ReKi
                     dvdtheta_r = 0.0_ReKi
                  else
                     S = p%z(iz)/r_tmp ! Sine
                     C = p%y(iy)/r_tmp ! Cosine
                     dvdtheta_r = (m%dvx_dy(iy,iz,i) * (-p%z(iz)) + m%dvx_dz(iy,iz,i) * p%y(iy)) / r_tmp
                  endif
                  dvdr = m%dvx_dy(iy,iz,i) * C  + m%dvx_dz(iy,iz,i) * S
                  ! Calculate scaling factor k_mt for wake-added Turbulence (equation 16)
                  y%WAT_k(iy,iz,i) =           (k_Def /U0 *       abs(y%Vx_wake2(iy,iz,i)) &
                                   &  +         k_Grad/U0 * R * ( abs(dvdr) + abs(dvdtheta_r) ))
               end do ! iy
            end do ! iz
            if(verbose) write(tmpStr,'(A,I3,A,F6.2,A,F6.3,A,F6.3,A,F8.3)') 'Plane:',i,'  x/D:',xd%x_plane(i)/u%D_rotor,'  kmax:',maxval(y%WAT_k(:,:,i)), '  velmax:',maxval(abs(y%Vx_wake2(:,:,i)))
            if(verbose) call WrScr(trim(tmpStr))
         endif
      end do !i, planes
!       print*,'kmax ', maxval(y%WAT_k(:,:,0)), maxval(y%WAT_k(:,:,1)) , maxval(y%WAT_k(:,:,maxPln-1)), maxval(y%WAT_k(:,:,maxPln))

   end subroutine Calc_k_WAT
   
end subroutine WD_CalcOutput

!----------------------------------------------------------------------------------------------------------------------------------
!> 
subroutine WD_WritePlaneOutputs( t, u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
   use VTK ! 
   REAL(DbKi),                   INTENT(IN   )  :: t           !< Current simulation time in seconds
   TYPE(WD_InputType),           INTENT(IN   )  :: u           !< Inputs at Time t
   TYPE(WD_ParameterType),       INTENT(IN   )  :: p           !< Parameters
   TYPE(WD_ContinuousStateType), INTENT(IN   )  :: x           !< Continuous states at t
   TYPE(WD_DiscreteStateType),   INTENT(IN   )  :: xd          !< Discrete states at t
   TYPE(WD_ConstraintStateType), INTENT(IN   )  :: z           !< Constraint states at t
   TYPE(WD_OtherStateType),      INTENT(IN   )  :: OtherState  !< Other states at t
   TYPE(WD_OutputType),          INTENT(IN   )  :: y           !< Outputs computed at t (Input only so that mesh con-
   type(WD_MiscVarType),         intent(IN   )  :: m           !< Misc/optimization variables
   INTEGER(IntKi),               INTENT(  OUT)  :: errStat     !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT)  :: errMsg      !< Error message if errStat /= ErrID_None
   integer(intKi)                               :: n, i, maxPln
   integer(intKi)                               :: ErrStat2
   character(ErrMsgLen)                         :: ErrMsg2
   character(*), parameter                      :: RoutineName = 'WD_WritePlaneOutputs'
   real(ReKi)                                   :: correction(3)
   character(1024) :: Filename
   type(VTK_Misc)   :: mvtk
   real(ReKi), dimension(3) :: dx
   real(ReKi), dimension(3) :: x0
   errStat = ErrID_None
   errMsg  = ""
   
   n = nint(t/p%DT_low)
   maxPln = NINT(xd%NumPlanes)-1
   ! --- VTK outputs per plane
   if (p%OutAllPlanes) then 
      call vtk_misc_init(mvtk)
      call set_vtk_binary_format(.false., mvtk)
      do i = 0, maxPln, 1
!             if (EqualRealNos(t,0.0_DbKi) ) then
!                write(Filename,'(A,I4.4,A)') trim(p%OutFileVTKDir)//'/PlaneOutputsAtPlane_',i,'_Init.vtk'
!             else
!                write(Filename,'(A,I4.4,A,I9.9,A)') trim(p%OutFileVTKDir)//'PlaneOutputsAtPlane_',i,'_Time_',int(t*10),'.vtk'
!             endif
!             if ( vtk_new_ascii_file(trim(filename),'vel',mvtk) ) then
!                dx(1) = 0.0
!                dx(2) = p%dr
!                dx(3) = p%dr
!                call vtk_dataset_structured_points((/xd%p_plane(1,i),xd%p_plane(2,i)-dx*p%NumRadii, xd%p_plane(3,i)-dx*p%NumRadii /),dx,(/1,p%NumRadii*2-1,p%NumRadii*2-1/),mvtk)
!                call vtk_point_data_init(mvtk)
!                call vtk_point_data_scalar(xd%Vx_wake2(:,:,i),'Vx',mvtk)
!                call vtk_point_data_scalar(xd%Vy_wake2(:,:,i),'Vy',mvtk)
!                call vtk_point_data_scalar(xd%Vz_wake2(:,:,i),'Vz',mvtk)
!                call vtk_close_file(mvtk)
!             endif

         ! --- Output Plane "per time"
         write(Filename,'(A,I9.9,A,I4.4,A)') trim(p%OutFileVTKDir)// PathSep //trim(p%OutFileRoot)//'.WT'//trim(num2lstr(p%TurbNum))//'.PlaneAtTime_',int(t*100),'_Plane_',i,'.vtk'
         if ( vtk_new_ascii_file(trim(filename),'vel',mvtk) ) then
            dx(1) = 0.0
            dx(2) = p%dr
            dx(3) = p%dr
            x0(1) = xd%p_plane(1,i)
            x0(2) = xd%p_plane(2,i) - p%dr*p%NumRadii
            x0(3) = xd%p_plane(3,i) - p%dr*p%NumRadii
            call vtk_dataset_structured_points(x0, dx, (/1,p%NumRadii*2-1,p%NumRadii*2-1/),mvtk)
            call vtk_point_data_init(mvtk)
            call vtk_point_data_scalar(y%Vx_wake2(:,:,i),'Vx',mvtk) 
            call vtk_point_data_scalar(y%Vy_wake2(:,:,i),'Vy',mvtk) 
            call vtk_point_data_scalar(y%Vz_wake2(:,:,i),'Vz',mvtk) 
            call vtk_point_data_scalar(m%vt_amb2(:,:,i),'vt_amb2', mvtk) 
            call vtk_point_data_scalar(m%vt_shr2(:,:,i),'vt_shr2', mvtk) 
            call vtk_point_data_scalar(m%vt_tot2(:,:,i),'vt_tot2', mvtk) 

            if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
               call vtk_point_data_scalar(m%dvx_dy(:,:,i),'dvx_dy', mvtk) 
               call vtk_point_data_scalar(m%dvx_dz(:,:,i),'dvx_dz', mvtk) 
            endif
            if ( p%WAT ) then
               call vtk_point_data_scalar(y%WAT_k(:,:,i),'WAT_k', mvtk)
            endif             
            call vtk_close_file(mvtk)
         else
            call SetErrStat(ErrID_Fatal, '[INFO] Failed to write: '//trim(filename), errStat, errMsg, RoutineName)
         endif
      enddo ! loop on planes
   endif
   
end subroutine WD_WritePlaneOutputs


!----------------------------------------------------------------------------------------------------------------------------------
!> Tight coupling routine for solving for the residual of the constraint state equations
subroutine WD_CalcConstrStateResidual( Time, u, p, x, xd, z, OtherState, m, z_residual, errStat, errMsg )
   REAL(DbKi),                   INTENT(IN   )   :: Time        !< Current simulation time in seconds
   TYPE(WD_InputType),           INTENT(IN   )   :: u           !< Inputs at Time
   TYPE(WD_ParameterType),       INTENT(IN   )   :: p           !< Parameters
   TYPE(WD_ContinuousStateType), INTENT(IN   )   :: x           !< Continuous states at Time
   TYPE(WD_DiscreteStateType),   INTENT(IN   )   :: xd          !< Discrete states at Time
   TYPE(WD_ConstraintStateType), INTENT(IN   )   :: z           !< Constraint states at Time (possibly a guess)
   TYPE(WD_OtherStateType),      INTENT(IN   )   :: OtherState  !< Other states at Time
   TYPE(WD_MiscVarType),         INTENT(INOUT)   :: m           !< Misc/optimization variables
   TYPE(WD_ConstraintStateType), INTENT(INOUT)   :: Z_residual  !< Residual of the constraint state equations using
                                                                !!     the input values described above
   INTEGER(IntKi),               INTENT(  OUT)   :: errStat     !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT)   :: errMsg      !< Error message if errStat /= ErrID_None

      ! Local variables   
   !integer, parameter                            :: indx = 1  
   !integer(intKi)                                :: ErrStat2
   !character(ErrMsgLen)                          :: ErrMsg2
   !character(*), parameter                       :: RoutineName = 'WD_CalcConstrStateResidual'
   
   errStat = ErrID_None
   errMsg  = ""
end subroutine WD_CalcConstrStateResidual

subroutine InitStatesWithInputs(numPlanes, numRadii, u, p, xd, m, errStat, errMsg)
   integer(IntKi),               intent(in   )   :: numPlanes
   integer(IntKi),               intent(in   )   :: numRadii
   TYPE(WD_InputType),           intent(in   )   :: u           !< Inputs at Time
   TYPE(WD_ParameterType),       intent(in   )   :: p           !< Parameters
   TYPE(WD_DiscreteStateType),   intent(inout)   :: xd          !< Discrete states at Time
   type(WD_MiscVarType),         intent(inout)   :: m           !< Misc/optimization variables
   INTEGER(IntKi),               intent(  out)   :: errStat     !< Error status of the operation
   CHARACTER(*),                 intent(  out)   :: errMsg      !< Error message if errStat /= ErrID_None
   character(*), parameter                       :: RoutineName = 'InitStatesWithInputs'
   integer(IntKi) :: i
   integer(intKi)                               :: ErrStat2
   character(ErrMsgLen)                         :: ErrMsg2
   real(ReKi)     :: correction(3)
   real(ReKi)     :: dx          ! signed plane displacement along xhat_disk
   ! Note, all of these states will have been set to zero in the WD_Init routine

   ErrStat = ErrID_None
   ErrMsg = ""

   correction = 0.0_ReKi
   do i = 0, 1
      ! as in WD_UpdateStates: the distance is abs(dx); the signed dx gives the yaw correction and plane position
      dx = u%Vx_rel_disk*real(i,ReKi)*real(p%DT_low,ReKi)
      xd%x_plane     (i)   = abs(dx)
      xd%YawErr_filt (i)   = u%YawErr
      xd%psi_skew_filt     = u%psi_skew
      xd%chi_skew_filt     = u%chi_skew

      correction = correction + GetYawCorrection(u%YawErr, u%xhat_disk, dx, p,  errStat2, errMsg2)
      call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)   
      if (errStat >= AbortErrLev) then
         ! TEST: E3      
         return
      end if

      !correction = ( p%C_HWkDfl_x + p%C_HWkDfl_xY*u%YawErr )*xd%x_plane(i) + correctionA

      xd%p_plane   (:,i)      = u%p_hub(:) + dx*u%xhat_disk(:) + correction
      xd%xhat_plane(:,i)      = u%xhat_disk(:)
      xd%V_plane_filt(:,i)    = u%V_plane(:,i)
      xd%Vx_wind_disk_filt(i) = u%Vx_wind_disk
      xd%TI_amb_filt      (i) = u%TI_amb
      xd%D_rotor_filt     (i) = u%D_rotor
   end do

   xd%Vx_rel_disk_filt     = u%Vx_rel_disk    

   ! Initialze Ct_azavg_filt, Cq_azavg_filt, and Vx_wake; Vr_wake is already initialized to zero, so, we don't need to do that here.
   xd%Ct_azavg_filt (:) = u%Ct_azavg(:)
   xd%Cq_azavg_filt (:) = u%Cq_azavg(:)

   call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, xd%Vx_wake(:,0), m%Vt_wake, xd%D_rotor_filt(0), errStat, errMsg )
   xd%Vx_wake(:,1) = xd%Vx_wake(:,0)


   ! Initialize states for cartesian and curled wake formulations
   if (p%Mod_Wake == Mod_Wake_Cartesian .or. p%Mod_Wake == Mod_Wake_Curl) then
      ! Compute Vx(r)
      call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, m%Vx_polar(:), m%Vt_wake, xd%D_rotor_filt(0), errStat2, errMsg2 )
      call SetErrStat(ErrStat2, ErrMsg2, errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) return
      call Axisymmetric2CartesianVx(m%Vx_polar, p%r, p%y, p%z, xd%Vx_wake2(:,:,0))
      xd%Vy_wake2(:,:,0) = 0.0_ReKi
      xd%Vz_wake2(:,:,0) = 0.0_ReKi
      xd%Vx_wake2(:,:,1) = xd%Vx_wake2(:,:,0)
      xd%Vy_wake2(:,:,1) = xd%Vy_wake2(:,:,0)
      xd%Vz_wake2(:,:,1) = xd%Vz_wake2(:,:,0)
   endif

end subroutine InitStatesWithInputs
   
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine validates the inputs from the WakeDynamics input files.
SUBROUTINE ValidateInitInputData( DT_low, InitInp, InputFileData, errStat, errMsg )
   real(DbKi),               intent(in   )  :: DT_low                            !< requested simulation time step size (s)
   type(WD_InitInputType),   intent(in   )  :: InitInp                           !< Input data for initialization routine
   type(WD_InputFileType),   intent(in)     :: InputFileData                     !< All the data in the WakeDynamics input file
   integer(IntKi),           intent(out)    :: errStat                           !< Error status
   character(*),             intent(out)    :: errMsg                            !< Error message
   
      ! local variables
   character(*), parameter                  :: RoutineName = 'ValidateInitInputData'
   
   errStat = ErrID_None
   errMsg  = ""
   
   ! TODO: Talk to Bonnie about whether we want to convert <= or >= checks to EqualRealNos() .or. >  checks, etc.  GJH
   ! TEST: E13,
   !if (NumBl > MaxBl .or. NumBl < 1) call SetErrStat( ErrID_Fatal, 'Number of blades must be between 1 and '//trim(num2lstr(MaxBl))//'.', ErrSTat, errMsg, RoutineName )
   if (  DT_low                    <=  0.0)  call SetErrStat ( ErrID_Fatal, 'DT_low must be greater than zero.', errStat, errMsg, RoutineName )  
   if (  InputFileData%NumRadii    <   2  )  call SetErrStat ( ErrID_Fatal, 'Number of radii in the radial finite-difference grid must be greater than one.', ErrSTat, errMsg, RoutineName )
   if (  InputFileData%dr          <=  0.0)  call SetErrStat ( ErrID_Fatal, 'dr must be greater than zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%f_c         <=  0.0)  call SetErrStat ( ErrID_Fatal, 'f_c must be greater than or equal to zero.', errStat, errMsg, RoutineName ) 
   if ( (InputFileData%C_NearWake  <=  1.0)  .or. (InputFileData%C_NearWake  >= 2.5)) call SetErrStat ( ErrID_Fatal, 'C_NearWake must be greater than 1.0 and less than 2.5.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%k_vAmb      <   0.0)  call SetErrStat ( ErrID_Fatal, 'k_vAmb must be greater than or equal to zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%k_vShr      <   0.0)  call SetErrStat ( ErrID_Fatal, 'k_vShr must be greater than or equal to zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vAmb_DMin <   0.0)  call SetErrStat ( ErrID_Fatal, 'C_vAmb_DMin must be greater than or equal to zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vAmb_DMax <=  InputFileData%C_vAmb_DMin)  call SetErrStat ( ErrID_Fatal, 'C_vAmb_DMax must be greater than C_vAmb_DMin.', errStat, errMsg, RoutineName ) 
   if ( (InputFileData%C_vAmb_FMin <   0.0)  .or. (InputFileData%C_vAmb_FMin > 1.0) ) call SetErrStat ( ErrID_Fatal, 'C_vAmb_FMin must be greater than or equal to zero and less than or equal to 1.0.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vAmb_Exp  <=  0.0)  call SetErrStat ( ErrID_Fatal, 'C_vAmb_Exp must be greater than zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vShr_DMin <   0.0)  call SetErrStat ( ErrID_Fatal, 'C_vShr_DMin must be greater than or equal to zero.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vShr_DMax <=  InputFileData%C_vShr_DMin)  call SetErrStat ( ErrID_Fatal, 'C_vShr_DMax must be greater than C_vShr_DMin.', errStat, errMsg, RoutineName ) 
   if ( (InputFileData%C_vShr_FMin <   0.0)  .or. (InputFileData%C_vShr_FMin > 1.0) ) call SetErrStat ( ErrID_Fatal, 'C_vShr_FMin must be greater than or equal to zero and less than or equal to 1.0.', errStat, errMsg, RoutineName ) 
   if (  InputFileData%C_vShr_Exp  <=  0.0)  call SetErrStat ( ErrID_Fatal, 'C_vShr_Exp must be greater than zero.', errStat, errMsg, RoutineName ) 
   if (.not. ((InputFileData%Mod_WakeDiam == 1) .or. (InputFileData%Mod_WakeDiam == 2) .or. (InputFileData%Mod_WakeDiam == 3) .or. (InputFileData%Mod_WakeDiam == 4)) ) call SetErrStat ( ErrID_Fatal, 'Mod_WakeDiam must be equal to 1, 2, 3, or 4.', errStat, errMsg, RoutineName ) 
   if ( (.not. (InputFileData%Mod_WakeDiam == 1)) .and.( (InputFileData%C_WakeDiam <=   0.0)  .or. (InputFileData%C_WakeDiam >= 1.0)) ) call SetErrStat ( ErrID_Fatal, 'When Mod_WakeDiam is not equal to 1, then C_WakeDiam must be greater than zero and less than 1.0.', errStat, errMsg, RoutineName ) 
   
END SUBROUTINE ValidateInitInputData

end module WakeDynamics
