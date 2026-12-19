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
   use NWTC_FFTPACK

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

   public :: WD_TEST_Axi2Cart
   public :: WD_TEST_AddVelocityCurl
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
!> This subroutine solves the pentadiagonal linear system for x() using the PTRANS-I algorithm
subroutine PentadiagonalSolver(nr, a, b, c, d, e, f, x, errStat, errMsg)

   integer(IntKi),      intent(in   ) :: nr                 !< Number of points in the finite-difference grid
   real(ReKi),          intent(in   ) :: a(0:)              !< Second subdiagonal
   real(ReKi),          intent(in   ) :: b(0:)              !< First subdiagonal
   real(ReKi),          intent(in   ) :: c(0:)              !< Main diagonal
   real(ReKi),          intent(in   ) :: d(0:)              !< First superdiagonal
   real(ReKi),          intent(in   ) :: e(0:)              !< Second superdiagonal
   real(ReKi),          intent(in   ) :: f(0:)              !< Right-hand side
   real(ReKi),          intent(  out) :: x(0:)              !< Solution of the linear solve
   integer(IntKi),      intent(  out) :: errStat            !< Error status of the operation
   character(*),        intent(  out) :: errMsg             !< Error message if errStat /= ErrID_None

   real(ReKi)                         :: alpha(0:nr-1)
   real(ReKi)                         :: beta(0:nr-1)
   real(ReKi)                         :: gamma(0:nr-1)
   real(ReKi)                         :: mu(0:nr-1)
   real(ReKi)                         :: z(0:nr-1)
   real(ReKi)                         :: scale
   real(ReKi)                         :: pivotTol
   integer(IntKi)                     :: i
   character(*), parameter            :: RoutineName = 'PentadiagonalSolver'

   errStat = ErrID_None
   errMsg  = ''

   ! Assumes all arrays contain at least nr entries, indexed from 0 to nr-1.
   !
   ! The system is defined as:
   !
   !   a(i)*x(i-2) + b(i)*x(i-1) + c(i)*x(i)
   !                 + d(i)*x(i+1) + e(i)*x(i+2) = f(i)
   !
   ! Coefficients outside the matrix boundaries are zero.
   !
   ! PTRANS-I transformation followed by backward substitution.
   ! The input diagonals and right-hand side are not modified.

   if (nr < 1) then
      call SetErrStat(ErrID_Fatal, 'Pentadiagonal system must contain at least one equation.', &
                      errStat, errMsg, RoutineName)
      return
   end if

   ! Check the coefficient scale to detect numerically small pivots.

   scale = max(maxval(abs(a(0:nr-1))), maxval(abs(b(0:nr-1))), &
               maxval(abs(c(0:nr-1))), maxval(abs(d(0:nr-1))), &
               maxval(abs(e(0:nr-1))))

   if (scale == 0.0_ReKi) then
      call SetErrStat(ErrID_Fatal, 'Pentadiagonal matrix is identically zero.', &
                      errStat, errMsg, RoutineName)
      return
   end if

   pivotTol = 100.0_ReKi * epsilon(1.0_ReKi) * scale

   !...............................................................................................................................
   ! PTRANS-I: Transformation
   !...............................................................................................................................

   ! First equation.

   mu(0) = c(0)

   if (abs(mu(0)) <= pivotTol) then
      call SetErrStat(ErrID_Fatal, 'PTRANS-I failed: first pivot is zero or numerically small.', &
                      errStat, errMsg, RoutineName)
      return
   end if

   alpha(0) = d(0) / mu(0)
   beta(0)  = e(0) / mu(0)
   z(0)     = f(0) / mu(0)

   ! Second equation.

   if (nr >= 2) then

      gamma(1) = b(1)
      mu(1)    = c(1) - alpha(0)*gamma(1)

      if (abs(mu(1)) <= pivotTol) then
         call SetErrStat(ErrID_Fatal, 'PTRANS-I failed: second pivot is zero or numerically small.', &
                         errStat, errMsg, RoutineName)
         return
      end if

      alpha(1) = (d(1) - beta(0)*gamma(1)) / mu(1)
      beta(1)  = e(1) / mu(1)
      z(1)     = (f(1) - z(0)*gamma(1)) / mu(1)

   end if

   ! Remaining equations.

   do i = 2, nr-1

      gamma(i) = b(i) - alpha(i-2)*a(i)

      mu(i) = c(i) &
            - beta(i-2)*a(i) &
            - alpha(i-1)*gamma(i)

      if (abs(mu(i)) <= pivotTol) then
         call SetErrStat(ErrID_Fatal, 'PTRANS-I failed: a pivot is zero or numerically small.', &
                         errStat, errMsg, RoutineName)
         return
      end if

      alpha(i) = (d(i) - beta(i-1)*gamma(i)) / mu(i)
      beta(i)  = e(i) / mu(i)

      z(i) = (f(i) &
            - z(i-2)*a(i) &
            - z(i-1)*gamma(i)) / mu(i)

   end do

   !...............................................................................................................................
   ! PTRANS-I: Backward substitution
   !...............................................................................................................................

   x(nr-1) = z(nr-1)

   if (nr >= 2) then

      x(nr-2) = z(nr-2) - alpha(nr-2)*x(nr-1)

      do i = nr-3, 0, -1

         x(i) = z(i) &
              - alpha(i)*x(i+1) &
              - beta(i)*x(i+2)

      end do

   end if

end subroutine PentadiagonalSolver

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
   ! Parameters from input file
   p%NumScheme     = InitInp%InputFileData%NumScheme
   p%Cartesian     = InitInp%InputFileData%Cartesian
   p%Continuity    = InitInp%InputFileData%Continuity
   p%Swirl         = InitInp%InputFileData%Swirl
   p%Curl          = InitInp%InputFileData%Curl
   p%ShearVeer     = InitInp%InputFileData%ShearVeer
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
   call testContinuityGaussian()
   ! call testContinuityGaussianFFT() ask correct call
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

   if (p%ShearVeer) then
      allocate( u%SV_Slopes(6, 0:p%MaxNumPlanes-1), stat=errStat2);  if (Failed0('u%SV_Slopes.' )) return;
   endif
   

         
      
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
   xd%V_plane_filt        = 0.0_ReKi
   xd%Vx_wind_disk_filt   = 0.0_ReKi
   xd%TI_amb_filt         = 0.0_ReKi
   xd%D_rotor_filt        = 0.0_ReKi
   xd%Vx_rel_disk_filt    = 0.0_ReKi
   xd%Ct_azavg_filt       = 0.0_ReKi
   xd%Cq_azavg_filt       = 0.0_ReKi
   OtherState%firstPass   = .true.     
   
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
   if (.not. p%Cartesian) then
      allocate (   m%dvtdr  (0:p%NumRadii-1 ) , STAT=ErrStat2 );  if (Failed0('m%dvtdr.')) return;
      allocate (   m%vt_tot (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_tot.')) return;
      allocate (   m%vt_amb (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_amb.')) return;
      allocate (   m%vt_shr (0:p%NumRadii-1,0:p%MaxNumPlanes-1 ) , STAT=ErrStat2 );  if (Failed0('m%vt_shr.')) return;
   else ! Cartesian
      allocate (   m%nu_dvx_dy(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%nu_dvx_dy.')) return;
      allocate (   m%nu_dvx_dz(-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%nu_dvx_dz.')) return;
      allocate (   m%dnuvx_dy (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%dnuvx_dy.' )) return;
      allocate (   m%dnuvx_dz (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1), STAT=ErrStat2 );  if (Failed0('m%dnuvx_dz.' )) return;
      if (errStat /= ErrID_None) return
      m%nu_dvx_dy = 0.0_ReKi
      m%nu_dvx_dz = 0.0_ReKi
      m%dnuvx_dy  = 0.0_ReKi
      m%dnuvx_dz  = 0.0_ReKi
   endif


   allocate (    m%a(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%a.')) return;
   allocate (    m%b(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%b.')) return;
   allocate (    m%c(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%c.')) return;
   allocate (    m%d(0:p%NumRadii-1 ),        STAT=ErrStat2 );  if (Failed0('m%d.')) return;
   allocate (    m%r_wake(0:p%NumRadii-1 ),   STAT=ErrStat2 );  if (Failed0('m%r_wake.'  )) return;
   allocate (    m%Vx_high(0:p%NumRadii-1 ),  STAT=ErrStat2 );  if (Failed0('m%Vx_high.' )) return;
   allocate (    m%Vt_wake(0:p%NumRadii-1 ),  STAT=ErrStat2 );  if (Failed0('m%Vx_high.' )) return;
   allocate (    m%Vx_polar(0:p%NumRadii-1 ), STAT=ErrStat2 );  if (Failed0('m%Vx_polar.')) return;
   
   ! Allocated 3d but should be 2d
   allocate (   m%dnu_dy  (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%dnu_dy.')) return;
   allocate (   m%dnu_dz  (-p%NumRadii+1:p%NumRadii-1,-p%NumRadii+1:p%NumRadii-1,0:p%MaxNumPlanes-1), STAT=ErrStat2 );  if (Failed0('m%dnu_dz.')) return;

   m%Vx_polar = 0.0_ReKi
   m%Vt_wake = 0.0_ReKi

   ! same here, they can be assigned only if cartesian
   m%dnu_dy   = 0.0_ReKi
   m%dnu_dz   = 0.0_ReKi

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

subroutine testContinuityGaussianFFT()

   use NWTC_FFTPACK

   implicit none

   ! Grid parameters
   integer(IntKi), parameter :: nHalf = 30
   integer(IntKi), parameter :: Ny = 2*nHalf + 1
   integer(IntKi), parameter :: Nz = 2*nHalf + 1

   ! Physical parameters
   real(ReKi), parameter :: S0 = 1.0_ReKi
   real(ReKi), parameter :: sigma = 10.0_ReKi
   real(ReKi), parameter :: dx = 1.0_ReKi
   real(ReKi), parameter :: dy = 2.0_ReKi
   real(ReKi), parameter :: dz = 2.0_ReKi
   real(ReKi), parameter :: gamma_e = 0.5772156649015329_ReKi

   ! FFT dimensions: 2N x 2N, matching Python
   integer(IntKi), parameter :: NFFT1 = 2*Ny
   integer(IntKi), parameter :: NFFT2 = 2*Nz

   integer(IntKi) :: iy, iz
   integer(IntKi) :: dump_unit, ios
   integer(IntKi) :: ErrStat

   real(ReKi) :: y, z
   real(ReKi) :: r2, r
   real(ReKi) :: kernel
   real(ReKi) :: offset

   real(ReKi) :: error_rms, error_max, error_sum
   real(ReKi) :: source_error, phi_error

   real(ReKi), allocatable :: Vx_old(:,:), Vx_new(:,:)
   real(ReKi), allocatable :: source(:,:), source_exact(:,:)
   real(ReKi), allocatable :: phi_num(:,:), phi_exact(:,:)
   real(ReKi), allocatable :: y_ext(:), z_ext(:)

   ! FFTPACK workspace and arrays
   type(FFT2D_DataType) :: FFT_Data
   complex(SiKi), allocatable :: fft_source(:,:), fft_green(:,:)

   ! ---------------------------------------------------------------
   ! 1. Allocate and initialize arrays
   ! ---------------------------------------------------------------

   allocate(Vx_old(Ny,Nz), Vx_new(Ny,Nz))
   allocate(source(Ny,Nz), source_exact(Ny,Nz))
   allocate(phi_num(Ny,Nz), phi_exact(Ny,Nz))

   allocate(y_ext(NFFT1), z_ext(NFFT2))

   allocate(fft_source(NFFT1,NFFT2))
   allocate(fft_green(NFFT1,NFFT2))

   Vx_old = 0.0_ReKi
   Vx_new = 0.0_ReKi
   source = 0.0_ReKi
   source_exact = 0.0_ReKi
   phi_num = 0.0_ReKi
   phi_exact = 0.0_ReKi

   fft_source = cmplx(0.0_SiKi, 0.0_SiKi, kind=SiKi)
   fft_green  = cmplx(0.0_SiKi, 0.0_SiKi, kind=SiKi)

   ! ---------------------------------------------------------------
   ! 2. Generate Gaussian source
   ! ---------------------------------------------------------------

   do iz = 1,Nz
      do iy = 1,Ny

         y = real(iy-nHalf-1,ReKi)*dy
         z = real(iz-nHalf-1,ReKi)*dz

         source_exact(iy,iz) = S0*exp( &
            -(y**2+z**2)/(2.0_ReKi*sigma**2))

         Vx_old(iy,iz) = 0.0_ReKi
         Vx_new(iy,iz) = -dx*source_exact(iy,iz)

      enddo
   enddo

   source = -(Vx_new-Vx_old)/dx

   ! ---------------------------------------------------------------
   ! 3. Extend physical coordinates
   !    Reproduces Python extend_vector()
   ! ---------------------------------------------------------------

   do iy = 1,NFFT1
      y_ext(iy) = real(iy-Ny-1,ReKi)*dy
   enddo

   do iz = 1,NFFT2
      z_ext(iz) = real(iz-Nz-1,ReKi)*dz
   enddo

   ! ---------------------------------------------------------------
   ! 4. Embed source in top-left corner of padded array
   ! ---------------------------------------------------------------

   do iz = 1,Nz
      do iy = 1,Ny

         fft_source(iy,iz) = &
            cmplx(source(iy,iz), 0.0_SiKi, kind=SiKi)

      enddo
   enddo

   ! ---------------------------------------------------------------
   ! 5. Construct Green function on extended coordinates
   !    Reproduces Python Green_function()
   ! ---------------------------------------------------------------

   do iz = 1,NFFT2
      do iy = 1,NFFT1

         r2 = y_ext(iy)**2 + z_ext(iz)**2

         if (r2 > 0.0_ReKi) then
            kernel = log(sqrt(r2))/(2.0_ReKi*pi)
         else
            kernel = 0.0_ReKi
         endif

         fft_green(iy,iz) = &
            cmplx(kernel, 0.0_SiKi, kind=SiKi)

      enddo
   enddo

   ! ---------------------------------------------------------------
   ! 6. Initialize 2D complex FFT
   ! ---------------------------------------------------------------

   call InitCFFT2D(NFFT1, NFFT2, FFT_Data, &
                   NormalizeIn=.FALSE., ErrStat=ErrStat)

   if (ErrStat >= AbortErrLev) then
      print *, 'ERROR: Could not initialize 2D FFT.'
      goto 900
   endif

   ! ---------------------------------------------------------------
   ! 7. Forward FFT of source
   ! ---------------------------------------------------------------

   call ApplyCFFT2D_f(fft_source, FFT_Data, ErrStat=ErrStat)

   if (ErrStat >= AbortErrLev) then
      print *, 'ERROR: Forward FFT of source failed.'
      call ExitCFFT2D(FFT_Data)
      goto 900
   endif

   ! ---------------------------------------------------------------
   ! 8. Forward FFT of Green function
   ! ---------------------------------------------------------------

   call ApplyCFFT2D_f(fft_green, FFT_Data, ErrStat=ErrStat)

   if (ErrStat >= AbortErrLev) then
      print *, 'ERROR: Forward FFT of Green function failed.'
      call ExitCFFT2D(FFT_Data)
      goto 900
   endif

   ! ---------------------------------------------------------------
   ! 9. Multiply in frequency domain
   ! ---------------------------------------------------------------

   fft_source = fft_source*fft_green

   ! ---------------------------------------------------------------
   ! 10. Inverse FFT
   ! ---------------------------------------------------------------

   call ApplyCFFT2D(fft_source, FFT_Data, ErrStat=ErrStat)

   if (ErrStat >= AbortErrLev) then
      print *, 'ERROR: Inverse FFT failed.'
      call ExitCFFT2D(FFT_Data)
      goto 900
   endif

   call ExitCFFT2D(FFT_Data)

   ! ---------------------------------------------------------------
   ! 11. Extract numerical potential
   !     Python: phi_padded[-Ny:, -Nz:]
   ! ---------------------------------------------------------------

   do iz = 1,Nz
      do iy = 1,Ny

         phi_num(iy,iz) = &
            real(fft_source(NFFT1-Ny+iy, NFFT2-Nz+iz),ReKi) &
            * dy*dz / real(NFFT1*NFFT2,ReKi)

      enddo
   enddo

   ! ---------------------------------------------------------------
   ! 12. Analytical Gaussian potential
   ! ---------------------------------------------------------------

   do iz = 1,Nz
      do iy = 1,Ny

         y = real(iy-nHalf-1,ReKi)*dy
         z = real(iz-nHalf-1,ReKi)*dz

         r2 = y**2+z**2
         r = sqrt(r2)

         if (r2 > 0.0_ReKi) then

            phi_exact(iy,iz) = S0*sigma**2 * &
               (log(r)-0.5_ReKi*ei_negative( &
               r2/(2.0_ReKi*sigma**2)))

         else

            phi_exact(iy,iz) = 0.5_ReKi*S0*sigma**2 * &
               (log(2.0_ReKi*sigma**2)-gamma_e)

         endif

      enddo
   enddo

   ! ---------------------------------------------------------------
   ! 13. Remove arbitrary potential offset
   ! ---------------------------------------------------------------

   offset = sum(phi_num-phi_exact)/real(Ny*Nz,ReKi)

   ! ---------------------------------------------------------------
   ! 14. Calculate errors
   ! ---------------------------------------------------------------

   error_sum = 0.0_ReKi
   error_max = 0.0_ReKi

   do iz = 1,Nz
      do iy = 1,Ny

         phi_error = phi_num(iy,iz)-offset-phi_exact(iy,iz)

         error_sum = error_sum+phi_error**2
         error_max = max(error_max,abs(phi_error))

      enddo
   enddo

   error_rms = sqrt(error_sum/real(Ny*Nz,ReKi))

   ! ---------------------------------------------------------------
   ! 15. Write results
   ! ---------------------------------------------------------------

   open(newunit=dump_unit, &
        file='continuity_gaussian_test_FFT.txt', &
        status='replace',action='write',iostat=ios)

   if (ios == 0) then

      write(dump_unit,'(A)') &
         'iy iz y z source_analytical source_numerical source_error phi_numerical phi_analytical phi_error'

      do iz = 1,Nz
         do iy = 1,Ny

            y = real(iy-nHalf-1,ReKi)*dy
            z = real(iz-nHalf-1,ReKi)*dz

            source_error = source(iy,iz)-source_exact(iy,iz)
            phi_error = phi_num(iy,iz)-offset-phi_exact(iy,iz)

            write(dump_unit,'(2(I5,1X),8(ES16.8,1X))') &
               iy,iz,y,z,source_exact(iy,iz),source(iy,iz), &
               source_error,phi_num(iy,iz)-offset, &
               phi_exact(iy,iz),phi_error

         enddo
      enddo

      close(dump_unit)

   endif

   ! ---------------------------------------------------------------
   ! 16. Print summary
   ! ---------------------------------------------------------------

   print *, ' '
   print *, 'Gaussian continuity FFT test'
   print *, '--------------------------------------'
   print *, 'Grid:             ',Ny,' x ',Nz
   print *, 'FFT grid:         ',NFFT1,' x ',NFFT2
   print *, 'Source RMS error: ', &
      sqrt(sum((source-source_exact)**2)/real(Ny*Nz,ReKi))
   print *, 'Potential RMS:    ',error_rms
   print *, 'Potential max:    ',error_max
   print *, 'Potential offset: ',offset
   print *, 'Output: continuity_gaussian_test_FFT.txt'
   print *, '--------------------------------------'

   ! ---------------------------------------------------------------
   ! 17. Cleanup
   ! ---------------------------------------------------------------

900 continue

   deallocate(Vx_old,Vx_new)
   deallocate(source,source_exact)
   deallocate(phi_num,phi_exact)
   deallocate(y_ext,z_ext)
   deallocate(fft_source,fft_green)

end subroutine testContinuityGaussianFFT

subroutine testContinuityGaussian()

   implicit none

   ! Grid parameters
   integer(IntKi), parameter :: nHalf = 30
   integer(IntKi), parameter :: Ny = 2*nHalf + 1
   integer(IntKi), parameter :: Nz = 2*nHalf + 1

   ! Physical parameters
   real(ReKi), parameter :: pi = acos(-1.0_ReKi)
   real(ReKi), parameter :: S0 = 1.0_ReKi
   real(ReKi), parameter :: sigma = 10.0_ReKi
   real(ReKi), parameter :: dx = 1.0_ReKi
   real(ReKi), parameter :: dy = 2.0_ReKi
   real(ReKi), parameter :: dz = 2.0_ReKi
   real(ReKi), parameter :: gamma_e = 0.5772156649015329_ReKi

   ! Indices and file handling
   integer(IntKi) :: iy, iz, jy, jz
   integer(IntKi) :: dump_unit, ios

   ! Coordinates and convolution variables
   real(ReKi) :: y, z
   real(ReKi) :: dy_sep, dz_sep, r2, r
   real(ReKi) :: kernel
   real(ReKi) :: offset

   ! Error variables
   real(ReKi) :: error_rms
   real(ReKi) :: error_max
   real(ReKi) :: error_sum
   real(ReKi) :: source_error
   real(ReKi) :: phi_error

   ! Arrays
   real(ReKi), allocatable :: Vx_old(:,:)
   real(ReKi), allocatable :: Vx_new(:,:)
   real(ReKi), allocatable :: source(:,:)
   real(ReKi), allocatable :: source_exact(:,:)
   real(ReKi), allocatable :: phi_num(:,:)
   real(ReKi), allocatable :: phi_exact(:,:)

   allocate(Vx_old(Ny,Nz), Vx_new(Ny,Nz))
   allocate(source(Ny,Nz), source_exact(Ny,Nz))
   allocate(phi_num(Ny,Nz), phi_exact(Ny,Nz))

   Vx_old = 0.0_ReKi
   Vx_new = 0.0_ReKi
   source = 0.0_ReKi
   source_exact = 0.0_ReKi
   phi_num = 0.0_ReKi
   phi_exact = 0.0_ReKi

   ! ---------------------------------------------------------
   ! 1. Generate Gaussian source and Vx fields
   ! ---------------------------------------------------------

   do iz = 1, Nz
      do iy = 1, Ny

         y = real(iy-nHalf-1,ReKi)*dy
         z = real(iz-nHalf-1,ReKi)*dz

         source_exact(iy,iz) = S0 * exp( &
            -(y**2 + z**2)/(2.0_ReKi*sigma**2))

         Vx_old(iy,iz) = 0.0_ReKi
         Vx_new(iy,iz) = -dx*source_exact(iy,iz)

      enddo
   enddo

   ! Recover source using the same definition as the solver
   source = -(Vx_new - Vx_old)/dx

   ! ---------------------------------------------------------
   ! 2. Direct Green's-function convolution
   !
   ! phi(y,z) = integral G(y-y',z-z') S(y',z') dy' dz'
   !
   ! G(r) = log(r)/(2*pi)
   ! ---------------------------------------------------------

   do iz = 1, Nz
      do iy = 1, Ny

         phi_num(iy,iz) = 0.0_ReKi

         do jz = 1, Nz
            do jy = 1, Ny

               dy_sep = real(iy-jy,ReKi)*dy
               dz_sep = real(iz-jz,ReKi)*dz

               r2 = dy_sep**2 + dz_sep**2

               if (r2 > 0.0_ReKi) then

                  kernel = log(sqrt(r2))/(2.0_ReKi*pi)

                  phi_num(iy,iz) = phi_num(iy,iz) + &
                     kernel*source(jy,jz)*dy*dz

               endif

            enddo
         enddo

      enddo
   enddo

   ! ---------------------------------------------------------
   ! 3. Analytical Gaussian potential
   ! ---------------------------------------------------------

   do iz = 1, Nz
      do iy = 1, Ny

         y = real(iy-nHalf-1,ReKi)*dy
         z = real(iz-nHalf-1,ReKi)*dz

         r2 = y**2 + z**2
         r = sqrt(r2)

         if (r2 > 0.0_ReKi) then

            phi_exact(iy,iz) = S0*sigma**2 * ( &
               log(r) - 0.5_ReKi*ei_negative( &
               r2/(2.0_ReKi*sigma**2)))

         else

            phi_exact(iy,iz) = 0.5_ReKi*S0*sigma**2 * &
               (log(2.0_ReKi*sigma**2) - gamma_e)

         endif

      enddo
   enddo

   ! ---------------------------------------------------------
   ! 4. Remove arbitrary additive constant
   ! ---------------------------------------------------------

   offset = sum(phi_num - phi_exact)/real(Ny*Nz,ReKi)

   ! ---------------------------------------------------------
   ! 5. Calculate errors
   ! ---------------------------------------------------------

   error_sum = 0.0_ReKi
   error_max = 0.0_ReKi

   do iz = 1, Nz
      do iy = 1, Ny

         phi_error = phi_num(iy,iz) - offset - phi_exact(iy,iz)

         error_sum = error_sum + phi_error**2
         error_max = max(error_max,abs(phi_error))

      enddo
   enddo

   error_rms = sqrt(error_sum/real(Ny*Nz,ReKi))

   ! ---------------------------------------------------------
   ! 6. Dump results
   ! ---------------------------------------------------------

   open(newunit=dump_unit, &
        file='continuity_gaussian_test.txt', &
        status='replace', action='write', iostat=ios)

   if (ios == 0) then

      write(dump_unit,'(A)') &
         '# iy iz y z source_analytical source_numerical source_error '// &
         'phi_numerical phi_analytical phi_error'

      do iz = 1, Nz
         do iy = 1, Ny

            y = real(iy-nHalf-1,ReKi)*dy
            z = real(iz-nHalf-1,ReKi)*dz

            source_error = source(iy,iz)-source_exact(iy,iz)

            phi_error = phi_num(iy,iz)-offset-phi_exact(iy,iz)

            write(dump_unit,'(2(I6,1X),8(ES20.10,1X))') &
               iy, iz, y, z, &
               source_exact(iy,iz), source(iy,iz), source_error, &
               phi_num(iy,iz)-offset, phi_exact(iy,iz), phi_error

         enddo
      enddo

      close(dump_unit)

   else

      write(*,*) 'WARNING: Could not open continuity test dump. IOSTAT=',ios

   endif

   ! ---------------------------------------------------------
   ! 7. Print summary
   ! ---------------------------------------------------------

   write(*,*)
   write(*,*) '=========================================='
   write(*,*) '       GAUSSIAN CONVOLUTION TEST'
   write(*,*) '=========================================='
   write(*,*) 'Grid:              ', Ny, ' x ', Nz
   write(*,*) 'Grid spacing:      ', dy, dz
   write(*,*) 'Gaussian sigma:    ', sigma
   write(*,*) 'Source RMS error:  ', &
      sqrt(sum((source-source_exact)**2)/real(Ny*Nz,ReKi))
   write(*,*) 'Potential RMS error:', error_rms
   write(*,*) 'Potential max error:', error_max
   write(*,*) 'Dump: continuity_gaussian_test.txt'
   write(*,*) '=========================================='
   write(*,*)

   deallocate(Vx_old, Vx_new)
   deallocate(source, source_exact)
   deallocate(phi_num, phi_exact)
end subroutine testContinuityGaussian

   ! ---------------------------------------------------------
   ! Exponential integral Ei(-x), x > 0
   ! ---------------------------------------------------------

   function ei_negative(x) result(value)

      implicit none

      real(ReKi), intent(in) :: x
      real(ReKi) :: value
      real(ReKi) :: term, total, previous
      integer(IntKi) :: k
      REAL(ReKi), PARAMETER :: gamma_e = 0.5772156649015329_ReKi

      if (x <= 0.0_ReKi) then
         value = 0.0_ReKi
         return
      endif

      if (x <= 5.0_ReKi) then

         total = 0.0_ReKi
         term = 1.0_ReKi

         do k = 1, 500

            term = term*(-x)/real(k,ReKi)
            total = total + term/real(k,ReKi)

            if (abs(term/real(k,ReKi)) < &
                1.0e-14_ReKi*max(1.0_ReKi,abs(total))) exit

         enddo
         
         value = gamma_e + log(x) + total

      else

         total = 1.0_ReKi
         term = 1.0_ReKi

         do k = 1, 500

            previous = abs(term)
            term = term*(-real(k,ReKi)/x)

            if (abs(term) >= previous) exit

            total = total + term

            if (abs(term) < 1.0e-14_ReKi*abs(total)) exit

         enddo

         value = -exp(-x)*total/x

      endif

   end function ei_negative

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

         ! Initialize errStat
      errStat = ErrID_None
      errMsg  = ""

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

   errStat = ErrID_None
   errMsg  = ""
   
   if ( EqualRealNos(u%D_Rotor,0.0_ReKi) .or. u%D_Rotor < 0.0_ReKi ) then
      call Abort('Rotor diameter must be greater than zero.')
      return
   end if
   
      ! Check if we are fully initialized
   if ( OtherState%firstPass ) then
      call InitStatesWithInputs(p%MaxNumPlanes, p%NumRadii, u, p, xd, m, errStat2, errMsg2)
      OtherState%firstPass = .false.        
      if (failed()) return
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


   ! --- Compute eddy viscosity terms
   ! compute eddy-viscosity terms for all planes, NOTE: starting from maxPln+1 here
   do i = maxPln+1, 1, -1  
      lstar = WakeDiam( p%Mod_WakeDiam, p%numRadii, p%dr, p%r, xd%Vx_wake(:,i-1), xd%Vx_wind_disk_filt(i-1), xd%D_rotor_filt(i-1), p%C_WakeDiam) / 2.0_ReKi     

      Vx_wake_min = huge(ReKi)
      if (p%Cartesian) then
         Vx_wake_min = minval(xd%Vx_wake2(:,:,i-1))
      else
         do j = 0,p%NumRadii-1
            Vx_wake_min = min(Vx_wake_min, xd%Vx_wake(j,i-1))
         end do
      endif

      EddyTermA = EddyFilter(xd%x_plane(i-1),xd%D_rotor_filt(i-1), p%C_vAmb_DMin, p%C_vAmb_DMax, p%C_vAmb_FMin, p%C_vAmb_Exp) * p%k_vAmb * xd%TI_amb_filt(i-1) * xd%Vx_wind_disk_filt(i-1) * xd%D_rotor_filt(i-1)/2.0_ReKi
      EddyTermB = EddyFilter(xd%x_plane(i-1),xd%D_rotor_filt(i-1), p%C_vShr_DMin, p%C_vShr_DMax, p%C_vShr_FMin, p%C_vShr_Exp) * p%k_vShr
      vt_min    = abs(1.e-4_ReKi * xd%D_Rotor_filt(i-1) * xd%Vx_rel_disk_filt) ! Miminum eddy viscosity
      if (.not. p%Cartesian) then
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
      else 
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

   ! --- Update Vx and Vr or Vy, Vz
   if (p%Cartesian) then
      if ( p%NumScheme == NumScheme_FE ) then
         call updateVelocityCartesianFE()

      elseif ( p%NumScheme == NumScheme_FD ) then
         call updateVelocityCartesianFD()
      endif
   else
      ! --- Polar
      if ( p%NumScheme == NumScheme_FE ) then
         !call updateVelocityPolarFE()
         call Abort('Polar forward-Euler not implemented yet.'); return

      elseif ( p%NumScheme == NumScheme_FD ) then
         call updateVelocityPolarFD()
      endif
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
      dy_HWkDfl = GetYawCorrection(xd%YawErr_filt(i), xd%xhat_plane(:,i), dx, p, errStat2, errMsg2); if(failed()) return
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
      call Abort('The nacelle-yaw has rotated 180 degrees between time steps, i.e., the L2 norm of xd%xhat_plane(:,0)*p%filtParam + u%xhat_disk(:)*(1-p%filtParam) is zero.');
      return
   end if
   xd%xhat_plane     (:,0) =  xd%xhat_plane(:,0) / norm2_xhat_plane
   
   call filter_angles2(xd%psi_skew_filt, xd%chi_skew_filt, u%psi_skew, u%chi_skew, p%filtParam, p%oneMinusFiltParam)
   
   xd%YawErr_filt      (0) =  xd%YawErr_filt(0)*p%filtParam + u%YawErr  *p%oneMinusFiltParam
  
   if ( EqualRealNos(abs(xd%YawErr_filt(0)), pi/2) .or. abs(xd%YawErr_filt(0)) > pi/2 ) then
      ! TEST: E4
      call Abort('The time-filtered nacelle-yaw error has reached +/- pi/2.')
      return
   end if
   
   ! The function state-related arguments must be at time [n+1], so we must update YawErr_filt and xhat_plane before computing the deflection
   dx = 0.0_ReKi
   dy_HWkDfl = GetYawCorrection(xd%YawErr_filt(0), xd%xhat_plane(:,0), dx, p, errStat2, errMsg2); if(failed()) return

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
   if (.not. p%Cartesian) then
      ! --- Polar
      ! Compute wake deficit of first plane based on rotor loading, outputs: Vx_Wake, m
      call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, xd%Vx_wake(:,0), m%Vt_wake, xd%D_rotor_filt(0), errStat2, errMsg2 ); if(failed()) return
      m%Ct_avg =  get_Ctavg(p%r, xd%Ct_azavg_filt, xd%D_rotor_filt(0))

   else
      ! --- Cartesian
      ! Initialize the spanwise velocities to zero.
      ! Thses will be changed by AddSwirl and/or AddVelocityCurl
      xd%Vy_wake2(:,:,0) = 0._ReKi 
      xd%Vz_wake2(:,:,0) = 0._ReKi

      ! --- Compute Vx
      ! Compute Vx(r)
      call NearWakeCorrection( xd%Ct_azavg_filt, xd%Cq_azavg_filt, xd%Vx_rel_disk_filt, p, m, m%Vx_polar(:), m%Vt_wake, xd%D_rotor_filt(0), errStat2, errMsg2 ); if(failed()) return
      ! Convert to Cartesian
      call Axisymmetric2CartesianVx(m%Vx_polar, p%r, p%y, p%z, xd%Vx_wake2(:,:,0))
      call FilterVx(xd%Vx_wake2(:,:,0), p%FilterInit) ! don't filter if FilterInit is 0
      m%Ct_avg =  get_Ctavg(p%r, xd%Ct_azavg_filt, xd%D_rotor_filt(0))
      ! --- Add V/W from vorticies 
      if (p%Curl) then
         call AddVelocityCurl(xd%Vx_wind_disk_filt(0), xd%chi_skew_filt, p%NumVortices, xd%D_Rotor_filt(0)/2., &
                           xd%psi_skew_filt, p%y, p%z, m%Ct_avg, p%sigma_D, xd%Vy_wake2(:,:,0), xd%Vz_wake2(:,:,0), m%GammaCurl)

      endif
      ! --- Add Swirl
      if (p%Swirl) then
         call AddSwirl(p%r, m%Vt_wake, p%y, p%z, xd%Vy_wake2(:,:,0), xd%Vz_wake2(:,:,0))
      endif
   endif

   !Used for debugging: write(51,'(I5,100(1x,ES10.2E2))') n, xd%x_plane(n), xd%x_plane(n)/xd%D_rotor_filt(n), xd%Vx_wind_disk_filt(n) + xd%Vx_wake(:,n), xd%Vr_wake(:,n)    

   xd%NumPlanes = xd%NumPlanes + 1.0
   if ( NINT(xd%NumPlanes) > p%MaxNumPlanes ) then
      xd%NumPlanes = real(p%MaxNumPlanes,ReKi)
      call SetErrStat(ErrID_Warn, ' The number of wake planes of turbine '//trim(num2lstr(p%TurbNum))//' exceeded the allowed number ('//trim(num2lstr(p%MaxNumPlanes))//'). Excess plane(s) removed. ', errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) then
         call Cleanup()
         return
      end if
   end if
   if ( NINT(xd%NumPlanes) < 2 ) then
      ! Check just in case following implementation plan; however, this should never happen. Consider removing in the future.
      call Abort(' The number of wake planes of turbine '//trim(num2lstr(p%TurbNum))//' has dropped below 2. '); return
   end if

   maxPln = NINT(xd%NumPlanes) - 1

   do i=maxPln,0,-1

      ! if a plane is beyond the buffer, simply drop it and all following planes (it should only be the last plane that gets dropped)
      if ( xd%x_plane(i) > p%x_Buff ) then
         xd%NumPlanes = max( xd%NumPlanes - 1.0, 2.0 )   ! Plane indexing includes 0, hence the -1.0
         cycle
      endif

      ! If a plane overtakes another plane, merge the planes by averaging, then shift all remaining planes forward.
      if ( i+1 < NINT(xd%NumPlanes)) then    ! don't overstep bounds with i+1 indexing
         if (xd%x_plane(i) >= xd%x_plane(i+1) ) then

            call SetErrStat(ErrID_Warn, ' Turbine '//trim(num2lstr(p%TurbNum))//' wake plane '//trim(num2lstr(i))// &
                        ' (x_plane='//trim(num2lstr(xd%x_plane(i)))//') has overtaken wake plane '//trim(num2lstr(i+1))// &
                        ' (x_plane='//trim(num2lstr(xd%x_plane(i+1)))// &
                        '). Merging planes by averaging. Reduce f_c to prevent planes from passing each other. ', errStat, errMsg, RoutineName)
            if (errStat >= AbortErrLev) then
               call Cleanup()
               return
            end if

            ! Merge the i and i+1 plane by averaging them together
            xd%Vx_wind_disk_filt(i) = (xd%Vx_wind_disk_filt(i) + xd%Vx_wind_disk_filt(i+1)) / 2.0_ReKi
            xd%x_plane      (    i) = (xd%x_plane      (    i) + xd%x_plane      (    i+1)) / 2.0_ReKi
            xd%TI_amb_filt  (    i) = (xd%TI_amb_filt  (    i) + xd%TI_amb_filt  (    i+1)) / 2.0_ReKi
            xd%D_rotor_filt (    i) = (xd%D_rotor_filt (    i) + xd%D_rotor_filt (    i+1)) / 2.0_ReKi
            xd%YawErr_filt  (    i) = (xd%YawErr_filt  (    i) + xd%YawErr_filt  (    i+1)) / 2.0_ReKi
            xd%p_plane      (  :,i) = (xd%p_plane      (  :,i) + xd%p_plane      (  :,i+1)) / 2.0_ReKi
            xd%xhat_plane   (  :,i) = (xd%xhat_plane   (  :,i) + xd%xhat_plane   (  :,i+1)) / 2.0_ReKi
            xd%xhat_plane   (  :,i) =  xd%xhat_plane   (  :,i) / TwoNorm(xd%xhat_plane(  :,i))           ! renormalize
            xd%V_plane_filt (  :,i) = (xd%V_plane_filt (  :,i) + xd%V_plane_filt (  :,i+1)) / 2.0_ReKi
            xd%Vx_wake      (  :,i) = (xd%Vx_wake      (  :,i) + xd%Vx_wake      (  :,i+1)) / 2.0_ReKi
            xd%Vr_wake      (  :,i) = (xd%Vr_wake      (  :,i) + xd%Vr_wake      (  :,i+1)) / 2.0_ReKi
            xd%Vx_wake2     (:,:,i) = (xd%Vx_wake2     (:,:,i) + xd%Vx_wake2     (:,:,i+1)) / 2.0_ReKi
            xd%Vy_wake2     (:,:,i) = (xd%Vy_wake2     (:,:,i) + xd%Vy_wake2     (:,:,i+1)) / 2.0_ReKi
            xd%Vz_wake2     (:,:,i) = (xd%Vz_wake2     (:,:,i) + xd%Vz_wake2     (:,:,i+1)) / 2.0_ReKi

            ! Since i and i+1 planes are now merged effectively dropping a plane, shift all planes that follow forward
            do j = i+1,NINT(xd%NumPlanes)-2        ! NumPlanes includes 0 index plane, so last valid index is NumPlanes-1.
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

            ! Now that we shifted the planes up, remove the last one
            xd%NumPlanes = xd%NumPlanes - 1.0

         end if
      end if

   end do

   call CleanUp()
   
contains

   subroutine updateVelocityPolarFD()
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
            if ( p%Continuity ) then
               do j = 1,p%NumRadii-1
                  ! NOTE: xd%Vr_wake(0,:) was initialized to 0 and remains 0.
                  xd%Vr_wake(j,i) = real(  j-1,ReKi)*(  xd%Vr_wake(j-1,i)  )/real(j,ReKi) &
                  !  Vx_wake is for the                           [n+1]       ,      [n+1]        ,      [n]          , and    [n]        increments             
                                  - real(2*j-1,ReKi)*p%dr * (  xd%Vx_wake(j,i) + xd%Vx_wake(j-1,i) - xd%Vx_wake(j,i-1) - xd%Vx_wake(j-1,i-1)  ) / ( real(4*j,ReKi) * absdx )
               end do  
            end if ! Continuity
         end if
      end do ! i = maxPln, 1, -1
   end subroutine updateVelocityPolarFD

   !> 
   subroutine updateVelocityPolarFE()
      ! TODO (very low priority)
   end subroutine updateVelocityPolarFE




   !>
   subroutine updateVelocityCartesianFD()

      integer(intKi) :: iy, iz, i
      integer(intKi) :: II, JJ
      integer(intKi) :: N
      integer(intKi) :: info
      integer(intKi) :: iyMin, izMin
      integer(intKi) :: Ny, Nz
      integer(intKi) :: KL, KU, LDAB

      real(ReKi), allocatable :: AB(:,:), rhs(:)
      integer(IntKi), allocatable :: ipiv(:)
      real(ReKi), allocatable :: Vy_green(:,:), Vz_green(:,:)
      
      real(ReKi) :: a, b, c, d, e
      real(ReKi) :: rhs_term
      real(ReKi) :: advection
      real(ReKi) :: divTau
      real(ReKi) :: dy, dz
      real(ReKi) :: SyU, SzU, SyV, SzV, SyW, SzW
      real(ReKi) :: UU, VV, WW
      real(ReKi) :: xp

      ! Debug variables
      integer :: debug_unit
      integer :: ios
      integer(intKi) :: dbg_iy, dbg_iz, dbg_row, dbg_col

      integer, save :: debug_dump_count = 0
      integer, save :: debug_target_index = 1

      real(ReKi), save :: debug_elapsed_time = 0.0_ReKi
      real(ReKi), parameter :: debug_target_times(3) = &
         (/ 0.0_ReKi, 3.0_ReKi, 6.0_ReKi /)

      logical, save :: debug_capture_next = .FALSE.
      logical :: debug_this_call
      logical :: debug_dir_exists

      logical, save :: continuity_test_done = .false.

      ! First-frame unit test
      if (.not. continuity_test_done) then
         call testTransverseVelocityGreen()
         continuity_test_done = .true.
      endif

      Ny = 2*p%NumRadii - 1
      Nz = 2*p%NumRadii - 1
      N = Ny*Nz

      ! --------------------------------------------------
      ! BANDED MATRIX STORAGE
      ! --------------------------------------------------

      KL = Ny
      KU = Ny
      LDAB = 2*KL + KU + 1

      allocate(AB(LDAB,N))
      allocate(rhs(N))
      allocate(ipiv(N))
      allocate(Vy_green(-p%NumRadii+1:p%NumRadii-1, &
                  -p%NumRadii+1:p%NumRadii-1))

      allocate(Vz_green(-p%NumRadii+1:p%NumRadii-1, &
                        -p%NumRadii+1:p%NumRadii-1))

      Vy_green = 0.0_ReKi
      Vz_green = 0.0_ReKi
      ! --------------------------------------------------
      ! SELECT DEBUG CAPTURES
      ! --------------------------------------------------

      debug_this_call = .FALSE.

      if (debug_capture_next) then

         debug_this_call = .TRUE.
         debug_capture_next = .FALSE.
         debug_target_index = debug_target_index + 1

      else if (debug_target_index <= 3) then

         if (debug_elapsed_time >= debug_target_times(debug_target_index)) then

            debug_this_call = .TRUE.
            debug_capture_next = .TRUE.

         endif

      endif

      ! --------------------------------------------------
      ! OPEN DEBUG FILE
      ! --------------------------------------------------

      if (debug_this_call) then

         inquire(file='debug/.', exist=debug_dir_exists)

         if (.NOT. debug_dir_exists) then
            call execute_command_line('mkdir -p debug', exitstat=ios)

            if (ios /= 0) then
               print *, 'WARNING: Could not create debug directory.'
            endif
         endif

         if (debug_dump_count == 0) then
            open(newunit=debug_unit, file='debug/debug_dump.txt', &
               status='replace', action='write', iostat=ios)
         else
            open(newunit=debug_unit, file='debug/debug_dump.txt', &
               status='old', position='append', action='write', iostat=ios)
         endif

         if (ios /= 0) then
            print *, 'WARNING: Could not open debug/debug_dump.txt'
            debug_this_call = .FALSE.
         else

            write(debug_unit,*)
            write(debug_unit,*) '======================================'
            write(debug_unit,*) 'updateVelocityCartesianFD DEBUG DUMP'
            write(debug_unit,*) 'DEBUG CALL NUMBER: ', debug_dump_count + 1
            write(debug_unit,*) 'DEBUG ELAPSED TIME (s): ', debug_elapsed_time
            write(debug_unit,*) 'DEBUG TARGET INDEX: ', debug_target_index
            write(debug_unit,*) '======================================'

            write(debug_unit,*) 'maxPln = ', maxPln
            write(debug_unit,*) 'NumRadii = ', p%NumRadii
            write(debug_unit,*) 'Ny = ', Ny
            write(debug_unit,*) 'Nz = ', Nz
            write(debug_unit,*) 'N = ', N
            write(debug_unit,*) 'DT_low = ', p%DT_low
            write(debug_unit,*) 'dr = ', p%dr

         endif

      endif

      ! --------------------------------------------------
      ! ORIGINAL NUMERICAL CALCULATIONS
      ! --------------------------------------------------

      do i = maxPln, 1, -1

         dy = p%dr
         dz = p%dr

         dx = abs(dot_product(xd%xhat_plane(:,i-1), &
                              xd%V_plane_filt(:,i-1))*p%DT_low)

         xp = (xd%x_plane(i-1) + abs(dx))/u%D_rotor

         ! Initialize banded matrix
         AB = 0.0_ReKi

         ! Dirichlet BCs
         ! do II = 1, N
         !    AB(KL+KU+1,II) = 1.0_ReKi
         ! enddo

         rhs = 0.0_ReKi

         !=========================================================
         ! Homogeneous Neumann boundary conditions
         !=========================================================

         ! Lower y boundary: V(1,k) - V(2,k) = 0
         do iz = 1, Nz
            II = iz
            JJ = II + Ny

            AB(KL+KU+1,II) = 1.0_ReKi
            AB(KL+KU+1+II-JJ,JJ) = -1.0_ReKi
         enddo

         ! Upper y boundary: V(Ny,k) - V(Ny-1,k) = 0
         do iz = 1, Nz
            II = (Ny-1)*Ny + iz
            JJ = II - Ny

            AB(KL+KU+1,II) = 1.0_ReKi
            AB(KL+KU+1+II-JJ,JJ) = -1.0_ReKi
         enddo

         ! Lower z boundary: V(j,1) - V(j,2) = 0
         do iy = 1, Ny
            II = (iy-1)*Ny + 1
            JJ = II + 1

            AB(KL+KU+1,II) = 1.0_ReKi
            AB(KL+KU+1+II-JJ,JJ) = -1.0_ReKi
         enddo

         ! Upper z boundary: V(j,Nz) - V(j,Nz-1) = 0
         do iy = 1, Ny
            II = (iy-1)*Ny + Nz
            JJ = II - 1

            AB(KL+KU+1,II) = 1.0_ReKi
            AB(KL+KU+1+II-JJ,JJ) = -1.0_ReKi
         enddo

         if (allocated(u%SV_Slopes)) then
            SyU = u%SV_Slopes(1,i-1)
            SzU = u%SV_Slopes(2,i-1)
            SyV = u%SV_Slopes(3,i-1)
            SzV = u%SV_Slopes(4,i-1)
            SyW = u%SV_Slopes(5,i-1)
            SzW = u%SV_Slopes(6,i-1)
         else
            SyU = 0.0_ReKi
            SzU = 0.0_ReKi
            SyV = 0.0_ReKi
            SzV = 0.0_ReKi
            SyW = 0.0_ReKi
            SzW = 0.0_ReKi
         endif

         ! Dump plane inputs
         if (debug_this_call) then

            write(debug_unit,*)
            write(debug_unit,*) '======================================'
            write(debug_unit,*) 'PLANE i = ', i
            write(debug_unit,*) '======================================'

            write(debug_unit,*) 'dx = ', dx
            write(debug_unit,*) 'xp = ', xp
            write(debug_unit,*) 'dy = ', dy
            write(debug_unit,*) 'dz = ', dz

            write(debug_unit,*) 'SyU SzU SyV SzV SyW SzW'
            write(debug_unit,*) SyU, SzU, SyV, SzV, SyW, SzW

            write(debug_unit,*) 'Vx_wind_disk_filt = ', &
                                 xd%Vx_wind_disk_filt(i-1)

            write(debug_unit,*) 'xhat_plane = ', xd%xhat_plane(:,i-1)
            write(debug_unit,*) 'V_plane_filt = ', xd%V_plane_filt(:,i-1)

            write(debug_unit,*) '--- INPUT FIELD: vt_tot2 ---'
            do dbg_iz = lbound(m%vt_tot2,2), ubound(m%vt_tot2,2)
               do dbg_iy = lbound(m%vt_tot2,1), ubound(m%vt_tot2,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    m%vt_tot2(dbg_iy,dbg_iz,i-1)
               enddo
            enddo

         endif

         ! Calculate gradients
         call gradient_y(m%vt_tot2(:,:,i-1), p%dr, m%dnu_dy(:,:,i-1))
         call gradient_z(m%vt_tot2(:,:,i-1), p%dr, m%dnu_dz(:,:,i-1))

         if (debug_this_call) then

            write(debug_unit,*) '--- GRADIENT: dnu_dy ---'
            do dbg_iz = lbound(m%dnu_dy,2), ubound(m%dnu_dy,2)
               do dbg_iy = lbound(m%dnu_dy,1), ubound(m%dnu_dy,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    m%dnu_dy(dbg_iy,dbg_iz,i-1)
               enddo
            enddo

            write(debug_unit,*) '--- GRADIENT: dnu_dz ---'
            do dbg_iz = lbound(m%dnu_dz,2), ubound(m%dnu_dz,2)
               do dbg_iy = lbound(m%dnu_dz,1), ubound(m%dnu_dz,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    m%dnu_dz(dbg_iy,dbg_iz,i-1)
               enddo
            enddo

            write(debug_unit,*) '--- INPUT FIELD: Vx_wake2 ---'
            do dbg_iz = lbound(xd%Vx_wake2,2), ubound(xd%Vx_wake2,2)
               do dbg_iy = lbound(xd%Vx_wake2,1), ubound(xd%Vx_wake2,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    xd%Vx_wake2(dbg_iy,dbg_iz,i-1)
               enddo
            enddo

         endif

         ! Assemble A*V = rhs
         do iz = -p%NumRadii+2, p%NumRadii-2
            do iy = -p%NumRadii+2, p%NumRadii-2

               UU = xd%Vx_wind_disk_filt(i-1) + SyU*p%y(iy) + SzU*p%z(iz)
               VV = SyV*p%y(iy) + SzV*p%z(iz)
               WW = SyW*p%y(iy) + SzW*p%z(iz)

               iyMin = -p%NumRadii+1
               izMin = -p%NumRadii+1

               II = (iy - iyMin)*Ny + (iz - izMin) + 1

               
               a = -(1/(4*dy))*(VV + Vy_green(iy,iz)) &
                  + (1/(4*dy))*m%dnu_dy(iy,iz,i-1) &
                  - m%vt_tot2(iy,iz,i-1)/(2*dy**2)

               b = UU/dx + xd%Vx_wake2(iy,iz,i-1)/dx + m%vt_tot2(iy,iz,i-1)/(dy**2) &
                         + m%vt_tot2(iy,iz,i-1)/(dz**2)

               c = +(1/(4*dy))*(VV + Vy_green(iy,iz)) &
                  - (1/(4*dy))*m%dnu_dy(iy,iz,i-1) &
                  - m%vt_tot2(iy,iz,i-1)/(2*dy**2)

               d = -(1/(4*dz))*(WW + Vz_green(iy,iz)) &
                  + (1/(4*dz))*m%dnu_dz(iy,iz,i-1) &
                  - m%vt_tot2(iy,iz,i-1)/(2*dz**2)

               e = +(1/(4*dz))*(WW + Vz_green(iy,iz)) &
                  - (1/(4*dz))*m%dnu_dz(iy,iz,i-1) &
                  - m%vt_tot2(iy,iz,i-1)/(2*dz**2)

               advection = -(VV + Vy_green(iy,iz))*SyU &
                           -(WW + Vz_green(iy,iz))*SzU

               divTau = m%dnu_dy(iy,iz,i-1)*SyU &
                     + m%dnu_dz(iy,iz,i-1)*SzU

               rhs_term = ( &
                     ((1/(4*dy))*(VV + Vy_green(iy,iz)) &
                     - (1/(4*dy))*m%dnu_dy(iy,iz,i-1) &
                     + m%vt_tot2(iy,iz,i-1)/(2*dy**2)) &
                     * xd%Vx_wake2(iy-1,iz,i-1) + &

                     (UU/dx + xd%Vx_wake2(iy,iz,i-1)/dx  - m%vt_tot2(iy,iz,i-1)/(dy**2) &
                     - m%vt_tot2(iy,iz,i-1)/(dz**2)) &
                     * xd%Vx_wake2(iy,iz,i-1) + &

                     (-(1/(4*dy))*(VV + Vy_green(iy,iz)) &
                     + (1/(4*dy))*m%dnu_dy(iy,iz,i-1) &
                     + m%vt_tot2(iy,iz,i-1)/(2*dy**2)) &
                     * xd%Vx_wake2(iy+1,iz,i-1) + &

                     ((1/(4*dz))*(WW + Vz_green(iy,iz)) &
                     + (1/(4*dz))*m%dnu_dz(iy,iz,i-1) &
                     - m%vt_tot2(iy,iz,i-1)/(2*dz**2)) &
                     * xd%Vx_wake2(iy,iz-1,i-1) + &

                     (-(1/(4*dz))*(WW + Vz_green(iy,iz)) &
                     + (1/(4*dz))*m%dnu_dz(iy,iz,i-1) &
                     + m%vt_tot2(iy,iz,i-1)/(2*dz**2)) &
                     * xd%Vx_wake2(iy,iz+1,i-1) + &

                     advection + divTau )


               if (debug_this_call) then

                  write(debug_unit,*)
                  write(debug_unit,*) '--- GRID POINT ---'
                  write(debug_unit,*) 'iy iz = ', iy, iz
                  write(debug_unit,*) 'II = ', II

                  write(debug_unit,*) 'UU VV WW = ', UU, VV, WW
                  write(debug_unit,*) 'a b c d e = ', a, b, c, d, e
                  write(debug_unit,*) 'advection = ', advection
                  write(debug_unit,*) 'divTau = ', divTau
                  write(debug_unit,*) 'rhs_term = ', rhs_term

                  write(debug_unit,*) 'Vx_wake2 center = ', &
                                    xd%Vx_wake2(iy,iz,i-1)
                  write(debug_unit,*) 'Vx_wake2 iy-1 = ', &
                                    xd%Vx_wake2(iy-1,iz,i-1)
                  write(debug_unit,*) 'Vx_wake2 iy+1 = ', &
                                    xd%Vx_wake2(iy+1,iz,i-1)
                  write(debug_unit,*) 'Vx_wake2 iz-1 = ', &
                                    xd%Vx_wake2(iy,iz-1,i-1)
                  write(debug_unit,*) 'Vx_wake2 iz+1 = ', &
                                    xd%Vx_wake2(iy,iz+1,i-1)

               endif

               ! Store five stencil coefficients in LAPACK band format
               JJ = II - Ny
               AB(KL+KU+1+II-JJ,JJ) = a

               JJ = II
               AB(KL+KU+1+II-JJ,JJ) = b

               JJ = II + Ny
               AB(KL+KU+1+II-JJ,JJ) = c

               JJ = II - 1
               AB(KL+KU+1+II-JJ,JJ) = d

               JJ = II + 1
               AB(KL+KU+1+II-JJ,JJ) = e

               rhs(II) = rhs(II) + rhs_term

            enddo
         enddo

         ! Dump assembled banded matrix and RHS
         if (debug_this_call) then

            write(debug_unit,*)
            write(debug_unit,*) '======================================'
            write(debug_unit,*) 'BANDED MATRIX BEFORE SGBSV'
            write(debug_unit,*) 'ROW  COLUMN  VALUE'
            write(debug_unit,*) '======================================'

            do dbg_row = 1, N
               do dbg_col = max(1,dbg_row-KU), min(N,dbg_row+KL)

                  if (AB(KL+KU+1+dbg_row-dbg_col,dbg_col) /= 0.0_ReKi) then
                     write(debug_unit,'(I8,1X,I8,1X,ES24.16E3)') &
                        dbg_row, dbg_col, &
                        AB(KL+KU+1+dbg_row-dbg_col,dbg_col)
                  endif

               enddo
            enddo

            write(debug_unit,*) '--- RHS BEFORE SGBSV ---'
            do dbg_row = 1, N
               write(debug_unit,*) dbg_row, rhs(dbg_row)
            enddo

         endif

         ! Solve banded system
         call SGBSV(N,KL,KU,1,AB,LDAB,ipiv,rhs,N,info)

         if (debug_this_call) then

            write(debug_unit,*)
            write(debug_unit,*) '======================================'
            write(debug_unit,*) 'SGBSV RESULTS'
            write(debug_unit,*) '======================================'

            write(debug_unit,*) 'info = ', info

            write(debug_unit,*) '--- SOLUTION RHS ---'
            do dbg_row = 1, N
               write(debug_unit,*) dbg_row, rhs(dbg_row)
            enddo

         endif

         if (info /= 0) then
            call ProgAbort('updateVelocityCartesianFD: SGBSV failed.')
         endif

         ! Unstack solution
         do iz = -p%NumRadii+2, p%NumRadii-2
            do iy = -p%NumRadii+2, p%NumRadii-2

               II = (iy - iyMin)*Ny + (iz - izMin) + 1

               xd%Vx_wake2(iy,iz,i) = rhs(II)

            enddo
         enddo

         ! Calculate transverse wake velocities from the Vx change
         ! call solveTransverseVelocityGreen( &
         !    xd%Vx_wake2(:,:,i-1), &
         !    xd%Vx_wake2(:,:,i),   &
         !    dx, dy, dz,           &
         !    Vy_green, Vz_green)

                  if (debug_this_call) then

            write(debug_unit,*)
            write(debug_unit,*) '--- OUTPUT Vx_wake2 ---'

            do dbg_iz = lbound(xd%Vx_wake2,2), ubound(xd%Vx_wake2,2)
               do dbg_iy = lbound(xd%Vx_wake2,1), ubound(xd%Vx_wake2,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    xd%Vx_wake2(dbg_iy,dbg_iz,i)
               enddo
            enddo

            write(debug_unit,*)
            write(debug_unit,*) '--- OUTPUT Vy_green ---'

            do dbg_iz = lbound(Vy_green,2), ubound(Vy_green,2)
               do dbg_iy = lbound(Vy_green,1), ubound(Vy_green,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    Vy_green(dbg_iy,dbg_iz)
               enddo
            enddo

            write(debug_unit,*)
            write(debug_unit,*) '--- OUTPUT Vz_green ---'

            do dbg_iz = lbound(Vy_green,2), ubound(Vy_green,2)
               do dbg_iy = lbound(Vy_green,1), ubound(Vy_green,1)
                  write(debug_unit,*) dbg_iy, dbg_iz, &
                                    Vz_green(dbg_iy,dbg_iz)
               enddo
            enddo

         endif

      enddo

      ! --------------------------------------------------
      ! CLOSE DEBUG FILE AND UPDATE COUNTERS
      ! --------------------------------------------------

      if (debug_this_call) then

         write(debug_unit,*)
         write(debug_unit,*) 'END OF DEBUG CALL ', debug_dump_count + 1

         close(debug_unit)

         debug_dump_count = debug_dump_count + 1

      endif

      debug_elapsed_time = debug_elapsed_time + p%DT_low

      deallocate(AB, rhs, ipiv)

   end subroutine updateVelocityCartesianFD




   !> 
   ! ONly used with curl before
   subroutine updateVelocityCartesianFE()
      integer(intKi) :: iy,iz,i
      real(ReKi)  :: dx
      real(ReKi)  :: xp !< x position of the plane
      real(ReKi)  :: divTau  
      real(ReKi) :: SyU, SzU, SyV, SzV, SyW, SzW
      real(ReKi) :: UU, VV, WW
      divTau =0.0_ReKi

      ! This is the formulation of curled wake algorithm (Martinez et al WES 2019)
      ! The quantities in these loops are all at time [n], so we need to compute prior to updating the states to [n+1] (loop in reversed)
      do i = maxPln, 1, -1  

         ! Offload the slopes here
         if (allocated(u%SV_Slopes)) then
            SyU = u%SV_Slopes(1,i-1)
            SzU = u%SV_Slopes(2,i-1)
            SyV = u%SV_Slopes(3,i-1)
            SzV = u%SV_Slopes(4,i-1)
            SyW = u%SV_Slopes(5,i-1)
            SzW = u%SV_Slopes(6,i-1)
         else
            SyU = 0.0_ReKi
            SzU = 0.0_ReKi
            SyV = 0.0_ReKi
            SzV = 0.0_ReKi
            SyW = 0.0_ReKi
            SzW = 0.0_ReKi
         endif

         ! NOTE: we cannot use data at i here since positions of planes have not been updated yet
         dx = abs(dot_product(xd%xhat_plane(:,i-1),xd%V_plane_filt(:,i-1))*p%DT_low)
         
         !xp = xd%p_plane(1,i-1)/u%D_rotor ! Current plane downstream x position in D
         xp = (xd%x_plane(i-1) + abs(dx))/u%D_rotor 

         !---------------------------------------------------------------
         ! Gradients needed for expanded eddy-viscosity formulation
         !---------------------------------------------------------------
         
         m%nu_dvx_dy(:,:) = m%vt_tot2(:,:,i-1) * m%dvx_dy(:,:,i-1)
         m%nu_dvx_dz(:,:) = m%vt_tot2(:,:,i-1) * m%dvx_dz(:,:,i-1)
         call gradient_y(m%nu_dvx_dy, p%dr, m%dnuvx_dy )
         call gradient_z(m%nu_dvx_dz, p%dr, m%dnuvx_dz )

         ! d(nu)/dy and d(nu)/dz
         call gradient_y( m%vt_tot2(:,:,i-1), p%dr, m%dnu_dy(:,:,i-1) )
         call gradient_z( m%vt_tot2(:,:,i-1), p%dr, m%dnu_dz(:,:,i-1) )

         ! d²Vx/dy² and d²Vx/dz²
         ! call gradient_y( m%dvx_dy(:,:,i-1), p%dr, m%d2vx_dy2(:,:,i-1) )
         ! call gradient_z( m%dvx_dz(:,:,i-1), p%dr, m%d2vx_dz2(:,:,i-1) )

         ! Loop through all the points on the plane (y, z)
         do iz = -p%NumRadii+2, p%NumRadii-2
            do iy = -p%NumRadii+2, p%NumRadii-2
               !UU = U0 + SyU*y(iy) + SzU*z(iz)
               VV = SyV*p%y(iy) + SzV*p%z(iz) !p%y(iy)
               WW = SyW*p%y(iy) + SzW*p%z(iz)

               ! Eddy viscosity term

               divTau = m%dnuvx_dy(iy,iz) + m%dnuvx_dz(iy,iz) &
                  + m%dnu_dy(iy,iz,i-1) * SyU &
                  + m%dnu_dz(iy,iz,i-1) * SzU

               ! For documentation:
               ! divTau = &
               !   m%dnu_dy(iy,iz,i-1) * SyU                                    &
               !   + m%dnu_dy(iy,iz,i-1) * m%dvx_dy(iy,iz,i-1)                    &
               !   + m%vt_tot2(iy,iz,i-1) * m%d2vx_dy2(iy,iz,i-1)                 &
               !   + m%dnu_dz(iy,iz,i-1) * SzU                                    &
               !   + m%dnu_dz(iy,iz,i-1) * m%dvx_dz(iy,iz,i-1)                    &
               !   + m%vt_tot2(iy,iz,i-1) * m%d2vx_dz2(iy,iz,i-1)


                  ! implement compact one
               ! Update state of Vx
               xd%Vx_wake2(iy,iz,i) = xd%Vx_wake2(iy,iz,i-1) -  &
                      p%DT_low * ( & 
                                         ( (VV + xd%Vy_wake2(iy,iz,i-1)) * SyU + (VV + xd%Vy_wake2(iy,iz,i-1) ) * m%dvx_dy(iy,iz,i-1) + &
                                           (WW + xd%Vz_wake2(iy,iz,i-1)) * SZU + (WW + xd%Vz_wake2(iy,iz,i-1) ) * m%dvx_dz(iy,iz,i-1) &
                                         - divTau) &
                                         ) 
               ! Update state (decay) of Vy and Vz
               xd%Vy_wake2(iy,iz,i)  = xd%Vy_wake2(iy,iz,i-1) * exp( - p%k_VortexDecay * dx)
               xd%Vz_wake2(iy,iz,i)  = xd%Vz_wake2(iy,iz,i-1) * exp( - p%k_VortexDecay * dx)

            enddo ! iy
         enddo ! iz     
      enddo ! i, planes

   end subroutine updateVelocityCartesianFE


!----------------------------------------------------------------------------------------------------------------------------------
!> Calculates transverse wake velocities from continuity using the
!> two-dimensional free-space Green's function.
!>
!> The Poisson equation is:
!>     d2(phi)/dy2 + d2(phi)/dz2 = -(dVx/dx)
!>
!> The transverse velocities are:
!>     Vy = d(phi)/dy
!>     Vz = d(phi)/dz
!>
!> Uses direct convolution (no FFT).
!>
!> Inputs:
!>     Vx_old  - Axial velocity on the upstream plane
!>     Vx_new  - Axial velocity on the downstream plane
!>     dx      - Distance between axial planes
!>     dy      - Grid spacing in y
!>     dz      - Grid spacing in z
!>
!> Outputs:
!>     Vy      - Transverse velocity in y
!>     Vz      - Transverse velocity in z
!----------------------------------------------------------------------------------------------------------------------------------
subroutine solveTransverseVelocityGreen(Vx_old, Vx_new, dx, dy, dz, Vy, Vz)

   implicit none

   ! Inputs
   real(ReKi), intent(in) :: Vx_old(:,:)
   real(ReKi), intent(in) :: Vx_new(:,:)
   real(ReKi), intent(in) :: dx, dy, dz

   ! Outputs
   real(ReKi), intent(out) :: Vy(:,:), Vz(:,:)

   ! Local variables
   integer(IntKi) :: Ny, Nz
   integer(IntKi) :: iy, iz, jy, jz

   real(ReKi) :: pi
   real(ReKi) :: dy_sep, dz_sep
   real(ReKi) :: r2
   real(ReKi) :: source_value
   real(ReKi) :: kernel_factor

   real(ReKi), allocatable :: source(:,:)

   ! Grid dimensions
   Ny = size(Vx_old,1)
   Nz = size(Vx_old,2)

   ! Initialize outputs
   Vy = 0.0_ReKi
   Vz = 0.0_ReKi

   ! Check dimensions and grid spacing
   if (size(Vx_new,1) /= Ny .or. size(Vx_new,2) /= Nz) return
   if (size(Vy,1) /= Ny .or. size(Vy,2) /= Nz) return
   if (size(Vz,1) /= Ny .or. size(Vz,2) /= Nz) return
   if (dx <= 0.0_ReKi .or. dy <= 0.0_ReKi .or. dz <= 0.0_ReKi) return

   pi = acos(-1.0_ReKi)

   allocate(source(Ny,Nz))

   ! Continuity source term:
   !     S = -(dVx/dx)
   do iz = 1, Nz
      do iy = 1, Ny
         source(iy,iz) = -(Vx_new(iy,iz) - Vx_old(iy,iz)) / dx
      end do
   end do

   ! Direct convolution with the derivatives of the Green's function:
   !
   !     dG/dy = (1/(2*pi)) * (y-y') / ((y-y')**2 + (z-z')**2)
   !
   !     dG/dz = (1/(2*pi)) * (z-z') / ((y-y')**2 + (z-z')**2)
   !
   !     Vy = integral integral (dG/dy) * S * dy' * dz'
   !     Vz = integral integral (dG/dz) * S * dy' * dz'
   !
   ! The singular self-cell contribution is zero by symmetry.

   do iz = 1, Nz
      do iy = 1, Ny

         do jz = 1, Nz
            do jy = 1, Ny

               dy_sep = real(iy-jy,ReKi) * dy
               dz_sep = real(iz-jz,ReKi) * dz

               r2 = dy_sep*dy_sep + dz_sep*dz_sep

               if (r2 > 0.0_ReKi) then

                  source_value = source(jy,jz)

                  kernel_factor = source_value * dy * dz / (2.0_ReKi*pi*r2)

                  Vy(iy,iz) = Vy(iy,iz) + kernel_factor * dy_sep
                  Vz(iy,iz) = Vz(iy,iz) + kernel_factor * dz_sep

               end if

            end do
         end do

      end do
   end do

   deallocate(source)

end subroutine solveTransverseVelocityGreen


subroutine testTransverseVelocityGreen()

   implicit none

   integer(IntKi), parameter :: nr = 20
   integer(IntKi), parameter :: Ny = 2*nr - 1
   integer(IntKi), parameter :: Nz = 2*nr - 1

   integer(IntKi) :: iy, iz
   integer(IntKi) :: debug_unit
   integer(IntKi) :: ios

   real(ReKi), parameter :: Ly = 1.0_ReKi
   real(ReKi), parameter :: Lz = 1.0_ReKi
   real(ReKi), parameter :: A = 1.0_ReKi
   real(ReKi), parameter :: dx = 1.0_ReKi

   real(ReKi) :: dy, dz
   real(ReKi) :: y_coord, z_coord
   real(ReKi) :: Y_shift, Z_shift
   real(ReKi) :: pi
   real(ReKi) :: lap_phi

   real(ReKi), allocatable :: Vx_old(:,:), Vx_new(:,:)
   real(ReKi), allocatable :: Vy(:,:), Vz(:,:)

   pi = acos(-1.0_ReKi)

   dy = Ly / real(Ny-1,ReKi)
   dz = Lz / real(Nz-1,ReKi)

   allocate(Vx_old(Ny,Nz), Vx_new(Ny,Nz))
   allocate(Vy(Ny,Nz), Vz(Ny,Nz))

   Vx_old = 0.0_ReKi
   Vx_new = 0.0_ReKi

   ! -----------------------------------------------
   ! Generate the sin^2 test case
   ! -----------------------------------------------

   do iz = 1, Nz
      do iy = 1, Ny

         y_coord = -Ly/2.0_ReKi + real(iy-1,ReKi)*dy
         z_coord = -Lz/2.0_ReKi + real(iz-1,ReKi)*dz

         Y_shift = y_coord + Ly/2.0_ReKi
         Z_shift = z_coord + Lz/2.0_ReKi

         lap_phi = &
            -2.0_ReKi*pi**2*A * &
            (sin(pi*Y_shift/Ly)**2 - cos(pi*Y_shift/Ly)**2) * &
            sin(pi*Z_shift/Lz)**2 / Ly**2 &
            -2.0_ReKi*pi**2*A * &
            (sin(pi*Z_shift/Lz)**2 - cos(pi*Z_shift/Lz)**2) * &
            sin(pi*Y_shift/Ly)**2 / Lz**2

         ! Your solver defines source = -(Vx_new - Vx_old)/dx
         Vx_new(iy,iz) = -dx*lap_phi

      enddo
   enddo

   ! -----------------------------------------------
   ! Run continuity solver
   ! -----------------------------------------------

   call solveTransverseVelocityGreen( &
      Vx_old, Vx_new, dx, dy, dz, Vy, Vz)

   ! -----------------------------------------------
   ! Dump inputs and outputs
   ! -----------------------------------------------

   open(newunit=debug_unit, file='debug/continuity_debug.txt', &
        status='replace', action='write', iostat=ios)

   if (ios /= 0) then
      print *, 'ERROR: Could not open continuity_debug.txt'
      deallocate(Vx_old, Vx_new, Vy, Vz)
      return
   endif

   write(debug_unit,*) 'TRANSVERSE VELOCITY GREEN SOLVER TEST'
   write(debug_unit,*) 'Ny, Nz = ', Ny, Nz
   write(debug_unit,*) 'dx, dy, dz = ', dx, dy, dz

   write(debug_unit,*)
   write(debug_unit,*) '--- Vx_old ---'
   do iz = 1, Nz
      do iy = 1, Ny
         write(debug_unit,*) iy, iz, Vx_old(iy,iz)
      enddo
   enddo

   write(debug_unit,*)
   write(debug_unit,*) '--- Vx_new ---'
   do iz = 1, Nz
      do iy = 1, Ny
         write(debug_unit,*) iy, iz, Vx_new(iy,iz)
      enddo
   enddo

   write(debug_unit,*)
   write(debug_unit,*) '--- Vy ---'
   do iz = 1, Nz
      do iy = 1, Ny
         write(debug_unit,*) iy, iz, Vy(iy,iz)
      enddo
   enddo

   write(debug_unit,*)
   write(debug_unit,*) '--- Vz ---'
   do iz = 1, Nz
      do iy = 1, Ny
         write(debug_unit,*) iy, iz, Vz(iy,iz)
      enddo
   enddo

   close(debug_unit)

   print *, 'Continuity test completed.'
   print *, 'Results written to continuity_debug.txt'

   deallocate(Vx_old, Vx_new, Vy, Vz)

end subroutine testTransverseVelocityGreen


   subroutine Abort(Message)
      character(len=*), intent(in) :: Message
      call SetErrStat( ErrID_Fatal, Message, errStat, errMsg, 'WD_UpdateStates')
      call CleanUp()
   end subroutine Abort

   logical function Failed()
      call SetErrStat(errStat2, errMsg2, errStat, errMsg, 'WD_UpdateStates') 
      Failed =  errStat >= AbortErrLev
      if (Failed) call CleanUp()
   end function Failed

   subroutine CleanUp()
   end subroutine CleanUp
   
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

!> Test the curled wake velocity curl function
subroutine WD_TEST_AddVelocityCurl()
  
   real(ReKi) :: Vy_curl(2,2)=0.0_ReKi
   real(ReKi) :: Vz_curl(2,2)=0.0_ReKi
   real(ReKi) :: y(2)=(/ 0., 2./)
   real(ReKi) :: z(2)=(/-1.,1./)
   real(ReKi) :: Gamma0

   call AddVelocityCurl(Vx=10., yaw_angle=0.1, nVortex=100, R=63., psi_skew=0.2, &
      y=y, z=z, Ct_avg=0.7, sigma_d=0.2, Vy_curl=Vy_curl, Vz_curl=Vz_curl, Gamma0=Gamma0)

   if (abs(Vy_curl(1,1)+0.217109)>1e-4) then
      print*,'Test fail for vy'
      !STOP
   endif
   if (abs(Vz_curl(2,2)+4.459746e-2)>1e-4) then
      print*,'>>> Test fail for vz'
      !STOP
   endif
end subroutine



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

subroutine WD_TEST_Axi2Cart()
   real(ReKi) :: r(4)=(/0.,1.,2.,3./)
!    real(ReKi) :: y(4)=(/-1.,0.,1.5,2./)
!    real(ReKi) :: z(5)=(/-2.5,-1.5,0.,1.5,2./)
   real(ReKi) :: y(4)=(/0.,1. ,1.5, 2./)
   real(ReKi) :: z(5)=(/0.,0.5,1. ,1.5,2./)
   real(ReKi) :: Vr_axi(4)
   real(ReKi) :: Vx_axi(4)
   real(ReKi) :: Vx(4,5)=0.0_ReKi
   real(ReKi) :: Vy(4,5)=0.0_ReKi
   real(ReKi) :: Vz(4,5)=0.0_ReKi
   integer :: i,j 
   real(ReKi) :: Vr, r_tmp
   Vr_axi=4._ReKi*r
   Vx_axi=3._ReKi*r
   call Axisymmetric2CartesianVel(Vx_axi, Vr_axi, r, y, z, Vx, Vy, Vz)

   do i = 1,size(y)
      do j = 1,size(z)
         r_tmp = sqrt(y(i)**2+z(j)**2)
         Vr    = sqrt(Vy(i,j)**2 + Vz(i,j)**2)
         if (abs(Vr-4*r_tmp)>1e-3) then
            print*,'>>Error Axi2Cart Vr',Vr,4*r_tmp
            STOP
         endif
         if (abs(Vx(i,j)-3*r_tmp)>1e-3) then
            print*,'>>Error Axi2Cart Vx',Vx(i,j),3*r_tmp
            STOP
         endif
      enddo
   enddo
end subroutine 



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

   ! --- Linearly decay wake deficits in the buffer region based on distance
   do i = 0,maxPln
      if ( xd%x_plane(i) > p%x_full ) then
          ! Note: Clamp to zero just in case, but all wake planes that propagated past x_buff should have been removed.
          ScBuff = max( ( p%x_buff - xd%x_plane(i) ) / p%d_buff , 0.0 )
          y%Vx_wake(:,i) = y%Vx_wake(:,i) * ScBuff
          y%Vr_wake(:,i) = y%Vr_wake(:,i) * ScBuff
      end if
   end do

   ! --- Velocity deficits on Cartesian grid
   if (.not. p%Cartesian) then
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
   else 
      do i = 0, maxPln
         y%Vx_wake2(:,:,i) = xd%Vx_wake2(:,:,i)
         y%Vy_wake2(:,:,i) = xd%Vy_wake2(:,:,i)
         y%Vz_wake2(:,:,i) = xd%Vz_wake2(:,:,i)
      enddo
   endif 

   ! --- WAT - Compute k_mt and add turbulence
   if ( p%WAT ) then
      call Calc_k_WAT()
   end if

contains
   subroutine Calc_k_WAT()
      integer(intKi) :: i, iy, iz
      real(ReKi)     :: C, S, dvdr, dvdtheta_r, R, r_tmp
      real(ReKi)     :: x_over_D, U0, k_Def, k_Grad
      character(1024):: tmpStr
      logical, parameter :: verbose =.False.

      ! Sone on the Cartesian grid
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

            if ( p%Cartesian ) then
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
