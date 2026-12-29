!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2015-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of Ambient Wind and Array Effects model for FAST.Farm.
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
!>  AWAE is a time-domain module for modeling Ambient Wind and Array Effects of one or more horizontal-axis wind turbines.
module AWAE

   use NWTC_Library
   use AWAE_Types
   use AWAE_IO
   use AWAE_vtk
   use InflowWind
   use IfW_FlowField
   use KdTree

#ifdef _OPENMP
   use OMP_LIB
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
#endif
#ifdef FF_TIMING_PRINTS
   use AWAE_Timings
#endif

   implicit none

   private


   ! ..... Public Subroutines ...................................................................................................

   public :: AWAE_Init                           ! Initialization routine
   public :: WakePlaneOutOfDomain                ! Wake-plane domain-exit check and kick velocity (public for unit testing)
   public :: ComputeReadMask                     ! Low-res cells to read for partial AMReX reads (public for unit testing)
   public :: OutPtStencil                        ! Low-res cells sampled by a wind-velocity output point (public for unit testing)
   public :: interp_planes_2_point               ! Wake volumes of a turbine containing a point (public for unit testing)
   public :: AWAE_End                            ! Ending routine (includes clean up)
   public :: AWAE_UpdateStates                   ! Loose coupling routine for solving for constraint states, integrating
                                               !   continuous states, and updating discrete states
   public :: AWAE_CalcOutput                     ! Routine for computing outputs
   public :: AWAE_CalcConstrStateResidual        ! Tight coupling routine for returning the constraint state residual
#ifdef FF_TIMING_PRINTS
   ! exposing the AWAE_timings module public subroutines for use in FAST.Farm
   public :: AWAE_ResetTiming                    ! Reset compile-time timing accumulators
   public :: AWAE_GetTimingData                  ! Retrieve compile-time timing accumulators
   public :: AWAE_DrainTimingData                ! Retrieve and reset compile-time timing accumulators
   public :: AWAE_SetTimingStage                 ! Set timing label prefix used by AWAE_CalcOutput timing
   public :: AWAE_MaxTimingEntries
   public :: AWAE_WallTime
   public :: AWAE_AddTiming
   public :: AWAE_AddStageTiming
#endif


      ! Unit testing routines
   public :: AWAE_TEST_Init_BadData
   public :: AWAE_TEST_Init_GoodData
   public :: AWAE_TEST_CalcOutput
   public :: AWAE_TEST_Interp2D

   contains


!----------------------------------------------------------------------------------------------------------------------------------
!> Extract a 2D slice from a 3D vector field `V` at the requested physical coordinate `s` along the slice-normal axis.
!! The slice orientation is selected by `sliceType` (XYSlice, YZSlice, or XZSlice). The location `s` (in meters) is
!! converted to grid units using the grid origin `s0` and spacing `ds`, the two bracketing grid planes are identified,
!! and the output `slice` is filled by linear interpolation between them. If `s` coincides with the last grid index,
!! the upper bracketing index is clamped so no out-of-bounds access occurs.
subroutine ExtractSlice( sliceType, s, s0, szs, sz1, sz2, ds,  V, slice)

   integer(IntKi),      intent(in   ) :: sliceType  !< Type of slice: XYSlice, YZSlice, XZSlice
   real(ReKi),          intent(in   ) :: s          !< data value in meters of the interpolatan
   real(ReKi),          intent(in   ) :: s0         !< origin value in meters of the interpolatan
   integer(IntKi),      intent(in   ) :: szs
   integer(IntKi),      intent(in   ) :: sz1        !< 1st dimension of slice
   integer(IntKi),      intent(in   ) :: sz2        !< 2nd dimension of slice
   real(ReKi),          intent(in   ) :: ds
   real(SiKi),          intent(in   ) :: V(:,0:,0:,0:)
   real(SiKi),          intent(inout) :: slice(:,0:,0:)

   integer(IntKi)   :: s_grid0,s_grid1,i,j
   real(SiKi)       :: s_grid, sd


      ! s is in meters but all the s_grid variables are in the grid units so that we can index into the grid arrays properly
      ! NOTE: The grid coordinates run from 0 to sz-1

   s_grid  = real((s-s0)/ds,SiKi)

      ! Lower bounds of grid cell in interpolation direction
   s_grid0 = floor(s_grid)

      ! Upper bounds of grid cell in interpolation direction
   s_grid1 = s_grid0 + 1

      ! fractional distance of requested slice from lower cell bounds in the range [0-1]
   sd = (s_grid-real(s_grid0,SiKi))

   if (s_grid0 == (szs-1)) s_grid1 = s_grid0  ! Handle case where s0 is the last index in the grid, in this case sd = 0.0, so the 2nd term in the interpolation will not contribute

   do j = 0,sz2-1
      do i = 0,sz1-1
         select case (sliceType)
         case (XYSlice)
            slice(:,i,j) = V(:,i,j,s_grid0)*(1.0_SiKi-sd) + V(:,i,j,s_grid1)*sd
         case (YZSlice)
            slice(:,i,j) = V(:,s_grid0,i,j)*(1.0_SiKi-sd) + V(:,s_grid1,i,j)*sd
         case (XZSlice)
            slice(:,i,j) = V(:,i,s_grid0,j)*(1.0_SiKi-sd) + V(:,i,s_grid1,j)*sd
         end select
      end do
   end do

end subroutine ExtractSlice
!----------------------------------------------------------------------------------------------------------------------------------
!> Precompute, for every pair of adjacent wake planes (np, np+1) of every turbine, the geometric quantities that
!! describe the relative orientation of the two planes. For each pair, this routine evaluates the cosine and sine of
!! the angle between the plane normals `u%xhat_plane(:,np,nt)` and `u%xhat_plane(:,np+1,nt)` and uses them, together
!! with the offset between the plane centers `u%p_plane`, to determine whether the planes are (numerically) parallel.
!! When they are not parallel, the routine computes and caches in the misc-var struct `m` the perpendicular distances
!! from each plane center to the line of intersection of the two planes (`r_s`, `r_e`), the in-plane unit vectors
!! pointing from that intersection line toward each plane center (`rhat_s`, `rhat_e`), and the closest points on the
!! intersection line to each plane center (`pvec_cs`, `pvec_ce`). The boolean `m%parallelFlag(np,nt)` records the
!! parallel/non-parallel decision. These cached quantities are reused downstream (e.g., in `interp_planes_2_point`) to
!! interpolate the wake-plane center and orientation between adjacent skewed wake planes.
subroutine ComputeLocals(n, u, p, y, m, errStat, errMsg)
   integer(IntKi),                 intent(in   )  :: n           !< Current simulation time increment (zero-based)
   type(AWAE_InputType),           intent(in   )  :: u           !< Inputs at Time t
   type(AWAE_ParameterType),       intent(in   )  :: p           !< Parameters
   type(AWAE_OutputType),          intent(inout)  :: y           !< Outputs computed at t (Input only so that mesh connectivity information does not have to be recalculated)
   type(AWAE_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
   integer(IntKi),                 intent(  out)  :: errStat     !< Error status of the operation
   character(*),                   intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

   integer(IntKi)      :: nt, np, maxPln
   real(ReKi)          :: cosTerm, sinTerm, dp(3), rmax

   errStat = 0
   errMsg  = ""

   rmax = p%y(p%NumRadii-1) 
   do nt = 1,p%NumTurbines
      maxPln = NINT(u%NumPlanes(nt))-2
      do np = 0, maxPln
         cosTerm = dot_product(u%xhat_plane(:,np+1,nt),u%xhat_plane(:,np,nt))
         if (EqualRealNos(cosTerm, 1.0_ReKi)) then
            sinTerm = 0.0_ReKi
         else
            sinTerm = sqrt(1.0_ReKi - cosTerm**2)
         end if

         dp      = u%p_plane(:,np+1,nt) - u%p_plane(:,np,nt)
         m%r_e(np,nt) = abs( dot_product( u%xhat_plane(:,np  ,nt), dp ) )
         m%r_s(np,nt) = abs( dot_product( u%xhat_plane(:,np+1,nt), dp ) )

         if (   sinTerm > ( max( m%r_e(np,nt), m%r_s(np,nt) ) / ( 100.0_ReKi*rmax ) ) ) then
            m%parallelFlag(np,nt) = .false.
            m%r_e(np,nt) = m%r_e(np,nt) / sinTerm
            m%r_s(np,nt) = m%r_s(np,nt) / sinTerm
            m%rhat_s(:,np,nt) = (u%xhat_plane(:,np,nt)*cosTerm - u%xhat_plane(:,np+1,nt)        ) / sinTerm
            m%rhat_e(:,np,nt) = (u%xhat_plane(:,np,nt)         - u%xhat_plane(:,np+1,nt)*cosTerm) / sinTerm
            m%pvec_cs(:,np,nt) = u%p_plane(:,np  ,nt) - m%r_s(np,nt)*m%rhat_s(:,np,nt)
            m%pvec_ce(:,np,nt) = u%p_plane(:,np+1,nt) - m%r_e(np,nt)*m%rhat_e(:,np,nt)
         else
            m%parallelFlag(np,nt) = .true.
         end if

      end do

   end do


end subroutine ComputeLocals
!----------------------------------------------------------------------------------------------------------------------------------
!> This function calculates jinc(x) = J_1(2*Pi*x)/x
real(ReKi) function jinc ( x )

   real(ReKi),      intent(in   ) :: x

   if ( EqualRealNos(x,0.0_ReKi) ) then
      jinc = Pi
   else
      ! NOTE: the Bessel function must be evaluated in R8Ki for the LLVM Flang compiler.  It maps
      !       single-precision BESSEL_JN to libm jnf, which is not available on all platforms
      !       (e.g. macOS).  R8Ki is used with all compilers so results do not depend on the compiler.
      jinc = REAL( BESSEL_JN( 1, REAL(TwoPi*x,R8Ki) ) / REAL(x,R8Ki), ReKi )
   end if

end function jinc


!> Interpolate values at grid point based on surrounding planes (if surrounded by planes)
!! Compute velocity, k_WAT, and store surrounding plane orientation
!! Orientations from plane to inertial for each wake, shape: 3x3xnWake
!!  R_p2i = [xphat|i^t  yphat|i^t  zphat|i^t]
subroutine interp_planes_2_point(u, p, m, GridP, iWT, maxPln, & 
   iw, wk_R_p2i, wk_V, wk_WAT_k, start_plane, end_plane)
   type(AWAE_InputType),     intent(in   ) :: u           !< Inputs at Time t
   type(AWAE_ParameterType), intent(in   ) :: p           !< Parameters
   type(AWAE_MiscVarType),   intent(in   ) :: m           !< Misc/optimization variables
   integer(IntKi),           intent(in   ) :: iWT
   integer(IntKi),           intent(in   ) :: maxPln 
   real(ReKi),               intent(in   ) :: GridP(3)       !< grid point, 3 x nFlat
   integer(IntKi),           intent(inout) :: iw             !< Cumulative index on number of wakes intersecting at that point
   real(ReKi),               intent(inout) :: wk_R_p2i(:,:,:)!< Orientations from plane to inertial for each wake, shape: 3x3xnWake
   real(ReKi),               intent(inout) :: wk_V(:,:)      !< Wake velocity from each overlapping wake,  shape: 3xnWake
   real(ReKi),               intent(inout) :: wk_WAT_k(:)   !< WAT scaling factors for all wakes (for overlap),  shape: nWake
   integer(IntKi), optional, intent(in)    :: start_plane    !< Start plane index for interpolation
   integer(IntKi), optional, intent(in)    :: end_plane      !< End plane index for interpolation

   ! Local
   real(ReKi)     :: x_end_plane
   real(ReKi)     :: x_start_plane
   real(ReKi)     :: p_tmp_plane(3)
   real(ReKi)     :: r_vec_plane(3)
   integer(IntKi) :: np, np1, sp, ep
   real(ReKi)     :: delta, deltad
   real(ReKi)     :: tmp_vec(3)
   real(ReKi)     :: xHat_plane(3), yHat_plane(3), zHat_plane(3)
   real(ReKi)     :: y_tmp_plane
   real(ReKi)     :: z_tmp_plane

   if (present(start_plane)) then
      sp = start_plane
   else
      sp = 0
   end if
   if (present(end_plane)) then
      ep = end_plane - 1
   else
      ep = maxPln
   end if

   !x_end_plane = dot_product(u%xhat_plane(:,0,iWT), (GridP(:) - u%p_plane(:,0,iWT)) )
   x_end_plane =  u%xhat_plane(1,sp,iWT) * (GridP(1) - u%p_plane(1,sp,iWT)) &
               +  u%xhat_plane(2,sp,iWT) * (GridP(2) - u%p_plane(2,sp,iWT)) &
               +  u%xhat_plane(3,sp,iWT) * (GridP(3) - u%p_plane(3,sp,iWT)) 

   do np = sp, ep
      np1 = np + 1
      ! Construct the endcaps of the current wake plane volume
      x_start_plane = x_end_plane
      !x_end_plane = dot_product(u%xhat_plane(:,np1,iWT), (GridP(:) - u%p_plane(:,np1,iWT)) )
      x_end_plane = u%xhat_plane(1,np1,iWT) * (GridP(1) - u%p_plane(1,np1,iWT)) &
                  + u%xhat_plane(2,np1,iWT) * (GridP(2) - u%p_plane(2,np1,iWT)) &
                  + u%xhat_plane(3,np1,iWT) * (GridP(3) - u%p_plane(3,np1,iWT)) 

      ! test if the point is within the end caps of the wake volume
      if ((x_start_plane * x_end_plane) < 0.0_ReKi) then

         ! Plane interpolation factor
         if ( EqualRealNos( x_start_plane, x_end_plane ) ) then
            delta = 0.5_ReKi
         else
            delta = x_start_plane / ( x_start_plane - x_end_plane )
         end if
         deltad = (1.0_ReKi - delta)

         ! Interpolate x_hat, plane normal at grid point 
         if ( m%parallelFlag(np,iWT) ) then
            p_tmp_plane = delta*u%p_plane(:,np+1,iWT) + deltad*u%p_plane(:,np,iWT)
         else
            tmp_vec     = delta*m%rhat_e(:,np,iWT)  + deltad*m%rhat_s(:,np,iWT)
            p_tmp_plane = delta*m%pvec_ce(:,np,iWT) + deltad*m%pvec_cs(:,np,iWT) + ( delta*m%r_e(np,iWT) + deltad*m%r_s(np,iWT) )* tmp_vec / TwoNorm(tmp_vec)
         end if

         ! Vector between current grid and plane position
         r_vec_plane = GridP(:) - p_tmp_plane

         ! Interpolate x_hat
         xHat_plane(1:3) = delta*u%xhat_plane(:,np1,iWT) + deltad*u%xhat_plane(:,np,iWT)
         xHat_plane(1:3) = xHat_plane(:) / TwoNorm(xHat_plane(:))
         ! Construct y_hat, orthogonal to x_hat when its z component is neglected (in a projected horizontal plane)
         yHat_plane(1:3) = (/ -xHat_plane(2), xHat_plane(1), 0.0_ReKi  /)
         yHat_plane(1:3) = yHat_plane / TwoNorm(yHat_plane)
         ! Construct z_hat
         zHat_plane(1)   = -xHat_plane(1)*xHat_plane(3)
         zHat_plane(2)   = -xHat_plane(2)*xHat_plane(3)
         zHat_plane(3)   =  xHat_plane(1)*xHat_plane(1) + xHat_plane(2)*xHat_plane(2) 
         zHat_plane(1:3) =  zHat_plane / TwoNorm(zHat_plane)

         ! Point positions in plane, y = yhat . (p-p_plane), z = zhat . (p-p_plane) 
         y_tmp_plane =  yHat_plane(1)*r_vec_plane(1) + yHat_plane(2)*r_vec_plane(2) + yHat_plane(3)*r_vec_plane(3)
         z_tmp_plane =  zHat_plane(1)*r_vec_plane(1) + zHat_plane(2)*r_vec_plane(2) + zHat_plane(3)*r_vec_plane(3)

         ! test if the point is within finite-difference grid (and there is room left to store another wake)
         if ( (abs(y_tmp_plane) <= p%y(p%numRadii-1)).and.(abs(z_tmp_plane) <= p%z(p%numRadii-1)) .and. iw < size(wk_V,2) ) then 
            ! Increment number of wakes contributing to current grid point
            iw = iw + 1

            ! Store unit vectors for projection
            wk_R_p2i(:,1,iw) = xHat_plane
            wk_R_p2i(:,2,iw) = yHat_plane
            wk_R_p2i(:,3,iw) = zHat_plane

            ! Velocity at point (y,z) by 2d interpolation in plane, and interpolations between planes (delta)
            wk_V(1,iw) = delta *interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vx_wake(:,:,np1,iWT)) &
                           + deltad*interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vx_wake(:,:,np, iWT))
            wk_V(2,iw) = delta *interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vy_wake(:,:,np1,iWT)) &
                           + deltad*interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vy_wake(:,:,np, iWT))
            wk_V(3,iw) = delta *interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vz_wake(:,:,np1,iWT)) &
                           + deltad*interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%Vz_wake(:,:,np, iWT))

            ! WAT scaling factor
            if (p%WAT_Enabled) then
               wk_WAT_k(iw) = delta *interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%WAT_k(:,:,np1,iWT)) &
                                + deltad*interp2d((/y_tmp_plane, z_tmp_plane/), p%y, p%z, u%WAT_k(:,:,np, iWT))
            endif

         end if  ! if the point is within radial finite-difference grid

         ! Keep searching: wake planes may pass one another (they are no longer merged when one overtakes another inside
         ! the domain), and a wake may fold back over its own path, so more than one wake volume of this turbine can
         ! contain the point. Each one that does is stored as a separate wake and combined with the others by
         ! mergeWakeVel, like overlapping wakes of different turbines. A volume whose endcaps bracket the point but whose
         ! footprint misses it contributes nothing and must not hide a later volume that does contain the point.

      end if  ! if the point is within the endcaps of the wake volume
   end do     ! np = 0, p%NumPlanes-2

end subroutine interp_planes_2_point

!> 
subroutine mergeWakeVel(n_wake, wk_V, wk_R_p2i, V_qs)
   integer(IntKi), intent(in ) :: n_wake          !< Total number of wakes crossing at a given point
   real(ReKi)    , intent(in ) :: wk_V(:,:)       !< Velocity for each wake crossing at a given point,   shape: 3xnWake
   real(ReKi)    , intent(in ) :: wk_R_p2i(:,:,:) !< Orientations from plane to inertial for each wake, shape: 3x3xnWake
   real(SiKi)    , intent(out) :: V_qs(3)         !< Merged quasi-steady wake deficit, after wake-intersection averaging (without WAT)
   ! Local
   real(ReKi) :: V_wake(3)          ! Wake velocity vector from a given plane
   real(ReKi) :: xhatBar(3)         !< plane x normal (in inertial coordinates) averaged over all wakes
   real(ReKi) :: xhatBar_norm
   real(ReKi) :: Vx_term
   real(SiKi) :: Vx_sum2            ! Squared sum of all quasi-steady x-components of wakes, oriented along their respective normal
   real(SiKi) :: V_sum(3)           ! Sum of all wake deficit components
   real(ReKi) :: Vax_qs(3)          ! Axial     quasi-steady wake, after wake-intersection averaging (without WAT)
   real(ReKi) :: Vtv_qs(3)          ! Transvere quasi-steady wake, after wake-intersection averaging (without WAT)
   integer    :: iw

   ! --- Average xhat over overlapping wakes
   xhatBar(:) = 0.0_ReKi
   do iw=1,n_wake
      !weighted xhat:        Vx|p         * xHat_plane|i
      xhatBar = xhatBar + abs(wk_V(1,iw)) * wk_R_p2i(:,1,iw)
   enddo
   ! Normalize xhatBar to unit vector
   xhatBar_norm = sqrt(xhatBar(1)*xhatBar(1)+ xhatBar(2)*xhatBar(2)+ xhatBar(3)*xhatBar(3))
   if ( EqualRealNos(xhatBar_norm, 0.0_ReKi) ) then
      xhatBar = 0.0_ReKi
   else
      xhatBar = xhatBar / xhatBar_norm
   end if

   ! -- Compute average contributions - Quasi steady wake
   ! - sqrt[ sum (e_x. V)^2 ] e_x  ! Axial (sqrt-avg)
   ! + sum [(I-e_x.e_x^T). V ]     ! Radial (sum)
   Vx_sum2   = 0.0_ReKi
   V_sum     = 0.0_ReKi
   do iw = 1,n_wake
      ! Transform V_wake from plane coordinate to inertial
      V_wake  = wk_V(1,iw) * wk_R_p2i(:,1,iw) + wk_V(2,iw) * wk_R_p2i(:,2,iw) + wk_V(3,iw) * wk_R_p2i(:,3,iw) 
      V_sum   = V_sum   + V_wake
      Vx_term = dot_product( xhatBar, V_wake )
      Vx_sum2 = Vx_sum2 + Vx_term*Vx_term
   end do
   ! [I - XX']V = V - (V dot X)X
   Vtv_qs = V_sum - dot_product(V_sum, xhatBar)*xhatBar
   Vax_qs = - xhatBar*sqrt(Vx_sum2)
   V_qs = real(Vax_qs + Vtv_qs, SiKi)
end subroutine mergeWakeVel

!> 
subroutine mergeWakeWAT_k(n_wake, wk_WAT_k, WAT_k)
   integer(IntKi), intent(in ) :: n_wake      !< Total number of wakes crossing at a given point
   real(ReKi)    , intent(in ) :: wk_WAT_k(:) !< value of k for each wake crossing at a given point,   shape: 3xnWake
   real(ReKi)    , intent(out) :: WAT_k       !< Merged WAT_k
   integer :: iw
   WAT_k = 0.0_ReKi
   do iw = 1,n_wake
      WAT_k = WAT_k + wk_WAT_k(iw)*wk_WAT_k(iw)
   enddo
   WAT_k = sqrt(WAT_k)
end subroutine mergeWakeWAT_k

! Update K-d Tree with current wake point locations from all turbines
subroutine CalcWakePointTurbineGridInteractions(p, m, u)

   type(AWAE_ParameterType), intent(in   )  :: p           !< Parameters
   type(AWAE_MiscVarType),   intent(inout)  :: m           !< Misc/optimization variables
   type(AWAE_InputType),     intent(in   )  :: u           !< Inputs at Time t

   real(ReKi)     :: WakePointSep   ! Distance between adjacent wake points
   real(ReKi)     :: MaxWakeRadius  ! maximum wake radius
   real(ReKi)     :: search_radius  ! radius to search for wakes interacting with grid
   integer(IntKi) :: n_wake_found
   integer(IntKi) :: t_src, c_dst, t_dst, i_wp
   integer(IntKi) :: i, j, k

   ! Maximum wake radius for interaction
   MaxWakeRadius = p%y(p%NumRadii-1)

   !----------------------------------------------------------------------------
   ! Update K-d Tree with current wake point locations from all turbines
   !----------------------------------------------------------------------------

   ! Initialize the maximum wake point separation to zero
   m%MaxWakePointSep = 0.0_ReKi

   ! Initialize the point counter
   k = 0

   ! Loop through the turbines in the farm
   do i = 1, p%NumTurbines

      ! Loop through the plane indices
      do j = 0, nint(u%NumPlanes(i)) - 1

         ! Increment point counter
         k = k + 1

         ! Copy point location (X,Y only) into array of points
         m%AllPlanePoints(:, k) = u%p_plane(:2, j, i)

         ! Copy plane and turbine indices into array
         m%KdTPointData(:, k) = [j, i]

         ! Calculate distance from current wake point to previous wake point
         ! Update maximum wake point separation
         if (j > 0) then
            WakePointSep = norm2(u%p_plane(:, j, i) - u%p_plane(:, j-1, i))
            m%MaxWakePointSep = max(m%MaxWakePointSep, WakePointSep)
         end if
      end do
   end do

   ! Update K-d Tree with new wake point locations
   call kdtree_update(m%KdT, m%AllPlanePoints(:,1:k))

   !----------------------------------------------------------------------------
   ! Populate start/end plane indices for each source turbine that
   ! interact with each low-resolution grid destination chunk
   !----------------------------------------------------------------------------

   ! Initialize start/end plane indices by turbine and chunk to invalid value
   m%iPlaneTurbChunk = -1

   ! Initialize array of flags that indicate if a chunk has any wake influence
   m%LowResChunkHasWake = .false.

   ! Loop through low res-grid chunks
   do c_dst = 1, size(p%LowRes%WakeChunks)

      ! Radius to search for wakes interacting with grid
      ! max of (grid radius + max wake radius) or half of max wake point separation
      search_radius = max(p%LowRes%WakeChunks(c_dst)%Radius + MaxWakeRadius, &
                          m%MaxWakePointSep/2.0_ReKi)

      ! Get indices of wake centers within search radius
      call kdtree_points_in_radius(m%KdT, p%LowRes%WakeChunks(c_dst)%Center, &
                                   search_radius, m%KdTResults, n_wake_found)

      ! If no wake points found within search radius, continue to next turbine
      if (n_wake_found == 0) cycle

      ! Set flag that wake was found in this chunk
      m%LowResChunkHasWake(c_dst) = .true.

      ! Loop through the wake points found, and group first/last point by turbine
      do i = 1, n_wake_found

         ! Get the source turbine index for this wake plane point
         t_src = m%KdTPointData(2, m%KdTResults(i))

         ! Get the plane index of the wake point
         i_wp = m%KdTPointData(1, m%KdTResults(i))

         ! If no start or end plane previously set for this turbine, set both
         ! Otherwise, if plane index is above or below current bounds, update bounds
         if (m%iPlaneTurbChunk(1, t_src, c_dst) == -1) then
            m%iPlaneTurbChunk(:, t_src, c_dst) = i_wp
         else
            if (i_wp < m%iPlaneTurbChunk(1, t_src, c_dst)) m%iPlaneTurbChunk(1, t_src, c_dst) = i_wp
            if (i_wp > m%iPlaneTurbChunk(2, t_src, c_dst)) m%iPlaneTurbChunk(2, t_src, c_dst) = i_wp
         end if
      end do

      ! Loop through start and end planes by turbine and expand by one plane if applicable
      do t_src = 1, p%NumTurbines

         ! Skip turbines with no planes in this grid
         if (m%iPlaneTurbChunk(1, t_src, c_dst) == -1) cycle

         ! Include the plane before the first or clamp to first plane
         m%iPlaneTurbChunk(1, t_src, c_dst) = max(0, m%iPlaneTurbChunk(1, t_src, c_dst) - 1)

         ! Include the plane after the last or clamp to last plane
         m%iPlaneTurbChunk(2, t_src, c_dst) = min(nint(u%NumPlanes(t_src)) - 1, m%iPlaneTurbChunk(2, t_src, c_dst) + 1)
      end do
   end do

   !----------------------------------------------------------------------------
   ! Populate start/end plane indices for each source turbine that
   ! interact with each destination turbine for the high-resolution grid
   !----------------------------------------------------------------------------

   ! Initialize start/end plane indices by turbine to invalid value
   m%iPlaneTurbTurb = -1

   ! Loop through destination turbines
   do t_dst = 1, p%NumTurbines

      ! Radius to search for wakes interacting with grid
      ! max of (grid radius + max wake radius) or half of max wake point separation
      search_radius = max((p%HighRes(t_dst)%Radius + MaxWakeRadius), &
                           m%MaxWakePointSep/2.0_ReKi)

      ! Get indices of wake centers within search radius
      call kdtree_points_in_radius(m%KdT, p%HighRes(t_dst)%Center, search_radius, m%KdTResults, n_wake_found)

      ! If no wake points found within search radius, continue to next turbine
      if (n_wake_found == 0) cycle

      ! Loop through the wake points found, and group first/last point by turbine
      do i = 1, n_wake_found

         ! Get the source turbine index for this wake plane point
         t_src = m%KdTPointData(2, m%KdTResults(i))

         ! If this plane belongs to the destination turbine, skip it
         if (t_dst == t_src) cycle

         ! Get the plane index of the wake point
         j = m%KdTPointData(1, m%KdTResults(i))

         ! If no start or end plane previously set for this turbine, set for both
         if (m%iPlaneTurbTurb(1, t_src, t_dst) == -1) then
            m%iPlaneTurbTurb(:, t_src, t_dst) = j
         else
            ! Otherwise, if plane index is above or below current bounds, update bounds
            if (j < m%iPlaneTurbTurb(1, t_src, t_dst)) m%iPlaneTurbTurb(1, t_src, t_dst) = j
            if (j > m%iPlaneTurbTurb(2, t_src, t_dst)) m%iPlaneTurbTurb(2, t_src, t_dst) = j
         end if
      end do

      ! Loop through start and end planes by turbine and expand by one plane if applicable
      do t_src = 1, p%NumTurbines

         ! Skip turbines with no planes in this grid
         if (m%iPlaneTurbTurb(1, t_src, t_dst) == -1) cycle

         ! Include the plane before the first or clamp to first plane
         m%iPlaneTurbTurb(1, t_src, t_dst) = max(0, m%iPlaneTurbTurb(1, t_src, t_dst) - 1)

         ! Include the plane after the last or clamp to last plane
         m%iPlaneTurbTurb(2, t_src, t_dst) = min(NINT(u%NumPlanes(t_src)) - 1, m%iPlaneTurbTurb(2, t_src, t_dst) + 1)

      end do
   end do

end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Loop over the entire grid of low resolution ambient wind data to compute:
!!    1) the disturbed flow at each point and 2) the averaged disturbed velocity of each wake plane
!! TODO explain algorithm
subroutine LowResGridCalcOutput(n, u, p, xd, y, m, errStat, errMsg)
   integer(IntKi),                 intent(in   )  :: n           !< Current simulation time increment (zero-based)
   type(AWAE_InputType),           intent(in   )  :: u           !< Inputs at Time t
   type(AWAE_ParameterType),       intent(in   )  :: p           !< Parameters
   type(AWAE_DiscreteStateType),   intent(in   )  :: xd          !< Discrete states at t
   type(AWAE_OutputType),          intent(inout)  :: y           !< Outputs computed at t (Input only so that mesh connectivity information does not have to be recalculated)
   type(AWAE_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
   integer(IntKi),                 intent(  out)  :: errStat     !< Error status of the operation
   character(*),                   intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

   character(*), parameter :: RoutineName = 'LowResGridCalcOutput'
   integer(IntKi)          :: ErrStat2
   character(ErrMsgLen)    :: ErrMsg2
   integer(IntKi)          :: nt, np, ix, iy, iz, nr, npsi, wamb, iwsum !< loop counters
   integer(IntKi)          :: iDim, exitDir(3)   ! dimension index; per-dimension domain-exit direction of a plane
   character(12)           :: tmpStr12           ! boundary description for warning message
   character(1), parameter :: dimLabels(3) = (/'X','Y','Z'/)
   integer(IntKi)          :: n_wake, n_r_polar, n_psi_polar       !< accumulating counters
   real(SiKi)              :: V_qs(3)            ! Quasi-steady wake deficit  , after wake-intersection averaging (without WAT)
   real(ReKi)              :: Vave_amb_low_norm, Vamb_lowpol_tmp(3), Vdist_lowpol_tmp(3), Vamb_low_tmp(3,8)
   real(ReKi)              :: wsum_tmp, w
   real(ReKi)              :: tmp_x,tmp_y,tmp_z !, tm1, tm2
   real(ReKi)              :: xxplane(3), xyplane(3), yyplane(3), yxplane(3), psi_polar, r_polar, p_polar(3)
   real(ReKi)              :: yzplane_Y(3), xyplane_norm
   real(ReKi)              :: xplane_sq, yplane_sq, xysq_Z(3), xzplane_X(3)
   real(ReKi)              :: WAT_k              ! WAT scaling factor (averaged from overlapping wakes)
   real(ReKi)              :: WAT_V(3)           ! WAT velocity contribution
   real(ReKi)              :: Pos_global(3)      ! global position
   real(SiKi)              :: Vamb_low(3)       ! Local copy of ambient velocity
   real(SiKi)              :: Vdist_low(3)       ! Local copy of disturbed velocity
   real(SiKi)              :: Vdist_low_full(3)  ! Local copy of full disturbed velocity
   real(ReKi), allocatable :: wk_R_p2i(:,:,:)!< Orientations from plane to inertial for each wake, shape: 3x3xnWake
   real(ReKi), allocatable :: wk_V(:,:)      !< Wake velocity from each overlapping wake,  shape: 3xnWake
   real(ReKi), allocatable :: wk_WAT_k(:)    !< WAT scaling factors for all wakes (for overlap)
   integer(IntKi)          :: iXYZ       !< Flat counter on X,Y,Z grid
   integer(IntKi)          :: i, j
   integer(IntKi)          :: maxPln
   integer(IntKi)          :: maxN_wake
   integer(IntKi)          :: WAT_iT,WAT_iY,WAT_iZ  !< indexes for WAT point (Time interchangeable with X)
   logical                 :: within
   real(ReKi)              :: yHat_plane(3), zHat_plane(3)
   real(SiKi)              :: C_rot(3,3)
   real(SiKi)              :: C_rot_norm
   integer(IntKi)          :: t_src, c_dst
   real(ReKi)              :: dist

   errStat = ErrID_None
   errMsg  = ""

   maxN_wake = p%NumTurbines*(p%MaxPlanes-1)

   ! Allocate variables stored for each wake crossing at a given point
   call AllocAry(wk_R_p2i, 3, 3, maxN_wake, "wk_R_p2i", ErrStat2, ErrMsg2); if (Failed()) return
   call AllocAry(wk_V, 3, maxN_wake, "wk_V", ErrStat2, ErrMsg2); if (Failed()) return
   call AllocAry(wk_WAT_k, maxN_wake, "wk_WAT_k", ErrStat2, ErrMsg2); if (Failed()) return


   !----------------------------------------------------------------------------
   ! Add wake contribution to each destination turbine's low-res inflow grid
   !----------------------------------------------------------------------------

   ! Initialize the disturbed flow equal to the ambient flow for this time step
   m%Vdist_low = m%Vamb_low
   m%Vdist_low_full = m%Vamb_low

   ! Loop through chunks in the low-res grid
   !$OMP parallel do default(none) &
   !$OMP shared(p, m, u, xd, maxN_wake) &
   !$OMP private(maxPln, c_dst, C_rot, c_rot_norm, i, ix, iy, iz, iXYZ, Pos_global, Vamb_low, Vdist_low, Vdist_low_full, &
   !$OMP         t_src, n_wake, WAT_k, WAT_V, wk_R_p2i, wk_V, wk_WAT_k, V_qs, WAT_iT, WAT_iY, WAT_iZ)
   do c_dst = 1, size(p%LowRes%WakeChunks)

      ! If no wake planes interact with the destination chunk's grid, continue
      if (.not. m%LowResChunkHasWake(c_dst)) cycle

      ! Loop through the grid point indices in the chunk
      do i = 1, size(p%LowRes%WakeChunks(c_dst)%iGridPoints)

         ! Set the grid point index
         iXYZ = p%LowRes%WakeChunks(c_dst)%iGridPoints(i)

         ! Get the position of the current grid point
         Pos_global = p%LowRes%GridPoints(:,iXYZ)

         ! From flat index iXYZ to grid indices
         ix = mod(    (iXYZ-1) ,p%LowRes%nXYZ(1))
         iy = mod(int((iXYZ-1) / (p%LowRes%nXYZ(1))),p%LowRes%nXYZ(2))
         iz =     int((iXYZ-1) / (p%LowRes%nXYZ(1)*p%LowRes%nXYZ(2)))

         ! Get the ambient flow at this point and initialize the local disturbed velocity
         Vamb_low       = m%Vamb_low(:,ix,iy,iz)
         Vdist_low      = Vamb_low
         Vdist_low_full = Vamb_low

         ! Loop through source turbines
         ! Compute variables wk_* (e.g. velocity) from each wakes reaching the current grid point 
         n_wake = 0 ! cumulative index, increases if point is at intersection of multiple wakes
         do t_src = 1, p%NumTurbines
            
            ! Skip turbines with no planes in this chunk
            if (m%iPlaneTurbChunk(1, t_src, c_dst) < 0) cycle

            ! Number of active wake volumes from the source turbine
            maxPln = NINT(u%NumPlanes(t_src))-2

            ! Interpolate applied wake effects from source turbine to the current point
            call interp_planes_2_point(u, p, m, Pos_global, t_src, &                      ! In
                                       maxPln, n_wake, wk_R_p2i, wk_V, wk_WAT_k, &        ! InOut
                                       start_plane=m%iPlaneTurbChunk(1, t_src, c_dst), &  ! Start plane index
                                       end_plane=m%iPlaneTurbChunk(2, t_src, c_dst))      ! End plane index
         end do      

         if (n_wake > 0) then

            ! --- Compute merged wake velocity V_qs
            call mergeWakeVel(n_wake, wk_V, wk_R_p2i, V_qs)

            ! --- Compute average WAT scaling factor and WAT velocity
            if (p%WAT_Enabled) then

               call mergeWakeWAT_k(n_wake, wk_WAT_k, WAT_k)

               ! The FlowField stores data in Y,Z,T -- Mean wind speed was set to 1.0, so Rate is 1/DT = 1/DX
               ! NOTE: the field moves with the average wind field.  So the +X is -T in the Mann box 
               WAT_iT = modulo( nint( (Pos_global(1) - xd%WAT_B_Box(1)) * p%WAT_FlowField%Grid3D%Rate  ), p%WAT_FlowField%Grid3D%NSteps ) + 1   ! eq 23
               WAT_iY = modulo( nint( (Pos_global(2) + xd%WAT_B_Box(2)) * p%WAT_FlowField%Grid3D%InvDY ), p%WAT_FlowField%Grid3D%NYGrids) + 1   ! eq 24
               WAT_iZ = modulo( nint( (Pos_global(3) + xd%WAT_B_Box(3)) * p%WAT_FlowField%Grid3D%InvDZ ), p%WAT_FlowField%Grid3D%NZGrids) + 1   ! eq 25

               WAT_V(1:3) = real(p%WAT_FlowField%Grid3D%Vel(1:3,WAT_iY,WAT_iZ,WAT_iT) * WAT_k, SiKi)
            else
               WAT_V = 0.0_SiKi
            endif

            !----------------------------------------------------------------------
            ! Store full velocity (Ambient + Wake QS + WAT) in grid
            !----------------------------------------------------------------------
            select case (p%Mod_Projection)

            ! We do not convect using WAT_T, but we include it in outputs
            case (3)
               Vdist_low      = Vdist_low      + V_qs
               Vdist_low_full = Vdist_low_full + V_qs + WAT_V

            ! We keep the full field (including cross flow components), done for outputs and VTK outputs
            case (1)
               Vdist_low      = Vdist_low      + V_qs + WAT_V
               Vdist_low_full = Vdist_low_full + V_qs + WAT_V
               
            ! We project against the normal of the plane to remove the cross flow components
            case (2)
               C_rot(1,1) = Vamb_low(1) * Vamb_low(1)
               C_rot(1,2) = Vamb_low(1) * Vamb_low(2)
               C_rot(1,3) = Vamb_low(1) * Vamb_low(3)

               C_rot(2,1) = Vamb_low(2) * Vamb_low(1)
               C_rot(2,2) = Vamb_low(2) * Vamb_low(2)
               C_rot(2,3) = Vamb_low(2) * Vamb_low(3)
               
               C_rot(3,1) = Vamb_low(3) * Vamb_low(1)
               C_rot(3,2) = Vamb_low(3) * Vamb_low(2)
               C_rot(3,3) = Vamb_low(3) * Vamb_low(3)

               C_rot_norm = C_rot(1,1) + C_rot(2,2) + C_rot(3,3) 

               if (.not. EqualRealNos(C_rot_norm, 0.0_SiKi)) then
                  C_rot = C_rot / C_rot_norm
                  ! Full field is for VTK outputs, contains the cross flow components
                  Vdist_low      = Vdist_low      + matmul(C_rot, V_qs + WAT_V)
                  Vdist_low_full = Vdist_low_full +               V_qs + WAT_V
               end if
            end select

            ! Update disturbed velocity fields from local values
            m%Vdist_low(:,ix,iy,iz) = Vdist_low
            m%Vdist_low_full(:,ix,iy,iz) = Vdist_low_full
            
         end if  ! (n_wake > 0)
      end do ! iXYZ, loop NumGrid_low points
   end do
   
   !----------------------------------------------------------------------------
   ! Calculate plane velocity vector
   !----------------------------------------------------------------------------

   ! Loop through turbines
   do nt = 1, p%NumTurbines

      maxPln = NINT(u%NumPlanes(nt))-1

      ! Loop through wake planes
      do np = 0, maxPln
      
         ! Define yhat and zhat for this plane
         xxplane = [u%xhat_plane(1,np,nt), 0.0_ReKi, 0.0_ReKi]
         xyplane = [0.0_ReKi, u%xhat_plane(1,np,nt), 0.0_ReKi]
         yyplane = [0.0_ReKi, u%xhat_plane(2,np,nt), 0.0_ReKi]
         yxplane = [u%xhat_plane(2,np,nt), 0.0_ReKi, 0.0_ReKi]
         xyplane_norm = TwoNorm(xxplane+yyplane)

         ! If xy-plane norm is zero, set turbine outputs to zero
         ! This should only be true during the first call to AWAE_CalcOutput at model initialization
         IF (EqualRealNos(xyplane_norm, 0.0_ReKi)) THEN 

            y%Vx_wind_disk(nt) = 0.0_ReKi
            y%TI_amb(      nt) = 0.0_ReKi
            y%V_plane(:,np,nt) = 0.0_ReKi

         ELSE  ! All subsequent calls to AWAE_CalcOutput

            xplane_sq = u%xhat_plane(1,np,nt)**2.0_ReKi
            yplane_sq = u%xhat_plane(2,np,nt)**2.0_ReKi
            xysq_Z = [0.0_ReKi, 0.0_ReKi, xplane_sq+yplane_sq]
            xzplane_X = [u%xhat_plane(1,np,nt)*u%xhat_plane(3,np,nt), 0.0_ReKi, 0.0_ReKi]
            yzplane_Y = [0.0_ReKi, u%xhat_plane(2,np,nt)*u%xhat_plane(3,np,nt), 0.0_ReKi]
            yHat_plane = (xyplane-yxplane)/xyplane_norm
            zHat_plane = (xysq_Z-xzplane_X-yzplane_Y)/xyplane_norm

            !-------------------------------------------------------------------
            ! Calculate y%Vx_wind_disk and y%TI_amb at the rotor disk
            !-------------------------------------------------------------------

            ! If this is the first plane for the turbine
            if (np == 0) then

               m%V_amb_low_disk(1:3,nt) = 0.0_ReKi
               iwsum = 0
               n_r_polar = FLOOR((p%C_Meander*u%D_wake(np,nt))/(2.0_ReKi*p%dpol))

               do nr = 0,n_r_polar

                  r_polar = REAL(nr,ReKi)*p%dpol
                  n_psi_polar = MAX(CEILING(TwoPi*REAL(nr,ReKi))-1,0)

                  do npsi = 0,n_psi_polar

                     psi_polar = (TwoPi*REAL(npsi,ReKi))/(REAL(n_psi_polar+1,ReKi))
                     p_polar = u%p_plane(:,np,nt) + r_polar*COS(psi_polar)*yHat_plane + r_polar*SIN(psi_polar)*zHat_plane
                     Vamb_lowpol_tmp = INTERP3D(p_polar, p%LowRes%oXYZ, p%LowRes%dXYZ, m%Vamb_low, within, Vbox=Vamb_low_tmp)
                     if (within) then
                        m%V_amb_low_disk(1:3,nt) = m%V_amb_low_disk(1:3,nt) + Vamb_lowpol_tmp
                        do i = 1,8
                           iwsum = iwsum + 1
                           m%Vamb_lowpol(:,iwsum) = Vamb_low_tmp(:,i)
                        end do
                     end if

                  end do

               end do

               if ( iwsum == 0 ) then

                  call SetErrStat( ErrID_Fatal, 'The rotor plane for turbine '//trim(num2lstr(nt))//' has left the low-resolution domain (i.e., there are no points in the polar grid that lie within the low-resolution domain).', errStat, errMsg, RoutineName )
                  return

               else

                  m%V_amb_low_disk(1:3,nt) = m%V_amb_low_disk(1:3,nt)/REAL(iwsum/8,ReKi)   ! iwsum is always a multiple of 8
                  Vave_amb_low_norm  = TwoNorm(m%V_amb_low_disk(1:3,nt))
                  if ( EqualRealNos(Vave_amb_low_norm, 0.0_ReKi ) )  then
                     call SetErrStat( ErrID_Fatal, 'The magnitude of the spatial-averaged ambient wind speed in the low-resolution domain associated with the wake plane at the rotor disk for turbine #'//trim(num2lstr(nt))//' is zero.', errStat, errMsg, RoutineName )
                     return
                  else
                     y%Vx_wind_disk(nt) = dot_product( u%xhat_plane(:,np,nt),m%V_amb_low_disk(1:3,nt) )
                     y%TI_amb(nt) = 0.0_ReKi
                     do wamb = 1, iwsum
                        y%TI_amb(nt) = y%TI_amb(nt)+TwoNorm(m%Vamb_lowpol(:,wamb)-m%V_amb_low_disk(1:3,nt))**2.0_ReKi
                     end do  !wamb
                     y%TI_amb(nt) = sqrt(y%TI_amb(nt)/(3.0_ReKi*REAL(iwsum,ReKi)))/Vave_amb_low_norm
                  end if !Vave_amb_low_norm

               end if

            end if


            ! Classify the plane from its current position (no stored state; see WakePlaneOutOfDomain, issue #3537).
            ! If outside the low-resolution domain, V_plane is set to the kick velocity and the normal calculation is skipped.
            call WakePlaneOutOfDomain(u%p_plane(:,np,nt), p%y(p%NumRadii-1)+p%y(1), p%LowRes%oXYZ, p%LowRes%Size, p%dt_low, xd%Ufarm(1:3), y%V_plane(:,np,nt), exitDir)
            if (any(exitDir /= 0_IntKi)) then
               if (.not. m%PlaneExitWarned(nt)) then
                  iDim = 1
                  do while (exitDir(iDim) == 0_IntKi)   ! first exited dimension
                     iDim = iDim + 1
                  end do
                  if (exitDir(iDim) < 0_IntKi) then
                     tmpStr12 = 'lower-most '//dimLabels(iDim)
                  else
                     tmpStr12 = 'upper-most '//dimLabels(iDim)
                  end if
                  call SetErrStat(ErrID_Warn, 'The center of wake plane #'//trim(num2lstr(np))//' of turbine #'//trim(num2lstr(nt)) &
                     //' passed the '//trim(tmpStr12)//' boundary of the low-resolution domain at T = '//trim(num2lstr(real(n,DbKi)*p%dt_low)) &
                     //' s, global position ('//trim(num2lstr(u%p_plane(1,np,nt)))//', '//trim(num2lstr(u%p_plane(2,np,nt)))//', ' &
                     //trim(num2lstr(u%p_plane(3,np,nt)))//') m. Planes outside the domain are moved one plane half-width beyond the boundary.' &
                     //' Further warnings for this turbine are suppressed.', ErrStat, ErrMsg, RoutineName)
                  m%PlaneExitWarned(nt) = .true.
               end if
               cycle
            end if


            ! Calculate y%V_plane
            y%V_plane(:,np,nt) = 0.0_ReKi
            wsum_tmp = 0.0_ReKi
            n_r_polar = FLOOR((p%C_ScaleDiam*u%D_wake(np,nt))/p%dpol)

            do nr = 0, n_r_polar

               r_polar = REAL(nr,ReKi)*p%dpol

               select case ( p%Mod_Meander )
               case (MeanderMod_Uniform)
                  w = 1.0_ReKi
               case (MeanderMod_TruncJinc)
                  w = jinc( r_polar/(p%C_Meander*u%D_wake(np,nt) ) )
               case (MeanderMod_WndwdJinc)
                  w = jinc( r_polar/(p%C_Meander*u%D_wake(np,nt) ) )*jinc( r_polar/(2.0_ReKi*p%C_Meander*u%D_wake(np,nt) ) )
               end select

               n_psi_polar = MAX(CEILING(TwoPi*REAL(nr,ReKi))-1,0)

               do npsi = 0,n_psi_polar

                  psi_polar = (TwoPi*REAL(npsi,ReKi))/(REAL(n_psi_polar+1,ReKi))
                  p_polar = u%p_plane(:,np,nt) + r_polar*COS(psi_polar)*yHat_plane + r_polar*SIN(psi_polar)*zHat_plane
                  Vdist_lowpol_tmp = INTERP3D(p_polar, p%LowRes%GridPoints(:,1), p%LowRes%dXYZ, m%Vdist_low, within)
                  if (within) then
                     y%V_plane(:,np,nt) = y%V_plane(:,np,nt) + w*Vdist_lowpol_tmp
                     wsum_tmp = wsum_tmp + w
                  end if

               end do !npsi

            end do !nr

            if ( EqualRealNos( wsum_tmp, 0.0_ReKi ) ) then
               y%V_plane(:,np,nt) = 0.0_ReKi
            else
               y%V_plane(:,np,nt) = y%V_plane(:,np,nt)/wsum_tmp
            end if

         end if
      end do ! np, tmpPln
   end do ! nt, turbines

contains

   logical function Failed()
      call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function Failed
end subroutine LowResGridCalcOutput

!----------------------------------------------------------------------------------------------------------------------------------
!> Check whether the center of a wake plane is outside the low-resolution domain and, if so, compute the velocity that kicks it
!! back toward a target just beyond the boundary (issue #3537).
!!
!! The classification is made purely from the CURRENT plane position on every call, independently for each dimension:
!!    exitDir(i) = -1 if p_plane(i) < oXYZ(i); +1 if p_plane(i) > oXYZ(i)+Size(i); 0 otherwise.
!! No state is stored.  Planes are re-indexed by WakeDynamics (merging and dropping planes), so any per-index flag would
!! end up attached to a different plane; a plane that was kicked out stays classified as outside on its own because the kick moves
!! it a full plane half-width beyond the boundary.
!!
!! If any exitDir(i) /= 0:
!!    -  V_plane is REPLACED (not added to) by the farm-level velocity Ufarm, so the plane keeps drifting with the flow and no stale
!!       velocity from the previous time step (which belonged to a different plane) is carried over.
!!    -  For each dimension that is outside, the component is overridden so that the plane reaches the target in ONE low-resolution
!!       time step (not an asymptotic approach):
!!          target = oXYZ(i) - PlaneHalfWidth  (lower)  or  oXYZ(i) + Size(i) + PlaneHalfWidth  (upper)
!!          V_plane(i) = (target - p_plane(i)) / dt_low
!! If the plane is inside the domain in all dimensions, V_plane is not modified.
!!
!! To understand intent, consider 2 cases for mean velocity in +X direction:
!!    plane exits +Y boundary:
!!       1. plane will get a kick towards one plane half-width outside +Y boundary
!!       2. overall farm velocity added to keep plane drifting in +X following the target Y location (some jitter due to farm level Y velocity term)
!!    plane exits +X boundary (travels beyond domain end in direction of overall flow)
!!       1. plane will get a kick outside the end of the domain towards +X boundary plus plane half-width
!!       2. the X component is set entirely by the kick, so the plane is held near that target (Ufarm only drives Y and Z).
!!       --> planes that leave through the downstream end collect near the target location beyond the +X boundary; WakeDynamics
!!           merges out-of-bounds planes that are close together and eventually drops them, and they do not affect any planes
!!           still in bounds.
subroutine WakePlaneOutOfDomain(p_plane, PlaneHalfWidth, oXYZ, Size, dt_low, Ufarm, V_plane, exitDir)
   real(ReKi),                intent(in   )  :: p_plane(3)        !< global position of the wake plane center (u%p_plane(:,np,nt))
   real(ReKi),                intent(in   )  :: PlaneHalfWidth    !< half-width of wake plane + dr
   real(ReKi),                intent(in   )  :: oXYZ(3)           !< origin (lower corner) of the low-resolution domain
   real(ReKi),                intent(in   )  :: Size(3)           !< extent of the low-resolution domain in each dimension
   real(DbKi),                intent(in   )  :: dt_low            !< low-resolution time step
   real(ReKi),                intent(in   )  :: Ufarm(3)          !< farm-level background velocity (xd%Ufarm)
   real(ReKi),                intent(inout)  :: V_plane(3)        !< plane velocity (y%V_plane(:,np,nt)); only modified if outside
   integer(IntKi),            intent(  out)  :: exitDir(3)        !< per-dimension: 0 inside, -1 below lower bound, +1 above upper bound
   real(ReKi)                                :: D_tgt             !< target position outside bounds
   integer(IntKi)                            :: iDim              !< loop counter over dimensions

   ! Classify from the current position only
   do iDim = 1, 3
      if (p_plane(iDim) < oXYZ(iDim)) then
         exitDir(iDim) = -1_IntKi
      elseif (p_plane(iDim) > oXYZ(iDim) + Size(iDim)) then
         exitDir(iDim) =  1_IntKi
      else
         exitDir(iDim) =  0_IntKi
      end if
   end do

   ! If still fully in domain, nothing to do
   if (all(exitDir == 0_IntKi)) return

   ! Start from the background farm flow (replace, do not accumulate onto the previous output)
   V_plane(1:3) = Ufarm(1:3)

   ! For each dimension where the plane is outside the boundary, set velocity component to reach target in one timestep.
   !    example: V at -Y boundary:  Vy = (Y_target - Y_pos) / DT
   do iDim = 1, 3
      if (exitDir(iDim) == -1_IntKi) then
         D_tgt = oXYZ(iDim) - PlaneHalfWidth
      elseif (exitDir(iDim) == 1_IntKi) then
         D_tgt = oXYZ(iDim) + Size(iDim) + PlaneHalfWidth
      else
         cycle
      end if
      V_plane(iDim) = (D_tgt - p_plane(iDim)) / real(dt_low,ReKi)
   end do

end subroutine WakePlaneOutOfDomain

!----------------------------------------------------------------------------------------------------------------------------------
!> Mark the X-Y cells of the low-resolution domain that must be read from AMReX this step (partial reads, Mod_AmbWind = 4).
!! The reader then reads every AMReX box whose X-Y footprint touches a marked cell, over the full height of the domain.
!!
!! A cell is marked if it lies in, or within one cell (the INTERP3D stencil) of:
!!   (a) a low-res chunk that a wake plane reaches (m%LowResChunkHasWake, from CalcWakePointTurbineGridInteractions);
!!   (b) the polar sampling disk of a wake plane in LowResGridCalcOutput, bounded by a square of half-width
!!       max(C_Meander/2, C_ScaleDiam)*D_wake. With the windowed-jinc meander model, C_ScaleDiam*D_wake can exceed the
!!       chunk search radius (MaxWakeRadius), so (a) alone does not cover the sampling disks.
!! Each active chunk is marked separately, so chunks without wakes between or around the wakes are not read.
!! Planes entirely outside the domain mark nothing (they are not sampled; see WakePlaneOutOfDomain).
!!
!! The full domain is read (m%ReadFullDomain = .true.) when no chunk is active and when every chunk is active (nothing
!! to save). At n = 0 the read waits for the initial wake planes (see ReadLowResAMReX), so the same rule applies.
!!
!! Index conventions: WakeChunks(c)%iSubGridX/Y are 1-based and inclusive; m%ReadMask is (0:nX-1, 0:nY-1), matching
!! m%Vamb_low(:, 0:nX-1, 0:nY-1, :).
subroutine ComputeReadMask(p, u, m)
   type(AWAE_ParameterType), intent(in   ) :: p     !< Parameters
   type(AWAE_InputType),     intent(in   ) :: u     !< Inputs (wake plane positions and diameters)
   type(AWAE_MiscVarType),   intent(inout) :: m     !< Misc variables (LowResChunkHasWake in; ReadMask, ReadFullDomain out)

   integer(IntKi) :: c, nt, np, iDim
   integer(IntKi) :: lo(2), hi(2)                    ! 0-based cell index range to mark
   real(ReKi)     :: R                               ! half-width bounding the sampling disk of a wake plane

   ! (Re)allocate the mask to the X-Y extent of the grid, 0-based
   if (allocated(m%ReadMask)) then
      if (any(lbound(m%ReadMask) /= 0) .or. any(ubound(m%ReadMask) /= p%LowRes%nXYZ(1:2) - 1)) deallocate(m%ReadMask)
   end if
   if (.not. allocated(m%ReadMask)) allocate(m%ReadMask(0:p%LowRes%nXYZ(1)-1, 0:p%LowRes%nXYZ(2)-1))

   m%ReadFullDomain = (.not. any(m%LowResChunkHasWake)) .or. all(m%LowResChunkHasWake)
   if (m%ReadFullDomain) then
      m%ReadMask = 1
      return
   end if
   m%ReadMask = 0

   ! (a) active chunks, each with a one-cell margin
   do c = 1, size(p%LowRes%WakeChunks)
      if (.not. m%LowResChunkHasWake(c)) cycle
      lo = [p%LowRes%WakeChunks(c)%iSubGridX(1), p%LowRes%WakeChunks(c)%iSubGridY(1)] - 2
      hi = [p%LowRes%WakeChunks(c)%iSubGridX(2), p%LowRes%WakeChunks(c)%iSubGridY(2)]
      call MarkCells(lo, hi)
   end do

   ! (b) sampling disks of the wake planes (same plane range as the sampling loop in LowResGridCalcOutput)
   do nt = 1, p%NumTurbines
      do np = 0, nint(u%NumPlanes(nt)) - 1
         R = max(0.5_ReKi*p%C_Meander, p%C_ScaleDiam) * u%D_wake(np,nt)
         do iDim = 1, 2
            lo(iDim) = floor  ((u%p_plane(iDim,np,nt) - R - p%LowRes%oXYZ(iDim)) / p%LowRes%dXYZ(iDim)) - 1
            hi(iDim) = ceiling((u%p_plane(iDim,np,nt) + R - p%LowRes%oXYZ(iDim)) / p%LowRes%dXYZ(iDim)) + 1
         end do
         call MarkCells(lo, hi)
      end do
   end do

   ! (c) interpolation stencils of the wind-velocity output points (WVAmb*/WVDis* channels of FAST.Farm)
   if (allocated(p%OutPtCellLo)) then
      do c = 1, size(p%OutPtCellLo, 2)
         call MarkCells(p%OutPtCellLo(:,c), p%OutPtCellHi(:,c))
      end do
   end if

contains

   !> Mark cells lo..hi (0-based), clipped to the domain; nothing if the range lies outside it
   subroutine MarkCells(lo, hi)
      integer(IntKi), intent(in) :: lo(2), hi(2)
      integer(IntKi)             :: l(2), h(2)
      l = max(lo, 0)
      h = min(hi, p%LowRes%nXYZ(1:2) - 1)
      if (any(l > h)) return
      m%ReadMask(l(1):h(1), l(2):h(2)) = 1
   end subroutine

end subroutine ComputeReadMask

!----------------------------------------------------------------------------------------------------------------------------------
!> Low-res X-Y cells (0-based) of the trilinear interpolation stencil of a point, as sampled by TrilinearInterpRegGrid in
!! FAST.Farm: the cell holding the point (clamped to the grid) and its upper neighbor (none on the last grid line).
pure subroutine OutPtStencil(PtXY, oXY, dXY, nXY, CellLo, CellHi)
   real(ReKi),     intent(in   ) :: PtXY(2)      !< Global X-Y position of the point
   real(ReKi),     intent(in   ) :: oXY(2)       !< Low-res grid origin
   real(ReKi),     intent(in   ) :: dXY(2)       !< Low-res grid spacing
   integer(IntKi), intent(in   ) :: nXY(2)       !< Low-res grid point counts
   integer(IntKi), intent(  out) :: CellLo(2)    !< Lowest cell of the stencil
   integer(IntKi), intent(  out) :: CellHi(2)    !< Highest cell of the stencil

   CellLo = min(max(floor((PtXY - oXY) / dXY), 0), nXY - 1)
   CellHi = min(CellLo + 1, nXY - 1)
end subroutine OutPtStencil

!----------------------------------------------------------------------------------------------------------------------------------
!> Loop over each point of the high resolution ambient wind to compute:
!!    1) the disturbed flow at each point and 2) the averaged disturbed velocity of each wake plane
!! TODO explain algorithm
subroutine HighResGridCalcOutput(n, u, p, xd, y, m, errStat, errMsg)
   integer(IntKi),                 intent(in   )  :: n           !< Current high-res, simulation time increment (zero-based)
   type(AWAE_InputType),           intent(in   )  :: u           !< Inputs at Time t
   type(AWAE_ParameterType),       intent(in   )  :: p           !< Parameters
   type(AWAE_DiscreteStateType),   intent(in   )  :: xd          !< Discrete states at t
   type(AWAE_OutputType),          intent(inout)  :: y           !< Outputs computed at t (Input only so that mesh con-
                                                               !!   nectivity information does not have to be recalculated)
   type(AWAE_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
   integer(IntKi),                 intent(  out)  :: errStat     !< Error status of the operation
   character(*),                   intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

   character(*), parameter   :: RoutineName = 'HighResGridCalcOutput'
   integer(IntKi)      :: ErrStat2
   character(ErrMsgLen):: ErrMsg2
   integer(IntKi)      :: t_dst, t_src, np, ix, iy, iz, i_hl !< loop counters
   integer(IntKi)      :: n_wake       !< accumulating counters
   real(SiKi)          :: V_qs(3)            ! Quasi-steady wake deficit  , after wake-intersection averaging (without WAT)
   real(ReKi)          :: WAT_k              ! WAT scaling factor (averaged from overlapping wakes)
   real(SiKi)          :: WAT_V(3)           ! WAT velocity contribution
   real(ReKi)          :: Pos_global(3)      ! global position
   real(ReKi), allocatable :: WAT_B_BoxHi(:,:) ! position of WAT box (global) for each intermediate steps, shape: 3 x n_high_low_p1
   real(ReKi), allocatable :: wk_R_p2i(:,:,:)!< Orientations from plane to inertial for each wake, shape: 3x3xnWake
   real(ReKi), allocatable :: wk_V(:,:)      !< Wake velocity from each overlapping wake,  shape: 3xnWake
   real(ReKi), allocatable :: wk_WAT_k(:)    !< WAT scaling factors for all wakes (for overlap)
   real(ReKi)          :: MaxWakeRadius    ! maximum wake radius
   integer(IntKi)      :: np1
   integer(IntKi)      :: iXYZ !< Flat counter on X,Y,Z high res grid
   integer(IntKi)      :: maxPln
   integer(IntKi)      :: maxN_wake
   integer(IntKi)      :: NumGrid_high !< number of points in high res grid grid
   integer(IntKi)      :: n_high_low_p1
   integer(IntKi)      :: WAT_iT,WAT_iY,WAT_iZ  !< indexes for WAT point (Time interchangeable with X)
   real(ReKi)          :: search_radius      ! radius to search for wakes interacting with grid
   integer(IntKi)      :: n_wake_found
   integer(IntKi)      :: i, j

   errStat = ErrID_None
   errMsg  = ""

      ! We only need one high res file for that last simulation time
   if ( (n/p%n_high_low) == (p%NumDT-1) ) then
      n_high_low_p1 = 1
   else
      n_high_low_p1 = p%n_high_low_p1
   end if

   ! Maximum number of wake points
   maxN_wake = p%NumTurbines*( p%MaxPlanes-1 )

   ! Variables stored for each wake crossing at a given point
   call AllocAry(wk_R_p2i, 3, 3, maxN_wake, "wk_R_p2i", errStat2, errMsg2); if (Failed()) return
   call AllocAry(wk_V, 3, maxN_wake, "wk_V", errStat2, errMsg2); if (Failed()) return
   call AllocAry(wk_WAT_k, maxN_wake, "wk_WAT_k", errStat2, errMsg2); if (Failed()) return
   if (ErrStat >= AbortErrLev) return

   ! Convect WAT Box tracer for each intermediate step
   ! Note: we substract because the high-res points are "before" current low res point
   if (p%WAT_Enabled) then
      allocate(WAT_B_BoxHi(3, 0:n_high_low_p1), STAT=errStat2)
      if (errStat2 /= 0) then
         call SetErrStat(ErrID_Fatal, 'Could not allocate memory for WAT_B_BoxHi.', errStat, errMsg, RoutineName)
         return
      endif
      do i_hl = 0, n_high_low_p1
         WAT_B_BoxHi(:, i_hl) = xd%WAT_B_Box - (n_high_low_p1-i_hl) * xd%Ufarm * real(p%DT_high,ReKi)
      enddo
   endif

   ! --- Loop over the entire grid of high resolution ambient wind data to compute:
   !    1) the disturbed flow at each point and 2) the averaged disturbed velocity of each wake plane
   ! NOTE: loop here is different from low res grid, doing: turbines > grid > turbines(nt/=nt2) > planes
   ! instead of grid > turbines > planes
   ! TODO explain 
   !
   ! WARNING: the way this is setup can use a lot of memory, and may run out of OMP stack.  If that happens,
   !           use `export OMP_STACKSIZE="32 M"` (default is 4 M).
   !     Rough calculation of memory expected:
   !           maxN_wake * 13 * OMP_NUM_THREADS * <precision> = size in bytes
   !     HOWEVER, real world testing shows that for 103 threads with 114 turbines and maxN_wake=101346 is more like
   !           maxN_wake * 40 * <precision> = size in bytes

   !----------------------------------------------------------------------------
   ! Add wake contribution to each destination turbine's high-res inflow grid
   !----------------------------------------------------------------------------

   ! Loop through turbines where wake interaction is possible
   !$OMP parallel do default(none) &
   !$OMP shared(p, m, u, y, n_high_low_p1, WAT_B_BoxHi) &
   !$OMP private(maxPln, t_dst, iXYZ, ix, iy, iz, t_src, n_wake, V_qs, WAT_k, WAT_V, &
   !$OMP         wk_R_p2i, wk_V, wk_WAT_k, i_hl, Pos_global, wat_iT, WAT_iY, WAT_iZ)
   do t_dst = 1, p%NumTurbines

      ! set the disturbed flow equal to the ambient flow for this time step
      y%Vdist_high(t_dst)%data = m%Vamb_high(t_dst)%data

      ! If no wake planes interact with the destination turbine's grid, continue
      if (all(m%iPlaneTurbTurb(1, :, t_dst) == -1)) cycle

      ! Loop over all points of the high resolution ambient wind
      do iXYZ = 1, p%HighRes(t_dst)%nPoints

         ! From flat index iXYZ to grid indices
         ix = mod(     (iXYZ-1), p%HighRes(t_dst)%nXYZ(1))
         iy = mod(int( (iXYZ-1) / (p%HighRes(t_dst)%nXYZ(1)) ),p%HighRes(t_dst)%nXYZ(2))
         iz =     int( (iXYZ-1) / (p%HighRes(t_dst)%nXYZ(1)*p%HighRes(t_dst)%nXYZ(2)) )

         ! --- Compute variables wk_* (e.g. velocity) from each wakes reaching the current grid point 
         n_wake = 0 ! cumulative index, increases if point is at intersection of multiple wakes

         ! Loop through source turbines
         do t_src = 1,p%NumTurbines

            ! If source turbine doesn't have any interacting planes, skip
            if (m%iPlaneTurbTurb(1, t_src, t_dst) == -1) cycle

            maxPln = NINT(u%NumPlanes(t_src)) - 2

            ! Sum wake interactions from turbine at this point
            call interp_planes_2_point(u, p, m, p%HighRes(t_dst)%GridPoints(:,iXYZ), t_src, maxPln, &  ! In
                                       n_wake, wk_R_p2i, wk_V, wk_WAT_k, &                   ! InOut
                                       start_plane=m%iPlaneTurbTurb(1, t_src, t_dst), &     ! Start plane index
                                       end_plane=m%iPlaneTurbTurb(2, t_src, t_dst))         ! End plane index
         end do

         ! If no wake interaction found for this point, go to next point
         if (n_wake == 0) cycle

         ! Compute merged wake velocity V_qs
         call mergeWakeVel(n_wake, wk_V, wk_R_p2i, V_qs)

         ! Compute average WAT scaling factor and WAT velocity
         if (p%WAT_Enabled) then

            ! Compute average WAT scaling factor
            call mergeWakeWAT_k(n_wake, wk_WAT_k, WAT_k)

            ! Position of current grid point
            Pos_global = p%HighRes(t_dst)%GridPoints(:,iXYZ)

            ! Loop through time slices
            do i_hl=0, n_high_low_p1
               
               ! find location of grid point in the turbulent box, accounting for the convection of the box in between high res and low res
               WAT_iT = modulo( nint((Pos_global(1) - WAT_B_BoxHi(1, i_hl)) * p%WAT_FlowField%Grid3D%Rate  ), p%WAT_FlowField%Grid3D%NSteps ) + 1    ! eq 23
               WAT_iY = modulo( nint((Pos_global(2) + WAT_B_BoxHi(2, i_hl)) * p%WAT_FlowField%Grid3D%InvDY ), p%WAT_FlowField%Grid3D%NYGrids) + 1    ! eq 24
               WAT_iZ = modulo( nint((Pos_global(3) + WAT_B_BoxHi(3, i_hl)) * p%WAT_FlowField%Grid3D%InvDZ ), p%WAT_FlowField%Grid3D%NZGrids) + 1    ! eq 25

               ! Compute WAT velocity
               WAT_V(1:3) = p%WAT_FlowField%Grid3D%Vel(1:3,WAT_iY,WAT_iZ,WAT_iT) * WAT_k

               ! Add Wake and WAT contribution to the high-resolution grid
               y%Vdist_high(t_dst)%data(:,ix,iy,iz,i_hl) = y%Vdist_high(t_dst)%data(:,ix,iy,iz,i_hl) + V_qs + WAT_V
            end do

         else

            ! Loop through time slices and add wake contribution to the high-resolution grid
            do i_hl=0, n_high_low_p1
               y%Vdist_high(t_dst)%data(:,ix,iy,iz,i_hl) = y%Vdist_high(t_dst)%data(:,ix,iy,iz,i_hl) + V_qs
            end do
         end if
      end do       ! iXYZ=0,NumGrid_high-1
   end do          ! nt = 1,p%NumTurbines

contains

   logical function Failed()
      call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed =  ErrStat >= AbortErrLev
   end function Failed

end subroutine HighResGridCalcOutput





!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is called at the start of the simulation to perform initialization steps.
!! The parameters are set here and not changed during the simulation.
!! The initial states and initial guess for the input are defined.
subroutine AWAE_Init( InitInp, u, p, x, xd, z, OtherState, y, m, Interval, InitOut, errStat, errMsg )
   type(AWAE_InitInputType),       intent(in   ) :: InitInp       !< Input data for initialization routine
   type(AWAE_InputType),           intent(  out) :: u             !< An initial guess for the input; input mesh must be defined
   type(AWAE_ParameterType),       intent(  out) :: p             !< Parameters
   type(AWAE_ContinuousStateType), intent(  out) :: x             !< Initial continuous states
   type(AWAE_DiscreteStateType),   intent(  out) :: xd            !< Initial discrete states
   type(AWAE_ConstraintStateType), intent(  out) :: z             !< Initial guess of the constraint states
   type(AWAE_OtherStateType),      intent(  out) :: OtherState    !< Initial other states
   type(AWAE_OutputType),          intent(  out) :: y             !< Initial system outputs (outputs are not calculated;
                                                                  !!   only the output mesh is initialized)
   type(AWAE_MiscVarType),         intent(  out) :: m             !< Initial misc/optimization variables
   real(DbKi),                     intent(in   ) :: interval      !< Low-resolution (FAST.Farm driver/glue code) time step, s
   type(AWAE_InitOutputType),      intent(  out) :: InitOut       !< Output for initialization routine
   integer(IntKi),                 intent(  out) :: errStat       !< Error status of the operation
   character(*),                   intent(  out) :: errMsg        !< Error message if errStat /= ErrID_None

   character(1024)                               :: rootDir, baseName, OutFileVTKDir, OutFileVTKwakeDir ! Simulation root dir, basename for outputs
   integer(IntKi)                                :: i,j,nt,c      ! loop counter
   integer(IntKi)                                :: nOutPts       ! number of wind-velocity output points
   real(ReKi)                                    :: gridLoc       ! Location of requested output slice in grid coordinates [0,sz-1]
   integer(IntKi)                                :: errStat2      ! temporary error status of the operation
   character(ErrMsgLen)                          :: errMsg2       ! temporary error message
   character(*), parameter                       :: RoutineName = 'AWAE_Init'
   type(InflowWind_InitInputType)                :: IfW_InitInp
   type(InflowWind_InitOutputType)               :: IfW_InitOut
   type(InflowWind_ContinuousStateType)          :: IfW_x
   type(InflowWind_DiscreteStateType)            :: IfW_xd
   type(InflowWind_OtherStateType)               :: IfW_OtherState
   type(InflowWind_ConstraintStateType)          :: IfW_z
   type(InflowWind_MiscVarType)                  :: IfW_m

      ! Initialize variables for this routine
   errStat = ErrID_None
   errMsg  = ""

      ! Initialize the NWTC Subroutine Library
   call NWTC_Init( EchoLibVer=.FALSE. )

      ! Display the module information
   call DispNVD( AWAE_Ver )
   p%OutFileRoot  = TRIM(InitInp%OutFileRoot)

      ! Validate the initialization inputs
   call ValidateInitInputData( InitInp%InputFileData, ErrStat2, ErrMsg2 ); if(Failed()) return;

   !----------------------------------------------------------------------------
   ! Initialize parameters
   !----------------------------------------------------------------------------

   p%Mod_AmbWind      = InitInp%InputFileData%Mod_AmbWind
   p%PartialLowRead   = (p%Mod_AmbWind == 4)   ! read only the wake-affected parts of the low-res domain; no input-file switch yet
   p%dt_high          = InitInp%InputFileData%dt_high
   p%dt_low           = InitInp%InputFileData%dt_low
   p%NumRadii         = InitInp%InputFileData%NumRadii
   p%NumTurbines      = InitInp%InputFileData%NumTurbines
   p%MaxPlanes        = InitInp%MaxPlanes
   p%WindFilePath     = InitInp%InputFileData%WindFilePath ! TODO: Make sure this wasn't specified with the trailing folder separator. Note: on Windows a trailing / or \ causes no problem! GJH
   p%n_high_low       = InitInp%n_high_low                  ! number of timesteps between low res steps
   p%n_high_low_p1    = InitInp%n_high_low + 1              ! include a time slice at t_low-DT_high (for interpolation in AeroDyn -- this is a hack)
   p%NumDT            = InitInp%NumDT
   p%NOutDisWindXY    = InitInp%InputFileData%NOutDisWindXY
   p%NOutDisWindYZ    = InitInp%InputFileData%NOutDisWindYZ
   p%NOutDisWindXZ    = InitInp%InputFileData%NOutDisWindXZ
   p%WrDisWind        = InitInp%InputFileData%WrDisWind
   p%WrDisSkp1        = nint(InitInp%InputFileData%WrDisDT / p%dt_low)
   p%Mod_Meander      = InitInp%InputFileData%Mod_Meander
   p%C_Meander        = InitInp%InputFileData%C_Meander
   p%Mod_Projection   = InitInp%InputFileData%Mod_Projection

   ! AMReX Wind Parameters
   p%DirStartIndex    = InitInp%InputFileData%DirStartIndex
   p%DirIndexLen      = len_trim(InitInp%InputFileData%DirStartIndex)

   ! Wake Added Turbulence (WAT) Parameters
   p%WAT_Enabled = InitInp%WAT_Enabled
   if (p%WAT_Enabled) then
      if (associated(InitInp%WAT_FlowField)) p%WAT_FlowField => InitInp%WAT_FlowField
   endif

   select case ( p%Mod_Meander )
   case (MeanderMod_Uniform)
      p%C_ScaleDiam   = 0.5_ReKi*p%C_Meander
   case (MeanderMod_TruncJinc)
      p%C_ScaleDiam   = 0.5_ReKi*p%C_Meander*1.21967_ReKi
   case (MeanderMod_WndwdJinc)
      p%C_ScaleDiam   = 0.5_ReKi*p%C_Meander*2.23313_ReKi
   end select

   call allocAry( p%OutDisWindZ, p%NOutDisWindXY, "OutDisWindZ", ErrStat2, ErrMsg2 ); if(Failed()) return;
   call allocAry( p%OutDisWindX, p%NOutDisWindYZ, "OutDisWindX", ErrStat2, ErrMsg2 ); if(Failed()) return;
   call allocAry( p%OutDisWindY, p%NOutDisWindXZ, "OutDisWindY", ErrStat2, ErrMsg2 ); if(Failed()) return;

   p%OutDisWindZ = InitInp%InputFileData%OutDisWindZ
   p%OutDisWindX = InitInp%InputFileData%OutDisWindX
   p%OutDisWindY = InitInp%InputFileData%OutDisWindY

   ! --- Vtk Outputs
   call GetPath( p%OutFileRoot, rootDir, baseName ) 
   OutFileVTKDir      = trim(rootDir) // 'vtk_ff'  ! Directory for VTK outputs
   p%OutFileFFvtkRoot = trim(OutFileVTKDir) // PathSep // trim(baseName) ! Basename for VTK files
   p%VTK_tWidth = CEILING( log10( real(p%NumDT, ReKi)/real(p%WrDisSkp1, ReKi) ) + 1) ! Length for time stamp
   if (p%WrDisWind .or. p%NOutDisWindXY>0 .or. p%NOutDisWindYZ>0 .or. p%NOutDisWindXZ>0) then
      call MKDIR(OutFileVTKDir)
   end if

   ! Wake-plane VTK output is controlled solely by the OutAllPlanes input flag: it is
   ! IO-intensive, so it must not be implied by any other VTK output request.
   p%WrPlanes = InitInp%InputFileData%OutAllPlanes

   ! Low-res AMReX box wireframes go with any VTK output
   p%WrAMReXBoxes = (p%Mod_AmbWind == 4) .and. &
                    (p%WrDisWind .or. p%NOutDisWindXY>0 .or. p%NOutDisWindYZ>0 .or. p%NOutDisWindXZ>0 .or. p%WrPlanes)

   ! Low-res wake chunk wireframes go with any VTK output, for every ambient wind source
   p%WrWakeChunks = p%WrDisWind .or. p%NOutDisWindXY>0 .or. p%NOutDisWindYZ>0 .or. p%NOutDisWindXZ>0 .or. p%WrPlanes

   ! Setup wake plane writing
   if (p%WrPlanes) then
      OutFileVTKwakeDir  = trim(OutFileVTKDir) // PathSep // 'wakes'  ! Directory for VTK wake outputs
      call MKDIR(OutFileVTKDir)        ! we may not be writing out any other vtk, so create dir if doesn't exist
      call MKDIR(OutFileVTKwakeDir)
      p%OutFileFFvtkWakeRoot = trim(OutFileVTKwakeDir)  // PathSep // trim(baseName) ! Basename for VTK wake files
      p%VTK_tWidthPlanes = CEILING( log10(real(max(p%MaxPlanes, 1), ReKi)) + 1)         ! length for the number of planes
      ! Since a huge number of wake planes will be empty initially, we don't want to write all those out.
      p%OutFileFFvtkWakeNullData = "FF.WakePlane_Null.vtk"

      ! track how many plane slots are written at each VTK output step. The number of planes of a turbine goes down as
      ! well as up (planes are merged, or removed beyond the buffer), so a slot can miss steps after it first appears.
      allocate( m%WakeVTK_NumPlanes(0:(p%NumDT-1)/p%WrDisSkp1,p%NumTurbines), stat=ErrStat2); if (Failed0('Could not allocate memory for m%WakeVTK_NumPlanes')) return;
      m%WakeVTK_NumPlanes = 0

      ! write out the null wake plane
      call Write_NullPlane(OutFileVTKwakeDir, p)
   endif

   ! Plane grids
   allocate( p%y(-p%Numradii+1:p%NumRadii-1), stat=errStat2);  if (Failed0('Could not allocate memory for p%y.')) return;
   allocate( p%z(-p%Numradii+1:p%NumRadii-1), stat=errStat2);  if (Failed0('Could not allocate memory for p%z.')) return;
   if ( ErrStat >= AbortErrLev ) then
      return
   end if
   do i = -p%NumRadii+1,p%NumRadii-1
      p%y(i)       = InitInp%InputFileData%dr*i
      p%z(i)       = InitInp%InputFileData%dr*i
   end do

   ! Obtain the precursor grid information by parsing the necessary input files
   ! This will establish certain parameters as well as all of the initialization outputs
   ! Populates p%LowRes and p%HighRes grid information
   call AWAE_IO_InitGridInfo(InitInp, p, InitOut, errStat2, errMsg2); if(Failed()) return;

   ! Low-res cells sampled by the FAST.Farm wind-velocity output points (WVAmb*/WVDis* channels). A partial low-res read
   ! must always include them, wake or no wake, or those channels would be NaN. The cell range is that of the trilinear
   ! stencil used by Farm_WriteOutput (TrilinearInterpRegGrid): the cell holding the point and its upper neighbor.
   nOutPts = 0
   if (allocated(InitInp%WindVelXYZ)) nOutPts = size(InitInp%WindVelXYZ, 2)
   allocate(p%OutPtCellLo(2,nOutPts), p%OutPtCellHi(2,nOutPts), stat=ErrStat2);  if (Failed0('Could not allocate memory for p%OutPtCellLo/Hi')) return
   do i = 1, nOutPts
      call OutPtStencil(InitInp%WindVelXYZ(1:2,i), p%LowRes%oXYZ(1:2), p%LowRes%dXYZ(1:2), p%LowRes%nXYZ(1:2), p%OutPtCellLo(:,i), p%OutPtCellHi(:,i))
   end do

   ! --------------------------------------------------------------------------------
   ! --- Initialize states 
   ! --------------------------------------------------------------------------------

   allocate(m%u_IfW_High(p%NumTurbines), stat=errStat2); if (Failed0('InflowWind input data')) return;
   allocate(m%y_IfW_High(p%NumTurbines), stat=errStat2); if (Failed0('InflowWind output data')) return;

   ! initialize tracer for WAT box location
   xd%WAT_B_Box(1:3) = 0.0_ReKi

   if (p%Mod_AmbWind > 1) then

      ! Using InflowWind, so initialize that module now
      IfW_InitInp%Linearize         = .false.
      IfW_InitInp%RootName          = TRIM(p%OutFileRoot)//'.IfW'
      IfW_InitInp%FilePassingMethod = 0_IntKi      ! Read IfW input file from disk
      IfW_InitInp%InputFileName     = InitInp%InputFileData%InflowFile
      IfW_InitInp%HubPosition       = 0.0_ReKi
      IfW_InitInp%Use4Dext          = .false.
      IfW_InitInp%MHK               = MHK_None
      IfW_InitInp%WtrDpth           = 0.0_ReKi
      IfW_InitInp%MSL2SWL           = 0.0_ReKi

      if (p%Mod_AmbWind == 2) then ! one InflowWind module

         allocate(p%IfW(0:0), stat=ErrStat2);  if (Failed0('InflowWind parameter data')) return;

         ! Initialize InflowWind
         IfW_InitInp%FixedWindFileRootName = .false.
         IfW_InitInp%NumWindPoints         = p%LowRes%nPoints
         IfW_InitInp%RadAvg                = 0.25 * p%LowRes%nXYZ(3) * p%LowRes%dXYZ(1)    ! arbitrary garbage, just must be bigger than zero, but not bigger than grid (IfW will complain if this isn't set when it tries to calculate disk average vel)
      
         call InflowWind_Init(IfW_InitInp, m%u_IfW_Low, p%IfW(0), IfW_x, IfW_xd, IfW_z, IfW_OtherState, &
                              m%y_IfW_Low, IfW_m, Interval, IfW_InitOut, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! Initialize InflowWind input/output for each high-resolution domain
         do nt = 1,p%NumTurbines
            call AllocAry(m%u_IfW_High(nt)%PositionXYZ, 3, p%HighRes(nt)%nPoints, "m%u_IfW_High(nt)%PositionXYZ", errStat2, errMsg2); if (Failed()) return
            call AllocAry(m%y_IfW_High(nt)%VelocityUVW, 3, p%HighRes(nt)%nPoints, "m%y_IfW_High(nt)%VelocityUVW", errStat2, errMsg2); if (Failed()) return
            m%u_IfW_High(nt)%PositionXYZ = p%HighRes(nt)%GridPoints
         end do

      else if (p%Mod_AmbWind == 3) then ! multiple InflowWind modules

         allocate(p%IfW(0:p%NumTurbines), stat=ErrStat2);  if (Failed0('InflowWind parameter data')) return;

         ! Initialize InflowWind for the low-resolution domain
         IfW_InitInp%FixedWindFileRootName = .true.
         IfW_InitInp%NumWindPoints         = p%LowRes%nPoints
         IfW_InitInp%TurbineID             = 0
         IfW_InitInp%MHK                   = MHK_None
      
         call InflowWind_Init(IfW_InitInp, m%u_IfW_Low, p%IfW(0), IfW_x, IfW_xd, IfW_z, IfW_OtherState, &
                              m%y_IfW_Low, IfW_m, Interval, IfW_InitOut, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! Initialize InflowWind for each high-resolution domain
         do nt = 1,p%NumTurbines

            ! Destroy any previous data in types used only for initialization
            call InflowWind_DestroyContState(IfW_x, errStat2, errMsg2)
            call InflowWind_DestroyDiscState(IfW_xd, errStat2, errMsg2)
            call InflowWind_DestroyOtherState(IfW_OtherState, errStat2, errMsg2)
            call InflowWind_DestroyConstrState(IfW_z, errStat2, errMsg2)
            call InflowWind_DestroyMisc(IfW_m, errStat2, errMsg2)

            ! Update initialization inputs for this turbine
            IfW_InitInp%TurbineID = nt
            IfW_InitInp%NumWindPoints = p%HighRes(nt)%nPoints

            call InflowWind_Init(IfW_InitInp, m%u_IfW_High(nt), p%IfW(nt), IfW_x, IfW_xd, IfW_z, IfW_OtherState, &
                                 m%y_IfW_High(nt), IfW_m, Interval, IfW_InitOut, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! Check that the high resolution grid placement is correct
            !     The InflowWind grid location is exactly centered on the TurbPos location in the Y direction.  The high resolution grid
            !     must exactly match the sizing and location of the InflowWind grid.  We are only going to check the Y and Z locations
            !     for now and throw an error if these don't match appropriately.
            call CheckModAmb3Boundaries(); if (Failed()) return

            ! Set the position of the high-resolution grid points relative to the turbine position
            do c = 1, p%HighRes(nt)%nPoints
               m%u_IfW_High(nt)%PositionXYZ(:,c) = p%HighRes(nt)%GridPoints(:,c) - p%HighRes(nt)%WT_Position
            end do

         end do
      end if

      ! Set the position inputs once for the low-resolution grid
      m%u_IfW_Low%PositionXYZ = p%LowRes%GridPoints

      ! Destroy any previous data in types used only for initialization
      call InflowWind_DestroyInitInput(IfW_InitInp, errStat2, errMsg2)
      call InflowWind_DestroyInitOutput(IfW_InitOut, errStat2, errMsg2)
      call InflowWind_DestroyContState(IfW_x, errStat2, errMsg2)
      call InflowWind_DestroyDiscState(IfW_xd, errStat2, errMsg2)
      call InflowWind_DestroyMisc(IfW_m, errStat2, errMsg2)

   end if

   InitOut%Ver = AWAE_Ver

   ! Test the request output wind locations against grid information
      ! XY plane slices
   call AllocAry(p%OutDisWindZvalid, p%NOutDisWindXY, 'p%OutDisWindZvalid', ErrStat2, ErrMsg2); if(Failed()) return;
   p%OutDisWindZvalid = .true.
   do i = 1,p%NOutDisWindXY
      gridLoc = (p%OutDisWindZ(i) - p%LowRes%oXYZ(3)) / p%LowRes%dXYZ(3)
      if ( ( gridLoc < 0.0_ReKi ) .or. ( gridLoc > real(p%LowRes%nXYZ(3)-1, ReKi) ) ) then
         call SetErrStat(ErrID_Warn, "The requested low-resolution XY output slice location, Z="//TRIM(Num2LStr(p%OutDisWindZ(i)))//", is outside of the low-resolution grid. Ignoring this slice.", errStat, errMsg, RoutineName )
         p%OutDisWindZvalid(i) = .false.
      end if
   end do

      ! XZ plane slices
   call AllocAry(p%OutDisWindYvalid,p%NOutDisWindXZ,'p%OutDisWindYvalid', ErrStat2, ErrMsg2); if(Failed()) return;
   p%OutDisWindYvalid = .true.
   do i = 1,p%NOutDisWindXZ
      gridLoc = (p%OutDisWindY(i) - p%LowRes%oXYZ(2)) / p%LowRes%dXYZ(2)
      if ( ( gridLoc < 0.0_ReKi ) .or. ( gridLoc > real(p%LowRes%nXYZ(2)-1, ReKi) ) ) then
         call SetErrStat(ErrID_Warn, "The requested low-resolution XZ output slice location, Y="//TRIM(Num2LStr(p%OutDisWindY(i)))//", is outside of the low-resolution grid. Ignoring this slice.", errStat, errMsg, RoutineName )
         p%OutDisWindYvalid(i) = .false.
      end if
   end do

      ! YZ plane slices
   call AllocAry(p%OutDisWindXvalid,p%NOutDisWindYZ,'p%OutDisWindXvalid', ErrStat2, ErrMsg2); if(Failed()) return;
   p%OutDisWindXvalid = .true.
   do i = 1,p%NOutDisWindYZ
      gridLoc = (p%OutDisWindX(i) - p%LowRes%oXYZ(1)) / p%LowRes%dXYZ(1)
      if ( ( gridLoc < 0.0_ReKi ) .or. ( gridLoc > real(p%LowRes%nXYZ(1)-1, ReKi) ) ) then
         call SetErrStat(ErrID_Warn, "The requested low-resolution YZ output slice location, X="//TRIM(Num2LStr(p%OutDisWindX(i)))//", is outside of the low-resolution grid. Ignoring this slice.", errStat, errMsg, RoutineName )
         p%OutDisWindXvalid(i) = .false.
      end if
   end do
   if (errStat >= AbortErrLev) return


   !----------------------------------------------------------------------------
   ! Initialize inputs 
   !----------------------------------------------------------------------------

   allocate ( u%NumPlanes (                                                                      1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%NumPlanes.' )) return;
   allocate ( u%xhat_plane(                        3,                            0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%xhat_plane.')) return;
   allocate ( u%p_plane   (                        3,                            0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%p_plane.'   )) return;
   allocate ( u%Vx_wake   (1-p%NumRadii:p%NumRadii-1, 1-p%NumRadii:p%NumRadii-1, 0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%Vx_wake.'   )) return;
   allocate ( u%Vy_wake   (1-p%NumRadii:p%NumRadii-1, 1-p%NumRadii:p%NumRadii-1, 0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%Vy_wake.'   )) return;
   allocate ( u%Vz_wake   (1-p%NumRadii:p%NumRadii-1, 1-p%NumRadii:p%NumRadii-1, 0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%Vz_wake.'   )) return;
   allocate ( u%D_wake    (                                                      0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%D_wake.'    )) return;
   allocate ( u%WAT_k     (1-p%NumRadii:p%NumRadii-1, 1-p%NumRadii:p%NumRadii-1, 0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2 );  if (Failed0('u%WAT_k.'     )) return;

   u%NumPlanes  = 2.0_ReKi
   u%xhat_plane = 0.0_ReKi
   u%p_plane    = 0.0_ReKi
   u%Vx_wake    = 0.0_ReKi
   u%Vy_wake    = 0.0_ReKi
   u%Vz_wake    = 0.0_ReKi
   u%D_wake     = 0.0_ReKi
   u%WAT_k      = 0.0_ReKi


   !----------------------------------------------------------------------------
   ! Initialize outputs
   !----------------------------------------------------------------------------

   allocate (y%V_plane(3,0:p%MaxPlanes-1,1:p%NumTurbines), STAT=ErrStat2);  if (Failed0('y%V_plane.'   )) return;
   allocate (y%Vdist_High(1:p%NumTurbines),                STAT=ErrStat2);  if (Failed0('y%Vdist_High.')) return;
   do nt = 1, p%NumTurbines
      allocate (y%Vdist_High(nt)%data(3, 0:p%HighRes(nt)%nXYZ(1)-1, 0:p%HighRes(nt)%nXYZ(2)-1, 0:p%HighRes(nt)%nXYZ(3)-1, 0:p%n_high_low_p1), STAT=ErrStat2)
      if (Failed0('y%Vdist_High%data.')) return
      y%Vdist_High(nt)%data = 0.0_Siki
   end do

   allocate (y%Vx_wind_disk (1:p%NumTurbines), STAT=ErrStat2);  if (Failed0('y%Vx_rel_disk.')) return;
   allocate (y%TI_amb       (1:p%NumTurbines), STAT=ErrStat2);  if (Failed0('y%TI_amb.')) return;

   ! Set pointers to high resolution wind in InitOutput
   allocate(InitOut%Vdist_High(1:p%NumTurbines), STAT=ErrStat2 )
      if (errStat2 /= 0) call SetErrStat ( ErrID_Fatal, 'Could not allocate memory for y%Vdist_High.', errStat, errMsg, RoutineName )
   do nt = 1, p%NumTurbines
      InitOut%Vdist_High(nt)%data => y%Vdist_High(nt)%data
   end do

      ! This next step is not strictly necessary
   y%V_plane          = 0.0_Reki
   y%Vx_wind_disk     = 0.0_Reki
   y%TI_amb           = 0.0_Reki

   !----------------------------------------------------------------------------
   ! Initialize misc 
   !----------------------------------------------------------------------------
   ! Initialize misc vars : Note these are not the correct initializations because
   ! that would require valid input data, which we do not have here.  Instead we will check for
   ! an firstPass flag on the miscVars and if it is false we will properly initialize these state
   ! in CalcOutput or UpdateStates, as necessary.

   if ( p%NOutDisWindXY > 0 ) then
      ALLOCATE ( m%OutVizXYPlane(3,p%LowRes%nXYZ(1), p%LowRes%nXYZ(2),1) , STAT=ErrStat2 );  if (Failed0('the Fast.Farm OutVizXYPlane arrays.')) return;
      m%OutVizXYPlane = 0.0_SiKi
   end if
   if ( p%NOutDisWindYZ > 0 ) then
      ALLOCATE ( m%OutVizYZPlane(3,p%LowRes%nXYZ(2), p%LowRes%nXYZ(3),1) , STAT=ErrStat2 );  if (Failed0('the Fast.Farm OutVizYZPlane arrays.')) return;
      m%OutVizYZPlane = 0.0_SiKi
   end if
   if ( p%NOutDisWindXZ > 0 ) then
      ALLOCATE ( m%OutVizXZPlane(3,p%LowRes%nXYZ(1), p%LowRes%nXYZ(3),1) , STAT=ErrStat2 );  if (Failed0('the Fast.Farm OutVizXZPlane arrays.')) return;
      m%OutVizXZPlane = 0.0_SiKi
   end if

   ! miscvars to avoid the allocation per timestep
   allocate(m%Vamb_lowpol(    3, 0:p%n_rp_max*8 ),                             STAT=errStat2);  if (Failed0('m%Vamb_lowpol.'  )) return;
   allocate(m%Vamb_low(       3, 0:p%LowRes%nXYZ(1)-1 , 0:p%LowRes%nXYZ(2)-1 , 0:p%LowRes%nXYZ(3)-1 ), STAT=errStat2);  if (Failed0('m%Vamb_low.'     )) return;
   allocate(m%Vdist_low(      3, 0:p%LowRes%nXYZ(1)-1 , 0:p%LowRes%nXYZ(2)-1 , 0:p%LowRes%nXYZ(3)-1 ), STAT=errStat2);  if (Failed0('m%Vdist_low.'    )) return;
   allocate(m%Vdist_low_full( 3, 0:p%LowRes%nXYZ(1)-1 , 0:p%LowRes%nXYZ(2)-1 , 0:p%LowRes%nXYZ(3)-1 ), STAT=errStat2);  if (Failed0('m%Vdist_low_full')) return;
   m%Vamb_lowpol    = 0.0_ReKi
   m%Vamb_low       = 0.0_SiKi
   m%Vdist_low      = 0.0_SiKi
   m%Vdist_low_full = 0.0_SiKi

   allocate(m%Vamb_high(1:p%NumTurbines), STAT=ErrStat2);   if (Failed0('Could not allocate memory for m%Vamb_high.')) return;
   do nt = 1, p%NumTurbines
      allocate(m%Vamb_high(nt)%data(3,0:p%HighRes(nt)%nXYZ(1)-1, 0:p%HighRes(nt)%nXYZ(2)-1, 0:p%HighRes(nt)%nXYZ(3)-1, 0:p%n_high_low_p1), STAT=ErrStat2)
      if (Failed0('m%Vamb_high%data.')) return;
      m%Vamb_high(nt)%data = 0.0_SiKi
   end do

   allocate(m%parallelFlag( 0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%parallelFlag.')) return;   m%parallelFlag = .false.
   allocate(m%r_s(          0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%r_s.'         )) return;   m%r_s     = 0.0_ReKi 
   allocate(m%r_e(          0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%r_e.'         )) return;   m%r_e     = 0.0_ReKi
   allocate(m%rhat_s(     3,0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%rhat_s.'      )) return;   m%rhat_s  = 0.0_ReKi
   allocate(m%rhat_e(     3,0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%rhat_e.'      )) return;   m%rhat_e  = 0.0_ReKi
   allocate(m%pvec_cs(    3,0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%pvec_cs.'     )) return;   m%pvec_cs = 0.0_ReKi
   allocate(m%pvec_ce(    3,0:p%MaxPlanes-2,1:p%NumTurbines ), STAT=errStat2);   if (Failed0('m%pvec_ce.'     )) return;   m%pvec_ce = 0.0_ReKi

   ! WAT - store array of disk average velocities for all turbines
   call AllocAry(m%V_amb_low_disk,3,p%NumTurbines,'m%V_amb_low_disk', ErrStat2, ErrMsg2); if(Failed()) return;
   m%V_amb_low_disk=0.0_ReKi ! IMPORTANT ALLOCATION. This misc var is not set before a low res calcoutput
   xd%Ufarm = 0.0_ReKi        ! farm-average ambient velocity; set in AWAE_UpdateStates
   y%Ufarm  = 0.0_ReKi

   ! Initialize array to hold all wake plane point data used in constructing the KdTree
   call AllocAry(m%AllPlanePoints, 2, p%MaxPlanes*p%NumTurbines, 'm%AllPlanePoints', ErrStat2, ErrMsg2); if(Failed()) return;

   ! Create array to hold data associated with the points in the KdTree (plane and turbine indices for each point)
   call AllocAry(m%KdTPointData, 2, p%MaxPlanes*p%NumTurbines, 'm%KdTPointData', ErrStat2, ErrMsg2); if(Failed()) return;

   ! Create array to hold KdTree search result indices (reduces allocations but keeps search from being done in parallel)
   call AllocAry(m%KdTResults, max(p%MaxPlanes*p%NumTurbines, p%MaxPlanes*size(p%LowRes%WakeChunks)), 'm%KdTResults', ErrStat2, ErrMsg2); if(Failed()) return;

   ! Create array to hold the start and end plane index of the source turbine wake for each destination turbine
   ! array dimensions = (start & end plane index, wake source turbine, destination turbine)
   call AllocAry(m%iPlaneTurbTurb, 2, p%NumTurbines, p%NumTurbines, "m%iPlaneTurbTurb", ErrStat2, ErrMsg2); if(Failed()) return;

   ! Create array to hold the start and end plane index of the source turbine wake for each destination low-res chunk
   ! array dimensions = (start & end plane index, wake source turbine, destination low-res grid chunk)
   call AllocAry(m%iPlaneTurbChunk, 2, p%NumTurbines, size(p%LowRes%WakeChunks), "m%iPlaneTurbChunk", ErrStat2, ErrMsg2); if(Failed()) return;

   ! Allocate array for holding flags for if the chunk was updated because it had wake pass through it
   call AllocAry(m%LowResChunkHasWake, size(p%LowRes%WakeChunks), "m%LowResChunkHasWake", ErrStat2, ErrMsg2); if(Failed()) return;

   ! Initialize the KdTree with no active points
   call kdtree_build(m%KdT, m%AllPlanePoints(:,1:1), n_max=p%MaxPlanes*p%NumTurbines)
   
   ! Flag per turbine: the first wake-plane domain-exit warning has been issued
   allocate(m%PlaneExitWarned(1:p%NumTurbines), STAT=ErrStat2);   if (Failed0('m%PlaneExitWarned.')) return;
   m%PlaneExitWarned = .false.

   ! Read-in the ambient wind data for the initial calculate output
   call AWAE_UpdateStates(0, u, p, x, xd, z, OtherState, m, errStat2, errMsg2 ); if(Failed()) return;

contains
   subroutine CheckModAmb3Boundaries()
      real(ReKi)                       :: Dxyz
      real(ReKi)                       :: ff_lim(2)
      real(ReKi)                       :: hr_lim(2)
      real(ReKi),          parameter   :: GridTol = 1.0E-3  ! Tolerance from IfW for checking the high-res grid (Mod_AmbWind=3 only).
      character(1024)                  :: tmpMsg

      associate(ff => p%IfW(nt)%FlowField, wfi => IfW_InitOut%WindFileInfo)

      tmpMsg = NewLine//NewLine//'Turbine '//trim(Num2LStr(nt))//' -- Mod_AmbWind=3 requires the FAST.Farm high-res grid '// &
               'is entirely contained within the flow-field from InflowWind. '//NewLine//' Try setting:'//NewLine

      ! check Z limits, if ZRange is limited (we don't care what kind of wind)
      if (wfi%ZRange_Limited) then

         ! flow field limits (with grid tolerance)
         ff_lim(1) = p%HighRes(nt)%WT_Position(3) + wfi%ZRange(1) - GridTol
         ff_lim(2) = p%HighRes(nt)%WT_Position(3) + wfi%ZRange(2) + GridTol

         ! high-res Z limits
         hr_lim(1) = p%HighRes(nt)%oXYZ(3)
         hr_lim(2) = p%HighRes(nt)%oXYZ(3) + p%HighRes(nt)%Size(3)

         if ((hr_lim(1) < ff_lim(1))   .or.  &
             (hr_lim(2) > ff_lim(2)) ) then
            ErrStat2 = ErrID_Fatal
            ErrMsg2  = trim(tmpMsg)// &
                       '    Z0_high = '//trim(Num2LStr(p%HighRes(nt)%WT_Position(3)+wfi%ZRange(1)))
            if (allocated(ff%Grid3D%Vel)) then
               Dxyz = abs(wfi%ZRange(2)-wfi%ZRange(1))/(real(p%HighRes(nt)%nXYZ(3),ReKi)-1.0_ReKi)
               ErrMsg2=trim(ErrMsg2)//NewLine//'    dZ_High = '//trim(Num2LStr(Dxyz))
               call SetErrStat ( errStat2, errMsg2, errStat, errMsg, RoutineName )
            endif
            ErrMsg2=NewLine//' for Turbine '//trim(Num2LStr(nt))
         endif
      endif

      ! check FlowField Y limits if range limited.  Depends on orientation of winds.
      if (wfi%YRange_Limited) then
         ! wind X aligned with high-res X
         if ((.not. ff%RotateWindBox) .or. EqualRealNos(abs(ff%PropagationDir),Pi)) then
            ! flow field limits (with grid tolerance)
            ff_lim(1) = p%HighRes(nt)%WT_Position(2) + wfi%YRange(1) - GridTol
            ff_lim(2) = p%HighRes(nt)%WT_Position(2) + wfi%YRange(2) + GridTol
            ! high-res Y limits
            hr_lim(1) = p%HighRes(nt)%oXYZ(2)
            hr_lim(2) = p%HighRes(nt)%oXYZ(2) + p%HighRes(nt)%Size(2)
            if ((hr_lim(1) < ff_lim(1))   .or.  &
                (hr_lim(2) > ff_lim(2)) ) then
               ErrStat2 = ErrID_Fatal
               ErrMsg2  = trim(tmpMsg)// &
                          '    Y0_high = '//trim(Num2LStr(p%HighRes(nt)%WT_Position(2)+wfi%YRange(1)))
               if (allocated(ff%Grid3D%Vel)) then
                  Dxyz = abs(wfi%YRange(2)-wfi%YRange(1))/(real(p%HighRes(nt)%nXYZ(2),ReKi)-1.0_ReKi)
                  ErrMsg2=trim(ErrMsg2)//NewLine//'    dY_High = '//trim(Num2LStr(Dxyz))
                  call SetErrStat ( errStat2, errMsg2, errStat, errMsg, RoutineName )
               endif
               ErrMsg2=NewLine//' for Turbine '//trim(Num2LStr(nt))
            endif

         ! wind X aligned with high-res Y
         elseif (EqualRealNos(abs(ff%PropagationDir),PiBy2)) then
            ! flow field limits (with grid tolerance)
            ff_lim(1) = p%HighRes(nt)%WT_Position(1) + wfi%YRange(1) - GridTol
            ff_lim(2) = p%HighRes(nt)%WT_Position(1) + wfi%YRange(2) + GridTol
            ! high-res X limits
            hr_lim(1) = p%HighRes(nt)%oXYZ(1)
            hr_lim(2) = p%HighRes(nt)%oXYZ(1) + (real(p%HighRes(nt)%nXYZ(1),ReKi)-1.0_ReKi)*p%HighRes(nt)%dXYZ(1)
            if ((hr_lim(1) < ff_lim(1))   .or.  &
                (hr_lim(2) > ff_lim(2)) ) then
               ErrStat2 = ErrID_Fatal
               ErrMsg2  = trim(tmpMsg)// &
                          '    X0_high = '//trim(Num2LStr(p%HighRes(nt)%WT_Position(1)+wfi%YRange(1)))
               if (allocated(ff%Grid3D%Vel)) then
                  Dxyz = abs(wfi%YRange(2)-wfi%YRange(1))/(real(p%HighRes(nt)%nXYZ(1),ReKi)-1.0_ReKi)
                  ErrMsg2=trim(ErrMsg2)//NewLine//'    dX_High = '//trim(Num2LStr(Dxyz))
                  call SetErrStat ( errStat2, errMsg2, errStat, errMsg, RoutineName )
               endif
               ErrMsg2=NewLine//' for Turbine '//trim(Num2LStr(nt))
            endif
         elseif (.not. EqualRealNos(ff%PropagationDir,0.0_ReKi))  then        ! wind not aligned with X or Y.  This is not allowed at present
            ErrStat2 = ErrID_Fatal
            ErrMsg2  = NewLine//NewLine//'Turbine '//trim(Num2LStr(nt))//' -- Mod_AmbWind=3 requires InflowWind propagation direction alignment with X or Y (0, 90, 180, 270 degrees).'
         endif
      endif
      end associate
   end subroutine CheckModAmb3Boundaries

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
      Failed0 = ErrStat >= AbortErrLev
   end function Failed0
end subroutine AWAE_Init

!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is called at the end of the simulation.
subroutine AWAE_End( u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
      type(AWAE_InputType),           intent(inout)  :: u           !< System inputs
      type(AWAE_ParameterType),       intent(inout)  :: p           !< Parameters
      type(AWAE_ContinuousStateType), intent(inout)  :: x           !< Continuous states
      type(AWAE_DiscreteStateType),   intent(inout)  :: xd          !< Discrete states
      type(AWAE_ConstraintStateType), intent(inout)  :: z           !< Constraint states
      type(AWAE_OtherStateType),      intent(inout)  :: OtherState  !< Other states
      type(AWAE_OutputType),          intent(inout)  :: y           !< System outputs
      type(AWAE_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
      integer(IntKi),                 intent(  out)  :: errStat     !< Error status of the operation
      character(*),                   intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

      integer(IntKi)                                 :: nt          !< loop counter

         ! Initialize errStat
      errStat = ErrID_None
      errMsg  = ""

#ifdef FF_TIMING_PRINTS
      ! Report how much of the low-res AMReX data the partial reads skipped
      if (p%PartialLowRead) then
         call WrScr('')
         call WrScr('AWAE low-res AMReX reads: '//trim(Num2LStr(m%NumPartialReads))//' partial, '// &
                    trim(Num2LStr(m%NumFullReads))//' full.')
         if (m%NumBoxesTotal > 0.0_R8Ki) then
            call WrScr('   Partial reads read '//trim(Num2LStr(real(m%NumBoxesRead,ReKi)))//' of '// &
                       trim(Num2LStr(real(m%NumBoxesTotal,ReKi)))//' boxes ('// &
                       trim(Num2LStr(real(100.0_R8Ki*m%NumBoxesRead/m%NumBoxesTotal,ReKi)))//'%).')
         end if
      end if
#endif

      ! Write .vtk.series files for disturbed-wind output slices
      do nt = 1, p%NOutDisWindXY
         if (.not. p%OutDisWindZvalid(nt)) cycle
         call Write_DisWind_Series(p, "DisXY", nt)
      end do
      do nt = 1, p%NOutDisWindYZ
         if (.not. p%OutDisWindXvalid(nt)) cycle
         call Write_DisWind_Series(p, "DisYZ", nt)
      end do
      do nt = 1, p%NOutDisWindXZ
         if (.not. p%OutDisWindYvalid(nt)) cycle
         call Write_DisWind_Series(p, "DisXZ", nt)
      end do

      ! Write .vtk.series files for the disturbed-wind volumes: the low-res grid and one high-res grid per turbine
      if (p%WrDisWind) then
         call Write_Step_Series(p, "Low.Dis", DisWindVTKExt(p))
         do nt = 1, p%NumTurbines
            call Write_Step_Series(p, "HighT"//trim(Num2LStr(nt))//".Dis", DisWindVTKExt(p))
         end do
      end if

      if (p%WrAMReXBoxes) call Write_Step_Series(p, "Low.AMReXBoxes",   ".vtk")
      if (p%WrWakeChunks) call Write_Step_Series(p, "Low.kdtreeChunks", ".vtk")

      if (p%WrPlanes) then
         ! Write final ParaView .vtk.series files for wake planes
         call Write_WakePlane_Series(p, m)
         call Write_WireFrame_Series(p)
      endif

      ! Destroy InflowWind data
      select case(p%Mod_AmbWind)
      case (2)
         call InflowWind_DestroyInput(m%u_IfW_Low, errStat, errMsg)
         call InflowWind_DestroyParam(p%IfW(0), errStat, errMsg)
         call InflowWind_DestroyOutput(m%y_IfW_Low, errStat, errMsg)
      case (3)
         call InflowWind_DestroyInput(m%u_IfW_Low, errStat, errMsg)
         call InflowWind_DestroyParam(p%IfW(0), errStat, errMsg)
         call InflowWind_DestroyOutput(m%y_IfW_Low, errStat, errMsg)
         do nt = 1,p%NumTurbines
            call InflowWind_DestroyInput(m%u_IfW_High(nt), errStat, errMsg)
            call InflowWind_DestroyParam(p%IfW(nt), errStat, errMsg)
            call InflowWind_DestroyOutput(m%y_IfW_High(nt), errStat, errMsg)
         end do
      end select

      ! Destroy the input data:
      call AWAE_DestroyInput( u, errStat, errMsg )

      ! Destroy the parameter data:
      call AWAE_DestroyParam( p, errStat, errMsg )

      ! Destroy the state data:
      call AWAE_DestroyContState(   x,           errStat, errMsg )
      call AWAE_DestroyDiscState(   xd,          errStat, errMsg )
      call AWAE_DestroyConstrState( z,           errStat, errMsg )
      call AWAE_DestroyOtherState(  OtherState,  errStat, errMsg )
      call AWAE_DestroyMisc(        m,           errStat, errMsg )

      ! Destroy the output data:
      call AWAE_DestroyOutput( y, errStat, errMsg )

end subroutine AWAE_End
!----------------------------------------------------------------------------------------------------------------------------------
!> Read the low-resolution AMReX plotfile for step n (Mod_AmbWind = 4). With partial reads, the wake-grid interactions
!! are computed from the current wake planes and ComputeReadMask chooses between a partial and a full read.
!! Cells that are not read are NaN, so any use of them fails visibly instead of using stale wind; they appear as NaN
!! in the disturbed-wind VTK output.
subroutine ReadLowResAMReX(n, u, p, m, errStat, errMsg)
   integer(IntKi),           intent(in   ) :: n          !< Low-resolution time step to read
   type(AWAE_InputType),     intent(in   ) :: u          !< Inputs (wake planes)
   type(AWAE_ParameterType), intent(in   ) :: p          !< Parameters
   type(AWAE_MiscVarType),   intent(inout) :: m          !< Misc variables (Vamb_low and read bookkeeping)
   integer(IntKi),           intent(  out) :: errStat    !< Error status of the operation
   character(*),             intent(  out) :: errMsg     !< Error message if errStat /= ErrID_None

   character(*), parameter :: RoutineName = 'ReadLowResAMReX'
   integer(IntKi)          :: errStat2
   character(ErrMsgLen)    :: errMsg2
   integer(IntKi)          :: nBoxesRead, nBoxes   ! AMReX boxes read by a partial read, and boxes in the plotfile
#ifdef FF_TIMING_PRINTS
   real(DbKi)              :: tmSerA, tmParA
#endif

   errStat = ErrID_None
   errMsg  = ""

   if (p%PartialLowRead) then
#ifdef FF_TIMING_PRINTS
      call cpu_time(tmSerA)
      tmParA = AWAE_WallTime()
#endif
      call CalcWakePointTurbineGridInteractions(p, m, u)
      call ComputeReadMask(p, u, m)
#ifdef FF_TIMING_PRINTS
      call AWAE_AddStageTiming('ActiveRegion', tmSerA, tmParA)
#endif
   else
      m%ReadFullDomain = .true.
   end if

   if (m%ReadFullDomain) then
      call ReadWindAMReX(0, n, p, m%Vamb_low, errStat2, errMsg2)
      call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) return
      m%NumFullReads = m%NumFullReads + 1
      m%LowBoxesReadStep = -1
   else
      m%Vamb_low = ieee_value(0.0_SiKi, ieee_quiet_nan)
      call ReadWindAMReX_Partial(0, n, p, m%Vamb_low, m%ReadMask, errStat2, errMsg2, nBoxesRead, nBoxes)
      call SetErrStat(errStat2, errMsg2, errStat, errMsg, RoutineName)
      if (errStat >= AbortErrLev) return
      m%NumPartialReads = m%NumPartialReads + 1
      m%NumBoxesRead    = m%NumBoxesRead  + real(nBoxesRead, R8Ki)
      m%NumBoxesTotal   = m%NumBoxesTotal + real(nBoxes, R8Ki)
      m%LowBoxesReadStep = nBoxesRead
   end if
end subroutine ReadLowResAMReX
!----------------------------------------------------------------------------------------------------------------------------------
!> Loose coupling routine for solving for constraint states, integrating continuous states, and updating discrete and other states.
!! Continuous, constraint, discrete, and other states are updated for t + Interval
!! Populates the ambient wind data in low and high resolution grids that is needed for t+dt, i.e., n+1
subroutine AWAE_UpdateStates(n, u, p, x, xd, z, OtherState, m, errStat, errMsg)
   integer(IntKi),                   intent(in   ) :: n          !< Current simulation time step n = 0,1,...
   type(AWAE_InputType),             intent(inout) :: u          !< Inputs at utimes (out only for mesh record-keeping in ExtrapInterp routine)
   type(AWAE_ParameterType),         intent(in   ) :: p          !< Parameters
   type(AWAE_ContinuousStateType),   intent(inout) :: x          !< Input: Continuous states at t;
                                                                 !!   Output: Continuous states at t + Interval
   type(AWAE_DiscreteStateType),     intent(inout) :: xd         !< Input: Discrete states at t;
                                                                 !!   Output: Discrete states at t  + Interval
   type(AWAE_ConstraintStateType),   intent(inout) :: z          !< Input: Constraint states at t;
                                                                 !!   Output: Constraint states at t+dt
   type(AWAE_OtherStateType),        intent(inout) :: OtherState !< Input: Other states at t;
                                                                 !!   Output: Other states at t+dt
   type(AWAE_MiscVarType), target,   intent(inout) :: m          !< Misc/optimization variables
   integer(IntKi),                   intent(  out) :: errStat    !< Error status of the operation
   character(*),                     intent(  out) :: errMsg     !< Error message if errStat /= ErrID_None

   character(*), parameter    :: RoutineName = 'AWAE_UpdateStates'
   integer(intKi)             :: errStat2          ! temporary Error status
   character(ErrMsgLen)       :: errMsg2           ! temporary Error message
   type(AWAE_InputType)       :: uInterp           ! Interpolated/Extrapolated input
   integer(IntKi)             :: n_high_low, nt, i_hl
   integer(IntKi)             :: i,j,k,c
   real(ReKi), pointer        :: V_Grid(:,:,:,:)
   real(ReKi), allocatable    :: AccUVW(:,:)
   logical                    :: WriteWindVTK
   real(DbKi)                 :: t
#ifdef FF_TIMING_PRINTS
   real(DbKi)                                      :: tmSer0, tmPar0
#endif

   errStat = ErrID_None
   errMsg  = ""

#ifdef FF_TIMING_PRINTS
   if (len_trim(AWAE_TimingPrefix) == 0) AWAE_TimingPrefix = 'US:AWAE:UpdateStates'
#endif
   ! If last time step, don't populate high-resolution grid
   if (n == (p%NumDT - 1)) then
      n_high_low = 0
   else
      n_high_low = p%n_high_low
   end if

   ! Current simulation time
   t = n * p%DT_low

   !----------------------------------------------------------------------------
   ! Populate low resolution grids based on ambient wind source
   !----------------------------------------------------------------------------

#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif

   select case (p%Mod_AmbWind)

   ! File-based ambient wind
   case (1)
   
      ! Read from file the ambient flow for the n time step
      call ReadLowResWindVTK(n, p, m%Vamb_Low, errStat2, errMsg2);   if (Failed()) return;

   ! InflowWind-based ambient wind (single or multiple instances)
   case (2, 3)

      ! Calculate the low-resolution grid inflow velocities
      call IfW_FlowField_GetVelAcc(p%IfW(0)%FlowField, 1, t, p%LowRes%GridPoints, m%y_IfW_Low%VelocityUVW, AccUVW, errStat2, errMsg2)
      if (Failed()) return
      
      ! Transfer velocities to low resolution grid
      V_Grid(lbound(m%Vamb_low,1):ubound(m%Vamb_low,1),&
             lbound(m%Vamb_low,2):ubound(m%Vamb_low,2),&
             lbound(m%Vamb_low,3):ubound(m%Vamb_low,3),&
             lbound(m%Vamb_low,4):ubound(m%Vamb_low,4)) => m%y_IfW_Low%VelocityUVW
      m%Vamb_Low = V_Grid

   ! AMReX-based inflow
   case (4)

      ! With partial reads, the n = 0 read (from AWAE_Init) waits until the initial wake planes exist: it is done
      ! in the first AWAE_CalcOutput call with valid planes (FARM_InitialCO), which is the first use of the
      ! data. Until then m%Vamb_low holds zeros, so the first initial call computes on zeros (its outputs
      ! are set to zero anyway). Every later step reads here, after Transfer_WD_to_AWAE.
      if (p%PartialLowRead .and. n == 0) then
         m%LowReadPending = .true.
         m%Vamb_low       = 0.0_SiKi
      else
         m%LowReadPending = .false.
         call ReadLowResAMReX(n, u, p, m, errStat2, errMsg2)
         if (Failed()) return
      end if

   end select

#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('PopulateLowRes', tmSer0, tmPar0)
#endif

   !----------------------------------------------------------------------------
   ! Populate high-resolution grid based on ambient wind source
   !----------------------------------------------------------------------------

#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif

   select case (p%Mod_AmbWind)

   ! File-based ambient wind
   case (1)

      !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(nt, i_hl, errStat2, errMsg2) &
      !$OMP SHARED(p, n_high_low, n, m, errStat, errMsg, AbortErrLev)
      do nt = 1,p%NumTurbines

         ! Copy T=T_low_previous-DT_high (end-1 index in Vamb_high) into T=T_low_now-DT_high (0 index in Vamb_high).  Note that n starts at 0
         if (n /= 0_IntKi)   m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,ubound(m%Vamb_high(nt)%data,5)-1)

         do i_hl=0, n_high_low
            
            ! read from file the ambient flow for the current time step
            call ReadHighResWindVTK(nt, n*p%n_high_low + i_hl, p, m%Vamb_high(nt)%data(:,:,:,:,i_hl+1), errStat2, errMsg2)
            if (ErrStat2 >= AbortErrLev) then
               !$OMP CRITICAL  ! Needed to avoid data race on ErrStat and ErrMsg
                call SetErrStat( ErrStat2, ErrMsg2, errStat, errMsg, RoutineName )
               !$OMP END CRITICAL
            endif
         end do

         ! Special handling at T=0 for time slice at -DT_high (0 index in Vamb_high).  Note that n starts at 0
         !  -> Copy T=0 data into T=-DT_high for AD extrap/interp
         if (n == 0_IntKi)   m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,1)

      end do
      !$OMP END PARALLEL DO  

      if (errStat >= AbortErrLev) return 

   ! Single InflowWind instance
   case (2)

      ! Loop through turbines
      do nt = 1, p%NumTurbines

         ! Copy T=T_low_previous-DT_high (end-1 index in Vamb_high) into T=T_low_now-DT_high (0 index in Vamb_high).  Note that n starts at 0
         if (n /= 0_IntKi)   m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,ubound(m%Vamb_high(nt)%data,5)-1)

         ! Loop through high resolution grids
         do i_hl = 0, n_high_low

            ! Calculate wind velocities at grid locations from InflowWind
            call IfW_FlowField_GetVelAcc(p%IfW(0)%FlowField, 1, t + i_hl*p%DT_high, &
                                         m%u_IfW_High(nt)%PositionXYZ, &
                                         m%y_IfW_High(nt)%VelocityUVW, AccUVW, errStat2, errMsg2)
            if (Failed()) return

            ! Transfer velocities to high resolution grid
            V_Grid(lbound(m%Vamb_high(nt)%data,1):ubound(m%Vamb_high(nt)%data,1),&
                   lbound(m%Vamb_high(nt)%data,2):ubound(m%Vamb_high(nt)%data,2),&
                   lbound(m%Vamb_high(nt)%data,3):ubound(m%Vamb_high(nt)%data,3),&
                   lbound(m%Vamb_high(nt)%data,4):ubound(m%Vamb_high(nt)%data,4)) => m%y_IfW_High(nt)%VelocityUVW
            m%Vamb_high(nt)%data(:,:,:,:,i_hl+1) = V_Grid
         end do

         ! Special handling at T=0 for time slice at -DT_high (0 index in Vamb_high).  Note that n starts at 0
         !  -> Copy T=0 data into T=-DT_high for AD extrap/interp
         if (n == 0_IntKi) m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,1)

      end do

   ! Multiple InflowWind instances (one per turbine)
   case (3)

      ! Loop through turbines
      do nt = 1, p%NumTurbines

         ! Copy T=T_low_previous-DT_high (end-1 index in Vamb_high) into T=T_low_now-DT_high (0 index in Vamb_high).  Note that n starts at 0
         if (n /= 0_IntKi) m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,ubound(m%Vamb_high(nt)%data,5)-1)

         ! Loop through high resolution grids
         do i_hl = 0, n_high_low

            ! Calculate wind velocities at grid locations from InflowWind
            call IfW_FlowField_GetVelAcc(p%IfW(nt)%FlowField, 1, t + i_hl*p%DT_high, &
                                         m%u_IfW_High(nt)%PositionXYZ, &
                                         m%y_IfW_High(nt)%VelocityUVW, AccUVW, errStat2, errMsg2)
            if (Failed()) return

            ! Transfer velocities to high resolution grid
            V_Grid(lbound(m%Vamb_high(nt)%data,1):ubound(m%Vamb_high(nt)%data,1),&
                   lbound(m%Vamb_high(nt)%data,2):ubound(m%Vamb_high(nt)%data,2),&
                   lbound(m%Vamb_high(nt)%data,3):ubound(m%Vamb_high(nt)%data,3),&
                   lbound(m%Vamb_high(nt)%data,4):ubound(m%Vamb_high(nt)%data,4)) => m%y_IfW_High(nt)%VelocityUVW
            m%Vamb_high(nt)%data(:,:,:,:,i_hl+1) = V_Grid
         end do

         ! Special handling at T=0 for time slice at -DT_high.  Note that n starts at 0
         !  -> Copy T=0 data into T=-DT_high for AD extrap/interp
         if (n == 0_IntKi) m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,1)

      end do

   ! AMReX-based ambient wind
   case (4)

      ! Loop through turbines
      do nt = 1, p%NumTurbines

         ! Copy T=T_low_previous-DT_high (end-1 index in Vamb_high) into T=T_low_now-DT_high (0 index in Vamb_high).  Note that n starts at 0
         if (n /= 0_IntKi) m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,ubound(m%Vamb_high(nt)%data,5)-1)

         ! Loop through high resolution grids
         do i_hl = 0, n_high_low

            call ReadWindAMReX(nt, n*p%n_high_low + i_hl, p, m%Vamb_high(nt)%data(:,:,:,:,i_hl+1), errStat2, errMsg2)
            if (Failed()) return

         end do

         ! Special handling at T=0 for time slice at -DT_high.  Note that n starts at 0
         !  -> Copy T=0 data into T=-DT_high for AD extrap/interp
         if (n == 0_IntKi) m%Vamb_high(nt)%data(:,:,:,:,0) = m%Vamb_high(nt)%data(:,:,:,:,1)

      end do

   end select

#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('PopulateHighRes', tmSer0, tmPar0)
#endif

   !----------------------------------------------------------------------------
   ! Farm-average ambient velocity: mean of the disk-averaged ambient velocity of all turbines.
   ! Always computed (not only for WAT): it is the background drift applied to wake planes that
   ! have left the low-resolution domain, and it is passed to WakeDynamics as the dominant flow
   ! direction.
   !----------------------------------------------------------------------------
   xd%Ufarm = 0.0_ReKi
   do nt=1,p%NumTurbines
      xd%Ufarm = xd%Ufarm + m%V_amb_low_disk(:,nt)
   enddo
   xd%Ufarm(1:3) = xd%Ufarm(1:3) / real(p%NumTurbines,ReKi)

   !----------------------------------------------------------------------------
   ! Propagate WAT tracer
   !----------------------------------------------------------------------------

   if (p%WAT_Enabled) then

#ifdef FF_TIMING_PRINTS
      call cpu_time(tmSer0)
      tmPar0 = AWAE_WallTime()
#endif

      ! add mean velocity * dt to the tracer for the position of the WAT box
      xd%WAT_B_Box = xd%WAT_B_Box + xd%Ufarm*real(p%dt_low,ReKi)

#ifdef FF_TIMING_PRINTS
      call AWAE_AddStageTiming('PropagateWAT', tmSer0, tmPar0)
#endif
   endif

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function Failed
end subroutine AWAE_UpdateStates


!----------------------------------------------------------------------------------------------------------------------------------
!> Routine for computing outputs, used in both loose and tight coupling.
!! This subroutine is used to compute the output channels (motions and loads) and place them in the WriteOutput() array.
!! The descriptions of the output channels are not given here. Please see the included OutListParameters.xlsx sheet for
!! for a complete description of each output parameter.
subroutine AWAE_CalcOutput( t, u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
! NOTE: no matter how many channels are selected for output, all of the outputs are calcalated
! All of the calculated output channels are placed into the m%AllOuts(:), while the channels selected for outputs are
! placed in the y%WriteOutput(:) array.
   use VTK
   real(DbKi),                     intent(in   )  :: t           !< Current simulation time in seconds
   type(AWAE_InputType), target,   intent(in   )  :: u           !< Inputs at Time t
   type(AWAE_ParameterType),       intent(in   )  :: p           !< Parameters
   type(AWAE_ContinuousStateType), intent(in   )  :: x           !< Continuous states at t
   type(AWAE_DiscreteStateType),   intent(in   )  :: xd          !< Discrete states at t
   type(AWAE_ConstraintStateType), intent(in   )  :: z           !< Constraint states at t
   type(AWAE_OtherStateType),      intent(in   )  :: OtherState  !< Other states at t
   type(AWAE_OutputType),          intent(inout)  :: y           !< Outputs computed at t (Input only so that mesh con-
                                                                 !!   nectivity information does not have to be recalculated)
   type(AWAE_MiscVarType),         intent(inout)  :: m           !< Misc/optimization variables
   integer(IntKi),                 intent(  out)  :: errStat     !< Error status of the operation
   character(*),                   intent(  out)  :: errMsg      !< Error message if errStat /= ErrID_None

   character(p%VTK_tWidth)                        :: Tstr        ! string for current VTK write-out step (padded with zeros)
   integer(intKi)                                 :: i, j, k
   integer(intKi)                                 :: PrevPoint

   integer(intKi)                                 :: ErrStat2
   character(ErrMsgLen)                           :: ErrMsg2
   character(*), parameter                        :: RoutineName = 'AWAE_CalcOutput'
   integer(intKi)                                 :: n, n_high
   character(3)                                   :: PlaneNumStr ! 2 digit number of the output plane
   CHARACTER(1024)                                :: FileName
   INTEGER(IntKi)                                 :: Un          ! unit number of opened file
   logical                                        :: WriteWindVTK
#ifdef FF_TIMING_PRINTS
   real(DbKi)                                     :: tmSer0, tmPar0
#endif

   errStat = ErrID_None
   errMsg  = ""

   ! some variables and indexing
   n = nint(t / p%dt_low)
   n_high =  n*p%n_high_low

   ! Farm-average ambient velocity (updated in AWAE_UpdateStates); WakeDynamics uses it for the dominant flow direction
   y%Ufarm = xd%Ufarm

   ! Deferred n = 0 low-res read (partial AMReX reads, see AWAE_UpdateStates): done in the first call with wake planes
   ! from WakeDynamics. The first call in FARM_InitialCO has zeroed inputs (all plane normals zero) and is skipped.
   if (m%LowReadPending) then
      if (any(u%xhat_plane(1,0,:) /= 0.0_ReKi .or. u%xhat_plane(2,0,:) /= 0.0_ReKi .or. u%xhat_plane(3,0,:) /= 0.0_ReKi)) then
         call ReadLowResAMReX(n, u, p, m, errStat2, errMsg2);   if (Failed()) return
         m%LowReadPending = .false.
      end if
   end if

#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif
   call ComputeLocals(n, u, p, y, m, errStat2, errMsg2);                if (Failed()) return;
#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('ComputeLocals', tmSer0, tmPar0)
#endif

   ! Set flag to write wind VTK files if it's the correct step
   WriteWindVTK = mod(n, p%WrDisSkp1) == 0

   !----------------------------------------------------------------------------
   ! Calculate the wake planes that interact with the grids. Populates:
   !  m%iPlaneTurbChunk(2,p%NumTurbines,size(p%LowRes%WakeChunks)) (Low-res grid)
   !  m%iPlaneTurbTurb(2,p%NumTurbines,p%NumTurbines) (High-res grid)
   !----------------------------------------------------------------------------

#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif
   call CalcWakePointTurbineGridInteractions(p, m, u)
#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('CalcWakePointTurbineGridInteractions', tmSer0, tmPar0)
#endif

   ! high-res
#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif
   call HighResGridCalcOutput(n_high, u, p, xd, y, m, errStat2, errMsg2);   if (Failed()) return;
#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('HighResGridCalcOutput', tmSer0, tmPar0)
#endif

   ! Low-resolution grid output
#ifdef FF_TIMING_PRINTS
   call cpu_time(tmSer0)
   tmPar0 = AWAE_WallTime()
#endif
   call LowResGridCalcOutput(n, u, p, xd, y, m, ErrStat2, ErrMsg2)
   if (Failed()) return
#ifdef FF_TIMING_PRINTS
   call AWAE_AddStageTiming('LowResGridCalcOutput', tmSer0, tmPar0)
#endif

   ! If it's time to write wind VTK files
   if (WriteWindVTK) then
#ifdef FF_TIMING_PRINTS
      call cpu_time(tmSer0)
      tmPar0 = AWAE_WallTime()
#endif

      if (p%WrDisWind) then
         call WriteDisWindFiles(n, p%WrDisSkp1, p, y, m, ErrStat2, ErrMsg2)
         if (Failed()) return
      end if

      ! TimeStamp
      write(Tstr, '(i' // trim(Num2LStr(p%VTK_tWidth)) //'.'// trim(Num2LStr(p%VTK_tWidth)) // ')') n/p%WrDisSkp1 ! TODO use n instead..

      ! XY plane slices
      do k = 1, p%NOutDisWindXY
         ! skip if invalid
         if (.not. p%OutDisWindZvalid(k)) cycle
         write(PlaneNumStr, '(i3.3)') k
         call ExtractSlice(XYSlice, p%OutDisWindZ(k), p%LowRes%oXYZ(3), p%LowRes%nXYZ(3), p%LowRes%nXYZ(1), p%LowRes%nXYZ(2), p%LowRes%dXYZ(3), m%Vdist_low_full, m%outVizXYPlane(:,:,:,1))

         ! Create the output vtk file with naming <WindFilePath>/Low/DisXY<k>.t<n/p%WrDisSkp1>.vtk
         FileName = trim(p%OutFileFFvtkRoot)//".Low.DisXY"//PlaneNumStr//"."//trim(Tstr)//DisWindVTKExt(p)
         call WrVTK_SP_header(FileName, "Low resolution, disturbed wind of XY Slice at time = "//trim(num2lstr(t))//" seconds.", Un, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p));   if (Failed()) return;
         call WrVTK_SP_vectors3D(Un, "Velocity", &
                                 [p%LowRes%nXYZ(1), p%LowRes%nXYZ(2), 1_IntKi], &
                                 [p%LowRes%oXYZ(1), p%LowRes%oXYZ(2), p%OutDisWindZ(k)], &
                                 p%LowRes%dXYZ, m%outVizXYPlane, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p))
         if (Failed()) return
      end do

      ! YZ plane slices
      do k = 1, p%NOutDisWindYZ
         ! skip if invalid
         if (.not. p%OutDisWindXvalid(k)) cycle
         write(PlaneNumStr, '(i3.3)') k
         call ExtractSlice(YZSlice, p%OutDisWindX(k), p%LowRes%oXYZ(1), p%LowRes%nXYZ(1), p%LowRes%nXYZ(2), p%LowRes%nXYZ(3), p%LowRes%dXYZ(1), m%Vdist_low_full, m%outVizYZPlane(:,:,:,1))

         ! Create the output vtk file with naming <WindFilePath>/Low/DisYZ<k>.t<n/p%WrDisSkp1>.vtk
         FileName = trim(p%OutFileFFvtkRoot)//".Low.DisYZ"//PlaneNumStr//"."//trim(Tstr)//DisWindVTKExt(p)
         call WrVTK_SP_header(FileName, "Low resolution, disturbed wind of YZ Slice at time = "//trim(num2lstr(t))//" seconds.", Un, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p));   if (Failed()) return;
         call WrVTK_SP_vectors3D(Un, "Velocity", &
                                 [1, p%LowRes%nXYZ(2), p%LowRes%nXYZ(3)], &
                                 [p%OutDisWindX(k),p%LowRes%oXYZ(2),p%LowRes%oXYZ(3)], &
                                 p%LowRes%dXYZ, m%outVizYZPlane, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p))
         if (Failed()) return
      end do

      ! XZ plane slices
      do k = 1, p%NOutDisWindXZ
         ! skip if invalid
         if (.not. p%OutDisWindYvalid(k)) cycle
         write(PlaneNumStr, '(i3.3)') k
         call ExtractSlice(XZSlice, p%OutDisWindY(k), p%LowRes%oXYZ(2), p%LowRes%nXYZ(2), p%LowRes%nXYZ(1), p%LowRes%nXYZ(3), p%LowRes%dXYZ(2), m%Vdist_low_full, m%outVizXZPlane(:,:,:,1))

         ! Create the output vtk file with naming <WindFilePath>/Low/DisXZ<k>.t<n/p%WrDisSkp1>.vtk
         FileName = trim(p%OutFileFFvtkRoot)//".Low.DisXZ"//PlaneNumStr//"."//trim(Tstr)//DisWindVTKExt(p)
         call WrVTK_SP_header(FileName, "Low resolution, disturbed wind of XZ Slice at time = "//trim(num2lstr(t))//" seconds.", Un, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p));   if (Failed()) return;
         call WrVTK_SP_vectors3D(Un, "Velocity", &
                                 [p%LowRes%nXYZ(1), 1, p%LowRes%nXYZ(3)], &
                                 [p%LowRes%oXYZ(1), p%OutDisWindY(k), p%LowRes%oXYZ(3)], &
                                 p%LowRes%dXYZ, m%outVizXZPlane, ErrStat2, ErrMsg2, Binary=DisWindVTKBinary(p))
         if (Failed()) return
      end do

      ! Low-res AMReX boxes read at this step
      if (p%WrAMReXBoxes .and. .not. m%LowReadPending) then
         call Write_AMReX_Boxes(p, m, n, t, Tstr, ErrStat2, ErrMsg2)
         if (Failed()) return
      end if

      ! Low-res wake chunks in use at this step (kd-tree flags from above)
      if (p%WrWakeChunks) then
         call Write_WakeChunks(p, m, t, Tstr, ErrStat2, ErrMsg2)
         if (Failed()) return
      end if

      if (p%WrPlanes) then
         !-------------------------------------------------------------------------
         ! Write a VTK polydata file containing the four corners of every active
         ! wake plane for every turbine as a set of quads.
         !-------------------------------------------------------------------------
         call Write_Planes_WireFrame(p, u, t, Tstr)
 
         !-------------------------------------------------------------------------
         ! Write one VTK STRUCTURED_GRID file per wake plane (per turbine) with
         ! the wake velocity sampled on the plane's structured Y-Z grid, plus a
         ! ParaView .vtk.series JSON index of all wake-plane files written so far.
         !-------------------------------------------------------------------------
         call Write_Planes_Data(p, u, m, n, t, Tstr)
      endif

#ifdef FF_TIMING_PRINTS
      call AWAE_AddStageTiming('WriteDisWind', tmSer0, tmPar0)
#endif
   end if

contains


   logical function Failed()
      call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed =  ErrStat >= AbortErrLev
   end function Failed

end subroutine AWAE_CalcOutput

!----------------------------------------------------------------------------------------------------------------------------------
!> Tight coupling routine for solving for the residual of the constraint state equations
subroutine AWAE_CalcConstrStateResidual( Time, u, p, x, xd, z, OtherState, m, z_residual, errStat, errMsg )
!..................................................................................................................................

   real(DbKi),                     intent(in   )   :: Time        !< Current simulation time in seconds
   type(AWAE_InputType),           intent(in   )   :: u           !< Inputs at Time
   type(AWAE_ParameterType),       intent(in   )   :: p           !< Parameters
   type(AWAE_ContinuousStateType), intent(in   )   :: x           !< Continuous states at Time
   type(AWAE_DiscreteStateType),   intent(in   )   :: xd          !< Discrete states at Time
   type(AWAE_ConstraintStateType), intent(in   )   :: z           !< Constraint states at Time (possibly a guess)
   type(AWAE_OtherStateType),      intent(in   )   :: OtherState  !< Other states at Time
   type(AWAE_MiscVarType),         intent(inout)   :: m           !< Misc/optimization variables
   type(AWAE_ConstraintStateType), intent(inout)   :: Z_residual  !< Residual of the constraint state equations using
                                                                !!     the input values described above
   integer(IntKi),                 intent(  out)   :: errStat     !< Error status of the operation
   character(*),                   intent(  out)   :: errMsg      !< Error message if errStat /= ErrID_None

      ! Local variables
   integer, parameter                            :: indx = 1
   integer(intKi)                                :: ErrStat2
   character(ErrMsgLen)                          :: ErrMsg2
   character(*), parameter                       :: RoutineName = 'AWAE_CalcConstrStateResidual'



   errStat = ErrID_None
   errMsg  = ""

end subroutine AWAE_CalcConstrStateResidual



!----------------------------------------------------------------------------------------------------------------------------------
!> This routine validates the inputs from the Wind_AmbientAndArray input files.
subroutine ValidateInitInputData( InputFileData, errStat, errMsg )
   type(AWAE_InputFileType), intent(in)     :: InputFileData                     !< All the data in the Wind_AmbientAndArray input file
   integer(IntKi),           intent(out)    :: errStat                           !< Error status
   character(*),             intent(out)    :: errMsg                            !< Error message

   integer(IntKi)                           :: k                                 ! Blade number
   integer(IntKi)                           :: j                                 ! node number
   character(*), parameter                  :: RoutineName = 'ValidateInitInputData'

   errStat = ErrID_None
   errMsg  = ""

   select case (InputFileData%Mod_AmbWind)
   case (1,4)
      if (len_trim(InputFileData%WindFilePath) == 0) call SetErrStat ( ErrID_Fatal, 'WindFilePath must contain at least one character.', errStat, errMsg, RoutineName )
   case (2,3)
      if (len_trim(InputFileData%InflowFile) == 0) call SetErrStat ( ErrID_Fatal, 'InflowFile must contain at least one character.', errStat, errMsg, RoutineName )
      if ( (InputFileData%nX_low < 2) .or. (InputFileData%nY_low < 2) .or. (InputFileData%nZ_low < 2) ) &
         call SetErrStat ( ErrID_Fatal, 'The low resolution grid dimensions must contain a minimum of 2 nodes in each spatial direction. ', errStat, errMsg, RoutineName )
      if ( (InputFileData%nX_high < 2) .or. (InputFileData%nY_high < 2) .or. (InputFileData%nY_high < 2) ) &
         call SetErrStat ( ErrID_Fatal, 'The high resolution grid dimensions must contain a minimum of 2 nodes in each spatial direction. ', errStat, errMsg, RoutineName )
      if ( (InputFileData%dX_low <= 0.0_ReKi) .or. (InputFileData%dY_low <= 0.0_ReKi) .or. (InputFileData%dY_low <= 0.0_ReKi) ) &
         call SetErrStat ( ErrID_Fatal, 'The low resolution spatial resolution must be greater than zero in each spatial direction. ', errStat, errMsg, RoutineName )
   case default
      call SetErrStat ( ErrID_Fatal, 'Mod_AmbWind must be 1: high-fidelity precursor in VTK format, 2: one instance of InflowWind module (will be deprecated in future), 3: multiple instances of InflowWind module, 4: high-fidelity precursor in AMReX format', errStat, errMsg, RoutineName )
   end select

   if (  InputFileData%NumTurbines <   1  )  call SetErrStat ( ErrID_Fatal, 'Number of turbines must be greater than zero.', errStat, errMsg, RoutineName )
   if (  InputFileData%NumRadii    <   2  )  call SetErrStat ( ErrID_Fatal, 'Number of radii in the radial finite-difference grid must be greater than one.', errStat, errMsg, RoutineName )
   if (  InputFileData%dr          <=  0.0)  call SetErrStat ( ErrID_Fatal, 'dr must be greater than zero.', errStat, errMsg, RoutineName )
   if (.not. ((InputFileData%Mod_Meander == 1) .or. (InputFileData%Mod_Meander == 2) .or. (InputFileData%Mod_Meander == 3)) ) call SetErrStat ( ErrID_Fatal, 'Mod_Meander must be equal to 1, 2, or 3.', errStat, errMsg, RoutineName )
   if (  InputFileData%C_Meander   <   1.0_ReKi ) call SetErrStat ( ErrID_Fatal, 'C_Meander must not be less than 1.', errStat, errMsg, RoutineName )

end subroutine ValidateInitInputData



!=======================================================================
! Unit Tests
!=======================================================================
subroutine AWAE_TEST_Init_BadData(errStat, errMsg)

   integer(IntKi),           intent(out)    :: errStat                           !< Error status
   character(*),             intent(out)    :: errMsg                            !< Error message

   type(AWAE_InitInputType)       :: InitInp       !< Input data for initialization routine
   type(AWAE_InputType)           :: u             !< An initial guess for the input; input mesh must be defined
   type(AWAE_ParameterType)       :: p             !< Parameters
   type(AWAE_ContinuousStateType) :: x             !< Initial continuous states
   type(AWAE_DiscreteStateType)   :: xd            !< Initial discrete states
   type(AWAE_ConstraintStateType) :: z             !< Initial guess of the constraint states
   type(AWAE_OtherStateType)      :: OtherState    !< Initial other states
   type(AWAE_OutputType)          :: y             !< Initial system outputs (outputs are not calculated;
                                                 !!   only the output mesh is initialized)
   type(AWAE_MiscVarType)         :: m             !< Initial misc/optimization variables
   real(DbKi)                   :: interval      !< Coupling interval in seconds: the rate that

   type(AWAE_InitOutputType)      :: initOut                         !< Input data for initialization routine


   ! Set up the initialization inputs
   interval               = 0.0_DbKi
   InitInp%InputFileData%WindFilePath   = ''
   InitInp%InputFileData%NumTurbines    = 0
   InitInp%InputFileData%NumRadii       = 0
   InitInp%InputFileData%dr             = 0.0_ReKi
   InitInp%InputFileData%Mod_Meander    = 0
   InitInp%InputFileData%C_Meander      = 0.0_ReKi

   call AWAE_Init( InitInp, u, p, x, xd, z, OtherState, y, m, Interval, InitOut, errStat, errMsg )

   return
end subroutine AWAE_TEST_Init_BadData

subroutine AWAE_TEST_SetGoodInitInpData(interval, InitInp)
   real(DbKi)            , intent(out)       :: interval
   type(AWAE_InitInputType), intent(out)       :: InitInp       !< Input data for initialization routine

   ! Based on NREL 5MW
   interval               = 2.0_DbKi
   InitInp%InputFileData%WindFilePath   = 'C:\Dev\OpenFAST-farm\OpenFAST-test\fast-farm\steady'
   InitInp%InputFileData%WindFilePath   = 'Y:\Wind\Public\Projects\Projects F\FAST.Farm\AmbWind\04'
   InitInp%InputFileData%NumTurbines    = 1
   InitInp%InputFileData%NumRadii       = 40
   InitInp%InputFileData%dr             = 5.0_ReKi
   InitInp%n_high_low                   = 6
   InitInp%InputFileData%dt_low         = 2.0_DbKi
   InitInp%NumDT                        = 1
   InitInp%InputFileData%NOutDisWindXY  = 0
   InitInp%InputFileData%NOutDisWindYZ  = 0
   InitInp%InputFileData%NOutDisWindXZ  = 0
   InitInp%InputFileData%WrDisWind      = .false.
   InitInp%InputFileData%WrDisDT        = 0.0
   InitInp%InputFileData%OutDisWindY    = 0
   InitInp%InputFileData%OutDisWindZ    = 0
   InitInp%InputFileData%OutDisWindX    = 0
   InitInp%InputFileData%Mod_Meander    = 1
   InitInp%InputFileData%C_Meander      = 2.0_ReKi


end subroutine AWAE_TEST_SetGoodInitInpData


subroutine AWAE_TEST_Init_GoodData(errStat, errMsg)
   integer(IntKi),           intent(out)    :: errStat                           !< Error status
   character(*),             intent(out)    :: errMsg                            !< Error message

   type(AWAE_InitInputType)       :: InitInp       !< Input data for initialization routine
   type(AWAE_InputType)           :: u             !< An initial guess for the input; input mesh must be defined
   type(AWAE_ParameterType)       :: p             !< Parameters
   type(AWAE_ContinuousStateType) :: x             !< Initial continuous states
   type(AWAE_DiscreteStateType)   :: xd            !< Initial discrete states
   type(AWAE_ConstraintStateType) :: z             !< Initial guess of the constraint states
   type(AWAE_OtherStateType)      :: OtherState    !< Initial other states
   type(AWAE_OutputType)          :: y             !< Initial system outputs (outputs are not calculated;
                                                 !!   only the output mesh is initialized)
   type(AWAE_MiscVarType)         :: m             !< Initial misc/optimization variables
   real(DbKi)                   :: interval      !< Coupling interval in seconds: the rate that

   type(AWAE_InitOutputType)      :: initOut                         !< Input data for initialization routine

      ! Set up the initialization inputs
   call AWAE_TEST_SetGoodInitInpData(interval, InitInp)
   call AWAE_Init( InitInp, u, p, x, xd, z, OtherState, y, m, interval, InitOut, errStat, errMsg )

   return
end subroutine AWAE_TEST_Init_GoodData


subroutine AWAE_TEST_CalcOutput(errStat, errMsg)
   integer(IntKi),           intent(out)    :: errStat                           !< Error status
   character(*),             intent(out)    :: errMsg                            !< Error message

   type(AWAE_InitInputType)       :: InitInp       !< Input data for initialization routine
   type(AWAE_InputType)           :: u             !< An initial guess for the input; input mesh must be defined
   type(AWAE_ParameterType)       :: p             !< Parameters
   type(AWAE_ContinuousStateType) :: x             !< Initial continuous states
   type(AWAE_DiscreteStateType)   :: xd            !< Initial discrete states
   type(AWAE_ConstraintStateType) :: z             !< Initial guess of the constraint states
   type(AWAE_OtherStateType)      :: OtherState    !< Initial other states
   type(AWAE_OutputType)          :: y             !< Initial system outputs (outputs are not calculated;
                                                 !!   only the output mesh is initialized)
   type(AWAE_MiscVarType)         :: m             !< Initial misc/optimization variables
   real(DbKi)                   :: interval      !< Coupling interval in seconds: the rate that

   type(AWAE_InitOutputType)      :: initOut                         !< Input data for initialization routine

   integer(IntKi)  :: nt, ny, nz, np
   real(DbKi) :: t

   ! This example creates turbine 1 at the global coordinate [0,0,0]
   ! The data is hardcoded in: AWAE_IO_InitGridInfo() as follows:
   ! X0_low = -750.0_ReKi
   ! Y0_low = -500.0_ReKi
   ! Z0_low = 0.0_ReKi
   ! dX_low = 10.0_ReKi
   ! dY_low = 10.0_ReKi
   ! dZ_low = 10.0_ReKi
   !    ! Parse a low res wind input file to gather the grid information
   ! p%nX_Low           = 151
   ! p%nY_low           = 101
   ! p%nZ_low           = 51
   !    ! Grid runs from (X0_low, Y0_low, Z0_low) to (X0_low + (p%nX_Low-1)*dX_low, Y0_low+ (p%nY_Low-1)*dY_low, Z0_low+ (p%nZ_Low-1)*dZ_low)
   !    ! (0,0,0) to (180,180,180)
   !    ! Parse a high res wind input file to gather the grid information
   ! p%nX_high          = 16
   ! p%nY_high          = 16
   ! p%nZ_high          = 16
   ! The low resolution grid extends from [-750,-500,0] to [750,500,500]
   ! The first turbine's grid is located at [

      ! Based on NREL 5MW
    interval               = 1.0_DbKi
    InitInp%InputFileData%WindFilePath   = 'C:\Dev\NWTC Github\FAST.Farm\data'
    InitInp%InputFileData%NumTurbines    = 3
    InitInp%InputFileData%NumRadii       = 40
    InitInp%InputFileData%dr             = 5.0_ReKi

      ! Initialize the module
   call AWAE_Init( InitInp, u, p, x, xd, z, OtherState, y, m, interval, InitOut, errStat, errMsg )
   if (errStat > ErrID_None) then
      return
   end if

      ! Set up the inputs
   do nt = 1,p%NumTurbines
      do np = 0,NINT(u%NumPlanes(nt))-1
         do nz = -p%NumRadii+1,p%NumRadii-1
            do ny = -p%NumRadii+1,p%NumRadii-1
                  u%Vx_wake(ny,nz,np,nt) = -1.0_ReKi
                  u%Vy_wake(ny,nz,np,nt) =  0.1_ReKi ! TODO initialize to radial
                  u%Vz_wake(ny,nz,np,nt) =  0.1_ReKi
            end do
         end do
      end do
   end do

   u%xhat_plane(1,:,:) = 1.0_ReKi
   u%xhat_plane(2,:,:) = 0.0_ReKi
   u%xhat_plane(3,:,:) = 0.0_ReKi

   do nt = 1,p%NumTurbines
      do np = 0,NINT(u%NumPlanes(nt))-1
         u%p_plane(1,np,nt)    = 0.0_ReKi + 8.0*np*interval + 250.0_ReKi*(nt-1)
         u%p_Plane(2,np,nt)    = 0.0_ReKi
         u%p_Plane(3,np,nt)    = 90.0_ReKi
         u%D_wake(np,nt)       = 126.0_ReKi
      end do
   end do

   t = 0.0_DbKi

   call AWAE_CalcOutput(t, u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
   if (errStat > ErrID_None) then
      return
   end if
  ! call AWAE_UpdateStates(t, 0, u, p, x, xd, z, OtherState, m, errStat, errMsg )

   !t = t + interval
   !call AWAE_CalcOutput(t, u, p, x, xd, z, OtherState, y, m, errStat, errMsg )
   !
   !   ! Verify that xd and y are the same
   !
   !if (errStat == ErrID_None) then
   !   call AWAE_UpdateStates(0.0_DbKi, 1, u, p, x, xd, z, OtherState, m, errStat, errMsg )
   !end if

   return
end subroutine AWAE_TEST_CalcOutput

! WAT TODO
!> Compute non-scaled turbulence at a given plane based on a Mann Box, current time, and convection velocity of the box
subroutine TurbPlane(Uconv, t, nr, u_p, v_p, w_p)
   integer(IntKi),                               intent(in)  :: nr    !< Number of radius in wake plane
   !real(ReKi), dimension(0:,0:,0:), pointer,    intent(in)  :: u_b   !< TODO turbulence box
   real(ReKi),                                   intent(in)  :: Uconv !< Convection velocity of the box
   real(DbKi),                                   intent(in)  :: t     !< Current time
   real(ReKi), dimension(-nr+1:nr+1,-nr+1:nr+1), intent(out) :: u_p   !< Plane to be filled with turbulence values, shape
   real(ReKi), dimension(-nr+1:nr+1,-nr+1:nr+1), intent(out) :: v_p   !< Plane to be filled with turbulence values, shape
   real(ReKi), dimension(-nr+1:nr+1,-nr+1:nr+1), intent(out) :: w_p   !< Plane to be filled with turbulence values, shape
   integer(IntKi) :: iz, iy ! indices in plane coordinates
   integer(IntKi) :: ix_b, iy_b, iz_b, ib0, nb  ! Indices in box coordinates

   !nb = size(u_b, 1)
   nb=2 ! TODO
   ib0 = int(nb/2)-1 ! NOTE: nb is multiple of 2

   ! Interpolate time
   ! TODO use Uconv/t to find ix_b

   ! Loop through all plane points
   do iz = -nr+1, nr-1
      iz_b = modulo(ib0 + iz, nb) ! NOTE: assumes that turbulene box has indexing starting from 0
      do iy = -nr+1, nr-1
         iy_b = modulo(ib0 + iz, nb)
         u_p(iy,iz) = 0.0_ReKi
         v_p(iy,iz) = 0.0_ReKi
         w_p(iy,iz) = 0.0_ReKi
         !u_b = u_b(iy_b, iz_b, ix_b) ! TODO
      enddo
   enddo
end subroutine 

function Interp3D(p, p0, delta, V, within, Vbox) result(v_out)
   real(ReKi), intent(in)              :: p(3)            !< Position where the 3D velocity field will be interpreted (m)
   real(ReKi), intent(in)              :: p0(3)           !< Origin of the spatial domain (m)
   real(ReKi), intent(in)              :: delta(3)        !< XYZ-components of the spatial increment of the domain (m)
   real(SiKi), intent(in)              :: V(:,:,:,:)      !< 3D velocity field to be interpolated
   logical, intent(out)                :: within          !< Logical flag indicating weather or not the input position lies within the domain (flag)
   real(ReKi), optional, intent(out)   :: Vbox(3,8)       !< Wind velocities at the 8 points in the 3D spatial domain surrounding the input position

   real(SiKi)                          :: v_out(3)        !< Interpolated velocity (m/s)
   integer(IntKi)                      :: i
   real(ReKi)                          :: f(3), N(8)
   real(SiKi)                          :: Vtmp(3,8)
   integer(IntKi)                      :: n_lo(3), n_hi(3)

   ! Determine if point is within the field being interpolated
   within = .true.
   f = (p - p0) / delta
   n_lo = floor(f)
   n_hi = n_lo + 1_IntKi
   f = 2.0_ReKi*(f - real(n_lo,ReKi)) - 1.0_ReKi  ! convert to value between -1 and 1
   n_lo = n_lo + 1_IntKi
   n_hi = n_hi + 1_IntKi
   do i = 1, 3
      if ((n_lo(i) < 1) .OR. (n_hi(i) > size(V,i+1))) then
         within = .false.
      end if
   end do

   v_out = 0.0_SiKi

   ! If point is within the grid, interpolate
   if (within) then
      
      N(1) = ((1.0_ReKi-f(1))*(1.0_ReKi-f(2))*(1.0_ReKi-f(3)))/8.0_ReKi
      N(2) = ((1.0_ReKi+f(1))*(1.0_ReKi-f(2))*(1.0_ReKi-f(3)))/8.0_ReKi
      N(3) = ((1.0_ReKi-f(1))*(1.0_ReKi+f(2))*(1.0_ReKi-f(3)))/8.0_ReKi
      N(4) = ((1.0_ReKi+f(1))*(1.0_ReKi+f(2))*(1.0_ReKi-f(3)))/8.0_ReKi
      N(5) = ((1.0_ReKi-f(1))*(1.0_ReKi-f(2))*(1.0_ReKi+f(3)))/8.0_ReKi
      N(6) = ((1.0_ReKi+f(1))*(1.0_ReKi-f(2))*(1.0_ReKi+f(3)))/8.0_ReKi
      N(7) = ((1.0_ReKi-f(1))*(1.0_ReKi+f(2))*(1.0_ReKi+f(3)))/8.0_ReKi
      N(8) = ((1.0_ReKi+f(1))*(1.0_ReKi+f(2))*(1.0_ReKi+f(3)))/8.0_ReKi

      Vtmp(:,1) = V(:,n_lo(1),n_lo(2),n_lo(3))
      Vtmp(:,2) = V(:,n_hi(1),n_lo(2),n_lo(3))
      Vtmp(:,3) = V(:,n_lo(1),n_hi(2),n_lo(3))
      Vtmp(:,4) = V(:,n_hi(1),n_hi(2),n_lo(3))
      Vtmp(:,5) = V(:,n_lo(1),n_lo(2),n_hi(3))
      Vtmp(:,6) = V(:,n_hi(1),n_lo(2),n_hi(3))
      Vtmp(:,7) = V(:,n_lo(1),n_hi(2),n_hi(3))
      Vtmp(:,8) = V(:,n_hi(1),n_hi(2),n_hi(3))

      do i = 1, 8

         ! To support complex terrain, the wind data will have NaNs at any point in the domain below the ground; throw away these points.
         if (Is_NaN(real(vtmp(1,i), DbKi)) .OR. Is_NaN(real(vtmp(2,i), DbKi)) .OR. Is_NaN(real(vtmp(3,i), DbKi))) then
            within = .FALSE.
            v_out(:) = 0.0_SiKi
            exit
         end if

         v_out(:) = v_out(:) + N(i)*Vtmp(:,i)

      end do

   else

      Vtmp = 0.0_SiKi

   end if

   ! Output the wind velocities at the 8 points in the 3D spatial domain surrounding the input position (if necessary)
   if (present(Vbox)) Vbox = REAL(Vtmp, ReKi)

END FUNCTION INTERP3D

! 
!> 2D interpolation of a scalar field field defined on a 2D-rectilinear grid, using lambda 1 kernel
function interp2d(Point, v1, v2, mesh) result(PointVal)
   ! Argument declarations
   real(ReKi), dimension(2)  ,     intent(in)  :: Point !< Point where values are to be interpolated
   real(ReKi), dimension(:),       intent(in)  :: v1,v2 !< Array of values along 1st and 2nd dimension
   real(ReKi), dimension(:,:),     intent(in)  :: mesh  !< Mesh values
   real(ReKi)                                  :: PointVal !< Output
   ! Variable declarations 
   real(ReKi)               :: ax1,ax2 !< 
   integer                  :: i1,i2   !< 
   real(ReKi)               :: ay1,ay2 !< 
   integer                  :: j1,j2   !< 
   integer                  :: i
   real(ReKi), dimension(2) :: dc      !< 
   integer, dimension(2)    :: ic      !< 
   ! Indices (ic) and distances (dc) in grid index space (to nearest left grid point) 
   call coordRectilinearGrid(Point(1), v1, ic(1), dc(1)) 
   call coordRectilinearGrid(Point(2), v2, ic(2), dc(2)) 
   ! Getting the lambda 1 kernel coefficients 
   call interp_coeff_l1(ic(1),dc(1),size(v1),ax1,ax2,i1,i2)  
   call interp_coeff_l1(ic(2),dc(2),size(v2),ay1,ay2,j1,j2)  
   ! Interpolation
   PointVal  = ax1*ay1*mesh(i1,j1) + &
             & ax2*ay1*mesh(i2,j1) + &
             & ax1*ay2*mesh(i1,j2) + &
             & ax2*ay2*mesh(i2,j2)
end function 

!> Returns index and distance of closest value in vx below x0
subroutine coordRectilinearGrid(x0, vx, ic, dc)
   ! Arguments declarations 
   real(ReKi), dimension(:), intent(in)  :: vx !< Array of values
   real(ReKi),               intent(in)  :: x0 !< Point looked for in array
   real(ReKi),               intent(out) :: dc !< distance to left grid point
   integer,                  intent(out) :: ic !< index of left grid point
   ! 
   dc=0
   ic=binary_search(vx,x0) ! ic can be -1
   if (ic/=-1 .and. ic<size(vx)) then 
      dc=(x0-vx(ic))/(vx(ic+1)-vx(ic))
   end if 
end subroutine coordRectilinearGrid 

!> Return interpolation coefficients for a lambda 1 kernel (linear interpolation)
subroutine interp_coeff_l1(i, dx, nx, ax1, ax2, i1, i2)
   ! Arguments declarations 
   integer,    intent(in)  :: i   !< Index of left node
   real(ReKi), intent(in)  :: dx  !< Normalized distance to mid left node
   integer,    intent(in)  :: nx  !< Maximum number of values
   real(ReKi), intent(out) :: ax1 !< Interpolation coefficients
   real(ReKi), intent(out) :: ax2 !< 
   integer,    intent(out) :: i1  !< Node indexes spreading over the stencil
   integer,    intent(out) :: i2  !< 
   ! --- Find index of other cells 
   i1 = i
   i2 = i+1
   ! --- The Lambda 1 kernel coeffs
   ax1 = 1._ReKi-dx
   ax2 = dx
   ! --- Safety if box exceeded
   if (i1<0) then 
      i1=1; i2=1; ax1=1._ReKi; ax2=0;
   elseif (i2>nx) then 
      i1=nx; i2=nx; ax1=1._ReKi; ax2=0;
   end if 
   i1=max(i1,1)
   i2=max(i2,1)
   i1=min(i1,nx)
   i2=min(i2,nx)
end subroutine interp_coeff_l1

!> Perform binary search in an array
integer function binary_search(x, x0) result(i_inf)
   ! Arguments declarations 
   real(ReKi), dimension(:),intent(in) :: x ! < array 
   real(ReKi), intent(in) :: x0             ! < searched value
   ! Variable declarations 
   integer :: i_sup  !<  
   integer :: mid  !<  
   ! x a sorted vector (typically a grid vector) 
   ! Performs binary search and return the largest index such that x(i) <= x0 
   i_inf=1
   i_sup=size(x)

   ! Safety test 
   if (x0<x(1)) then 
      i_inf=-1
      return
   end if 
   if (x0>=x(i_sup)) then 
      i_inf=i_sup
      return
   end if 

   ! We loop until we narrow down to one index 
   do while (i_inf+1<i_sup) 
      mid=(int((i_inf+i_sup)/2))
      if (x(mid)<=x0) then 
         i_inf=mid
      else
         i_sup=mid
      end if 
   end do 
end function binary_search 


subroutine AWAE_TEST_Interp2D()
   real(ReKi) :: y(3)=(/0.,  1. , 2./)
   real(ReKi) :: z(4)=(/0., 0.5, 1. ,5./)
   real(ReKi) :: Vx(3,4)=0.0_ReKi
   real(ReKi) :: y2(3)=(/0.1, 1.1, 1.5/)
   real(ReKi) :: z2(3)=(/0.1, 1.5, 3./)
   integer :: i,j 
   real(ReKi) :: Vi, Vi_th
   do i = 1,size(y)
      do j = 1,size(z)
         Vx(i,j)=testf(y(i),z(j))
      enddo
   enddo

   ! --- Test exactly on points
   do i = 1,size(y)
      do j = 1,size(z)
         Vi    = interp2d((/y(i), z(j)/), y, z, Vx)
         Vi_th = testf(y(i),z(j))
         if (abs(Vi-Vi_th)>1e-5) then
            print*,'>>Error interp2d on points',i,j,Vi,Vi_th
            STOP
         endif
      enddo
   enddo

   ! --- Test at different points
   do i = 1,size(y2)
      do j = 1,size(z2)
         Vi    = interp2d((/y2(i), z2(j)/), y, z, Vx)
         Vi_th = testf(y2(i),z2(j))
         if (abs(Vi-Vi_th)>1e-5) then
            print*,'>>Error interp2d on misc points',i,j,Vi,Vi_th
            STOP
         endif
      enddo
   enddo
   contains 
      real(ReKi) function testf(y,z)
         real(ReKi) :: y, z
         testf=3._ReKi*y +5._ReKi*z + 10.0_ReKi
      end function
end subroutine 

end module AWAE
