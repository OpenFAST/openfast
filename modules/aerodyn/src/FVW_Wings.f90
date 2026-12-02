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
module FVW_Wings 

   use NWTC_Library
   use FVW_Types
   use FVW_BiotSavart, only: ui_seg_11
   use FVW_VortexTools, only: tic, toc
   use FVW_Subs, only: DEV_VERSION, OLAF_PROFILING
   use FVW_Subs, only: idCircPrescribed, idCircPolarData, idCircNoFlowThrough
   use FVW_Subs, only: LiftingLineInducedVelocities
   use AirFoilInfo,   only : AFI_ComputeAirfoilCoefs
 
   implicit none

contains
  
   !> Meshing function. Create a 1D mesh of size `n`, based on a `method` and an input vector `x`
   subroutine Meshing(method, x, n, y)
      ! Arguments declarations 
      character(len=*), intent(in)          :: method !< String defining the method used
      integer(IntKi), intent(in)            :: n      !< size of vector y
      real(ReKi), dimension(:),intent(in)   :: x      !< input vector of nodes or (/ min, max/)
      real(ReKi), dimension(:), intent(out) :: y      !< output vector with meshing values
      ! Variable declarations 
      real(ReKi), dimension(:),allocatable :: dx  !<  
      integer::jr
      y = 0.0_ReKi
      select case (method) !
      case ('middle') !
         allocate(dx(1:n))
         dx=diff(x) ! dx is the width of each panel 
         y(1:n)=x(1:n)+dx(1:n)/2._ReKi
         deallocate(dx)

      case ('fullcosineapprox') !
         ! x is assumed to be of size n+1
         if (n==1) then
            y(1)=(x(1)+x(2))/2._ReKi ! middle
            return
         else
            allocate(dx(1:n))
            dx=diff(x) ! dx is the width of each panel 
            y(1) = x(1)+(dx(1)  /(dx(1)  +dx(2)))*dx(1)
            y(n) = x(n)+(dx(n-1)/(dx(n-1)+dx(n)))*dx(n)
            do jr=2,n-1 
               y(jr)=x(jr)+0.25_ReKi*(dx(jr-1)/(dx(jr-1)+dx(jr)) + dx(jr)/(dx(jr)+dx(jr+1))+1 )*dx(jr)
            end do 
            deallocate(dx)
         endif
      end select 

   contains
      !> Compute: x(2:n)-x(1:n-1)
      function diff(d)
         real(ReKi),dimension(:),intent(in) ::d
         real(ReKi),dimension(size(d)-1) ::diff
         integer::i
         do i=1,size(d)-1
            diff(i)=d(i+1)-d(i)
         enddo
      end function
   end subroutine Meshing


   !----------------------------------------------------------------------------------------------------------------------------------
   !> Based on an input mesh, sets the following:
   !!  - s_LL       : Dimensionless spanwise coordinate of LL    
   !!  - s_CP       : Dimensionless spanwise coordinate of LL CP 
   !!  - chord_LL   : chord on LL nodes
   !!  - chord_CP   : chord on LL control points (CP)
   subroutine Wings_Panelling_Init(Meshes, p, ErrStat, ErrMsg )
      type(MeshType), dimension(:),    intent(in   )  :: Meshes         !< Wings mesh
      type(FVW_ParameterType),         intent(inout)  :: p              !< Parameters
      !type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
      integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
      character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
      ! Local
      !integer(IntKi)          :: ErrStat2       ! temporary error status of the operation
      !character(ErrMsgLen)    :: ErrMsg2        ! temporary error message
      integer(IntKi) :: iW, iSpan
      real(ReKi), dimension(3) :: DP
      real(ReKi), dimension(:),allocatable :: s_in !< Dimensionless spanwise coordinate of input

      ! Initialize ErrStat
      ErrStat = ErrID_None
      ErrMsg  = ""

      ! --- Meshing
      do iW = 1,p%nWings
         if (allocated(s_in)) deallocate(s_in)
         allocate(s_in(1:Meshes(iW)%nNodes))
         ! --- Computing spanwise coordinate of input mesh normalized from 0 to 1
         s_in(:) = -999
         s_in(1) = 0
         do iSpan = 2, Meshes(iW)%nNodes
            DP          = Meshes(iW)%Position(1:3, iSpan) - Meshes(iW)%Position(1:3, iSpan-1)
            s_in(iSpan) = s_in(iSpan-1) + TwoNorm(DP)
         enddo

         ! --- Setting up Lifting line variables based on input  and a "meshing" method (TODO)
         if (Meshes(iW)%nNodes /= p%W(iW)%nSpan+1) then
            ! TODO Possibly interpolate based on FVW meshing
            ! NOTE: p%chord is copied from the InitInput
            ErrMsg ='TODO different discretization InputMesh / vortex code'; ErrStat=ErrID_Fatal; return
         endif
         do iSpan = 1, p%W(iW)%nSpan+1
            p%W(iW)%s_LL    (iSpan) = s_in(iSpan)
            !p%W(iW)%chord_LL(iSpan) = p%W(iW)%chord(iSpan)
         enddo
         ! --- Control points spanwise location
         ! NOTE: we use the cos approximation of VanGarrel. For equispacing, it returns mid point
         !       otherwise, points are slightly closer to panels that are shorter
         !call Meshing('middle'           , p%W(iW)%s_LL(:), p%W(iW)%nSpan, p%s_CP(:))
         call Meshing('fullcosineapprox' , p%W(iW)%s_LL(:), p%W(iW)%nSpan, p%W(iW)%s_CP(:))
         call InterpArray(p%W(iW)%s_LL(:), p%W(iW)%chord_LL(:), p%W(iW)%s_CP(:), p%W(iW)%chord_CP(:))

         deallocate(s_in)
      enddo

   end subroutine Wings_Panelling_Init
   !----------------------------------------------------------------------------------------------------------------------------------
   !> Based on an input mesh, sets the following:
   !!  - LE      : Leading edge points                 (3 x nSpan+1 x nWings)
   !!  - TE      : Trailing edge points                (3 x nSpan+1 x nWings)
   !!  - CP      : Coordinates of LL CP"              (3 x nSpan x nWings)
   !!  - Tang    : Unit Tangential vector on LL CP" -
   !!  - Norm    : Unit Normal vector on LL CP    " -
   !!  - Orth    : Unit Orthogonal vector on LL CP" -
   !!  - Vstr_LL : Structural velocity on LL CP" m/s
   subroutine Wings_Panelling(Meshes, p, m, ErrStat, ErrMsg )
      type(MeshType), dimension(:),    intent(in   )  :: Meshes         !< Wings mesh at aerodynamic center
      type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
      type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
      integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
      character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
      ! Local
      !integer(IntKi)          :: ErrStat2       ! temporary error status of the operation
      !character(ErrMsgLen)    :: ErrMsg2        ! temporary error message
      integer(IntKi) ::iSpan , iW
      real(ReKi), dimension(3) :: P_ref         ! Reference point of Input Mesh (e.g. AeroDynamic Center?)
      real(ReKi), dimension(3) :: DP_LE ! Distance between reference point and Leading edge
      real(ReKi), dimension(3) :: DP_TE ! Distance between reference point and trailing edge
      real(ReKi), dimension(3) :: P1,P2,P3,P4,P5,P7,P8,P6,P9,P10
      real(ReKi), dimension(3) :: DP1, DP2, DP3
      ! Initialize ErrStat
      ErrStat = ErrID_None
      ErrMsg  = ""
      ! --- Position of leading edge (LE) and trailing edge (TE)
      ! NOTE, this assumes one to one between InputMesh and FVW Mesh
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan+1
            P_ref = Meshes(iW)%Position(1:3, iSpan )+Meshes(iW)%TranslationDisp(1:3, iSpan)
            DP_LE(1:3) =  0.0
            DP_LE(1)   = -p%W(iW)%chord_LL(iSpan)/4.
            DP_TE(1:3) =  0.0
            DP_TE(1)   = +3.*p%W(iW)%chord_LL(iSpan)/4. 
            ! MirrorRotor: the section is used as the mirror image of the tabulated one,
            ! so its leading and trailing edges lie on the other side of the reference
            ! point. Without this the bound vortex and the shedding line sit on the wrong
            ! side of the chord, and the wake is not the mirror image of the clockwise
            ! one - an error of order chord over span.
            m%W(iW)%LE(1:3, iSpan) = P_ref + p%W(iW)%RotDir*DP_LE(1)*Meshes(iW)%Orientation(2,1:3,iSpan)
            m%W(iW)%TE(1:3, iSpan) = P_ref + p%W(iW)%RotDir*DP_TE(1)*Meshes(iW)%Orientation(2,1:3,iSpan)
         enddo         
      enddo
      ! --- Generic code below to compute normal/tangential vectors of a lifting line panel
      ! Notations follow vanGarrel [ECN-C--03-079, Development of a wind turbine aerodynamics simulation module,2003]
      !
      !   P4 -P10---P7------ P3
      !   |
      !   P8                 P6
      !   |        
      !   P1 -P9----P5------ P2
      !
      do iW = 1,p%nWings
         do iSpan = 1,p%W(iW)%nSpan
            P1                    = m%W(iW)%LE(:,iSpan  )
            P4                    = m%W(iW)%LE(:,iSpan+1)
            P3                    = m%W(iW)%TE(:,iSpan+1)
            P2                    = m%W(iW)%TE(:,iSpan  )
            P8                    = (P1+P4)/2
            P6                    = (P2+P3)/2
            P5                    = (P1+P2)/2
            P7                    = (P4+P3)/2
            P9                    = 0.75_ReKi*P1+0.25_ReKi*P2
            P10                   = 0.75_ReKi*P4+0.25_ReKi*P3
            DP1                   = P6-P8
            DP2                   = P10-P9
            DP3                   = P7-P5

            ! NOTE: The denominator below has seg-faulted with Intel Fortran in Release mode, possibly due to nuances in copmiler optimizations.
            !       This code was previously after the m%Norm calculations, but moving it up "fixes" the bug.
            m%W(iW)%Tang(1:3,iSpan)  = (DP1)/TwoNorm(DP1)                       ! tangential unit vector, along chord
            m%W(iW)%Norm(1:3,iSpan)  = cross_product(DP1,DP2)
            m%W(iW)%Norm(1:3,iSpan)  = m%W(iW)%Norm(1:3,iSpan)/TwoNorm(m%W(iW)%Norm(1:3,iSpan))
            ! m%Tscoord(1:3,iSpan) = (DP3)/norm2(DP3)                      ! tangential unit vector, along span, follows ref line
            m%W(iW)%dl  (1:3,iSpan)  = DP2
            m%W(iW)%Orth(1:3,iSpan)  = cross_product(m%W(iW)%Norm(1:3,iSpan),m%W(iW)%Tang(1:3,iSpan)) ! orthogonal vector to N and T
            m%W(iW)%Area(iSpan) = TwoNorm(cross_product(DP1,DP3))
            DP3 = P1-P3
            m%W(iW)%diag_LL(iSpan) = TwoNorm(DP3)
         end do
      enddo
      ! --- Lifting Line/ Bound Circulation panel
      if (p%WakeAtTE) then
         ! For now: goes from 1/4 chord to TE
         ! More panelling options may be considered in the future
         do iW = 1,p%nWings
            do iSpan = 1,p%W(iW)%nSpan+1
               m%W(iW)%r_LL(1:3,iSpan,1)= m%W(iW)%TE(1:3,iSpan)*0.25_ReKi+m%W(iW)%LE(1:3,iSpan)*0.75_ReKi  ! 1/4 chord
               m%W(iW)%r_LL(1:3,iSpan,2)= m%W(iW)%TE(1:3,iSpan)                                         ! TE
            enddo
         enddo
      else
         ! In this formulation we collapse the "TE" and "LL"
         do iW = 1,p%nWings
            do iSpan = 1,p%W(iW)%nSpan+1
               m%W(iW)%r_LL(1:3,iSpan,1)= m%W(iW)%TE(1:3,iSpan)*0.25_ReKi+m%W(iW)%LE(1:3,iSpan)*0.75_ReKi  ! 1/4 chord
               m%W(iW)%r_LL(1:3,iSpan,2)= m%W(iW)%r_LL(1:3,iSpan,1)
            enddo
         enddo
      endif

      ! --- Position of control points CP
      ! For now: placed exactly on the LL panel
      ! NOTE: separated from other loops just in case a special discretization is used
      do iW = 1,p%nWings
         call InterpArray(p%W(iW)%s_LL(:), m%W(iW)%r_LL(1,:,1), p%W(iW)%s_CP(:), m%W(iW)%CP(1,:))
         call InterpArray(p%W(iW)%s_LL(:), m%W(iW)%r_LL(2,:,1), p%W(iW)%s_CP(:), m%W(iW)%CP(2,:))
         call InterpArray(p%W(iW)%s_LL(:), m%W(iW)%r_LL(3,:,1), p%W(iW)%s_CP(:), m%W(iW)%CP(3,:))
      enddo

      ! --- Structural velocity on LL CP and Nodes
      ! TODO: difference meshes in/LL
      do iW = 1,p%nWings
         call InterpArray(p%W(iW)%s_LL(:), Meshes(iW)%TranslationVel(1,:) ,p%W(iW)%s_CP(:), m%W(iW)%Vstr_CP(1,:))
         call InterpArray(p%W(iW)%s_LL(:), Meshes(iW)%TranslationVel(2,:) ,p%W(iW)%s_CP(:), m%W(iW)%Vstr_CP(2,:))
         call InterpArray(p%W(iW)%s_LL(:), Meshes(iW)%TranslationVel(3,:) ,p%W(iW)%s_CP(:), m%W(iW)%Vstr_CP(3,:))
      enddo
      !do iW = 1,p%nWings
      !   m%W(iW)%Vstr_LL(1:3,:)= Meshes(iW)%TranslationVel(1:3,:)
      !enddo
   end subroutine Wings_Panelling

   !----------------------------------------------------------------------------------------------------------------------------------
   !>
   subroutine Wings_ComputeCirculation(t, z, z_prev, p, x, m, AFInfo, ErrStat, ErrMsg, iLabel)
      real(DbKi),                      intent(in   )  :: t           !< Current simulation time in seconds
      type(FVW_ConstraintStateType),   intent(inout)  :: z            !< z%W%Gamma_LL
      type(FVW_ConstraintStateType),   intent(in   )  :: z_prev       !< z_prev%W%Gamma_LL
      !real(ReKi), dimension(:,:),      intent(inout)  :: Gamma_LL       !< Circulation on all the lifting lines
      !real(ReKi), dimension(:,:),      intent(in   )  :: Gamma_LL_prev  !< Previous/Guessed circulation
      !type(FVW_InputType),             intent(in   )  :: u              !< Inputs
      type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
      type(FVW_ContinuousStateType),   intent(in   )  :: x              !< Continuous States
      type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
      type(AFI_ParameterType),         intent(in   )  :: AFInfo(:)      !< The airfoil parameter data
      integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
      character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
      integer(IntKi), intent(in) :: iLabel
      ! Local
      integer(IntKi) :: iW
      real(DbKi) :: s, RealAxis
      real(ReKi) :: GammaScale
      ErrStat = ErrID_None
      ErrMsg  = ""

      if (t<p%FullCircStart) then
         ! The circulation is ramped up progressively, starting from 0 
         if (t<=0.0_DbKi) then
            GammaScale=0.0_ReKi
         else
            s=t/p%FullCircStart
            ! If we have at least 10 points we use a smooth Heavyside, otherwise we use a simple linear scaling
            if (p%FullCircStart/p%DTfvw >= 9) then
               ! Smooth approximations of the Heavyside function
               ! Example 1: 1/2 (1+2/pi arctan(k x) )  x \in ]-infty,+infty [
               ! Example 2: 1/(1+exp(k x) )            x \in ]-infty,+infty [
               ! Example 3: sin(pi/2*s)**2             s \in [0,1]
               RealAxis = (1-2*s)/(s*(s-1._DbKi)-1.0e-02_DbKi) ! Scaling from 0-1 to real axis
               GammaScale = 1._ReKi- 1._ReKi/(1._ReKi+exp(real(RealAxis,ReKi)))
            else
               GammaScale = s  ! Using a linear scaling
            endif
         endif
      else
         GammaScale=1.0_ReKi
      endif

      select case (p%CircSolvMethod)
      ! Prescribed circulation
      case (idCircPrescribed)
         do iW = 1, p%nWings !Loop over lifting lines
            ! MirrorRotor: the circulation file describes the clockwise rotor, like every
            ! other input, so a mirrored wing takes the opposite bound circulation, just
            ! as the polar-data solve does when it converts Cl to Gamma.
            z%W(iW)%Gamma_LL(1:p%W(iW)%nSpan) = p%W(iW)%RotDir * p%W(iW)%PrescribedCirculation(1:p%W(iW)%nSpan)
            m%W(iW)%Vind_CP=-9999._ReKi !< Safety 
            m%W(iW)%Vtot_CP=-9999._ReKi !< Safety 
         enddo

      ! Solve for circulation using polar data
      case (idCircPolarData)
         CALL Wings_ComputeCirculationPolarData(z, z_prev, p, x, m, AFInfo, GammaScale, ErrStat, ErrMsg, iLabel)

      case (idCircNoFlowThrough)
         ! ---  Solve for circulation using the no-flow through condition
         ErrMsg='Circulation method nor implemented'; ErrStat=ErrID_Fatal; return ! should never happen
      case default
         ErrMsg='Circulation method nor implemented'; ErrStat=ErrID_Fatal; return ! should never happen
      end select

      ! Scale circulation (for initial transient)
      do iW = 1, p%nWings !Loop over lifting lines
         z%W(iW)%Gamma_LL(1:p%W(iW)%nSpan) = z%W(iW)%Gamma_LL(1:p%W(iW)%nSpan) * GammaScale
      enddo

   endsubroutine Wings_ComputeCirculation

   !----------------------------------------------------------------------------------------------------------------------------------
   !> Solve the circulation on all wings using polar data
   !! NOTE: All wings are solved at once, and a flat vector of circulation is created for all wings
   subroutine Wings_ComputeCirculationPolarData(z, z_prev, p, x, m, AFInfo, GammaScale, ErrStat, ErrMsg, iLabel)
      !real(ReKi), dimension(:,:),      intent(inout)  :: Gamma_LL       !< Circulation on all the lifting lines
      !real(ReKi), dimension(:,:),      intent(in   )  :: Gamma_LL_prev  !< Previous/Guessed circulation
      type(FVW_ConstraintStateType),   intent(inout)  :: z            !< z%W%Gamma_LL
      type(FVW_ConstraintStateType),   intent(in   )  :: z_prev       !< z_prev%W%Gamma_LL
      type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
      type(FVW_ContinuousStateType),   intent(in   )  :: x              !< Parameters
      type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
      real(ReKi),                      intent(in   )  :: GammaScale     !< Scaling factor used at init
      type(AFI_ParameterType),         intent(in   )  :: AFInfo(:)      !< The airfoil parameter data
      integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
      character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None
      integer(IntKi), intent(in) :: iLabel
      ! Local
      real(ReKi), dimension(:), allocatable :: DGamma        !< 
      real(ReKi), dimension(:), allocatable :: Gamma_LL !< 
      real(ReKi), dimension(:), allocatable :: GammaLastIter !< 
      real(ReKi), dimension(:,:), allocatable :: Vcst !< Part of the velocity that is constant 
      real(ReKi), dimension(:,:), allocatable :: Vvar !< Part of the velocity that is varies due to the solve
      logical                                 :: bConverged    !< 
      integer(IntKi)                          :: iIter         !< iteration step number
      real(ReKi)                              :: MeanGamma
      integer(IntKi) :: iW, iSpan, iDepth, nSpan, nCP_tot, kCP, kOff, iE1, iE2
      real(ReKi) :: Gamm, GammPrev, GammNext, EpsLeg, GammKnown, EpsKnown
      logical :: bKnownRow     !< A known near-wake row (iNWStart+1) exists
      ! Error handling
      integer(IntKi)           :: ErrStat2
      character(ErrMsgLen)     :: ErrMsg2


      ! Initialize ErrStat
      ErrStat = ErrID_None
      ErrMsg  = ""
      bKnownRow = m%nNW >= p%iNWStart+1

      ! --- Flattening circulation onto one vector
      ! Count total number of CP
      nCP_tot =0
      do iW=1,p%nWings
         nCP_tot = nCP_tot + p%W(iW)%nSpan 
      enddo
      allocate(DGamma       (nCP_tot))
      allocate(Gamma_LL     (nCP_tot))
      allocate(GammaLastIter(nCP_tot))

      ! --- Getting last iteration circulation "GammaLastIter"
      if (m%FirstCall) then
         ! We find a guess by looking simply at the Wind and Elasticity velocity
         do iW=1,p%nWings
            m%W(iW)%Vtot_CP = m%W(iW)%Vwnd_CP - m%W(iW)%Vstr_CP
         enddo
         ! Input: Vtot_LL, output: GammaLastIter
         call CirculationFromPolarData(GammaLastIter, p, m, AFInfo,ErrStat2,ErrMsg2);  if(Failed()) return;
      else
         ! Flatten z_prev into GammaLastIter
         kCP=0
         do iW=1,p%nWings
            do iSpan=1,p%W(iW)%nSpan
               kCP=kCP+1
               GammaLastIter(kCP) = z_prev%W(iW)%Gamma_LL(iSpan)
            enddo
         enddo
         ! NOTE: we need to inverse the scaling to speed up the convergence
         if (.not. EqualRealNos(GammaScale, 0.0_ReKi)) then
            GammaLastIter(:) = GammaLastIter(:)/ GammaScale
         endif
      endif

      ! --- Setting up Vcst: part of the velocity that is constant withing the iteration loop
      ! Vrel_ll_cst = U_u0 - U_body 
      call AllocAry(Vvar,  3, nCP_tot, 'Vvar',  ErrStat2, ErrMsg2);  if(Failed()) return;
      call AllocAry(Vcst,  3, nCP_tot, 'Vcst',  ErrStat2, ErrMsg2);  if(Failed()) return;

      !--- Induction on the lifting line control point or nodes
      ! Set induced velocity from Known wake only (after iNWStart+1) (closing-line core corrected below)
      ! if     InductionAtCP : In: m%W%CP,     Out:m%W%Vind_CP                 and m%W%Vind_LL (averaged)
      ! if not InductionAtCP : In: m%W%r_LL,   Out:m%W%Vind_CP (interp/extrap) and m%W%Vind_LL
      if (OLAF_PROFILING) call tic('LLUI')
      call LiftingLineInducedVelocities(p, x, p%InductionAtCP, p%iNWStart+1, m, ErrStat2, ErrMsg2);  if(Failed()) return;
      if (OLAF_PROFILING) call toc()

      kCP=0
      do iW=1,p%nWings
        do iSpan=1,p%W(iW)%nSpan
           kCP=kCP+1
           Vcst(1:3,kCP) = m%W(iW)%Vind_CP(1:3,iSpan) + m%W(iW)%Vwnd_CP(1:3,iSpan) - m%W(iW)%Vstr_CP(1:3,iSpan)
         enddo
      enddo

      ! Closing shed line of the known row (iNWStart+1): Vcst already holds +Gamma_known with the core of row iNWStart+1.
      ! The final induction uses the mean core of rows iNWStart and iNWStart+1, so we add +Gamma_known with the mean core
      ! and remove the original contribution (-Gamma_known with the row iNWStart+1 core).
      if (bKnownRow) then
         do iW=1,p%nWings
            do iSpan=1,p%W(iW)%nSpan
               GammKnown = x%W(iW)%Gamma_NW(iSpan,p%iNWStart+1)
               EpsKnown  = x%W(iW)%Eps_NW(1,iSpan,p%iNWStart+1)
               call AddSegmentToVelocity(Vcst, x%W(iW)%r_NW(1:3,iSpan,p%iNWStart+1), x%W(iW)%r_NW(1:3,iSpan+1,p%iNWStart+1),  GammKnown, ClosingCore(iW,iSpan))
               call AddSegmentToVelocity(Vcst, x%W(iW)%r_NW(1:3,iSpan,p%iNWStart+1), x%W(iW)%r_NW(1:3,iSpan+1,p%iNWStart+1), -GammKnown, EpsKnown)
            enddo
         enddo
      endif ! known closing row

      ! --- DEBUG checks
      if (DEV_VERSION) then
         do iW=1,p%nWings
            if (any(x%W(iW)%r_NW(1,:,1:m%nNW+1)<-999)) then
               ErrMsg='Wings_ComputeCirculationPolarData: Problem in input NW points'; ErrStat=ErrID_Fatal; return
            endif
            if (any(m%W(iW)%Vind_CP(1:3,:)<-99)) then
               ErrMsg='Wings_ComputeCirculationPolarData: Problem in induced velocity on LL points'; ErrStat=ErrID_Fatal; return
            endif
            if (any(m%W(iW)%Vwnd_CP(1:3,:)<-99)) then
               ErrMsg='Wings_ComputeCirculationPolarData: Problem in wind velocity on LL points'; ErrStat=ErrID_Fatal; return
            endif
         enddo
      endif

      ! --- Convergence loop until near wake gives induction coherent with circulation
      if (OLAF_PROFILING) call tic('Convergence loop')
      bConverged=.false.
      iIter=0
      do while (.not.(bConverged) .and. iIter<p%CircSolvMaxIter) 
          !print*,'------- ITERATION',iIter
          ! --- The induced velocity from the profiles is different at each iteration:
          ! The first iNWStart near-wake rows share Gamma. They are packed as in LatticeToSegments (iDepthStart=1), used for the final induction:
          ! the shed lines between rows cancel, the trailing lines carry the net circulation with the mean eps,
          ! and the closing line uses the mean core of rows iNWStart and iNWStart+1 (see ClosingCore).
          Vvar=0.0_ReKi
          kOff=0
          do iW=1,p%nWings
             nSpan=p%W(iW)%nSpan
             do iSpan=1,nSpan
                Gamm=GammaLastIter(kOff+iSpan)
                ! Bound vortex (first row) and shed line closing the iNWStart rows
                call AddSegmentToVelocity(Vvar, x%W(iW)%r_NW(1:3,iSpan,1), x%W(iW)%r_NW(1:3,iSpan+1,1), Gamm, x%W(iW)%Eps_NW(1,iSpan,1))
                call AddSegmentToVelocity(Vvar, x%W(iW)%r_NW(1:3,iSpan,p%iNWStart+1), x%W(iW)%r_NW(1:3,iSpan+1,p%iNWStart+1), -Gamm, ClosingCore(iW,iSpan))
             enddo
             ! Trailing lines, at the span nodes
             do iDepth=1,p%iNWStart
                do iSpan=1,nSpan+1
                   GammPrev=0.0_ReKi
                   GammNext=0.0_ReKi
                   if (iSpan>1)      GammPrev=GammaLastIter(kOff+iSpan-1)
                   if (iSpan<=nSpan) GammNext=GammaLastIter(kOff+iSpan)
                   iE1=max(iSpan-1,1)
                   iE2=min(iSpan,nSpan)
                   EpsLeg=0.5_ReKi*(x%W(iW)%Eps_NW(3,iE1,iDepth)+x%W(iW)%Eps_NW(3,iE2,iDepth))
                   call AddSegmentToVelocity(Vvar, x%W(iW)%r_NW(1:3,iSpan,iDepth), x%W(iW)%r_NW(1:3,iSpan,iDepth+1), GammPrev-GammNext, EpsLeg)
                enddo
             enddo
             kOff=kOff+nSpan
          enddo ! Wings

          ! Total velocity on the lifting line
          kCP=0
          do iW=1,p%nWings
             do iSpan=1,p%W(iW)%nSpan
                kCP=kCP+1
                m%W(iW)%Vtot_CP(:,iSpan) = Vcst(:,kCP) + Vvar(:,kCP)
             enddo
          enddo
          ! --- Computing circulation based on Vtot_LL
          ! Input: Vtot_LL, Output: Gamma_LL
          call CirculationFromPolarData(Gamma_LL, p, m, AFInfo,ErrStat2,ErrMsg2);  if(Failed()) return;

          ! --------------------------------------------- 
          ! Differences between iterations and relaxation
          DGamma=Gamma_LL-GammaLastIter 
          GammaLastIter=GammaLastIter+p%CircSolvRelaxation*DGamma

          iIter=iIter+1
          MeanGamma  = sum(abs(GammaLastIter))/(nCP_tot)
          bConverged = maxval(abs(DGamma))/(MeanGamma)<p%CircSolvConvCrit

      end do ! convergence loop
      if (OLAF_PROFILING) call toc()
      if (iIter==p%CircSolvMaxIter) then
         if (DEV_VERSION) then
            print'(A,I0,A,I0,A)','Circulation solve, call ',iLabel,', done after ........................ nIter: ', iIter, ' <<< Max reached'
         endif
         Gamma_LL=GammaLastIter ! returning relaxed value if not converged
      else
         if (DEV_VERSION) then
            print'(A,I0,A,I0)','Circulation solve, call ',iLabel,', done after ........................ nIter: ', iIter
         endif
         ! We return Gamma_LL
      endif

      ! --- Deflattening Gamma
      kCP=0
      do iW=1,p%nWings
         do iSpan=1,p%W(iW)%nSpan
            kCP=kCP+1
            z%W(iW)%Gamma_LL(iSpan) = Gamma_LL(kCP) 
         enddo
      enddo

      ! KEEP ME: --- ADP: removed m%iStep in favor of m%VTKstep
      !iW=1
      !call Output_Gamma(m%CP_ll(1:3,:), Gamma_LL(:), iW, m%iStep, iLabel, iIter)
      !call print_mean_3d( m%Vwnd_LL(:,:,:), 'Mean wind    vel. LL (cst)')
      !call print_mean_3d( m%Vstr_LL(:,:,:), 'Mean struct  vel. LL (cst)')
      !call print_mean_3d( m%W(iW)%Vind_CP(:,:,:), 'Mean induced vel. LL (cst)')
      !call print_mean_3d( Vvar(:,:,:)     , 'Mean induced vel. LL (var)')
      !call print_mean_3d( Vvar+m%W(iW)%Vind_CP(:,:,:), 'Mean induced vel. LL (tot)')
      !call print_mean_3d( m%Vtot_LL(:,:,:), 'Mean relativevel. LL (tot)')
      !print*,'m%W(iW)%Vind_CP',m%Vind_CP(1,:,:)
      !print*,'m%Vwnd_LL',m%Vwnd_LL(1,:,:)
      !print*,'m%Vcst_LL',Vcst(1,:,:)
      !print*,'Gamm: ',Gamma_LL(1, 1), Gamma_LL(p%W(iW)%nSpan,1)
      do iW=1,size(p%W)
         m%W(iW)%Vind_CP=-9999._ReKi !< Safety (the induction above was not the true one)
         m%W(iW)%Vtot_CP=-9999._ReKi !< Safety 
      enddo
      call CleanUp()
   contains

      logical function Failed()
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'Wings_ComputeCirculationPolarData')
         Failed =  ErrStat >= AbortErrLev
         if (Failed) call CleanUp()
      end function Failed
      subroutine CleanUp()
         if(allocated(DGamma       ))       deallocate(DGamma       )
         if(allocated(GammaLastIter))       deallocate(GammaLastIter)
         if(allocated(Gamma_LL     ))       deallocate(Gamma_LL     )
         if(allocated(Vcst))                deallocate(Vcst)
         if(allocated(Vvar))                deallocate(Vvar)
      end subroutine
      !> Core of the shed line closing the iNWStart rows: mean of rows iNWStart and iNWStart+1 when a known row exists
      function ClosingCore(iW, iSpan)
         integer(IntKi), intent(in) :: iW, iSpan
         real(ReKi)                 :: ClosingCore
         ClosingCore = x%W(iW)%Eps_NW(1,iSpan,p%iNWStart)
         if (bKnownRow) ClosingCore = 0.5_ReKi*(ClosingCore + x%W(iW)%Eps_NW(1,iSpan,p%iNWStart+1))
      end function ClosingCore
      !> Adds to V the velocity induced on the control points of all wings by one vortex segment
      subroutine AddSegmentToVelocity(V, Pa, Pb, SegGamma, SegEps)
         real(ReKi), dimension(:,:), intent(inout) :: V
         real(ReKi), dimension(3),   intent(in)    :: Pa, Pb
         real(ReKi),                 intent(in)    :: SegGamma, SegEps
         real(ReKi), dimension(3)                  :: Uind
         integer(IntKi)                            :: iWCP, iCP, kC
         kC=0
         do iWCP=1,p%nWings
            do iCP=1,p%W(iWCP)%nSpan
               kC=kC+1
               call ui_seg_11(m%W(iWCP)%CP(1:3,iCP)-Pa, m%W(iWCP)%CP(1:3,iCP)-Pb, SegGamma, p%RegFunction, SegEps, Uind)
               V(1:3,kC)=V(1:3,kC)+Uind
            enddo
         enddo
      end subroutine AddSegmentToVelocity
   end subroutine Wings_ComputeCirculationPolarData


   !>  Compute circulation based on polar data
   !! Uses m%Vtot_ll to compute Gamma_ll
   subroutine CirculationFromPolarData(Gamma_LL, p, m, AFInfo, ErrStat, ErrMsg)
      real(ReKi), dimension(:),        intent(inout)  :: Gamma_LL       !< Circulation on all the lifting lines
      type(FVW_ParameterType),         intent(in   )  :: p              !< Parameters
      type(FVW_MiscVarType),           intent(inout)  :: m              !< Initial misc/optimization variables
      type(AFI_ParameterType),         intent(in   )  :: AFInfo(:)      !< The airfoil parameter data
      integer(IntKi),                  intent(  out)  :: ErrStat        !< Error status of the operation
      character(*),                    intent(  out)  :: ErrMsg         !< Error message if ErrStat /= ErrID_None

      ! Local
      integer(IntKi) :: iW, iCP, kCP  !< Index on wings and spanwise control points, and total CP
      real(ReKi), dimension(3) :: N, Tc      !<  Normal and Tangent vector
      real(ReKi), dimension(3) :: Vrel, Vrel_orth, Vjouk, Vjouk_orth
      real(ReKi)               :: Vrel_orth_norm, Vjouk_orth_norm, Vrel_norm
      real(ReKi)               :: alpha, Re, Cl, Cd, Cm
      type(AFI_OutputType)     :: AFI_interp
      integer(IntKi)           :: ErrStat2
      character(ErrMsgLen)     :: ErrMsg2

      ! Initialize ErrStat
      ErrStat = ErrID_None
      ErrMsg  = ""

      kCP=0
      do iW=1,p%nWings 
         do icp=1,p%W(iW)%nSpan
            kCP=kCP+1
            ! Aliases to shorten notations
            N    = m%W(iW)%Norm(1:3, icp) 
            Tc   = m%W(iW)%Tang(1:3, icp)
            Vrel = m%W(iW)%Vtot_CP(1:3,icp)
            ! "Orth": cross sectional plane of the lifting line 
            Vrel_orth(1:3)  = dot_product(Vrel,N)*N + dot_product(Vrel,Tc)*Tc
            Vrel_orth_norm  = TwoNorm(Vrel_orth(1:3))
            Vjouk(1:3)      = cross_product(Vrel,m%W(iW)%dl(1:3,icp))
            Vjouk_orth(1:3) = dot_product(Vjouk,N)*N + dot_product(Vjouk,Tc)*Tc
            Vjouk_orth_norm = TwoNorm(Vjouk_orth)
            Vrel_norm = TwoNorm(Vrel)

            ! MirrorRotor: the airfoil tables describe the clockwise section, so the angle
            ! of attack has to be taken in the clockwise-equivalent frame. Note that the
            ! factor sits on the normal term here, not the tangential one as it does in
            ! FVW_AeroOuts. Tang is a true vector but Norm is a cross product of two true
            ! vectors, so it is a pseudovector and picks up the extra sign of the
            ! reflection; the two routines describe the same angle through oppositely
            ! signed quantities.
            ! With the leading and trailing edges mirrored above, Tang reflects as a true
            ! vector while Norm, being their cross product with the span, reflects as a
            ! pseudovector and carries the extra sign. So RotDir sits on the normal term
            ! here, unlike FVW_AeroOuts, which works from the airfoil DCM instead.
            alpha = atan2(p%W(iW)%RotDir*dot_product(Vrel,N) , dot_product(Vrel,Tc) ) ! [rad]
            Re = p%W(iW)%chord_CP(icp) * Vrel_norm  / p%KinVisc  ! Reynolds number (not in Million)

            !if (p%CircSolvPolar==idPolarAeroDyn) then
               ! compute steady Airfoil Coefs      ! NOTE: UserProp set to 0.0_ReKi (no idea what it does).  Also, note this assumes airfoils at nodes.
!TODO: AFindx is on the nodes, not control points.
            call AFI_ComputeAirfoilCoefs( alpha, Re, 0.0_ReKi,  AFInfo(p%W(iW)%AFindx(icp,1)), AFI_interp, ErrStat2, ErrMsg2 ); if(Failed()) return;
            Cl = AFI_interp%Cl
            Cd = AFI_interp%Cd
            Cm = AFI_interp%Cm
            ! Simple method:
            !    Gamma_LL=(0.5 * Cl * Vrel_orth_norm*chord)
            ! VanGarrel's method:
            ! MirrorRotor: Cl above is the clockwise-equivalent value, so this is the
            ! clockwise circulation. Bound circulation is a pseudovector along the span
            ! while the span axis itself is a true vector, so the scalar strength
            ! reverses on a mirrored wing. The wake stays in the physical frame.
            Gamma_LL(kCP) = p%W(iW)%RotDir*(0.5_ReKi * Cl * Vrel_orth_norm**2*m%W(iW)%Area(icp)/(Vjouk_orth_norm)) ! TODO
            ! Convenient storage
            m%W(iW)%alpha_LL(icp) = alpha ! [rad]
            m%W(iW)%Vreln_LL(icp) = Vrel_norm
         enddo
      enddo
   contains
      logical function Failed()
         character(25)              :: NodeText
         if (ErrStat2 /= ErrID_None) then
            NodeText = '(node '//trim(num2lstr(icp))//', blade '//trim(num2lstr(iW))//')'
            call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,'CirculationFromPolarData'//trim(NodeText))
         end if
         Failed =  ErrStat >= AbortErrLev
      end function Failed
   end subroutine CirculationFromPolarData

end module FVW_Wings
