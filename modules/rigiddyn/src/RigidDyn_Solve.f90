!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of RigidDyn.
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
!**********************************************************************************************************************************
!> RigidDyn equations of motion: applied loads, Schur-complement solve of the constrained Newton-Euler equations,
!! redundancy (active-set) detection, and coordinate projection (RigidDyn theory, sections 4, 5.3 and 6).
module RigidDyn_Solve

   use NWTC_Library
   use RigidDyn_Types
   use RigidDyn_Kin

   implicit none
   private

   ! Internal solver constants (Theory 5.3: no user-facing stabilization settings)
   real(R8Ki), parameter, public :: RD_RankTol     = 1.0e-9_R8Ki    !< relative pivot tolerance of the rank-revealing QR
   real(R8Ki), parameter, public :: RD_RcondMin    = 1.0e-12_R8Ki   !< condition estimate below which the SVD fallback is used
   real(R8Ki), parameter, public :: RD_LsqRcond    = 1.0e-12_R8Ki   !< rcond of the SVD least-squares fallback
   real(R8Ki), parameter, public :: RD_MonTol      = 1.0e-6_R8Ki    !< inactive-row violation that triggers re-detection
   real(R8Ki), parameter, public :: RD_ProjTol     = 1.0e-10_R8Ki   !< runtime position projection tolerance (scaled)
   integer(IntKi), parameter, public :: RD_ProjMaxIt = 6            !< runtime position projection iterations
   real(R8Ki), parameter, public :: RD_ProjTolInit = 1.0e-12_R8Ki   !< initial-condition projection tolerance
   integer(IntKi), parameter, public :: RD_ProjMaxItInit = 50       !< initial-condition projection iterations
   real(R8Ki), parameter, public :: RD_ProjGross   = 1.0e-3_R8Ki    !< residual after projection that is an error
   real(R8Ki), parameter, public :: RD_AxialMinLen = 1.0e-9_R8Ki    !< axial element length below which its force is zero (x Lc)

   public :: RD_MinvApply, RD_Loads, RD_ComputeAcc
   public :: RD_SchurSetup, RD_SchurSolve
   public :: RD_DetectActive, RD_Project, RD_UpdateOtherStates

   ! LAPACK (double precision; R8Ki is 8 bytes)
   external :: dpotrf, dpotrs, dpocon, dgelsd, dgeqp3

contains

!----------------------------------------------------------------------------------------------------------------------------------
!> X <- M^-1 X, for X of size (6*NBody, ncol). M is block diagonal: m_k*I and R_k*Jbar_k*R_k^T.
subroutine RD_MinvApply(p, R, X)
   type(RD_ParameterType), intent(in   ) :: p
   real(R8Ki),             intent(in   ) :: R(:,:,:)   !< active rotations of all bodies (3,3,NBody)
   real(R8Ki),             intent(inout) :: X(:,:)
   integer(IntKi)                        :: k
   real(R8Ki)                            :: Jinv(3,3)
   do k = 1, p%NBody
      X(6*k-5:6*k-3,:) = X(6*k-5:6*k-3,:)/p%Mass(k)
      Jinv = matmul(R(:,:,k), matmul(p%JbarInv(:,:,k), transpose(R(:,:,k))))
      X(6*k-2:6*k,:) = matmul(Jinv, X(6*k-2:6*k,:))
   end do
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Generalized forces Q (6*NBody, about each CoG, global) including gyroscopic terms (Theory 4.1, 4.3).
!! Also stores the revolute angles, rates and spring-damper loads in misc. m%R and m%rC must be current.
subroutine RD_Loads(t, u, p, x, OtherSt, m)
   real(DbKi),                   intent(in   ) :: t
   type(RD_InputType),           intent(in   ) :: u
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_OtherStateType),      intent(in   ) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m

   integer(IntKi)  :: k, i, ic, n, im
   real(R8Ki)      :: Rk(3,3), Jg(3,3), pA(3), vA(3), aA(3), pB(3), vB(3), aB(3)
   real(R8Ki)      :: d(3), dd(3), RB1m(3,3), rB1(3), vB1(3), wB1(3), dbar(3), dbard(3), F(3), L, e(3), Tax
   real(R8Ki)      :: th, thd, h(3), ld

   m%Q = 0.0_R8Ki

   ! Gravity and body damping (body axes, about CoG)
   do k = 1, p%NBody
      m%Q(6*k-3) = m%Q(6*k-3) - p%Mass(k)*p%Gravity
      if (any(p%Damp(:,k) /= 0.0_R8Ki)) then
         Rk = m%R(:,:,k)
         m%Q(6*k-5:6*k-3) = m%Q(6*k-5:6*k-3) - matmul(Rk, p%Damp(1:3,k)*matmul(transpose(Rk), x%v(:,k)))
         m%Q(6*k-2:6*k)   = m%Q(6*k-2:6*k)   - matmul(Rk, p%Damp(4:6,k)*matmul(transpose(Rk), x%w(:,k)))
      end if
   end do

   ! Linear bushings, axes follow Body1 (Theory 4.3d)
   do i = 1, p%NBushing
      associate (b => p%Bushing(i))
         call RD_PointKin(b%B1, b%sBar1, x, m, pA, vA, aA)
         call RD_PointKin(b%B2, b%sBar2, x, m, pB, vB, aB)
         call RD_BodyState(b%B1, x, m, rB1, RB1m, vB1, wB1)
         d     = pB - pA
         dd    = vB - vA
         dbar  = matmul(transpose(RB1m), d)
         dbard = matmul(transpose(RB1m), dd - RD_Cross(wB1, d))
         F     = matmul(RB1m, b%K*(dbar - b%dRef) + b%C*dbard)
         call AddPointLoad(b%B2, pB, -F)
         call AddPointLoad(b%B1, pB,  F)
      end associate
   end do

   ! Axial spring-dampers (Theory 4.3d)
   do i = 1, p%NAxial
      associate (a => p%Axial(i))
         call RD_PointKin(a%B1, a%sBar1, x, m, pA, vA, aA)
         call RD_PointKin(a%B2, a%sBar2, x, m, pB, vB, aB)
         d = pB - pA
         L = sqrt(dot_product(d, d))
         if (L > RD_AxialMinLen*p%Lc) then
            e = d/L
            Tax = a%K*(L - a%L0) + a%C*dot_product(vB - vA, e)
            if (a%TensOnly) Tax = max(Tax, 0.0_R8Ki)
            call AddPointLoad(a%B1, pA,  Tax*e)
            call AddPointLoad(a%B2, pB, -Tax*e)
         end if
      end associate
   end do

   ! Joint coordinates and spring-dampers (Theory 5.2a)
   do i = 1, p%NJoint
      associate (J => p%Joint(i))
         m%JntAng(i)  = 0.0_R8Ki; m%JntAngVel(i)  = 0.0_R8Ki; m%JntSpLd(i) = 0.0_R8Ki
         m%JntDisp(i) = 0.0_R8Ki; m%JntDispVel(i) = 0.0_R8Ki
         ! Rotation about Ax1: revolute and cylindrical
         if (J%JType == RD_Jnt_Revolute .or. J%JType == RD_Jnt_Cylindrical) then
            call RD_RevAngle(J, x, m, OtherSt%JntAngPrev(i), th, thd, h)
            m%JntAng(i) = th; m%JntAngVel(i) = thd
            if (J%HasSpr .and. J%JType == RD_Jnt_Revolute) then
               ld = -(J%SprK*(th - J%SprX0) + J%SprC*thd)   ! moment on Body2 about h
               m%JntSpLd(i) = ld
               if (J%B2 > 0) m%Q(6*J%B2-2:6*J%B2) = m%Q(6*J%B2-2:6*J%B2) + ld*h
               if (J%B1 > 0) m%Q(6*J%B1-2:6*J%B1) = m%Q(6*J%B1-2:6*J%B1) - ld*h
            end if
         end if
         ! Slide along Ax1: cylindrical and prismatic
         if (J%JType == RD_Jnt_Cylindrical .or. J%JType == RD_Jnt_Prismatic) then
            call RD_SlideDisp(J, x, m, th, thd, h, pB)
            m%JntDisp(i) = th; m%JntDispVel(i) = thd
            if (J%HasSpr .and. J%JType == RD_Jnt_Prismatic) then
               ! Force on Body2 along h; the reaction on Body1 acts at the same point pB, which is the
               ! virtual-work-consistent pair for X = h.d with h carried by Body1 (as for the bushing, Theory 4.3d)
               ld = -(J%SprK*(th - J%SprX0) + J%SprC*thd)
               m%JntSpLd(i) = ld
               call AddPointLoad(J%B2, pB,  ld*h)
               call AddPointLoad(J%B1, pB, -ld*h)
            end if
         end if
      end associate
   end do

   ! External loads: body RefPos mesh (driver) and coupling meshes (Theory 4.3b)
   if (u%BodyLoads%Committed) then
      do k = 1, p%NBody
         pA = m%rC(:,k) + matmul(m%R(:,:,k), p%sBarRef(:,k))
         call AddPointLoad(k, pA, real(u%BodyLoads%Force(:,k), R8Ki), real(u%BodyLoads%Moment(:,k), R8Ki))
      end do
   end if
   do ic = 1, p%NPort
      if (.not. u%PortLoads(ic)%Committed) cycle
      do n = 1, p%Port(ic)%nNode
         im = p%Port(ic)%iPt(n)
         k  = p%PortPt(im)%iBody
         pA = m%rC(:,k) + matmul(m%R(:,:,k), p%PortPt(im)%sBar)
         call AddPointLoad(k, pA, real(u%PortLoads(ic)%Force(:,n), R8Ki), real(u%PortLoads(ic)%Moment(:,n), R8Ki))
      end do
   end do

   ! Gyroscopic moment
   do k = 1, p%NBody
      Jg = matmul(m%R(:,:,k), matmul(p%Jbar(:,:,k), transpose(m%R(:,:,k))))
      m%Q(6*k-2:6*k) = m%Q(6*k-2:6*k) - RD_Cross(x%w(:,k), matmul(Jg, x%w(:,k)))
   end do

contains
   subroutine AddPointLoad(kb, pos, f, mom)
      integer(IntKi), intent(in)           :: kb
      real(R8Ki),     intent(in)           :: pos(3), f(3)
      real(R8Ki),     intent(in), optional :: mom(3)
      if (kb == 0) return
      m%Q(6*kb-5:6*kb-3) = m%Q(6*kb-5:6*kb-3) + f
      m%Q(6*kb-2:6*kb)   = m%Q(6*kb-2:6*kb) + RD_Cross(pos - m%rC(:,kb), f)
      if (present(mom)) m%Q(6*kb-2:6*kb) = m%Q(6*kb-2:6*kb) + mom
   end subroutine
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Accelerations m%Acc = dV/dt and multipliers m%Lam at state x and inputs u (Theory 4.4-4.5).
!! Leaves m%R, m%rC, m%VVec, m%Phi, m%G, m%Gam, m%Nu, m%MiGt, m%S (and its factorization) current.
subroutine RD_ComputeAcc(t, u, p, x, OtherSt, m, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_InputType),           intent(in   ) :: u
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_OtherStateType),      intent(in   ) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)                :: nA, i
   real(R8Ki), allocatable       :: rhs(:,:)
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_ComputeAcc'

   ErrStat = ErrID_None
   ErrMsg  = ''

   call RD_BodyKin(p, x, m)
   call RD_PackVel(p, x, m%VVec)
   call RD_Loads(t, u, p, x, OtherSt, m)

   m%AccFree = m%Q
   call MinvVec(m%AccFree)
   m%Acc = m%AccFree
   if (p%NCnstr == 0) return

   m%Lam = 0.0_R8Ki
   call RD_Constraints(t, p, x, m)
   nA = OtherSt%NActive
   if (nA == 0) return

   call RD_SchurSetup(p, OtherSt, m, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   allocate(rhs(nA,1))
   do i = 1, nA
      associate (r => OtherSt%iActive(i))
         ! S*lam = G*a_free - gamma_hat,  gamma_hat = gamma - 2*alpha*(G*V - nu) - beta^2*Phi
         rhs(i,1) = dot_product(m%G(r,:), m%AccFree) - ( m%Gam(r) &
                    - 2.0_R8Ki*p%BaumAlpha*(dot_product(m%G(r,:), m%VVec) - m%Nu(r)) - p%BaumBeta**2*m%Phi(r) )
      end associate
   end do
   call RD_SchurSolve(m, nA, rhs, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return
   m%Acc = m%AccFree - matmul(m%MiGt(:,1:nA), rhs(:,1))
   m%Lam(OtherSt%iActive(1:nA)) = rhs(:,1)

contains
   subroutine MinvVec(v)
      real(R8Ki), intent(inout) :: v(:)
      real(R8Ki)                :: tmp(size(v),1)
      tmp(:,1) = v
      call RD_MinvApply(p, m%R, tmp)
      v = tmp(:,1)
   end subroutine
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Build M^-1*Gr^T and S = Gr*M^-1*Gr^T for the active rows Gr, and factor S: Cholesky with a condition estimate,
!! otherwise mark it for the SVD least-squares fallback (Theory 4.5). m%R and m%G must be current.
subroutine RD_SchurSetup(p, OtherSt, m, ErrStat, ErrMsg)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_OtherStateType),      intent(in   ) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)               :: nA, i, info, ld
   real(R8Ki)                   :: anorm, rcond
   real(R8Ki), allocatable      :: work(:)
   integer,    allocatable      :: iwork(:)

   ErrStat = ErrID_None
   ErrMsg  = ''
   nA = OtherSt%NActive
   ld = size(m%S, 1)

   do i = 1, nA
      m%MiGt(:,i) = m%G(OtherSt%iActive(i),:)
   end do
   call RD_MinvApply(p, m%R, m%MiGt(:,1:nA))
   do i = 1, nA
      m%S(i,1:nA) = matmul(m%G(OtherSt%iActive(i),:), m%MiGt(:,1:nA))
   end do
   m%S(1:nA,1:nA) = 0.5_R8Ki*(m%S(1:nA,1:nA) + transpose(m%S(1:nA,1:nA)))

   m%Sfac(1:nA,1:nA) = m%S(1:nA,1:nA)
   call dpotrf('L', nA, m%Sfac, ld, info)
   m%SChol = (info == 0)
   if (m%SChol) then
      anorm = maxval(sum(abs(m%S(1:nA,1:nA)), dim=1))
      allocate(work(3*nA), iwork(nA))
      call dpocon('L', nA, m%Sfac, ld, anorm, rcond, work, iwork, info)
      m%SChol = (info == 0) .and. (rcond >= RD_RcondMin)
   end if
   if ((.not. m%SChol) .and. (.not. m%WarnedSolve)) then
      m%WarnedSolve = .true.
      call SetErrStat(ErrID_Warn, 'The constraint system is ill-conditioned (nearly redundant joints); using a least-squares '// &
                      'solve for the joint reactions. Reported joint loads may be one of many admissible distributions. '// &
                      'This warning is issued once.', ErrStat, ErrMsg, 'RD_SchurSetup')
   end if
end subroutine

!> Solve S*X = B for the active rows, in place in B(nA, nrhs), with the factorization from RD_SchurSetup.
subroutine RD_SchurSolve(m, nA, B, ErrStat, ErrMsg)
   type(RD_MiscVarType),         intent(in   ) :: m
   integer(IntKi),               intent(in   ) :: nA
   real(R8Ki),                   intent(inout) :: B(:,:)
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)               :: info, nrhs, rnk, lwork
   real(R8Ki), allocatable      :: A(:,:), sv(:), work(:)
   integer,    allocatable      :: iwork(:)
   real(R8Ki)                   :: wq(1)
   integer                      :: iwq(1)

   ErrStat = ErrID_None
   ErrMsg  = ''
   nrhs = size(B, 2)
   if (m%SChol) then
      call dpotrs('L', nA, nrhs, m%Sfac, size(m%Sfac,1), B, size(B,1), info)
   else
      allocate(A(nA,nA), sv(nA))
      A = m%S(1:nA,1:nA)
      call dgelsd(nA, nA, nrhs, A, nA, B, size(B,1), sv, RD_LsqRcond, rnk, wq, -1, iwq, info)
      lwork = max(1, int(wq(1)))
      allocate(work(lwork), iwork(max(1, iwq(1))))
      call dgelsd(nA, nA, nrhs, A, nA, B, size(B,1), sv, RD_LsqRcond, rnk, work, lwork, iwork, info)
   end if
   if (info /= 0) call SetErrStat(ErrID_Fatal, 'Constraint solve failed (LAPACK info = '//trim(Num2LStr(info))//').', &
                                  ErrStat, ErrMsg, 'RD_SchurSolve')
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Rank-revealing QR with column pivoting on (G*F)^T, F*F^T = M^-1 (Theory 4.5): sets the active (independent) rows.
!! Evaluated at state x. Returns the number of redundant rows in nRedundant.
subroutine RD_DetectActive(t, p, x, OtherSt, m, nRedundant, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_OtherStateType),      intent(inout) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: nRedundant
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)               :: nr, nc, k, i, j, rnk, info, lwork, itmp
   real(R8Ki), allocatable      :: A(:,:), tau(:), work(:)
   integer,    allocatable      :: jpvt(:)
   real(R8Ki)                   :: wq(1), RL(3,3), d0

   ErrStat = ErrID_None
   ErrMsg  = ''
   nRedundant = 0
   nc = p%NCnstr
   OtherSt%NActive = 0
   if (nc == 0) return

   call RD_BodyKin(p, x, m)
   call RD_Constraints(t, p, x, m)

   nr = 6*p%NBody
   allocate(A(nr, nc), tau(min(nr, nc)), jpvt(nc))
   do k = 1, p%NBody
      A(6*k-5:6*k-3,:) = transpose(m%G(:,6*k-5:6*k-3))/sqrt(p%Mass(k))
      RL = matmul(m%R(:,:,k), p%JbarInvL(:,:,k))
      A(6*k-2:6*k,:)   = matmul(transpose(RL), transpose(m%G(:,6*k-2:6*k)))
   end do
   jpvt = 0
   call dgeqp3(nr, nc, A, nr, jpvt, tau, wq, -1, info)
   lwork = max(1, int(wq(1)))
   allocate(work(lwork))
   call dgeqp3(nr, nc, A, nr, jpvt, tau, work, lwork, info)
   if (info /= 0) then
      call SetErrStat(ErrID_Fatal, 'Rank detection of the constraint Jacobian failed.', ErrStat, ErrMsg, 'RD_DetectActive')
      return
   end if

   rnk = 0
   d0  = abs(A(1,1))
   if (d0 > 0.0_R8Ki) then
      do i = 1, min(nr, nc)
         if (abs(A(i,i)) > RD_RankTol*d0) rnk = rnk + 1
      end do
   end if

   ! Active rows, in increasing order
   OtherSt%iActive = 0
   OtherSt%iActive(1:rnk) = jpvt(1:rnk)
   do i = 2, rnk
      itmp = OtherSt%iActive(i)
      j = i - 1
      do while (j >= 1)
         if (OtherSt%iActive(j) <= itmp) exit
         OtherSt%iActive(j+1) = OtherSt%iActive(j)
         j = j - 1
      end do
      OtherSt%iActive(j+1) = itmp
   end do
   OtherSt%NActive = rnk
   nRedundant = nc - rnk
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Mass-weighted projection of positions (Gauss-Newton) and velocities onto the constraint manifold (Theory 5.3).
!! On return Err is the scaled residual max|Phi| (all rows) before the last correction, Iter the corrections applied.
subroutine RD_Project(t, p, x, OtherSt, m, Tol, MaxIt, Err, Iter, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(inout) :: x
   type(RD_OtherStateType),      intent(in   ) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m
   real(R8Ki),                   intent(in   ) :: Tol
   integer(IntKi),               intent(in   ) :: MaxIt
   real(R8Ki),                   intent(  out) :: Err
   integer(IntKi),               intent(  out) :: Iter
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)               :: nA, it, k, i
   real(R8Ki), allocatable      :: b(:,:), dq(:)
   integer(IntKi)               :: ErrStat2
   character(ErrMsgLen)         :: ErrMsg2
   character(*), parameter      :: RoutineName = 'RD_Project'

   ErrStat = ErrID_None
   ErrMsg  = ''
   Err  = 0.0_R8Ki
   Iter = 0
   nA = OtherSt%NActive
   if (p%NCnstr == 0 .or. nA == 0) return

   allocate(b(nA,1), dq(6*p%NBody))

   ! Positions
   do it = 0, MaxIt
      call RD_BodyKin(p, x, m)
      call RD_Constraints(t, p, x, m)
      Err = maxval(abs(m%Phi))
      if (Err < Tol .or. it == MaxIt) exit
      call RD_SchurSetup(p, OtherSt, m, ErrStat2, ErrMsg2); if (Failed()) return
      b(:,1) = m%Phi(OtherSt%iActive(1:nA))
      call RD_SchurSolve(m, nA, b, ErrStat2, ErrMsg2); if (Failed()) return
      dq = -matmul(m%MiGt(:,1:nA), b(:,1))
      do k = 1, p%NBody
         x%u(:,k)    = x%u(:,k) + dq(6*k-5:6*k-3)
         x%quat(:,k) = RD_QuatFromRot(matmul(RD_ExpSO3(dq(6*k-2:6*k)), m%R(:,:,k)))
      end do
      Iter = Iter + 1
   end do

   ! Velocities (m%R, m%G are current for the final positions)
   call RD_PackVel(p, x, m%VVec)
   call RD_SchurSetup(p, OtherSt, m, ErrStat2, ErrMsg2); if (Failed()) return
   do i = 1, nA
      b(i,1) = dot_product(m%G(OtherSt%iActive(i),:), m%VVec) - m%Nu(OtherSt%iActive(i))
   end do
   call RD_SchurSolve(m, nA, b, ErrStat2, ErrMsg2); if (Failed()) return
   m%VVec = m%VVec - matmul(m%MiGt(:,1:nA), b(:,1))
   do k = 1, p%NBody
      x%v(:,k) = m%VVec(6*k-5:6*k-3)
      x%w(:,k) = m%VVec(6*k-2:6*k)
   end do

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Per-accepted-step bookkeeping of the other-states (Theory 4.5 item 4, 5.2a): store the unwrapped revolute angles,
!! and re-detect the active set if an inactive (redundant) row is violated. Call after projection, at the accepted state.
subroutine RD_UpdateOtherStates(t, p, x, OtherSt, m, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_OtherStateType),      intent(inout) :: OtherSt
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)               :: i, nRed, nOld
   real(R8Ki)                   :: th, thd, h(3), viol
   logical, allocatable         :: isActive(:)
   integer(IntKi)               :: ErrStat2
   character(ErrMsgLen)         :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg  = ''

   call RD_BodyKin(p, x, m)

   ! Stored revolute and cylindrical angles for unwrapping
   do i = 1, p%NJoint
      if (p%Joint(i)%JType /= RD_Jnt_Revolute .and. p%Joint(i)%JType /= RD_Jnt_Cylindrical) cycle
      call RD_RevAngle(p%Joint(i), x, m, OtherSt%JntAngPrev(i), th, thd, h)
      OtherSt%JntAngPrev(i) = th
   end do

   ! Monitor the inactive rows
   if (p%NCnstr > OtherSt%NActive) then
      call RD_Constraints(t, p, x, m)
      allocate(isActive(p%NCnstr))
      isActive = .false.
      isActive(OtherSt%iActive(1:OtherSt%NActive)) = .true.
      viol = 0.0_R8Ki
      do i = 1, p%NCnstr
         if (.not. isActive(i)) viol = max(viol, abs(m%Phi(i)))
      end do
      if (viol > RD_MonTol) then
         nOld = OtherSt%NActive
         call RD_DetectActive(t, p, x, OtherSt, m, nRed, ErrStat2, ErrMsg2)
            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'RD_UpdateOtherStates')
            if (ErrStat >= AbortErrLev) return
         call SetErrStat(ErrID_Warn, 'At t = '//trim(Num2LStr(t))//' s a redundant constraint row became violated ('// &
                         trim(Num2LStr(viol))//'); the active constraint set was re-detected: '//trim(Num2LStr(nOld))// &
                         ' -> '//trim(Num2LStr(OtherSt%NActive))//' independent rows.', ErrStat, ErrMsg, 'RD_UpdateOtherStates')
      end if
   end if
end subroutine

end module RigidDyn_Solve
