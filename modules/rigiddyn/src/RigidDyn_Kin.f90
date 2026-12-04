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
!> RigidDyn kinematics: rotation utilities, body and point kinematics, constraint primitives and joint quantities.
!!
!! Conventions (RigidDyn theory, sections 3 and 5):
!!  * R is the ACTIVE rotation body -> global. The glue stores the 3-component canonical quaternion of the PASSIVE dcm,
!!    so R = transpose(quat_to_dcm(q)).
!!  * Velocities are stacked per body as V = [v_1; w_1; v_2; w_2; ...] (global components, CoG translational velocity).
!!  * Body index 0 is ground: R = I, r = 0, v = w = 0, and its "offset" vectors are global points.
!!  * Constraint rows of point primitives are scaled by 1/Lc so that all rows are dimensionless.
module RigidDyn_Kin

   use NWTC_Library
   use RigidDyn_Types

   implicit none
   private

   real(R8Ki), parameter, public :: RD_I33(3,3) = reshape([1.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki, &
                                                           0.0_R8Ki, 1.0_R8Ki, 0.0_R8Ki, &
                                                           0.0_R8Ki, 0.0_R8Ki, 1.0_R8Ki], [3,3])

   public :: RD_Skew, RD_Cross, RD_RotFromQuat, RD_QuatFromRot, RD_ExpSO3
   public :: RD_Quat4FromQuat3, RD_Quat3FromQuat4, RD_QuatMul, RD_Quat4ToRot
   public :: RD_PerpPair
   public :: RD_BodyKin, RD_BodyState, RD_PointKin, RD_PackVel
   public :: RD_Constraints
   public :: RD_RevAngle
   public :: RD_SlideDisp

contains

!----------------------------------------------------------------------------------------------------------------------------------
pure function RD_Skew(a) result(S)
   real(R8Ki), intent(in) :: a(3)
   real(R8Ki)             :: S(3,3)
   S(:,1) = [ 0.0_R8Ki,  a(3), -a(2)]
   S(:,2) = [-a(3),  0.0_R8Ki,  a(1)]
   S(:,3) = [ a(2), -a(1),  0.0_R8Ki]
end function

pure function RD_Cross(a, b) result(c)
   real(R8Ki), intent(in) :: a(3), b(3)
   real(R8Ki)             :: c(3)
   c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
end function

!> Active rotation (body -> global) from the glue's 3-component quaternion of the passive dcm.
pure function RD_RotFromQuat(q) result(R)
   real(R8Ki), intent(in) :: q(3)
   real(R8Ki)             :: R(3,3)
   R = transpose(quat_to_dcm(q))
end function

!> Glue 3-component canonical quaternion from an active rotation.
function RD_QuatFromRot(R) result(q)
   real(R8Ki), intent(in) :: R(3,3)
   real(R8Ki)             :: q(3)
   q = dcm_to_quat(transpose(R))
end function

!> Active rotation exp(skew(v)) (Rodrigues).
pure function RD_ExpSO3(v) result(R)
   real(R8Ki), intent(in) :: v(3)
   real(R8Ki)             :: R(3,3), K(3,3), th, a, b
   th = sqrt(dot_product(v, v))
   K  = RD_Skew(v)
   if (th < 1.0e-6_R8Ki) then
      a = 1.0_R8Ki - th**2/6.0_R8Ki
      b = 0.5_R8Ki - th**2/24.0_R8Ki
   else
      a = sin(th)/th
      b = (1.0_R8Ki - cos(th))/th**2
   end if
   R = RD_I33 + a*K + b*matmul(K, K)
end function

!> Active unit quaternion [w; x; y; z] from the glue 3-component passive quaternion (vector part changes sign).
pure function RD_Quat4FromQuat3(q) result(p)
   real(R8Ki), intent(in) :: q(3)
   real(R8Ki)             :: p(4)
   p(1)   = sqrt(max(0.0_R8Ki, 1.0_R8Ki - dot_product(q, q)))
   p(2:4) = -q
end function

!> Glue 3-component canonical passive quaternion from an active 4-component quaternion (normalized here).
pure function RD_Quat3FromQuat4(p) result(q)
   real(R8Ki), intent(in) :: p(4)
   real(R8Ki)             :: q(3), pn(4)
   pn = p/sqrt(dot_product(p, p))
   if (pn(1) < 0.0_R8Ki) pn = -pn
   q = -pn(2:4)
end function

!> Quaternion product a (x) b, scalar first.
pure function RD_QuatMul(a, b) result(c)
   real(R8Ki), intent(in) :: a(4), b(4)
   real(R8Ki)             :: c(4)
   c(1)   = a(1)*b(1) - dot_product(a(2:4), b(2:4))
   c(2:4) = a(1)*b(2:4) + b(1)*a(2:4) + RD_Cross(a(2:4), b(2:4))
end function

!> Active rotation from a 4-component active quaternion (normalized here).
pure function RD_Quat4ToRot(p) result(R)
   real(R8Ki), intent(in) :: p(4)
   real(R8Ki)             :: R(3,3), w, x, y, z, pn(4)
   pn = p/sqrt(dot_product(p, p))
   w = pn(1); x = pn(2); y = pn(3); z = pn(4)
   R(1,:) = [1.0_R8Ki - 2.0_R8Ki*(y*y + z*z), 2.0_R8Ki*(x*y - w*z),             2.0_R8Ki*(x*z + w*y)]
   R(2,:) = [2.0_R8Ki*(x*y + w*z),             1.0_R8Ki - 2.0_R8Ki*(x*x + z*z), 2.0_R8Ki*(y*z - w*x)]
   R(3,:) = [2.0_R8Ki*(x*z - w*y),             2.0_R8Ki*(y*z + w*x),             1.0_R8Ki - 2.0_R8Ki*(x*x + y*y)]
end function

!> Two unit vectors perpendicular to h (normalized) and to each other: e1 = h x e_k / |.|, e2 = h x e1,
!! with e_k the global axis least aligned with h. Matches the Phase-0 prototype.
pure subroutine RD_PerpPair(h, e1, e2)
   real(R8Ki), intent(in)  :: h(3)
   real(R8Ki), intent(out) :: e1(3), e2(3)
   real(R8Ki)              :: hn(3), e(3)
   integer(IntKi)          :: k
   hn = h/sqrt(dot_product(h, h))
   k  = minloc(abs(hn), 1)
   e  = 0.0_R8Ki; e(k) = 1.0_R8Ki
   e1 = RD_Cross(hn, e); e1 = e1/sqrt(dot_product(e1, e1))
   e2 = RD_Cross(hn, e1)
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Rotation matrices and CoG positions of all bodies from the states.
subroutine RD_BodyKin(p, x, m)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi)                              :: k
   do k = 1, p%NBody
      m%R(:,:,k) = RD_RotFromQuat(x%quat(:,k))
      m%rC(:,k)  = p%rCoGRef(:,k) + x%u(:,k)
   end do
end subroutine

!> State of body k (0 = ground).
subroutine RD_BodyState(k, x, m, rC, Rot, v, w)
   integer(IntKi),               intent(in   ) :: k
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(R8Ki),                   intent(  out) :: rC(3), Rot(3,3), v(3), w(3)
   if (k == 0) then
      rC = 0.0_R8Ki; Rot = RD_I33; v = 0.0_R8Ki; w = 0.0_R8Ki
   else
      rC = m%rC(:,k); Rot = m%R(:,:,k); v = x%v(:,k); w = x%w(:,k)
   end if
end subroutine

!> Position, velocity and the lever arm a = R*sBar of a body-fixed point (body 0: sBar is the global point).
subroutine RD_PointKin(k, sBar, x, m, pos, vel, a)
   integer(IntKi),               intent(in   ) :: k
   real(R8Ki),                   intent(in   ) :: sBar(3)
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(R8Ki),                   intent(  out) :: pos(3), vel(3), a(3)
   if (k == 0) then
      pos = sBar; vel = 0.0_R8Ki; a = 0.0_R8Ki
   else
      a   = matmul(m%R(:,:,k), sBar)
      pos = m%rC(:,k) + a
      vel = x%v(:,k) + RD_Cross(x%w(:,k), a)
   end if
end subroutine

!> Stacked velocity vector V = [v_1; w_1; ...].
subroutine RD_PackVel(p, x, V)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   real(R8Ki),                   intent(  out) :: V(:)
   integer(IntKi)                              :: k
   do k = 1, p%NBody
      V(6*k-5:6*k-3) = x%v(:,k)
      V(6*k-2:6*k)   = x%w(:,k)
   end do
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Constraint residuals Phi, Jacobian G (w.r.t. V), acceleration terms gamma = -Gdot*V, and velocity targets nu
!! for ALL rows (Theory 5.1). m%R and m%rC must be current (RD_BodyKin). Rows with units of length (P1, P3) are scaled by 1/Lc.
!! t is carried for rheonomic (driven) rows (Theory 5.2c); all V1 rows are scleronomic, so nu = 0.
subroutine RD_Constraints(t, p, x, m)
   real(DbKi),                   intent(in   ) :: t
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(inout) :: m

   integer(IntKi)  :: ip, row, ci, cj
   real(R8Ki)      :: s, rCi(3), Ri(3,3), vi(3), wi(3), rCj(3), Rj(3,3), vj(3), wj(3)
   real(R8Ki)      :: ai(3), aj(3), uu(3), ww(3), uxw(3), dd(3), dv(3)

   if (p%NCnstr == 0) return
   m%Phi = 0.0_R8Ki
   m%G   = 0.0_R8Ki
   m%Gam = 0.0_R8Ki
   m%Nu  = 0.0_R8Ki
   s = 1.0_R8Ki/p%Lc

   do ip = 1, p%NPrim
      associate (pr => p%Prim(ip))
         call RD_BodyState(pr%Bi, x, m, rCi, Ri, vi, wi)
         call RD_BodyState(pr%Bj, x, m, rCj, Rj, vj, wj)
         row = pr%iRow
         ci  = 6*(pr%Bi - 1)
         cj  = 6*(pr%Bj - 1)
         select case (pr%Kind)
         case (RD_Prim_P1)
            ai = matmul(Ri, pr%a)
            aj = matmul(Rj, pr%b)
            m%Phi(row:row+2) = s*(rCi + ai - rCj - aj)
            if (pr%Bi > 0) then
               m%G(row:row+2, ci+1:ci+3) = m%G(row:row+2, ci+1:ci+3) + s*RD_I33
               m%G(row:row+2, ci+4:ci+6) = m%G(row:row+2, ci+4:ci+6) - s*RD_Skew(ai)
            end if
            if (pr%Bj > 0) then
               m%G(row:row+2, cj+1:cj+3) = m%G(row:row+2, cj+1:cj+3) - s*RD_I33
               m%G(row:row+2, cj+4:cj+6) = m%G(row:row+2, cj+4:cj+6) + s*RD_Skew(aj)
            end if
            m%Gam(row:row+2) = s*(-RD_Cross(wi, RD_Cross(wi, ai)) + RD_Cross(wj, RD_Cross(wj, aj)))
         case (RD_Prim_P2)
            uu  = matmul(Ri, pr%a)
            ww  = matmul(Rj, pr%b)
            m%Phi(row) = dot_product(uu, ww) - pr%c
            uxw = RD_Cross(uu, ww)
            if (pr%Bi > 0) m%G(row, ci+4:ci+6) = m%G(row, ci+4:ci+6) + uxw
            if (pr%Bj > 0) m%G(row, cj+4:cj+6) = m%G(row, cj+4:cj+6) - uxw
            m%Gam(row) = -( dot_product(RD_Cross(wi, RD_Cross(wi, uu)), ww) &
                          + 2.0_R8Ki*dot_product(RD_Cross(wi, uu), RD_Cross(wj, ww)) &
                          + dot_product(uu, RD_Cross(wj, RD_Cross(wj, ww))) )
         case (RD_Prim_P3)
            ! Phi = u.d, u = Ri*uBar, d = (rj + aj) - (ri + ai): the separation has no component along u
            uu = matmul(Ri, pr%u)
            ai = matmul(Ri, pr%a)
            aj = matmul(Rj, pr%b)
            dd = rCj + aj - rCi - ai
            dv = vj + RD_Cross(wj, aj) - vi - RD_Cross(wi, ai)
            m%Phi(row) = s*dot_product(uu, dd)
            if (pr%Bi > 0) then
               m%G(row, ci+1:ci+3) = m%G(row, ci+1:ci+3) - s*uu
               m%G(row, ci+4:ci+6) = m%G(row, ci+4:ci+6) + s*RD_Cross(uu, dd + ai)
            end if
            if (pr%Bj > 0) then
               m%G(row, cj+1:cj+3) = m%G(row, cj+1:cj+3) + s*uu
               m%G(row, cj+4:cj+6) = m%G(row, cj+4:cj+6) + s*RD_Cross(aj, uu)
            end if
            m%Gam(row) = -s*( dot_product(RD_Cross(wi, RD_Cross(wi, uu)), dd) &
                            + 2.0_R8Ki*dot_product(RD_Cross(wi, uu), dv) &
                            + dot_product(uu, RD_Cross(wj, RD_Cross(wj, aj)) - RD_Cross(wi, RD_Cross(wi, ai))) )
         end select
      end associate
   end do
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Revolute hinge angle (unwrapped against ThPrev), its rate, and the hinge axis h (global) (Theory 5.2a).
!! The angle is the rotation of Body2 relative to Body1, right-handed about Ax1 (carried by Body1).
subroutine RD_RevAngle(Jnt, x, m, ThPrev, Th, ThDot, h)
   type(RD_JointType),           intent(in   ) :: Jnt
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(R8Ki),                   intent(in   ) :: ThPrev
   real(R8Ki),                   intent(  out) :: Th, ThDot, h(3)
   real(R8Ki)  :: rCi(3), Ri(3,3), vi(3), wi(3), rCj(3), Rj(3,3), vj(3), wj(3), e1i(3), e1j(3), thw
   call RD_BodyState(Jnt%B1, x, m, rCi, Ri, vi, wi)
   call RD_BodyState(Jnt%B2, x, m, rCj, Rj, vj, wj)
   h   = matmul(Ri, Jnt%Ax1)
   e1i = matmul(Ri, Jnt%e1)
   e1j = matmul(Rj, Jnt%e1)
   thw = atan2(dot_product(RD_Cross(e1i, e1j), h), dot_product(e1i, e1j))
   Th  = thw + TwoPi_R8*anint((ThPrev - thw)/TwoPi_R8)
   ThDot = dot_product(h, wj - wi)
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Slide coordinate of a cylindrical or prismatic joint (Theory 5.2a): s = h.d with h = Ax1 carried by Body1 and
!! d = pB - pA, the separation of the joint points on Body2 and Body1 (zero in the reference configuration).
!! Also returns its rate, h, and pB (where the slide force acts on both bodies).
subroutine RD_SlideDisp(Jnt, x, m, Sl, SlDot, h, pB)
   type(RD_JointType),           intent(in   ) :: Jnt
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(R8Ki),                   intent(  out) :: Sl, SlDot, h(3), pB(3)
   real(R8Ki)  :: rCi(3), Ri(3,3), vi(3), wi(3), pA(3), vA(3), vB(3), a(3), d(3)
   call RD_BodyState(Jnt%B1, x, m, rCi, Ri, vi, wi)
   call RD_PointKin(Jnt%B1, Jnt%sBar1, x, m, pA, vA, a)
   call RD_PointKin(Jnt%B2, Jnt%sBar2, x, m, pB, vB, a)
   h    = matmul(Ri, Jnt%Ax1)
   d    = pB - pA
   Sl    = dot_product(h, d)
   SlDot = dot_product(RD_Cross(wi, h), d) + dot_product(h, vB - vA)
end subroutine

end module RigidDyn_Kin
