!..................................................................................................................................
! LICENSING
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of SubDyn.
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
!> Global linear elastic buckling check using KE-orthogonal Lanczos with geometric stiffness (-K_G).
MODULE SD_Buckling

   USE NWTC_Library
   USE SubDyn_Types
   USE SD_FEM
   USE NWTC_LAPACK, only: LAPACK_getrf, LAPACK_getrs, LAPACK_GEMV
   USE JSON, only: json_write_array

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: SD_Buckl_Init
   PUBLIC :: SD_Buckl_Step
   PUBLIC :: SD_Buckl_Commit
   PUBLIC :: SD_Buckl_WriteJSON

CONTAINS

!----------------------------------------------------------------------------------------------------------------------------------
!> Validate buckling configuration, factor active KE once via LU, and allocate buckling buffers.
SUBROUTINE SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
   TYPE(SD_InitType),      INTENT(IN   ) :: Init
   TYPE(SD_ParameterType), INTENT(INOUT) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   INTEGER(IntKi),         INTENT(  OUT) :: ErrStat
   CHARACTER(*),           INTENT(  OUT) :: ErrMsg

   LOGICAL,        ALLOCATABLE :: bDOF(:)
   REAL(R8Ki),     ALLOCATABLE :: r_fix(:), q_d(:)
   REAL(R8Ki)                  :: maxDiag, minDiag, absDiag, nrm
   REAL(ReKi)                  :: dx, dy, dz
   INTEGER(IntKi)              :: i, j, Na, ErrStat2
   CHARACTER(ErrMsgLen)        :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg  = ""

   m%BucklLastT      = -HUGE(1.0_DbKi)
   m%BucklMaxTime    = 0.0_DbKi
   m%BucklLastU      = 0.0_R8Ki
   m%BucklLastShr    = 0.0_R8Ki
   m%BucklLastMem    = 0_IntKi
   m%BucklMaxU       = 0.0_R8Ki
   m%BucklMaxMem     = 0_IntKi
   m%BucklMaxShr     = 0.0_R8Ki
   m%BucklHasPending = .false.
   m%BucklHasPrevN   = .false.
   m%BucklInPerturb  = .false.
   m%BucklHasWarm    = .false.
   m%BucklWarned     = .false.
   m%BucklConvWarned = .false.
   m%BucklUnSum      = -1_IntKi
   p%BucklNa         = 0_IntKi
   p%BucklMaxDisp    = 0.0_ReKi

   IF (p%BucklMod == 0_IntKi) RETURN

   IF (p%Floating) THEN
      CALL SetErrStat(ErrID_Fatal, 'BucklMod = 1 is only supported for fixed-bottom/supported structures.', ErrStat, ErrMsg, 'SD_Buckl_Init')
      RETURN
   END IF

   IF (p%SlDNonLinear) THEN
      CALL SetErrStat(ErrID_Fatal, 'BucklMod = 1 is not supported with nonlinear SoilDyn (SlDNonLinear = True).', ErrStat, ErrMsg, 'SD_Buckl_Init')
      RETURN
   END IF

   ! Require static improvement or full internal modes so axial forces are statically consistent.
   IF (p%SttcSolve == 0_IntKi .and. p%nDOFM < p%nDOF__L) THEN
      CALL SetErrStat(ErrID_Fatal, 'BucklMod = 1 requires SttcSolve = 1 (or keeping all internal modes Nmodes >= '// &
                      TRIM(Num2LStr(p%nDOF__L))//') so element axial forces are statically consistent.', &
                      ErrStat, ErrMsg, 'SD_Buckl_Init')
      RETURN
   END IF

   CALL AllocAry(bDOF, p%nDOF_red, 'bDOF_buckl', ErrStat2, ErrMsg2)
   IF (Failed()) RETURN
   bDOF(:)       = .true.
   bDOF(p%ID__F) = .false.
   Na = count(bDOF)
   IF (Na <= 0_IntKi) THEN
      CALL SetErrStat(ErrID_Fatal, 'BucklMod = 1 requires at least one unconstrained degree of freedom.', ErrStat, ErrMsg, 'SD_Buckl_Init')
      CALL CleanupInit()
      RETURN
   END IF
   p%BucklNa = Na

   CALL AllocAry(p%BucklAct2Red,   Na,     'BucklAct2Red',   ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(p%BucklKE_lu,     Na, Na, 'BucklKE_lu',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(p%BucklKE_ipiv,   Na,     'BucklKE_ipiv',   ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(p%BucklMemberIDs, p%NMembers, 'BucklMemberIDs', ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(p%BucklMemElStart,p%NMembers, 'BucklMemElStart',ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(p%BucklMemNDiv,   p%NMembers, 'BucklMemNDiv',   ErrStat2, ErrMsg2); IF (Failed()) RETURN

   j = 0
   DO i = 1, p%nDOF_red
      IF (bDOF(i)) THEN
         j = j + 1
         p%BucklAct2Red(j) = i
      END IF
   END DO

   p%BucklKE_lu = Init%K(p%BucklAct2Red, p%BucklAct2Red)
   CALL LAPACK_getrf(Na, Na, p%BucklKE_lu, p%BucklKE_ipiv, ErrStat2, ErrMsg2)
   IF (ErrStat2 >= AbortErrLev) THEN
      CALL SetErrStat(ErrID_Fatal, 'Elastic stiffness matrix KE is singular for buckling analysis: '//TRIM(ErrMsg2), &
                      ErrStat, ErrMsg, 'SD_Buckl_Init')
      CALL CleanupInit()
      RETURN
   END IF

   maxDiag = 0.0_R8Ki
   minDiag = HUGE(1.0_R8Ki)
   DO i = 1, Na
      absDiag = ABS(p%BucklKE_lu(i, i))
      IF (absDiag > maxDiag) maxDiag = absDiag
      IF (absDiag < minDiag) minDiag = absDiag
   END DO
   IF (maxDiag <= 0.0_R8Ki .or. (minDiag / maxDiag) < 1.0e-12_R8Ki) THEN
      CALL SetErrStat(ErrID_Fatal, 'Elastic stiffness matrix KE is singular or numerically ill-conditioned for buckling analysis.', &
                      ErrStat, ErrMsg, 'SD_Buckl_Init')
      CALL CleanupInit()
      RETURN
   END IF

   IF (p%NMembers > 0_IntKi) THEN
      p%BucklMemberIDs  = Init%Members(1:p%NMembers, 1)
      p%BucklMemElStart = Init%MemberElemStart(1:p%NMembers)
      p%BucklMemNDiv    = Init%MemberNDiv(1:p%NMembers)
   END IF

   dx = maxval(Init%Nodes(:, 2)) - minval(Init%Nodes(:, 2))
   dy = maxval(Init%Nodes(:, 3)) - minval(Init%Nodes(:, 3))
   dz = maxval(Init%Nodes(:, 4)) - minval(Init%Nodes(:, 4))
   p%BucklMaxDisp = max(dx, dy, dz) * 0.1_ReKi

   CALL AllocAry(m%BucklN,         size(p%ElemProps), 'BucklN',         ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklPrevN,     size(p%ElemProps), 'BucklPrevN',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklPertQ,     Na,                'BucklPertQ',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklPertP,     Na,                'BucklPertP',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklWarmQ,     Na,                'BucklWarmQ',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklWarmP,     Na,                'BucklWarmP',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklLastMode,  Na,                'BucklLastMode',  ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklLastP,     Na,                'BucklLastP',     ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklLastShare, p%NMembers,        'BucklLastShare', ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklMaxMode,   Na,                'BucklMaxMode',   ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(m%BucklMaxShare,  p%NMembers,        'BucklMaxShare',  ErrStat2, ErrMsg2); IF (Failed()) RETURN

   m%BucklN         = 0.0_R8Ki
   m%BucklPrevN     = 0.0_R8Ki
   m%BucklWarmQ     = 0.0_R8Ki
   m%BucklWarmP     = 0.0_R8Ki
   m%BucklLastMode  = 0.0_R8Ki
   m%BucklLastP     = 0.0_R8Ki
   m%BucklLastShare = 0.0_R8Ki
   m%BucklMaxMode   = 0.0_R8Ki
   m%BucklMaxShare  = 0.0_R8Ki

   ! Precompute normalized deterministic perturbation pair (PertQ = KE^-1 r_fix, PertP = r_fix)
   CALL AllocAry(r_fix, Na, 'r_fix', ErrStat2, ErrMsg2); IF (Failed()) RETURN
   CALL AllocAry(q_d,   Na, 'q_d',   ErrStat2, ErrMsg2); IF (Failed()) RETURN
   DO i = 1, Na
      r_fix(i) = 1.0_R8Ki + 0.37_R8Ki * SIN(1.23_R8Ki * REAL(i, R8Ki)) + 0.19_R8Ki * COS(2.71_R8Ki * REAL(i, R8Ki))
   END DO
   q_d = r_fix
   CALL LAPACK_getrs('N', Na, p%BucklKE_lu, p%BucklKE_ipiv, q_d, ErrStat2, ErrMsg2)
   IF (Failed()) RETURN
   nrm = SQRT(MAX(0.0_R8Ki, DOT_PRODUCT(q_d, r_fix)))
   IF (nrm <= 0.0_R8Ki) THEN
      CALL SetErrStat(ErrID_Fatal, 'KE matrix is not positive definite for buckling initialization.', ErrStat, ErrMsg, 'SD_Buckl_Init')
      CALL CleanupInit()
      RETURN
   END IF
   m%BucklPertQ = q_d / nrm
   m%BucklPertP = r_fix / nrm

   CALL CleanupInit()

CONTAINS
   LOGICAL FUNCTION Failed()
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'SD_Buckl_Init')
      Failed = ErrStat >= AbortErrLev
      IF (Failed) CALL CleanupInit()
   END FUNCTION Failed

   SUBROUTINE CleanupInit()
      IF (ALLOCATED(bDOF))  DEALLOCATE(bDOF)
      IF (ALLOCATED(r_fix)) DEALLOCATE(r_fix)
      IF (ALLOCATED(q_d))   DEALLOCATE(q_d)
   END SUBROUTINE CleanupInit
END SUBROUTINE SD_Buckl_Init

!----------------------------------------------------------------------------------------------------------------------------------
!> Evaluate buckling on new steps and changed converged iterates, committing the prior step on time advance.
SUBROUTINE SD_Buckl_Step(t, p, m, ErrStat, ErrMsg)
   REAL(DbKi),             INTENT(IN   ) :: t
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   INTEGER(IntKi),         INTENT(  OUT) :: ErrStat
   CHARACTER(*),           INTENT(  OUT) :: ErrMsg

   INTEGER(IntKi)       :: ErrStat2
   CHARACTER(ErrMsgLen) :: ErrMsg2
   REAL(R8Ki)           :: maxN, maxDiff
   LOGICAL              :: hasCompression, isNewStep

   ErrStat = ErrID_None
   ErrMsg  = ""

   IF (p%BucklMod == 0_IntKi) RETURN
   IF (m%BucklInPerturb) RETURN
   IF (t < m%BucklLastT) RETURN

   isNewStep = (t > m%BucklLastT)
   IF (isNewStep .and. m%BucklHasPending) THEN
      CALL SD_Buckl_Commit(p, m)
   END IF

   CALL ExtractAxialForces(p, m, hasCompression)
   IF ((.not. isNewStep) .and. m%BucklHasPrevN) THEN
      IF (size(m%BucklN) == 0_IntKi) RETURN
      maxN    = MAXVAL(ABS(m%BucklN))
      maxDiff = MAXVAL(ABS(m%BucklN - m%BucklPrevN))
      IF (maxDiff <= 1.0e-12_R8Ki * MAX(1.0_R8Ki, maxN)) RETURN
   END IF

   IF (.not. hasCompression) THEN
      m%BucklLastU     = 0.0_R8Ki
      m%BucklLastMem   = 0_IntKi
      m%BucklLastShr   = 0.0_R8Ki
      m%BucklLastMode  = 0.0_R8Ki
      m%BucklLastP     = 0.0_R8Ki
      m%BucklLastShare = 0.0_R8Ki
   ELSE
      CALL SolveBucklingMode1(p, m, ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'SD_Buckl_Step')
      IF (ErrStat >= AbortErrLev) RETURN
   END IF

   m%BucklPrevN      = m%BucklN
   m%BucklHasPrevN   = .true.
   m%BucklLastT      = t
   m%BucklHasPending = .true.
END SUBROUTINE SD_Buckl_Step

!----------------------------------------------------------------------------------------------------------------------------------
!> Commit the pending evaluated step: emit first-crossing warning, update worst-case snapshot and warm start.
SUBROUTINE SD_Buckl_Commit(p, m)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m

   IF (p%BucklMod == 0_IntKi .or. .not. m%BucklHasPending) RETURN

   IF (m%BucklLastU >= 1.0_R8Ki .and. .not. m%BucklWarned) THEN
      CALL WrScr('[WARNING] SubDyn global elastic buckling utilization reached BucklU1 = '// &
                 TRIM(Num2LStr(REAL(m%BucklLastU, ReKi)))//' >= 1.0 at t = '// &
                 TRIM(Num2LStr(REAL(m%BucklLastT, ReKi)))//' s (governing MemberID = '// &
                 TRIM(Num2LStr(m%BucklLastMem))//').')
      m%BucklWarned = .true.
   END IF

   IF (m%BucklLastU > m%BucklMaxU) THEN
      m%BucklMaxU     = m%BucklLastU
      m%BucklMaxTime  = m%BucklLastT
      m%BucklMaxMem   = m%BucklLastMem
      m%BucklMaxShr   = m%BucklLastShr
      m%BucklMaxMode  = m%BucklLastMode
      m%BucklMaxShare = m%BucklLastShare
   END IF

   IF (m%BucklLastU > 0.0_R8Ki) THEN
      m%BucklWarmQ   = m%BucklLastMode
      m%BucklWarmP   = m%BucklLastP
      m%BucklHasWarm = .true.
   END IF

   m%BucklHasPending = .false.
END SUBROUTINE SD_Buckl_Commit

!----------------------------------------------------------------------------------------------------------------------------------
!> Finalize <RootName>.BucklModes.json opened during SD_Init via WriteJSONCommon.
SUBROUTINE SD_Buckl_WriteJSON(p, m, ErrStat, ErrMsg)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   INTEGER(IntKi),         INTENT(  OUT) :: ErrStat
   CHARACTER(*),           INTENT(  OUT) :: ErrMsg

   INTEGER(IntKi)             :: i, iNode, UnSum, ErrStat2
   CHARACTER(ErrMsgLen)       :: ErrMsg2
   REAL(R8Ki),    ALLOCATABLE :: U_red(:), U_full(:)
   REAL(ReKi),    ALLOCATABLE :: NodesDisp(:,:), NodesRot(:,:), ShareRe(:)
   REAL(ReKi)                 :: maxAmplitude, scale
   CHARACTER(len=*), PARAMETER :: ReFmt = 'ES13.6E2'

   ErrStat = ErrID_None
   ErrMsg  = ""

   IF (p%BucklMod == 0_IntKi .or. p%OutBucklModes /= idOutputFormatJSON .or. m%BucklUnSum <= 0) RETURN

   UnSum = m%BucklUnSum
   WRITE(UnSum, '(A)', advance='no') ','//NewLine
   WRITE(UnSum, '(A)') '"Modes": ['

   IF (m%BucklMaxU > 0.0_R8Ki) THEN
      CALL AllocAry(U_red,     p%nDOF_red, 'U_red_buckl', ErrStat2, ErrMsg2); IF (Failed()) RETURN
      CALL AllocAry(U_full,    p%nDOF,     'U_full_buckl',ErrStat2, ErrMsg2); IF (Failed()) RETURN
      CALL AllocAry(NodesDisp, p%nNodes, 3,'NodesDisp_b', ErrStat2, ErrMsg2); IF (Failed()) RETURN
      CALL AllocAry(NodesRot,  p%nNodes, 3,'NodesRot_b',  ErrStat2, ErrMsg2); IF (Failed()) RETURN
      CALL AllocAry(ShareRe,   p%NMembers, 'ShareRe_b',   ErrStat2, ErrMsg2); IF (Failed()) RETURN

      U_red = 0.0_R8Ki
      U_red(p%BucklAct2Red) = m%BucklMaxMode
      CALL ExpandRedToFull(p, U_red, U_full)

      DO iNode = 1, p%nNodes
         DO i = 1, 3
            NodesDisp(iNode, i) = REAL(U_full(p%NodesDOF(iNode)%List(i)),   ReKi)
            NodesRot (iNode, i) = REAL(U_full(p%NodesDOF(iNode)%List(i+3)), ReKi)
         END DO
      END DO

      maxAmplitude = maxval(abs(NodesDisp))
      IF (maxAmplitude > 1.0e-5_ReKi .and. p%BucklMaxDisp > 0.0_ReKi) THEN
         scale = p%BucklMaxDisp / maxAmplitude
         NodesDisp = NodesDisp * scale
         NodesRot  = NodesRot  * scale
      END IF

      WRITE(UnSum, '(A,ES13.6E2,A,ES13.6E2,A)', advance='no') &
         '  {"name": "Buckl1", "time": ', REAL(m%BucklMaxTime, ReKi), &
         ', "utilization": ', REAL(m%BucklMaxU, ReKi), ','//NewLine//'   '
      CALL json_write_array(UnSum, '"Displ"', NodesDisp, ReFmt, ErrStat2, ErrMsg2); IF (Failed()) RETURN
      WRITE(UnSum, '(A)', advance='no') ','//NewLine//'   '
      CALL json_write_array(UnSum, '"Rot"',   NodesRot,  ReFmt, ErrStat2, ErrMsg2); IF (Failed()) RETURN
      WRITE(UnSum, '(A)', advance='no') ','//NewLine//'   "MemberIDs": ['
      DO i = 1, p%NMembers
         IF (i > 1) WRITE(UnSum, '(A)', advance='no') ','
         WRITE(UnSum, '(I0)', advance='no') p%BucklMemberIDs(i)
      END DO
      WRITE(UnSum, '(A)', advance='no') '],'//NewLine//'   "MemberEnergyShare": ['
      ShareRe = REAL(m%BucklMaxShare, ReKi)
      DO i = 1, p%NMembers
         IF (i > 1) WRITE(UnSum, '(A)', advance='no') ','
         WRITE(UnSum, '(ES13.6E2)', advance='no') ShareRe(i)
      END DO
      WRITE(UnSum, '(A)') ']'//NewLine//'  }'

      DEALLOCATE(U_red, U_full, NodesDisp, NodesRot, ShareRe)
   END IF

   WRITE(UnSum, '(A)') ']'
   WRITE(UnSum, '(A)') '}'
   CLOSE(UnSum)
   m%BucklUnSum = -1_IntKi

CONTAINS
   LOGICAL FUNCTION Failed()
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'SD_Buckl_WriteJSON')
      Failed = ErrStat >= AbortErrLev
      IF (Failed .and. UnSum > 0) THEN
         CLOSE(UnSum)
         m%BucklUnSum = -1_IntKi
      END IF
   END FUNCTION Failed
END SUBROUTINE SD_Buckl_WriteJSON

!----------------------------------------------------------------------------------------------------------------------------------
!> Extract signed axial force N_e (>0 tension, <0 compression) for all beam elements from m%U_full_elast.
SUBROUTINE ExtractAxialForces(p, m, hasCompression)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   LOGICAL,                INTENT(  OUT) :: hasCompression

   INTEGER(IntKi) :: e, k, eType
   REAL(R8Ki)     :: du(3), ez(3), eaOverL, ne

   hasCompression = .false.
   DO e = 1, size(p%ElemProps)
      eType = p%ElemProps(e)%eType
      IF (eType == idMemberBeamCirc .or. eType == idMemberBeamRect .or. eType == idMemberBeamArb) THEN
         DO k = 1, 3
            du(k) = m%U_full_elast(p%ElemsDOF(6 + k, e)) - m%U_full_elast(p%ElemsDOF(k, e))
         END DO
         ez = p%ElemProps(e)%DirCos(1:3, 3)
         eaOverL = REAL(p%ElemProps(e)%YoungE, R8Ki) * REAL(p%ElemProps(e)%Area, R8Ki) / REAL(p%ElemProps(e)%Length, R8Ki)
         ne = eaOverL * DOT_PRODUCT(ez, du)
         m%BucklN(e) = ne
         IF (ne < 0.0_R8Ki) hasCompression = .true.
      ELSE
         m%BucklN(e) = 0.0_R8Ki
      END IF
   END DO
END SUBROUTINE ExtractAxialForces

!----------------------------------------------------------------------------------------------------------------------------------
!> Apply -K_g^loc(N_e) to a 12-DOF local element vector vl and return local force fl = (-K_g^loc) vl.
PURE SUBROUTINE ApplyElemNegKgLocal(ep, ne, vl, fl)
   TYPE(ElemPropType), INTENT(IN   ) :: ep
   REAL(R8Ki),         INTENT(IN   ) :: ne
   REAL(R8Ki),         INTENT(IN   ) :: vl(12)
   REAL(R8Ki),         INTENT(  OUT) :: fl(12)

   REAL(R8Ki) :: L, L2, cm, ct

   L  = REAL(ep%Length, R8Ki)
   L2 = L * L
   cm = -ne / (30.0_R8Ki * L)

   ! Bending xz: (1, 5, 7, 11) matching ElemK_Beam (u_x' = +theta_y)
   fl(1)  = cm * ( 36.0_R8Ki * vl(1) + 3.0_R8Ki * L * vl(5) - 36.0_R8Ki * vl(7) + 3.0_R8Ki * L * vl(11))
   fl(5)  = cm * ( 3.0_R8Ki * L * vl(1) + 4.0_R8Ki * L2 * vl(5) - 3.0_R8Ki * L * vl(7) - L2 * vl(11))
   fl(7)  = cm * (-36.0_R8Ki * vl(1) - 3.0_R8Ki * L * vl(5) + 36.0_R8Ki * vl(7) - 3.0_R8Ki * L * vl(11))
   fl(11) = cm * ( 3.0_R8Ki * L * vl(1) - L2 * vl(5) - 3.0_R8Ki * L * vl(7) + 4.0_R8Ki * L2 * vl(11))

   ! Bending yz: (2, 4, 8, 10) matching ElemK_Beam (u_y' = -theta_x)
   fl(2)  = cm * ( 36.0_R8Ki * vl(2) - 3.0_R8Ki * L * vl(4) - 36.0_R8Ki * vl(8) - 3.0_R8Ki * L * vl(10))
   fl(4)  = cm * (-3.0_R8Ki * L * vl(2) + 4.0_R8Ki * L2 * vl(4) + 3.0_R8Ki * L * vl(8) - L2 * vl(10))
   fl(8)  = cm * (-36.0_R8Ki * vl(2) + 3.0_R8Ki * L * vl(4) + 36.0_R8Ki * vl(8) + 3.0_R8Ki * L * vl(10))
   fl(10) = cm * (-3.0_R8Ki * L * vl(2) - L2 * vl(4) + 3.0_R8Ki * L * vl(8) + 4.0_R8Ki * L2 * vl(10))

   ! Axial (3, 9)
   fl(3)  = 0.0_R8Ki
   fl(9)  = 0.0_R8Ki

   ! Torsion (6, 12) Wagner term: -N_e * I_p / (A * L) * [1, -1; -1, 1]
   ct     = -ne * REAL(ep%Ixx + ep%Iyy, R8Ki) / (REAL(ep%Area, R8Ki) * L)
   fl(6)  = ct * (vl(6) - vl(12))
   fl(12) = -fl(6)
END SUBROUTINE ApplyElemNegKgLocal

!----------------------------------------------------------------------------------------------------------------------------------
!> Map reduced vector u_red(1:nDOF_red) to unconstrained full vector u_full(1:nDOF).
SUBROUTINE ExpandRedToFull(p, u_red, u_full)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   REAL(R8Ki),             INTENT(IN   ) :: u_red(:)
   REAL(R8Ki),             INTENT(  OUT) :: u_full(:)

   IF (p%reduced) THEN
      CALL LAPACK_GEMV('N', p%nDOF, p%nDOF_red, 1.0_R8Ki, p%T_red, p%nDOF, u_red, 1, 0.0_R8Ki, u_full, 1)
   ELSE
      u_full = u_red
   END IF
END SUBROUTINE ExpandRedToFull

!----------------------------------------------------------------------------------------------------------------------------------
!> Return true if element type is one of SubDyn's linear beam element types.
LOGICAL PURE FUNCTION IsBeamElem(eType)
   INTEGER(IntKi), INTENT(IN   ) :: eType
   IsBeamElem = (eType == idMemberBeamCirc .or. eType == idMemberBeamRect .or. eType == idMemberBeamArb)
END FUNCTION IsBeamElem

!----------------------------------------------------------------------------------------------------------------------------------
!> Gather an element's 12 global DOFs and rotate into its local reference frame.
PURE SUBROUTINE GetElemLocalVec(dofs, dc, u_full, vl)
   INTEGER(IntKi), INTENT(IN   ) :: dofs(12)
   REAL(R8Ki),     INTENT(IN   ) :: dc(3, 3)
   REAL(R8Ki),     INTENT(IN   ) :: u_full(:)
   REAL(R8Ki),     INTENT(  OUT) :: vl(12)

   INTEGER(IntKi) :: k
   REAL(R8Ki)     :: ve(12)

   DO k = 1, 12
      ve(k) = u_full(dofs(k))
   END DO
   vl(1:3)   = MATMUL(TRANSPOSE(dc), ve(1:3))
   vl(4:6)   = MATMUL(TRANSPOSE(dc), ve(4:6))
   vl(7:9)   = MATMUL(TRANSPOSE(dc), ve(7:9))
   vl(10:12) = MATMUL(TRANSPOSE(dc), ve(10:12))
END SUBROUTINE GetElemLocalVec

!----------------------------------------------------------------------------------------------------------------------------------
!> Matrix-free action f_act = (-K_G) v_act in active DOF space (1:Na).
SUBROUTINE ApplyNegKgVec(p, m, v_act, f_act, v_red, v_full, f_full, f_red)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(IN   ) :: m
   REAL(R8Ki),             INTENT(IN   ) :: v_act(:)
   REAL(R8Ki),             INTENT(  OUT) :: f_act(:)
   REAL(R8Ki),             INTENT(INOUT) :: v_red(:), v_full(:), f_full(:), f_red(:)

   INTEGER(IntKi) :: e, k
   REAL(R8Ki)     :: vl(12), fl(12), fg(12), dc(3,3)

   v_red = 0.0_R8Ki
   v_red(p%BucklAct2Red) = v_act
   CALL ExpandRedToFull(p, v_red, v_full)

   f_full = 0.0_R8Ki
   DO e = 1, size(p%ElemProps)
      IF (.not. IsBeamElem(p%ElemProps(e)%eType)) CYCLE
      IF (m%BucklN(e) == 0.0_R8Ki) CYCLE

      dc = p%ElemProps(e)%DirCos
      CALL GetElemLocalVec(p%ElemsDOF(1:12, e), dc, v_full, vl)
      CALL ApplyElemNegKgLocal(p%ElemProps(e), m%BucklN(e), vl, fl)

      fg(1:3)   = MATMUL(dc, fl(1:3))
      fg(4:6)   = MATMUL(dc, fl(4:6))
      fg(7:9)   = MATMUL(dc, fl(7:9))
      fg(10:12) = MATMUL(dc, fl(10:12))
      DO k = 1, 12
         f_full(p%ElemsDOF(k, e)) = f_full(p%ElemsDOF(k, e)) + fg(k)
      END DO
   END DO

   IF (p%reduced) THEN
      CALL LAPACK_GEMV('T', p%nDOF, p%nDOF_red, 1.0_R8Ki, p%T_red, p%nDOF, f_full, 1, 0.0_R8Ki, f_red, 1)
   ELSE
      f_red = f_full
   END IF
   f_act = f_red(p%BucklAct2Red)
END SUBROUTINE ApplyNegKgVec

!----------------------------------------------------------------------------------------------------------------------------------
!> Solve (-K_G) phi = mu KE phi for largest positive utilization mu_1 using KE-orthogonal Lanczos + explicit restart.
SUBROUTINE SolveBucklingMode1(p, m, ErrStat, ErrMsg)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   INTEGER(IntKi),         INTENT(  OUT) :: ErrStat
   CHARACTER(*),           INTENT(  OUT) :: ErrMsg

   INTEGER(IntKi), PARAMETER :: maxM        = 40_IntKi
   INTEGER(IntKi), PARAMETER :: maxRestarts = 2_IntKi
   REAL(R8Ki),     PARAMETER :: convTol     = 1.0e-4_R8Ki
   REAL(R8Ki),     PARAMETER :: warmEps     = 1.0e-2_R8Ki
   REAL(R8Ki),     PARAMETER :: bdTol       = 1.0e-12_R8Ki

   INTEGER(IntKi) :: Na, mMax, iRest, j, i, mUsed, ErrStat2
   CHARACTER(ErrMsgLen) :: ErrMsg2
   REAL(R8Ki), ALLOCATABLE :: Q(:,:), Pmat(:,:), H(:,:), Hwork(:,:), V(:,:), evals(:)
   REAL(R8Ki), ALLOCATABLE :: q1(:), p1(:), w(:), r(:), r_raw(:)
   REAL(R8Ki), ALLOCATABLE :: v_red(:), v_full(:), f_full(:), f_red(:)
   REAL(R8Ki) :: nrm, hij, beta_j, resNorm
   LOGICAL    :: converged

   ErrStat = ErrID_None
   ErrMsg  = ""

   Na   = p%BucklNa
   mMax = MIN(maxM, Na)

   ALLOCATE(Q(Na, mMax), Pmat(Na, mMax), H(mMax, mMax), Hwork(mMax, mMax), V(mMax, mMax), evals(mMax), &
            q1(Na), p1(Na), w(Na), r(Na), r_raw(Na), &
            v_red(p%nDOF_red), v_full(p%nDOF), f_full(p%nDOF), f_red(p%nDOF_red), STAT=ErrStat2)
   IF (ErrStat2 /= 0) THEN
      CALL SetErrStat(ErrID_Fatal, 'Error allocating Lanczos workspace in SolveBucklingMode1.', ErrStat, ErrMsg, 'SolveBucklingMode1')
      RETURN
   END IF

   ! Seed q1 (with perturbed warm start when available) while keeping p1 = KE q1 exact.
   IF (m%BucklHasWarm) THEN
      q1 = m%BucklWarmQ + warmEps * m%BucklPertQ
      p1 = m%BucklWarmP + warmEps * m%BucklPertP
   ELSE
      q1 = m%BucklPertQ
      p1 = m%BucklPertP
   END IF
   nrm = SQRT(MAX(0.0_R8Ki, DOT_PRODUCT(q1, p1)))
   IF (nrm <= 0.0_R8Ki) THEN
      q1  = m%BucklPertQ
      p1  = m%BucklPertP
      nrm = 1.0_R8Ki
   ELSE
      q1 = q1 / nrm
      p1 = p1 / nrm
   END IF

   converged = .false.
   mUsed     = 0_IntKi

   DO iRest = 0_IntKi, maxRestarts
      H = 0.0_R8Ki
      Q(:, 1)    = q1
      Pmat(:, 1) = p1
      mUsed      = 1_IntKi

      DO j = 1_IntKi, mMax
         CALL ApplyNegKgVec(p, m, Q(:, j), r_raw, v_red, v_full, f_full, f_red)
         w = r_raw
         CALL LAPACK_getrs('N', Na, p%BucklKE_lu, p%BucklKE_ipiv, w, ErrStat2, ErrMsg2)
         IF (ErrStat2 >= AbortErrLev) THEN
            CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'SolveBucklingMode1')
            DEALLOCATE(Q, Pmat, H, Hwork, V, evals, q1, p1, w, r, r_raw, v_red, v_full, f_full, f_red)
            RETURN
         END IF
         r = r_raw

         ! Pass 1 + Pass 2 DGKS orthogonalization in KE-inner product while forming symmetric H(:, j).
         DO i = 1_IntKi, j
            hij = DOT_PRODUCT(Pmat(:, i), w)
            H(i, j) = hij
            w = w - hij * Q(:, i)
            r = r - hij * Pmat(:, i)
         END DO
         DO i = 1_IntKi, j
            hij = DOT_PRODUCT(Pmat(:, i), w)
            H(i, j) = H(i, j) + hij
            w = w - hij * Q(:, i)
            r = r - hij * Pmat(:, i)
         END DO
         DO i = 1_IntKi, j - 1_IntKi
            H(j, i) = H(i, j)
         END DO

         beta_j = SQRT(MAX(0.0_R8Ki, DOT_PRODUCT(w, r)))
         mUsed  = j

         Hwork(1:j, 1:j) = H(1:j, 1:j)
         CALL CyclicJacobiSym(j, Hwork(1:j, 1:j), evals(1:j), V(1:j, 1:j))

         ! Check convergence before breakdown handling.
         resNorm = beta_j * ABS(V(j, 1))
         IF (resNorm <= convTol * MAX(1.0_R8Ki, ABS(evals(1)))) THEN
            IF (evals(1) > 0.0_R8Ki) THEN
               converged = .true.
               EXIT
            ELSE IF (j == Na) THEN
               ! Full active space spanned and no positive eigenvalue exists.
               m%BucklLastU     = 0.0_R8Ki
               m%BucklLastMode  = 0.0_R8Ki
               m%BucklLastP     = 0.0_R8Ki
               m%BucklLastShare = 0.0_R8Ki
               m%BucklLastMem   = 0_IntKi
               m%BucklLastShr   = 0.0_R8Ki
               DEALLOCATE(Q, Pmat, H, Hwork, V, evals, q1, p1, w, r, r_raw, v_red, v_full, f_full, f_red)
               RETURN
            END IF
         END IF

         IF (j < mMax) THEN
            IF (beta_j > bdTol * MAX(1.0_R8Ki, SQRT(MAX(0.0_R8Ki, SUM(r_raw*r_raw))))) THEN
               Q(:, j + 1)    = w / beta_j
               Pmat(:, j + 1) = r / beta_j
            ELSE
               ! Invariant subspace reached before finding a positive eigenvalue; pick orthogonal seed.
               DO i = 1_IntKi, Na
                  r_raw(i) = SIN(REAL((j * 31_IntKi + iRest * 17_IntKi + i), R8Ki) * 1.732050807568877_R8Ki)
               END DO
               w = r_raw
               CALL LAPACK_getrs('N', Na, p%BucklKE_lu, p%BucklKE_ipiv, w, ErrStat2, ErrMsg2)
               IF (ErrStat2 >= AbortErrLev) THEN
                  CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'SolveBucklingMode1')
                  DEALLOCATE(Q, Pmat, H, Hwork, V, evals, q1, p1, w, r, r_raw, v_red, v_full, f_full, f_red)
                  RETURN
               END IF
               r = r_raw
               DO i = 1_IntKi, j
                  hij = DOT_PRODUCT(Pmat(:, i), w)
                  w = w - hij * Q(:, i)
                  r = r - hij * Pmat(:, i)
               END DO
               DO i = 1_IntKi, j
                  hij = DOT_PRODUCT(Pmat(:, i), w)
                  w = w - hij * Q(:, i)
                  r = r - hij * Pmat(:, i)
               END DO
               nrm = SQRT(MAX(0.0_R8Ki, DOT_PRODUCT(w, r)))
               IF (nrm <= bdTol) EXIT
               Q(:, j + 1)    = w / nrm
               Pmat(:, j + 1) = r / nrm
            END IF
         END IF
      END DO

      ! Recover best Ritz pair from this cycle.
      q1 = MATMUL(Q(:, 1:mUsed),    V(1:mUsed, 1))
      p1 = MATMUL(Pmat(:, 1:mUsed), V(1:mUsed, 1))
      nrm = SQRT(MAX(0.0_R8Ki, DOT_PRODUCT(q1, p1)))
      IF (nrm > 0.0_R8Ki) THEN
         q1 = q1 / nrm
         p1 = p1 / nrm
      END IF

      IF (converged) EXIT
   END DO

   IF ((.not. converged) .and. evals(1) > 0.0_R8Ki .and. (.not. m%BucklConvWarned)) THEN
      CALL SetErrStat(ErrID_Warn, 'SubDyn buckling Lanczos solver reached max restarts without meeting convTol (residual = '// &
                      TRIM(Num2LStr(REAL(resNorm, ReKi)))//').', ErrStat, ErrMsg, 'SolveBucklingMode1')
      m%BucklConvWarned = .true.
   END IF

   IF (evals(1) > 0.0_R8Ki) THEN
      m%BucklLastU    = evals(1)
      m%BucklLastMode = q1
      m%BucklLastP    = p1
      CALL ComputeMemberShares(p, m, q1, v_red, v_full)
   ELSE
      m%BucklLastU     = 0.0_R8Ki
      m%BucklLastMode  = 0.0_R8Ki
      m%BucklLastP     = 0.0_R8Ki
      m%BucklLastShare = 0.0_R8Ki
      m%BucklLastMem   = 0_IntKi
      m%BucklLastShr   = 0.0_R8Ki
   END IF

   DEALLOCATE(Q, Pmat, H, Hwork, V, evals, q1, p1, w, r, r_raw, v_red, v_full, f_full, f_red)
END SUBROUTINE SolveBucklingMode1

!----------------------------------------------------------------------------------------------------------------------------------
!> Cyclic symmetric Jacobi eigensolver for small j x j projected matrices, sorted descending by eigenvalue.
SUBROUTINE CyclicJacobiSym(n, A, d, V)
   INTEGER(IntKi), INTENT(IN   ) :: n
   REAL(R8Ki),     INTENT(INOUT) :: A(n, n)
   REAL(R8Ki),     INTENT(  OUT) :: d(n)
   REAL(R8Ki),     INTENT(  OUT) :: V(n, n)

   INTEGER(IntKi), PARAMETER :: maxSweeps = 30_IntKi
   INTEGER(IntKi) :: sweep, pIdx, qIdx, k, maxIdx
   REAL(R8Ki)     :: offMax, apq, tau, t, c, s, app, aqq, aip, aiq, vip, viq, tmp

   V = 0.0_R8Ki
   DO k = 1_IntKi, n
      V(k, k) = 1.0_R8Ki
   END DO

   DO sweep = 1_IntKi, maxSweeps
      offMax = 0.0_R8Ki
      DO pIdx = 1_IntKi, n - 1_IntKi
         DO qIdx = pIdx + 1_IntKi, n
            IF (ABS(A(pIdx, qIdx)) > offMax) offMax = ABS(A(pIdx, qIdx))
         END DO
      END DO
      IF (offMax <= 1.0e-15_R8Ki) EXIT

      DO pIdx = 1_IntKi, n - 1_IntKi
         DO qIdx = pIdx + 1_IntKi, n
            apq = A(pIdx, qIdx)
            IF (ABS(apq) <= 1.0e-16_R8Ki) CYCLE

            tau = (A(qIdx, qIdx) - A(pIdx, pIdx)) / (2.0_R8Ki * apq)
            IF (tau >= 0.0_R8Ki) THEN
               t = 1.0_R8Ki / (tau + SQRT(1.0_R8Ki + tau * tau))
            ELSE
               t = -1.0_R8Ki / (-tau + SQRT(1.0_R8Ki + tau * tau))
            END IF
            c = 1.0_R8Ki / SQRT(1.0_R8Ki + t * t)
            s = t * c

            app = A(pIdx, pIdx) - t * apq
            aqq = A(qIdx, qIdx) + t * apq
            A(pIdx, pIdx) = app
            A(qIdx, qIdx) = aqq
            A(pIdx, qIdx) = 0.0_R8Ki
            A(qIdx, pIdx) = 0.0_R8Ki

            DO k = 1_IntKi, n
               IF (k /= pIdx .and. k /= qIdx) THEN
                  aip = A(k, pIdx)
                  aiq = A(k, qIdx)
                  A(k, pIdx) = c * aip - s * aiq
                  A(pIdx, k) = A(k, pIdx)
                  A(k, qIdx) = s * aip + c * aiq
                  A(qIdx, k) = A(k, qIdx)
               END IF
               vip = V(k, pIdx)
               viq = V(k, qIdx)
               V(k, pIdx) = c * vip - s * viq
               V(k, qIdx) = s * vip + c * viq
            END DO
         END DO
      END DO
   END DO

   DO k = 1_IntKi, n
      d(k) = A(k, k)
   END DO

   ! Selection sort descending so evals(1) is the largest algebraic eigenvalue.
   DO pIdx = 1_IntKi, n - 1_IntKi
      maxIdx = pIdx
      DO qIdx = pIdx + 1_IntKi, n
         IF (d(qIdx) > d(maxIdx)) maxIdx = qIdx
      END DO
      IF (maxIdx /= pIdx) THEN
         tmp      = d(pIdx)
         d(pIdx)  = d(maxIdx)
         d(maxIdx)= tmp
         DO k = 1_IntKi, n
            tmp         = V(k, pIdx)
            V(k, pIdx)  = V(k, maxIdx)
            V(k, maxIdx)= tmp
         END DO
      END IF
   END DO
END SUBROUTINE CyclicJacobiSym

!----------------------------------------------------------------------------------------------------------------------------------
!> Compute per-member normalized compressive geometric strain energy shares from eigenvector phi1_act.
SUBROUTINE ComputeMemberShares(p, m, phi1_act, u_red, u_full)
   TYPE(SD_ParameterType), INTENT(IN   ) :: p
   TYPE(SD_MiscVarType),   INTENT(INOUT) :: m
   REAL(R8Ki),             INTENT(IN   ) :: phi1_act(:)
   REAL(R8Ki),             INTENT(INOUT) :: u_red(:), u_full(:)

   INTEGER(IntKi) :: mIdx, e, eStart, eEnd, k, eType, idxMax
   REAL(R8Ki)     :: ve(12), vl(12), fl(12), dc(3,3), wMember, sumPos

   u_red = 0.0_R8Ki
   u_red(p%BucklAct2Red) = phi1_act
   CALL ExpandRedToFull(p, u_red, u_full)

   sumPos = 0.0_R8Ki
   DO mIdx = 1_IntKi, p%NMembers
      wMember = 0.0_R8Ki
      eStart  = p%BucklMemElStart(mIdx)
      eEnd    = eStart + p%BucklMemNDiv(mIdx) - 1_IntKi
      DO e = eStart, eEnd
         IF (.not. IsBeamElem(p%ElemProps(e)%eType)) CYCLE
         IF (m%BucklN(e) == 0.0_R8Ki) CYCLE

         CALL GetElemLocalVec(p%ElemsDOF(1:12, e), p%ElemProps(e)%DirCos, u_full, vl)
         CALL ApplyElemNegKgLocal(p%ElemProps(e), m%BucklN(e), vl, fl)
         wMember = wMember + 0.5_R8Ki * DOT_PRODUCT(vl, fl)
      END DO

      IF (wMember > 0.0_R8Ki) THEN
         m%BucklLastShare(mIdx) = wMember
         sumPos = sumPos + wMember
      ELSE
         m%BucklLastShare(mIdx) = 0.0_R8Ki
      END IF
   END DO

   IF (sumPos > 0.0_R8Ki .and. p%NMembers > 0_IntKi) THEN
      m%BucklLastShare = m%BucklLastShare / sumPos
      idxMax = MAXLOC(m%BucklLastShare, dim=1)
      m%BucklLastMem = p%BucklMemberIDs(idxMax)
      m%BucklLastShr = m%BucklLastShare(idxMax)
   ELSE
      m%BucklLastShare = 0.0_R8Ki
      m%BucklLastMem   = 0_IntKi
      m%BucklLastShr   = 0.0_R8Ki
   END IF
END SUBROUTINE ComputeMemberShares

END MODULE SD_Buckling
