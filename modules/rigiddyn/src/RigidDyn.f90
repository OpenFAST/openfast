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
!> RigidDyn: rigid multibody structural module in maximal coordinates (quaternion orientation, global angular velocity,
!! Lagrange-multiplier joints solved by a Schur complement). See RigidDyn_Theory.md and RigidDyn_Implementation_Plan.md.
module RigidDyn

   use NWTC_Library
   use RigidDyn_Types
   use RigidDyn_Kin
   use RigidDyn_Solve
   use RigidDyn_IO

   implicit none
   private

   real(R8Ki), parameter :: RD_cB_Tight = 0.05_R8Ki     !< Baumgarte constant, tight coupling (Theory 5.3)
   real(R8Ki), parameter :: RD_cB_Loose = 0.0_R8Ki      !< Baumgarte constant, loose coupling / driver (RK4)

   public :: RD_Init, RD_End, RD_UpdateStates, RD_CalcOutput, RD_CalcContStateDeriv
   public :: RD_JacobianPInput, RD_JacobianPInputFD, RD_JacobianPContState
   public :: RD_ProjectStates
   public :: RD_Ver

contains

!----------------------------------------------------------------------------------------------------------------------------------
!> Initialization: read and check the input file, set parameters, build consistent initial states (Theory 6.2),
!! create the meshes, the module variables and the initial outputs.
subroutine RD_Init(InitInp, u, p, x, xd, z, OtherState, y, m, Interval, InitOut, ErrStat, ErrMsg)
   type(RD_InitInputType),       intent(in   ) :: InitInp
   type(RD_InputType),           intent(  out) :: u
   type(RD_ParameterType),       intent(  out) :: p
   type(RD_ContinuousStateType), intent(  out) :: x
   type(RD_DiscreteStateType),   intent(  out) :: xd
   type(RD_ConstraintStateType), intent(  out) :: z
   type(RD_OtherStateType),      intent(  out) :: OtherState
   type(RD_OutputType),          intent(  out) :: y
   type(RD_MiscVarType),         intent(  out) :: m
   real(DbKi),                   intent(inout) :: Interval
   type(RD_InitOutputType),      intent(  out) :: InitOut
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   type(FileInfoType)            :: FileInfo
   type(RD_InputFile)            :: F
   type(RD_ContinuousStateType)  :: x0
   integer(IntKi)                :: UnEc, k, nRed, nActOld, it
   real(R8Ki)                    :: Err, KE0, KE1, PE, dq4
   real(R8Ki), allocatable       :: InitCorr(:,:), DrvX0(:)
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_Init'

   ErrStat = ErrID_None
   ErrMsg  = ''
   UnEc    = -1

   call NWTC_Init(EchoLibVer=.false.)
   call DispNVD(RD_Ver)

   !------ Input file
   if (InitInp%UseInputFile) then
      call ProcessComFile(InitInp%InputFile, FileInfo, ErrStat2, ErrMsg2); if (Failed()) return
   else
      call NWTC_Library_CopyFileInfoType(InitInp%PassedFileData, FileInfo, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
   end if
   call RD_ParseInputFile(InitInp%InputFile, InitInp%RootName, Interval, FileInfo, F, UnEc, ErrStat2, ErrMsg2); if (Failed()) return
   if (UnEc > 0) close(UnEc)
   call RD_ValidateInput(F, ErrStat2, ErrMsg2); if (Failed()) return

   !------ Parameters
   call SetParameters(InitInp, F, Interval, p, ErrStat2, ErrMsg2); if (Failed()) return
   call RD_SetOutParam(F%OutList, F%NumOuts, p, ErrStat2, ErrMsg2); if (Failed()) return

   !------ States, other states and misc arrays
   call AllocStatesMisc(); if (ErrStat >= AbortErrLev) return
   xd%DummyDiscState = 0.0_ReKi
   z%DummyConstrState = 0.0_ReKi

   ! Initial conditions from the RefPos motion (Theory 6.2, step 1)
   do k = 1, p%NBody
      call SetBodyIC(k)
   end do
   ! Driven joints start at the prescribed speed; the prescribed coordinate starts from the initial one (Theory 5.2c)
   allocate(DrvX0(p%NDrive))
   call DriveIC()

   !------ Active constraint set at the reference configuration, then consistent initialization (Theory 4.5, 6.2)
   nRed = 0
   call RD_CopyContState(x, x0, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
   if (p%NCnstr > 0) then
      ! Reference configuration: joint coordinates are zero, and so are the drive coordinates (X0 = 0 until set below)
      x0%u = 0.0_R8Ki; x0%quat = 0.0_R8Ki; x0%v = 0.0_R8Ki; x0%w = 0.0_R8Ki
      call RD_DetectActive(0.0_DbKi, p, x0, OtherState, m, nRed, ErrStat2, ErrMsg2); if (Failed()) return
      do k = 1, p%NDrive
         p%Drive(k)%X0 = DrvX0(k)
      end do
      call RD_CopyContState(x, x0, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call ProjectIC(); if (ErrStat >= AbortErrLev) return
      ! Repeat the rank test at the projected initial configuration
      nActOld = OtherState%NActive
      call RD_DetectActive(0.0_DbKi, p, x, OtherState, m, nRed, ErrStat2, ErrMsg2); if (Failed()) return
      if (OtherState%NActive /= nActOld) then
         call SetErrStat(ErrID_Warn, 'The number of independent constraint rows differs between the reference ('// &
                         trim(Num2LStr(nActOld))//') and the initial ('//trim(Num2LStr(OtherState%NActive))// &
                         ') configurations; the initial configuration is used.', ErrStat, ErrMsg, RoutineName)
         call ProjectIC(); if (ErrStat >= AbortErrLev) return
      end if
      if (nRed > 0) call SetErrStat(ErrID_Info, trim(Num2LStr(nRed))//' redundant constraint row(s) detected; joint '// &
                         'reactions of the affected joints are statically indeterminate (see the summary file).', &
                         ErrStat, ErrMsg, RoutineName)
      call CheckJointBranches(); if (ErrStat >= AbortErrLev) return
   end if

   ! Size of the initial-condition correction, per body (Theory 6.2, steps 2-3)
   allocate(InitCorr(4, p%NBody))
   do k = 1, p%NBody
      InitCorr(1,k) = TwoNorm(x%u(:,k) - x0%u(:,k))
      dq4 = abs(dot_product(RD_Quat4FromQuat3(x%quat(:,k)), RD_Quat4FromQuat3(x0%quat(:,k))))
      InitCorr(2,k) = 2.0_R8Ki*acos(min(1.0_R8Ki, dq4))
      InitCorr(3,k) = TwoNorm(x%v(:,k) - x0%v(:,k))
      InitCorr(4,k) = TwoNorm(x%w(:,k) - x0%w(:,k))
      if (InitCorr(1,k) > 1.0e-3_R8Ki*p%Lc .or. InitCorr(2,k) > 0.1_R8Ki*D2R_D) &
         call SetErrStat(ErrID_Warn, 'Body '//trim(Num2LStr(k))//': the initial position/orientation was corrected to '// &
                         'satisfy the joints (|dr| = '//trim(Num2LStr(InitCorr(1,k)))//' m, rotation = '// &
                         trim(Num2LStr(InitCorr(2,k)*R2D_D))//' deg).', ErrStat, ErrMsg, RoutineName)
   end do
   call RD_BodyKin(p, x0, m); call RD_Energy(p, x0, m, KE0, PE)
   call RD_BodyKin(p, x,  m); call RD_Energy(p, x,  m, KE1, PE)
   if (KE0 > 0.0_R8Ki) then
      if (abs(KE1 - KE0) > 0.02_R8Ki*KE0) &
         call SetErrStat(ErrID_Warn, 'The initial velocities were projected onto the joint constraints; the kinetic '// &
                         'energy changed from '//trim(Num2LStr(KE0))//' J to '//trim(Num2LStr(KE1))//' J.', &
                         ErrStat, ErrMsg, RoutineName)
   end if

   ! Other-states from the projected state (Theory 6.2, step 5)
   OtherState%JntAngPrev = 0.0_R8Ki
   call RD_UpdateOtherStates(0.0_DbKi, p, x, OtherState, m, ErrStat2, ErrMsg2); if (Failed()) return

   !------ Meshes
   call InitMeshes(); if (ErrStat >= AbortErrLev) return

   !------ Initialization outputs
   allocate(InitOut%WriteOutputHdr(p%NumOuts), InitOut%WriteOutputUnt(p%NumOuts), y%WriteOutput(p%NumOuts))
   do k = 1, p%NumOuts
      InitOut%WriteOutputHdr(k) = p%OutParam(k)%Name
      InitOut%WriteOutputUnt(k) = p%OutParam(k)%Units
   end do
   y%WriteOutput = 0.0_ReKi
   InitOut%Ver = RD_Ver
   do k = 1, RD_NCpl
      InitOut%CplActive(k) = p%Cpl(k)%nNode > 0
   end do
   InitOut%HDPRPBody = p%HDPRPBody
   allocate(InitOut%BodyRefPos(3, p%NBody), InitOut%BodyInitPose(6, p%NBody))
   call RD_BodyKin(p, x, m)
   do k = 1, p%NBody
      InitOut%BodyRefPos(:,k)     = p%RefPos(:,k)
      InitOut%BodyInitPose(1:3,k) = m%rC(:,k) + matmul(m%R(:,:,k), p%sBarRef(:,k)) - p%RefPos(:,k)
      InitOut%BodyInitPose(4:6,k) = EulerExtractZYX(transpose(m%R(:,:,k)))
   end do

   !------ Module variables
   call InitVars(); if (ErrStat >= AbortErrLev) return

   !------ Initial outputs (meshes at the initial pose)
   call RD_CalcOutput(0.0_DbKi, u, p, x, xd, z, OtherState, y, m, ErrStat2, ErrMsg2); if (Failed()) return

   if (F%SumPrint) then
      call RD_WriteSummary(InitInp%RootName, p, x, OtherState, InitCorr, nRed, ErrStat2, ErrMsg2); if (Failed()) return
   end if

   Interval = p%DT
   call RD_DestroyContState(x0, ErrStat2, ErrMsg2)

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
      if (Failed .and. UnEc > 0) close(UnEc)
   end function

   subroutine AllocStatesMisc()
      integer(IntKi) :: N, nc
      N = p%NBody; nc = p%NCnstr
      allocate(x%u(3,N), x%quat(3,N), x%v(3,N), x%w(3,N), &
               OtherState%iActive(nc), OtherState%JntAngPrev(p%NJoint), &
               m%R(3,3,N), m%rC(3,N), m%Phi(nc), m%G(nc,6*N), m%Gam(nc), m%Nu(nc), m%Q(6*N), m%Acc(6*N), &
               m%AccFree(6*N), m%VVec(6*N), m%Lam(nc), m%S(max(1,nc),max(1,nc)), m%Sfac(max(1,nc),max(1,nc)), &
               m%MiGt(6*N,max(1,nc)), m%JntAng(p%NJoint), m%JntAngVel(p%NJoint), m%JntDisp(p%NJoint), &
               m%JntDispVel(p%NJoint), m%JntSpLd(p%NJoint), stat=ErrStat2)
      if (ErrStat2 /= 0) then
         call SetErrStat(ErrID_Fatal, 'Error allocating states and work arrays.', ErrStat, ErrMsg, RoutineName)
         return
      end if
      OtherState%NActive = 0
      OtherState%iActive = 0
      OtherState%JntAngPrev = 0.0_R8Ki
      m%Phi = 0.0_R8Ki; m%G = 0.0_R8Ki; m%Gam = 0.0_R8Ki; m%Nu = 0.0_R8Ki; m%Lam = 0.0_R8Ki
      m%Acc = 0.0_R8Ki; m%AccFree = 0.0_R8Ki; m%Q = 0.0_R8Ki; m%VVec = 0.0_R8Ki
      m%S = 0.0_R8Ki; m%Sfac = 0.0_R8Ki; m%MiGt = 0.0_R8Ki
      m%JntAng = 0.0_R8Ki; m%JntAngVel = 0.0_R8Ki; m%JntSpLd = 0.0_R8Ki
      m%JntDisp = 0.0_R8Ki; m%JntDispVel = 0.0_R8Ki
   end subroutine

   subroutine SetBodyIC(kb)
      integer(IntKi), intent(in) :: kb
      real(R8Ki) :: R0(3,3), rho(3), w0(3)
      R0  = transpose(EulerConstructZYX(F%IC(4:6,kb)))
      rho = matmul(R0, p%rCoGRef(:,kb) - p%RefPos(:,kb))
      x%u(:,kb)    = p%RefPos(:,kb) + F%IC(1:3,kb) + rho - p%rCoGRef(:,kb)
      x%quat(:,kb) = RD_QuatFromRot(R0)
      w0 = F%IC(10:12,kb)
      x%v(:,kb) = F%IC(7:9,kb) + RD_Cross(w0, rho)
      x%w(:,kb) = w0
   end subroutine

   !> Set the relative rate of each driven joint to the prescribed speed at t = 0 by turning (sliding) Body2 about (along)
   !! the joint axis, or Body1 the other way if Body2 is ground; the projection then makes the rest of the system consistent.
   !! Also stores the initial joint coordinate, from which the prescribed coordinate is integrated.
   subroutine DriveIC()
      integer(IntKi) :: i, id
      real(R8Ki)     :: Xr, Vr, Ar, Xj, Xjd, h(3), pB(3), a(3), pos(3), vel(3), dlt
      if (p%NDrive == 0) return
      call RD_BodyKin(p, x, m)
      do i = 1, p%NJoint
         id = p%Joint(i)%iDrv
         if (id == 0) cycle
         associate (J => p%Joint(i))
            call RD_DriveRef(p%Drive(id), 0.0_DbKi, Xr, Vr, Ar)
            if (J%JType == RD_Jnt_Revolute) then
               call RD_RevAngle(J, x, m, 0.0_R8Ki, Xj, Xjd, h)
               dlt = Vr - Xjd
               if (J%B2 > 0) then
                  call RD_PointKin(J%B2, J%sBar2, x, m, pos, vel, a)
                  x%w(:,J%B2) = x%w(:,J%B2) + dlt*h
                  x%v(:,J%B2) = x%v(:,J%B2) - dlt*RD_Cross(h, a)
               else
                  call RD_PointKin(J%B1, J%sBar1, x, m, pos, vel, a)
                  x%w(:,J%B1) = x%w(:,J%B1) - dlt*h
                  x%v(:,J%B1) = x%v(:,J%B1) + dlt*RD_Cross(h, a)
               end if
            else
               call RD_SlideDisp(J, x, m, Xj, Xjd, h, pB)
               dlt = Vr - Xjd
               if (J%B2 > 0) then
                  x%v(:,J%B2) = x%v(:,J%B2) + dlt*h
               else
                  x%v(:,J%B1) = x%v(:,J%B1) - dlt*h
               end if
            end if
            DrvX0(id) = Xj
         end associate
      end do
   end subroutine

   !> The dot-product joint equations are also satisfied with Body2 turned 180 deg (e.g. Ax1 reversed). Motion cannot
   !! switch branches, but initial conditions can start on the wrong one: reject a body axis that points opposite to its
   !! counterpart on the other body, since all of them coincide in the reference configuration.
   subroutine CheckJointBranches()
      integer(IntKi) :: i, k, nAx
      real(R8Ki)     :: Ax(3,3), R1(3,3), R2(3,3), c
      character(32)  :: AxName(3)
      call RD_BodyKin(p, x, m)
      do i = 1, p%NJoint
         associate (J => p%Joint(i))
            select case (J%JType)
            case (RD_Jnt_Revolute, RD_Jnt_Cylindrical)
               nAx = 1; Ax(:,1) = J%Ax1; AxName(1) = 'Ax1'
            case (RD_Jnt_Prismatic)
               nAx = 2; Ax(:,1) = J%Ax1; AxName(1) = 'Ax1'
               Ax(:,2) = J%e1; AxName(2) = 'a direction normal to Ax1'
            case (RD_Jnt_Fixed)
               nAx = 3; Ax = RD_I33; AxName = [character(32) :: 'the x axis', 'the y axis', 'the z axis']
            case default
               cycle     ! SPHERICAL has no direction equations; a flipped UNIVERSAL cross is a valid joint
            end select
            R1 = RD_I33; R2 = RD_I33
            if (J%B1 > 0) R1 = m%R(:,:,J%B1)
            if (J%B2 > 0) R2 = m%R(:,:,J%B2)
            do k = 1, nAx
               c = dot_product(matmul(R1, Ax(:,k)), matmul(R2, Ax(:,k)))
               if (c < 0.0_R8Ki) then
                  call SetErrStat(ErrID_Fatal, 'Joint '//trim(Num2LStr(J%ID))//': in the initial conditions, '// &
                                  trim(AxName(k))//' of Body2 points opposite to that of Body1 (Body2 is turned about '// &
                                  '180 deg relative to the reference configuration). The joint equations allow this, but '// &
                                  'the joint would not match its definition. Check the INITIAL CONDITIONS table.', &
                                  ErrStat, ErrMsg, RoutineName)
                  return
               end if
            end do
         end associate
      end do
   end subroutine

   subroutine ProjectIC()
      call RD_Project(0.0_DbKi, p, x, OtherState, m, RD_ProjTolInit, RD_ProjMaxItInit, Err, it, ErrStat2, ErrMsg2)
         if (Failed()) return
      if (Err > 1.0e-8_R8Ki) then
         call SetErrStat(ErrID_Fatal, 'The initial conditions could not be made consistent with the joints (scaled '// &
                         'residual '//trim(Num2LStr(Err))//' after '//trim(Num2LStr(it))//' iterations). Check the '// &
                         'INITIAL CONDITIONS and JOINTS tables.', ErrStat, ErrMsg, RoutineName)
      end if
   end subroutine

   subroutine InitMeshes()
      integer(IntKi) :: ic, n, im, kb
      ! Body RefPos motion/loads (driver, VTK, outputs)
      call CreatePointMesh(y%BodyMotion, p%NBody, p%RefPos); if (ErrStat >= AbortErrLev) return
      call MeshCopy(y%BodyMotion, u%BodyLoads, MESH_SIBLING, ErrStat2, ErrMsg2, IOS=COMPONENT_INPUT, &
                    Force=.true., Moment=.true.); if (Failed()) return
      u%BodyLoads%Force = 0.0_ReKi; u%BodyLoads%Moment = 0.0_ReKi
      ! Coupling meshes, one pair per module with at least one marker
      do ic = 1, RD_NCpl
         n = p%Cpl(ic)%nNode
         if (n == 0) cycle
         call CreatePointMesh(y%CplMotion(ic), n, reshape([(p%Marker(p%Cpl(ic)%iMarker(im))%PosRef, im = 1, n)], [3, n]))
            if (ErrStat >= AbortErrLev) return
         call MeshCopy(y%CplMotion(ic), u%CplLoads(ic), MESH_SIBLING, ErrStat2, ErrMsg2, IOS=COMPONENT_INPUT, &
                       Force=.true., Moment=.true.); if (Failed()) return
         u%CplLoads(ic)%Force = 0.0_ReKi; u%CplLoads(ic)%Moment = 0.0_ReKi
      end do
      ! HydroDyn PRP
      if (p%HDPRPBody > 0) then
         kb = p%HDPRPBody
         call CreatePointMesh(y%HDPRPMotion, 1, reshape(p%RefPos(:,kb), [3, 1])); if (ErrStat >= AbortErrLev) return
      end if
   end subroutine

   subroutine CreatePointMesh(Mesh, nNode, Pos)
      type(MeshType), intent(inout) :: Mesh
      integer(IntKi), intent(in)    :: nNode
      real(R8Ki),     intent(in)    :: Pos(:,:)
      integer(IntKi)                :: i
      call MeshCreate(BlankMesh=Mesh, IOS=COMPONENT_OUTPUT, Nnodes=nNode, ErrStat=ErrStat2, ErrMess=ErrMsg2, &
                      TranslationDisp=.true., Orientation=.true., TranslationVel=.true., RotationVel=.true., &
                      TranslationAcc=.true., RotationAcc=.true.); if (Failed()) return
      do i = 1, nNode
         call MeshPositionNode(Mesh, i, real(Pos(:,i), ReKi), ErrStat2, ErrMsg2); if (Failed()) return
         call MeshConstructElement(Mesh, ELEMENT_POINT, ErrStat2, ErrMsg2, p1=i); if (Failed()) return
      end do
      call MeshCommit(Mesh, ErrStat2, ErrMsg2); if (Failed()) return
   end subroutine

   subroutine InitVars()
      integer(IntKi) :: kb, ic, i
      real(R8Ki)     :: PertT, PertR, PertF, PertM
      character(ChanLen) :: Lbl
      PertT = 0.2_R8Ki*D2R_D*p%Lc
      PertR = 0.2_R8Ki*D2R_D
      PertF = 1.0e-2_R8Ki*sum(p%Mass)*9.80665_R8Ki
      PertM = PertF*p%Lc
      associate (Vars => InitOut%Vars)
         ! Continuous states: identical names pair displacements with velocities in the TC solver
         do kb = 1, p%NBody
            Lbl = 'Body '//trim(Num2LStr(kb))
            call MV_AddVar(Vars%x, Lbl, FieldTransDisp, DatLoc(RD_x_u), iAry=1, jAry=kb, Num=3, Flags=VF_DerivOrder2, &
                           Perturb=PertT, LinNames=[trim(Lbl)//' CoG translational displacement X, m', &
                                                    trim(Lbl)//' CoG translational displacement Y, m', &
                                                    trim(Lbl)//' CoG translational displacement Z, m'])
            call MV_AddVar(Vars%x, Lbl, FieldOrientation, DatLoc(RD_x_quat), iAry=1, jAry=kb, Num=3, Flags=VF_DerivOrder2, &
                           Perturb=PertR, LinNames=[trim(Lbl)//' rotational displacement X, rad', &
                                                    trim(Lbl)//' rotational displacement Y, rad', &
                                                    trim(Lbl)//' rotational displacement Z, rad'])
            call MV_AddVar(Vars%x, Lbl, FieldTransVel, DatLoc(RD_x_v), iAry=1, jAry=kb, Num=3, Flags=VF_DerivOrder2, &
                           Perturb=PertT, LinNames=[trim(Lbl)//' CoG translational velocity X, m/s', &
                                                    trim(Lbl)//' CoG translational velocity Y, m/s', &
                                                    trim(Lbl)//' CoG translational velocity Z, m/s'])
            call MV_AddVar(Vars%x, Lbl, FieldAngularVel, DatLoc(RD_x_w), iAry=1, jAry=kb, Num=3, Flags=VF_DerivOrder2, &
                           Perturb=PertR, LinNames=[trim(Lbl)//' angular velocity X, rad/s', &
                                                    trim(Lbl)//' angular velocity Y, rad/s', &
                                                    trim(Lbl)//' angular velocity Z, rad/s'])
         end do
         ! Inputs: coupling meshes only (BodyLoads is driver-only, Plan 3.3)
         do ic = 1, RD_NCpl
            call MV_AddMeshVar(Vars%u, trim(RD_CplName(ic))//' coupling', LoadFields, DatLoc(RD_u_CplLoads, ic), &
                               Mesh=u%CplLoads(ic), Perturbs=[PertF, PertM])
         end do
         ! Outputs: coupling meshes, HD PRP, WriteOutput
         do ic = 1, RD_NCpl
            call MV_AddMeshVar(Vars%y, trim(RD_CplName(ic))//' coupling', MotionFields, DatLoc(RD_y_CplMotion, ic), &
                               Mesh=y%CplMotion(ic))
         end do
         call MV_AddMeshVar(Vars%y, 'HD PRP', MotionFields, DatLoc(RD_y_HDPRPMotion), Mesh=y%HDPRPMotion)
         do i = 1, p%NumOuts
            call MV_AddVar(Vars%y, p%OutParam(i)%Name, FieldScalar, DatLoc(RD_y_WriteOutput), iAry=i, Flags=VF_WriteOut, &
                           LinNames=[trim(p%OutParam(i)%Name)//', '//trim(p%OutParam(i)%Units)])
         end do
         call MV_InitVarsJac(Vars, m%Jac, InitInp%Linearize, ErrStat2, ErrMsg2); if (Failed()) return
      end associate
      call RD_CopyContState(x, m%x_perturb, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call RD_CopyContState(x, m%dxdt_lin, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call RD_CopyInput(u, m%u_perturb, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call RD_CopyOutput(y, m%y_lin, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
   end subroutine
end subroutine RD_Init

!----------------------------------------------------------------------------------------------------------------------------------
!> Derived parameters: inertia, geometry of joints and force elements, constraint primitives, markers, sensors, scaling.
subroutine SetParameters(InitInp, F, Interval, p, ErrStat, ErrMsg)
   type(RD_InitInputType),  intent(in   ) :: InitInp
   type(RD_InputFile),      intent(in   ) :: F
   real(DbKi),              intent(in   ) :: Interval
   type(RD_ParameterType),  intent(inout) :: p
   integer(IntKi),          intent(  out) :: ErrStat
   character(*),            intent(  out) :: ErrMsg

   integer(IntKi)   :: NB, k, i, j, ip, row, nPrim, ic, n, b1, b2, info
   real(R8Ki)       :: Jc(3,3), rho(3), L(3,3), ev(3), work(20), h(3), h2(3), e1(3), e2(3), hB, P1(3), P2(3)
   real(R8Ki), parameter :: E(3,3) = reshape([1.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki, 1.0_R8Ki, 0.0_R8Ki, &
                                              0.0_R8Ki, 0.0_R8Ki, 1.0_R8Ki], [3,3])
   integer(IntKi)   :: ErrStat2
   character(ErrMsgLen) :: ErrMsg2
   character(*), parameter :: RoutineName = 'SetParameters'
   external :: dpotrf, dsyev

   ErrStat = ErrID_None
   ErrMsg  = ''

   NB = F%NBody
   p%RootName     = InitInp%RootName
   p%DT           = F%DT
   p%TightCoupled = InitInp%TightCoupled
   p%Gravity      = InitInp%Gravity
   p%NBody        = NB
   p%SumPrint     = F%SumPrint
   allocate(p%BodyName(NB), p%Mass(NB), p%Jbar(3,3,NB), p%JbarInv(3,3,NB), p%JbarInvL(3,3,NB), p%rCoGRef(3,NB), &
            p%RefPos(3,NB), p%sBarRef(3,NB), p%Damp(6,NB))
   p%BodyName = F%BodyName
   p%Mass     = F%Mass
   p%RefPos   = F%RefPos
   p%rCoGRef  = F%CoG
   p%sBarRef  = F%RefPos - F%CoG
   p%Damp     = F%Damp

   !------ Inertia (tensor components, ED convention; Theory 4.2)
   p%Lc = 1.0e-3_R8Ki
   do k = 1, NB
      Jc(1,:) = [F%Inertia(1,k), F%Inertia(4,k), F%Inertia(5,k)]
      Jc(2,:) = [F%Inertia(4,k), F%Inertia(2,k), F%Inertia(6,k)]
      Jc(3,:) = [F%Inertia(5,k), F%Inertia(6,k), F%Inertia(3,k)]
      if (F%InertiaRef(k) == 1) then
         rho = F%CoG(:,k) - F%RefPos(:,k)
         Jc = Jc - F%Mass(k)*(dot_product(rho, rho)*RD_I33 - OuterProduct(rho, rho))
      end if
      p%Jbar(:,:,k) = Jc
      L = Jc
      call dsyev('N', 'U', 3, L, 3, ev, work, size(work), info)
      if (info /= 0 .or. minval(ev) <= 0.0_R8Ki) then
         call SetErrStat(ErrID_Fatal, 'Body '//trim(Num2LStr(k))//': the inertia about the CoG is not positive definite.', &
                         ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (ev(1) + ev(2) < ev(3)*(1.0_R8Ki - 1.0e-9_R8Ki)) &
         call SetErrStat(ErrID_Warn, 'Body '//trim(Num2LStr(k))//': the principal moments of inertia violate the triangle '// &
                         'inequality (no physical mass distribution has these moments).', ErrStat, ErrMsg, RoutineName)
      p%JbarInv(:,:,k) = Inv33(Jc)
      L = p%JbarInv(:,:,k)
      call dpotrf('L', 3, L, 3, info)
      L(1,2) = 0.0_R8Ki; L(1,3) = 0.0_R8Ki; L(2,3) = 0.0_R8Ki
      p%JbarInvL(:,:,k) = L
      p%Lc = max(p%Lc, sqrt((Jc(1,1) + Jc(2,2) + Jc(3,3))/F%Mass(k)))
   end do

   !------ Joints and constraint primitives (Theory 5.1-5.2)
   p%NJoint = F%NJoint
   allocate(p%Joint(F%NJoint))
   nPrim = 0
   do i = 1, F%NJoint
      select case (F%JointType(i))
      case (RD_Jnt_Spherical); nPrim = nPrim + 1
      case (RD_Jnt_Revolute);  nPrim = nPrim + 3
      case (RD_Jnt_Universal); nPrim = nPrim + 2
      case (RD_Jnt_Fixed);     nPrim = nPrim + 4
      case (RD_Jnt_Cylindrical); nPrim = nPrim + 4
      case (RD_Jnt_Prismatic); nPrim = nPrim + 5
      end select
   end do
   nPrim = nPrim + F%NJntDrv                ! one row per joint drive
   nPrim = nPrim + count(.not. F%BodyDOF)   ! one row per locked body DOF
   p%NPrim = nPrim
   allocate(p%Prim(nPrim))

   ! Joint drives (Theory 5.2c): revolute speeds deg/s -> rad/s; X0 is set at initialization from the initial conditions
   p%NDrive = F%NJntDrv
   allocate(p%Drive(F%NJntDrv))
   do i = 1, F%NJntDrv
      call RD_CopyDriveType(F%JntDrv(i), p%Drive(i), MESH_NEWCOPY, ErrStat2, ErrMsg2)
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName); if (ErrStat >= AbortErrLev) return
      do j = 1, F%NJoint
         if (F%JointID(j) == p%Drive(i)%JointID .and. F%JointType(j) == RD_Jnt_Revolute) &
            p%Drive(i)%TabV = p%Drive(i)%TabV*D2R_D
      end do
      p%Drive(i)%X0 = 0.0_R8Ki
      call RD_DriveSetup(p%Drive(i))
   end do

   ip  = 0
   row = 1
   p%NRev = 0
   do i = 1, F%NJoint
      associate (Jt => p%Joint(i))
         Jt%ID    = F%JointID(i)
         Jt%JType = F%JointType(i)
         Jt%iDrv  = 0
         do j = 1, p%NDrive
            if (p%Drive(j)%JointID == Jt%ID) Jt%iDrv = j
         end do
         Jt%B1    = nint(F%Joint(1,i))
         Jt%B2    = nint(F%Joint(2,i))
         Jt%P     = F%Joint(3:5,i)
         Jt%Ax1   = 0.0_R8Ki; Jt%Ax2 = 0.0_R8Ki; Jt%e1 = 0.0_R8Ki
         Jt%sBar1 = BodyOffset(Jt%B1, Jt%P)
         Jt%sBar2 = BodyOffset(Jt%B2, Jt%P)
         if (Jt%B1 > 0) p%Lc = max(p%Lc, TwoNorm(Jt%sBar1))
         if (Jt%B2 > 0) p%Lc = max(p%Lc, TwoNorm(Jt%sBar2))
         Jt%iRow1 = row
         if (Jt%JType /= RD_Jnt_Cylindrical .and. Jt%JType /= RD_Jnt_Prismatic) &
            call AddPrim(RD_Prim_P1, Jt%B1, Jt%B2, i, Jt%sBar1, Jt%sBar2, 0.0_R8Ki)
         select case (Jt%JType)
         case (RD_Jnt_Revolute)
            h = F%Joint(6:8,i); h = h/TwoNorm(h)
            call RD_PerpPair(h, e1, e2)
            Jt%Ax1 = h; Jt%e1 = e1
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, h, e1, 0.0_R8Ki)
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, h, e2, 0.0_R8Ki)
            p%NRev = p%NRev + 1
            Jt%iRev = p%NRev
         case (RD_Jnt_Universal)
            h  = F%Joint(6:8,i);  h  = h/TwoNorm(h)
            h2 = F%Joint(9:11,i); h2 = h2/TwoNorm(h2)
            Jt%Ax1 = h; Jt%Ax2 = h2
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, h, h2, dot_product(h, h2))
         case (RD_Jnt_Fixed)
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, E(:,1), E(:,2), 0.0_R8Ki)
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, E(:,2), E(:,3), 0.0_R8Ki)
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, E(:,3), E(:,1), 0.0_R8Ki)
         case (RD_Jnt_Cylindrical, RD_Jnt_Prismatic)
            ! Axis h on Body1 stays parallel to Body2 (2 x P2), and the Body2 joint point stays on the axis line
            ! through the Body1 joint point (2 x P3). Prismatic: also no rotation about h (P2).
            h = F%Joint(6:8,i); h = h/TwoNorm(h)
            call RD_PerpPair(h, e1, e2)
            Jt%Ax1 = h; Jt%e1 = e1
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, h, e1, 0.0_R8Ki)
            call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, h, e2, 0.0_R8Ki)
            call AddPrim(RD_Prim_P3, Jt%B1, Jt%B2, i, Jt%sBar1, Jt%sBar2, 0.0_R8Ki, e1)
            call AddPrim(RD_Prim_P3, Jt%B1, Jt%B2, i, Jt%sBar1, Jt%sBar2, 0.0_R8Ki, e2)
            if (Jt%JType == RD_Jnt_Prismatic) call AddPrim(RD_Prim_P2, Jt%B1, Jt%B2, i, e1, e2, 0.0_R8Ki)
         end select
         Jt%nRow = row - Jt%iRow1
         ! Drive row right after the joint's rows: the joint reaction excludes the drive load, reported as RDJ<n>DrvLd (Theory 7.3)
         if (Jt%iDrv > 0) then
            p%Drive(Jt%iDrv)%iRow = row
            if (Jt%JType == RD_Jnt_Revolute) then
               call AddPrim(RD_Prim_RevDrv, Jt%B1, Jt%B2, i, Jt%e1, Jt%e1, 0.0_R8Ki, Jt%Ax1)
            else
               call AddPrim(RD_Prim_PrsDrv, Jt%B1, Jt%B2, i, Jt%sBar1, Jt%sBar2, 0.0_R8Ki, Jt%Ax1)
            end if
         end if
      end associate
   end do

   !------ Body DOF locks: constraints to ground holding the initial values (Theory 5.2b)
   allocate(p%BodyDOF(6,NB), p%LockRow1(NB), p%NLockRow(NB))
   p%BodyDOF  = F%BodyDOF
   p%LockRow1 = 0
   p%NLockRow = 0
   do k = 1, NB
      if (all(F%BodyDOF(:,k))) cycle
      p%LockRow1(k) = row
      ! Translation of RefPos along global axis n: P3 with ground as body i (direction e_n, point = initial RefPos)
      P1 = F%RefPos(:,k) + F%IC(1:3,k)
      do n = 1, 3
         if (.not. F%BodyDOF(n,k)) call AddPrim(RD_Prim_P3, 0, k, 0, P1, p%sBarRef(:,k), 0.0_R8Ki, E(:,n))
      end do
      ! Rotations: one P2 row to ground per ZYX Euler angle, exact at the initial angle (R = Rz(yaw) Ry(pitch) Rx(roll))
      e1 = [0.0_R8Ki, cos(F%IC(4,k)), -sin(F%IC(4,k))]          ! roll:  R32 cos(roll0) - R33 sin(roll0) = 0
      if (.not. F%BodyDOF(4,k)) call AddPrim(RD_Prim_P2, k, 0, 0, e1, E(:,3), 0.0_R8Ki)
      if (.not. F%BodyDOF(5,k)) call AddPrim(RD_Prim_P2, k, 0, 0, E(:,1), E(:,3), -sin(F%IC(5,k)))   ! pitch: R31 = -sin(pitch0)
      e2 = [-sin(F%IC(6,k)), cos(F%IC(6,k)), 0.0_R8Ki]          ! yaw:   R21 cos(yaw0) - R11 sin(yaw0) = 0
      if (.not. F%BodyDOF(6,k)) call AddPrim(RD_Prim_P2, k, 0, 0, E(:,1), e2, 0.0_R8Ki)
      p%NLockRow(k) = row - p%LockRow1(k)
   end do
   p%NCnstr = row - 1

   ! Joint spring-dampers (revolute: X0 in deg -> rad; prismatic: X0 in m)
   do i = 1, F%NJntSpr
      do j = 1, p%NJoint
         if (p%Joint(j)%ID == nint(F%JntSpr(1,i))) then
            p%Joint(j)%HasSpr = .true.
            p%Joint(j)%SprK   = F%JntSpr(2,i)
            p%Joint(j)%SprC   = F%JntSpr(3,i)
            if (p%Joint(j)%JType == RD_Jnt_Revolute) then
               p%Joint(j)%SprX0 = F%JntSpr(4,i)*D2R_D
            else
               p%Joint(j)%SprX0 = F%JntSpr(4,i)
            end if
         end if
      end do
   end do

   !------ Bushings and axial springs (Theory 4.3d)
   p%NBushing = F%NBushing
   allocate(p%Bushing(F%NBushing))
   do i = 1, F%NBushing
      P1 = F%Bushing(3:5,i); P2 = F%Bushing(7:9,i)
      p%Bushing(i)%ID    = nint(F%Bushing(1,i))
      p%Bushing(i)%B1    = nint(F%Bushing(2,i))
      p%Bushing(i)%B2    = nint(F%Bushing(6,i))
      p%Bushing(i)%sBar1 = BodyOffset(p%Bushing(i)%B1, P1)
      p%Bushing(i)%sBar2 = BodyOffset(p%Bushing(i)%B2, P2)
      p%Bushing(i)%dRef  = P2 - P1
      p%Bushing(i)%K     = F%Bushing(10:12,i)
      p%Bushing(i)%C     = F%Bushing(13:15,i)
   end do
   p%NAxial = F%NAxial
   allocate(p%Axial(F%NAxial))
   do i = 1, F%NAxial
      P1 = F%Axial(3:5,i); P2 = F%Axial(7:9,i)
      p%Axial(i)%ID       = nint(F%Axial(1,i))
      p%Axial(i)%B1       = nint(F%Axial(2,i))
      p%Axial(i)%B2       = nint(F%Axial(6,i))
      p%Axial(i)%sBar1    = BodyOffset(p%Axial(i)%B1, P1)
      p%Axial(i)%sBar2    = BodyOffset(p%Axial(i)%B2, P2)
      p%Axial(i)%K        = F%Axial(10,i)
      p%Axial(i)%C        = F%Axial(11,i)
      p%Axial(i)%L0       = F%Axial(12,i)
      p%Axial(i)%TensOnly = F%Axial(13,i) > 0.5_R8Ki
      if (TwoNorm(P2 - P1) < 1.0e-6_R8Ki*p%Lc) then
         call SetErrStat(ErrID_Fatal, 'Axial spring '//trim(Num2LStr(p%Axial(i)%ID))//': the end points coincide in the '// &
                         'reference configuration; the line of action is undefined.', ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (p%Axial(i)%L0 < 0.0_R8Ki) p%Axial(i)%L0 = TwoNorm(P2 - P1)
   end do

   !------ Coupling markers: body RefPos markers first, then user markers (Plan 5.1)
   p%NMarker = NB + F%NMarker
   allocate(p%Marker(p%NMarker))
   do k = 1, NB
      p%Marker(k)%ID      = 0
      p%Marker(k)%iBody   = k
      p%Marker(k)%PosRef  = p%RefPos(:,k)
      p%Marker(k)%sBar    = p%sBarRef(:,k)
      p%Marker(k)%CplFlag = F%BodyCpl(:,k)
   end do
   do i = 1, F%NMarker
      k = nint(F%Marker(2,i))
      p%Marker(NB+i)%ID      = nint(F%Marker(1,i))
      p%Marker(NB+i)%iBody   = k
      p%Marker(NB+i)%PosRef  = F%Marker(3:5,i)
      p%Marker(NB+i)%sBar    = F%Marker(3:5,i) - p%rCoGRef(:,k)
      p%Marker(NB+i)%CplFlag = F%MarkerCpl(:,i)
   end do
   do ic = 1, RD_NCpl
      n = count([(p%Marker(i)%CplFlag(ic), i = 1, p%NMarker)])
      p%Cpl(ic)%nNode = n
      allocate(p%Cpl(ic)%iMarker(n))
      n = 0
      do i = 1, p%NMarker
         if (p%Marker(i)%CplFlag(ic)) then
            n = n + 1
            p%Cpl(ic)%iMarker(n) = i
         end if
      end do
      ! Coincident nodes owned by different bodies make the nearest-neighbor assignment ambiguous (Plan 5.2)
      do i = 1, p%Cpl(ic)%nNode
         do j = 1, i - 1
            b1 = p%Marker(p%Cpl(ic)%iMarker(i))%iBody
            b2 = p%Marker(p%Cpl(ic)%iMarker(j))%iBody
            if (b1 /= b2 .and. TwoNorm(p%Marker(p%Cpl(ic)%iMarker(i))%PosRef - p%Marker(p%Cpl(ic)%iMarker(j))%PosRef) &
                               < 1.0e-6_R8Ki*p%Lc) then
               call SetErrStat(ErrID_Fatal, 'Coupling to '//trim(RD_CplName(ic))//': bodies '//trim(Num2LStr(b1))// &
                               ' and '//trim(Num2LStr(b2))//' have coincident coupling points. Couple one of them through '// &
                               'a marker placed elsewhere on that body.', ErrStat, ErrMsg, RoutineName)
               return
            end if
         end do
      end do
   end do
   p%HDPRPBody = F%HDPRPBody
   if (p%Cpl(RD_Cpl_HD)%nNode == 0) p%HDPRPBody = 0

   !------ Sensors
   p%NSensor = F%NSensor
   allocate(p%Sensor(F%NSensor))
   do i = 1, F%NSensor
      k = nint(F%Sensor(2,i))
      p%Sensor(i)%ID     = nint(F%Sensor(1,i))
      p%Sensor(i)%iBody  = k
      p%Sensor(i)%PosRef = F%Sensor(3:5,i)
      p%Sensor(i)%sBar   = F%Sensor(3:5,i) - p%rCoGRef(:,k)
   end do

   !------ Baumgarte gains, tied to the step (Theory 5.3): glue DT in tight coupling, RigidDyn DT otherwise
   if (p%TightCoupled) then
      hB = Interval
      p%BaumAlpha = RD_cB_Tight/hB
   else
      hB = p%DT
      p%BaumAlpha = RD_cB_Loose/hB
   end if
   p%BaumBeta = p%BaumAlpha   ! zeta_B = 1

contains
   function BodyOffset(kb, Pt) result(s)
      integer(IntKi), intent(in) :: kb
      real(R8Ki),     intent(in) :: Pt(3)
      real(R8Ki)                 :: s(3)
      if (kb == 0) then
         s = Pt
      else
         s = Pt - F%CoG(:,kb)
      end if
   end function

   subroutine AddPrim(Kind, Bi, Bj, iJ, a, b, c, u)
      integer(IntKi), intent(in)           :: Kind, Bi, Bj, iJ
      real(R8Ki),     intent(in)           :: a(3), b(3), c
      real(R8Ki),     intent(in), optional :: u(3)     !< P3 and drives: direction on body i
      ip = ip + 1
      p%Prim(ip)%Kind = Kind; p%Prim(ip)%Bi = Bi; p%Prim(ip)%Bj = Bj; p%Prim(ip)%iJoint = iJ
      p%Prim(ip)%a = a; p%Prim(ip)%b = b; p%Prim(ip)%c = c
      p%Prim(ip)%u = 0.0_R8Ki
      if (present(u)) p%Prim(ip)%u = u
      p%Prim(ip)%iRow = row
      if (Kind == RD_Prim_P1) then
         row = row + 3
      else
         row = row + 1
      end if
   end subroutine

   function Inv33(A) result(B)
      real(R8Ki), intent(in) :: A(3,3)
      real(R8Ki)             :: B(3,3), det
      B(1,1) = A(2,2)*A(3,3) - A(2,3)*A(3,2)
      B(1,2) = A(1,3)*A(3,2) - A(1,2)*A(3,3)
      B(1,3) = A(1,2)*A(2,3) - A(1,3)*A(2,2)
      B(2,1) = A(2,3)*A(3,1) - A(2,1)*A(3,3)
      B(2,2) = A(1,1)*A(3,3) - A(1,3)*A(3,1)
      B(2,3) = A(1,3)*A(2,1) - A(1,1)*A(2,3)
      B(3,1) = A(2,1)*A(3,2) - A(2,2)*A(3,1)
      B(3,2) = A(1,2)*A(3,1) - A(1,1)*A(3,2)
      B(3,3) = A(1,1)*A(2,2) - A(1,2)*A(2,1)
      det = A(1,1)*B(1,1) + A(1,2)*B(2,1) + A(1,3)*B(3,1)
      B = B/det
   end function
end subroutine SetParameters

!----------------------------------------------------------------------------------------------------------------------------------
!> End of simulation: destroy all data.
subroutine RD_End(u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg)
   type(RD_InputType),           intent(inout) :: u
   type(RD_ParameterType),       intent(inout) :: p
   type(RD_ContinuousStateType), intent(inout) :: x
   type(RD_DiscreteStateType),   intent(inout) :: xd
   type(RD_ConstraintStateType), intent(inout) :: z
   type(RD_OtherStateType),      intent(inout) :: OtherState
   type(RD_OutputType),          intent(inout) :: y
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg
   integer(IntKi)                              :: ErrStat2
   character(ErrMsgLen)                        :: ErrMsg2
   character(*), parameter                     :: RoutineName = 'RD_End'
   ErrStat = ErrID_None
   ErrMsg  = ''
   call RD_DestroyInput(u, ErrStat2, ErrMsg2);            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyParam(p, ErrStat2, ErrMsg2);            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyContState(x, ErrStat2, ErrMsg2);        call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyDiscState(xd, ErrStat2, ErrMsg2);       call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyConstrState(z, ErrStat2, ErrMsg2);      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyOtherState(OtherState, ErrStat2, ErrMsg2); call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyOutput(y, ErrStat2, ErrMsg2);           call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call RD_DestroyMisc(m, ErrStat2, ErrMsg2);             call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
end subroutine RD_End

!----------------------------------------------------------------------------------------------------------------------------------
!> Loose coupling / driver: advance the states from t to t + DT with RK4 on the active 4-component quaternion
!! (Theory 8.2), then project onto the constraints and update the other-states (RD_ProjectStates).
subroutine RD_UpdateStates(t, n, u, uTimes, p, x, xd, z, OtherState, m, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   integer(IntKi),               intent(in   ) :: n
   type(RD_InputType),           intent(inout) :: u(:)
   real(DbKi),                   intent(in   ) :: uTimes(:)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(inout) :: x
   type(RD_DiscreteStateType),   intent(inout) :: xd
   type(RD_ConstraintStateType), intent(inout) :: z
   type(RD_OtherStateType),      intent(inout) :: OtherState
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   type(RD_ContinuousStateType)  :: xs
   type(RD_InputType)            :: uI
   real(R8Ki), allocatable       :: u0(:,:), p0(:,:), v0(:,:), w0(:,:)
   real(R8Ki), allocatable       :: ku(:,:,:), kp(:,:,:), kv(:,:,:), kw(:,:,:)
   real(R8Ki)                    :: h
   integer(IntKi)                :: NB, k, s
   real(DbKi)                    :: tS(4)
   real(R8Ki), parameter         :: cS(4) = [0.0_R8Ki, 0.5_R8Ki, 0.5_R8Ki, 1.0_R8Ki]
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_UpdateStates'

   ErrStat = ErrID_None
   ErrMsg  = ''
   NB = p%NBody
   h = p%DT
   tS = t + real(cS, DbKi)*p%DT

   call RD_CopyContState(x, xs, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
   call RD_CopyInput(u(1), uI, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return

   allocate(u0(3,NB), p0(4,NB), v0(3,NB), w0(3,NB), ku(3,NB,4), kp(4,NB,4), kv(3,NB,4), kw(3,NB,4))
   u0 = x%u; v0 = x%v; w0 = x%w
   do k = 1, NB
      p0(:,k) = RD_Quat4FromQuat3(x%quat(:,k))
   end do

   do s = 1, 4
      ! Stage state y_s = y_0 + c_s*h*k_{s-1}
      if (s == 1) then
         xs%u = u0; xs%v = v0; xs%w = w0
         do k = 1, NB
            xs%quat(:,k) = RD_Quat3FromQuat4(p0(:,k))
         end do
      else
         xs%u = u0 + cS(s)*h*ku(:,:,s-1)
         xs%v = v0 + cS(s)*h*kv(:,:,s-1)
         xs%w = w0 + cS(s)*h*kw(:,:,s-1)
         do k = 1, NB
            xs%quat(:,k) = RD_Quat3FromQuat4(p0(:,k) + cS(s)*h*kp(:,k,s-1))
         end do
      end if
      call RD_Input_ExtrapInterp(u, uTimes, uI, tS(s), ErrStat2, ErrMsg2); if (Failed()) return
      call RD_ComputeAcc(tS(s), uI, p, xs, OtherState, m, ErrStat2, ErrMsg2); if (Failed()) return
      ku(:,:,s) = xs%v
      do k = 1, NB
         ! Quaternion derivative from the UNNORMALIZED stage quaternion, as in the Phase-0 prototype
         if (s == 1) then
            kp(:,k,s) = 0.5_R8Ki*RD_QuatMul([0.0_R8Ki, xs%w(:,k)], p0(:,k))
         else
            kp(:,k,s) = 0.5_R8Ki*RD_QuatMul([0.0_R8Ki, xs%w(:,k)], p0(:,k) + cS(s)*h*kp(:,k,s-1))
         end if
         kv(:,k,s) = m%Acc(6*k-5:6*k-3)
         kw(:,k,s) = m%Acc(6*k-2:6*k)
      end do
   end do

   x%u = u0 + h/6.0_R8Ki*(ku(:,:,1) + 2.0_R8Ki*ku(:,:,2) + 2.0_R8Ki*ku(:,:,3) + ku(:,:,4))
   x%v = v0 + h/6.0_R8Ki*(kv(:,:,1) + 2.0_R8Ki*kv(:,:,2) + 2.0_R8Ki*kv(:,:,3) + kv(:,:,4))
   x%w = w0 + h/6.0_R8Ki*(kw(:,:,1) + 2.0_R8Ki*kw(:,:,2) + 2.0_R8Ki*kw(:,:,3) + kw(:,:,4))
   do k = 1, NB
      x%quat(:,k) = RD_Quat3FromQuat4(p0(:,k) + h/6.0_R8Ki*(kp(:,k,1) + 2.0_R8Ki*kp(:,k,2) + 2.0_R8Ki*kp(:,k,3) + kp(:,k,4)))
   end do

   call RD_ProjectStates(t + p%DT, p, x, OtherState, m, ErrStat2, ErrMsg2); if (Failed()) return
   call CleanUp()

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
      if (Failed) call CleanUp()
   end function
   subroutine CleanUp()
      call RD_DestroyContState(xs, ErrStat2, ErrMsg2)
      call RD_DestroyInput(uI, ErrStat2, ErrMsg2)
   end subroutine
end subroutine RD_UpdateStates

!----------------------------------------------------------------------------------------------------------------------------------
!> Accepted-step hook (Plan 4.4): project positions and velocities onto the constraint manifold (Theory 5.3), then update
!! the other-states (stored joint angles, active-set monitor). Used after RK4 in loose coupling and by the glue in tight
!! coupling, at the start of each step.
subroutine RD_ProjectStates(t, p, x, OtherState, m, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(inout) :: x
   type(RD_OtherStateType),      intent(inout) :: OtherState
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   real(R8Ki)                    :: Err
   integer(IntKi)                :: it
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_ProjectStates'

   ErrStat = ErrID_None
   ErrMsg  = ''
   if (p%NCnstr > 0) then
      call RD_Project(t, p, x, OtherState, m, RD_ProjTol, RD_ProjMaxIt, Err, it, ErrStat2, ErrMsg2)
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat >= AbortErrLev) return
      m%ProjErr  = Err
      m%ProjIter = it
      if (Err > RD_ProjGross) then
         call SetErrStat(ErrID_Fatal, 'At t = '//trim(Num2LStr(t))//' s the joints could not be reassembled (scaled residual '// &
                         trim(Num2LStr(Err))//' after projection). Reduce the time step.', ErrStat, ErrMsg, RoutineName)
         return
      else if (Err >= RD_ProjTol .and. .not. m%WarnedProj) then
         m%WarnedProj = .true.
         call SetErrStat(ErrID_Warn, 'At t = '//trim(Num2LStr(t))//' s the constraint projection did not fully converge '// &
                         '(scaled residual '//trim(Num2LStr(Err))//'); continuing. This warning is issued once.', &
                         ErrStat, ErrMsg, RoutineName)
      end if
   end if
   call RD_UpdateOtherStates(t, p, x, OtherState, m, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
end subroutine RD_ProjectStates

!----------------------------------------------------------------------------------------------------------------------------------
!> Outputs: motion of the body RefPos points, coupling markers and the HD PRP (Theory 7.2), and WriteOutput (Theory 7.3).
subroutine RD_CalcOutput(t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_InputType),           intent(in   ) :: u
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_DiscreteStateType),   intent(in   ) :: xd
   type(RD_ConstraintStateType), intent(in   ) :: z
   type(RD_OtherStateType),      intent(in   ) :: OtherState
   type(RD_OutputType),          intent(inout) :: y
   type(RD_MiscVarType),         intent(inout) :: m
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)                :: k, ic, n, im
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_CalcOutput'

   ErrStat = ErrID_None
   ErrMsg  = ''

   call RD_ComputeAcc(t, u, p, x, OtherState, m, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   if (y%BodyMotion%Committed) then
      do k = 1, p%NBody
         call SetNodeMotion(y%BodyMotion, k, k, p%sBarRef(:,k))
      end do
   end if
   do ic = 1, RD_NCpl
      if (.not. y%CplMotion(ic)%Committed) cycle
      do n = 1, p%Cpl(ic)%nNode
         im = p%Cpl(ic)%iMarker(n)
         call SetNodeMotion(y%CplMotion(ic), n, p%Marker(im)%iBody, p%Marker(im)%sBar)
      end do
   end do
   if (y%HDPRPMotion%Committed) call SetNodeMotion(y%HDPRPMotion, 1, p%HDPRPBody, p%sBarRef(:,p%HDPRPBody))

   if (allocated(y%WriteOutput)) call RD_CalcWriteOutput(p, x, m, y%WriteOutput)

contains
   subroutine SetNodeMotion(Mesh, iNode, kb, sBar)
      type(MeshType), intent(inout) :: Mesh
      integer(IntKi), intent(in)    :: iNode, kb
      real(R8Ki),     intent(in)    :: sBar(3)
      real(R8Ki)                    :: a(3), w(3), wd(3)
      a  = matmul(m%R(:,:,kb), sBar)
      w  = x%w(:,kb)
      wd = m%Acc(6*kb-2:6*kb)
      Mesh%TranslationDisp(:,iNode) = m%rC(:,kb) + a - Mesh%Position(:,iNode)
      Mesh%Orientation(:,:,iNode)   = transpose(m%R(:,:,kb))
      Mesh%TranslationVel(:,iNode)  = x%v(:,kb) + RD_Cross(w, a)
      Mesh%RotationVel(:,iNode)     = w
      Mesh%TranslationAcc(:,iNode)  = m%Acc(6*kb-5:6*kb-3) + RD_Cross(wd, a) + RD_Cross(w, RD_Cross(w, a))
      Mesh%RotationAcc(:,iNode)     = wd
   end subroutine
end subroutine RD_CalcOutput

!----------------------------------------------------------------------------------------------------------------------------------
!> Continuous-state derivatives: du/dt = v, dpsi/dt = w (orientation rows carry the angular velocity), dv/dt, dw/dt.
subroutine RD_CalcContStateDeriv(t, u, p, x, xd, z, OtherState, m, dxdt, ErrStat, ErrMsg)
   real(DbKi),                   intent(in   ) :: t
   type(RD_InputType),           intent(in   ) :: u
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_DiscreteStateType),   intent(in   ) :: xd
   type(RD_ConstraintStateType), intent(in   ) :: z
   type(RD_OtherStateType),      intent(in   ) :: OtherState
   type(RD_MiscVarType),         intent(inout) :: m
   type(RD_ContinuousStateType), intent(inout) :: dxdt
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)                :: k
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_CalcContStateDeriv'

   ErrStat = ErrID_None
   ErrMsg  = ''
   if (.not. allocated(dxdt%u)) then
      call RD_CopyContState(x, dxdt, MESH_NEWCOPY, ErrStat2, ErrMsg2)
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat >= AbortErrLev) return
   end if
   call RD_ComputeAcc(t, u, p, x, OtherState, m, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return
   dxdt%u    = x%v
   dxdt%quat = x%w
   do k = 1, p%NBody
      dxdt%v(:,k) = m%Acc(6*k-5:6*k-3)
      dxdt%w(:,k) = m%Acc(6*k-2:6*k)
   end do
end subroutine RD_CalcContStateDeriv

!----------------------------------------------------------------------------------------------------------------------------------
!> Jacobians with respect to the inputs (Theory 9). dX/du and the acceleration rows of dY/du are analytical: the accelerations
!! are affine in the input loads, dVdot = (M^-1 - M^-1 Gr^T S^-1 Gr M^-1) dQ, using one factorization of S for all columns.
!! The WriteOutput rows of dY/du use central differences (the channels are also affine in the loads).
subroutine RD_JacobianPInput(Vars, t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdu, dXdu, dXddu, dZdu)
   type(ModVarsType),                 intent(in   ) :: Vars
   real(DbKi),                        intent(in   ) :: t
   type(RD_InputType),                intent(inout) :: u
   type(RD_ParameterType),            intent(in   ) :: p
   type(RD_ContinuousStateType),      intent(in   ) :: x
   type(RD_DiscreteStateType),        intent(in   ) :: xd
   type(RD_ConstraintStateType),      intent(in   ) :: z
   type(RD_OtherStateType),           intent(in   ) :: OtherState
   type(RD_OutputType),               intent(inout) :: y
   type(RD_MiscVarType),              intent(inout) :: m
   integer(IntKi),                    intent(  out) :: ErrStat
   character(*),                      intent(  out) :: ErrMsg
   real(R8Ki), allocatable, optional, intent(inout) :: dYdu(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dXdu(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dXddu(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dZdu(:,:)

   integer(IntKi)                :: i, j, iv, iCol, ic, nd, c, im, k, kk, nA, r0, nn
   real(R8Ki)                    :: dQ(6*p%NBody,1), lev(3), sb(3), a(3)
   real(R8Ki), allocatable       :: b(:,:), col(:)
   logical                       :: hasWO
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_JacobianPInput'

   ErrStat = ErrID_None
   ErrMsg  = ''

   ! Operating point: factorization of S (depends on x only)
   call RD_ComputeAcc(t, u, p, x, OtherState, m, ErrStat2, ErrMsg2); if (Failed()) return
   nA = OtherState%NActive
   if (nA > 0) allocate(b(nA,1))

   hasWO = .false.
   do iv = 1, size(Vars%y)
      if (MV_HasFlagsAll(Vars%y(iv), VF_WriteOut)) hasWO = .true.
   end do

   if (present(dYdu)) then
      if (.not. allocated(dYdu)) then
         call AllocAry(dYdu, m%Jac%Ny, m%Jac%Nu, 'dYdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      dYdu = 0.0_R8Ki
      if (hasWO) then
         allocate(col(m%Jac%Ny))
         call RD_CopyInput(u, m%u_perturb, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
         call RD_VarsPackInput(Vars, u, m%Jac%u)
      end if
   end if
   if (present(dXdu)) then
      if (.not. allocated(dXdu)) then
         call AllocAry(dXdu, m%Jac%Nx, m%Jac%Nu, 'dXdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      dXdu = 0.0_R8Ki
   end if

   do i = 1, size(Vars%u)
      ic = Vars%u(i)%DL%i1
      do j = 1, Vars%u(i)%Num
         iCol = Vars%u(i)%iLoc(1) + j - 1
         nd = (j - 1)/3 + 1
         c  = mod(j - 1, 3) + 1
         im = p%Cpl(ic)%iMarker(nd)
         k  = p%Marker(im)%iBody

         ! Unit load -> generalized force -> acceleration
         dQ = 0.0_R8Ki
         if (Vars%u(i)%Field == FieldForce) then
            lev = matmul(m%R(:,:,k), p%Marker(im)%sBar)
            dQ(6*k-6+c,1)   = 1.0_R8Ki
            dQ(6*k-2:6*k,1) = RD_Cross(lev, unitv(c))
         else
            dQ(6*k-3+c,1) = 1.0_R8Ki
         end if
         call RD_MinvApply(p, m%R, dQ)
         if (nA > 0) then
            b(:,1) = matmul(m%G(OtherState%iActive(1:nA),:), dQ(:,1))
            call RD_SchurSolve(m, nA, b, ErrStat2, ErrMsg2); if (Failed()) return
            dQ(:,1) = dQ(:,1) - matmul(m%MiGt(:,1:nA), b(:,1))
         end if

         if (present(dXdu)) then
            do iv = 1, size(Vars%x)
               kk = Vars%x(iv)%j
               select case (Vars%x(iv)%DL%Num)
               case (RD_x_v); dXdu(Vars%x(iv)%iLoc(1):Vars%x(iv)%iLoc(2), iCol) = dQ(6*kk-5:6*kk-3,1)
               case (RD_x_w); dXdu(Vars%x(iv)%iLoc(1):Vars%x(iv)%iLoc(2), iCol) = dQ(6*kk-2:6*kk,1)
               end select
            end do
         end if

         if (present(dYdu)) then
            do iv = 1, size(Vars%y)
               if (Vars%y(iv)%Field /= FieldTransAcc .and. Vars%y(iv)%Field /= FieldAngularAcc) cycle
               r0 = Vars%y(iv)%iLoc(1)
               do nn = 1, Vars%y(iv)%Nodes
                  select case (Vars%y(iv)%DL%Num)
                  case (RD_y_CplMotion)
                     kk = p%Marker(p%Cpl(Vars%y(iv)%DL%i1)%iMarker(nn))%iBody
                     sb = p%Marker(p%Cpl(Vars%y(iv)%DL%i1)%iMarker(nn))%sBar
                  case (RD_y_HDPRPMotion)
                     kk = p%HDPRPBody
                     sb = p%sBarRef(:,kk)
                  case default
                     cycle
                  end select
                  if (Vars%y(iv)%Field == FieldTransAcc) then
                     a = matmul(m%R(:,:,kk), sb)
                     dYdu(r0+3*nn-3:r0+3*nn-1, iCol) = dQ(6*kk-5:6*kk-3,1) + RD_Cross(dQ(6*kk-2:6*kk,1), a)
                  else
                     dYdu(r0+3*nn-3:r0+3*nn-1, iCol) = dQ(6*kk-2:6*kk,1)
                  end if
               end do
            end do

            if (hasWO) then
               call MV_Perturb(Vars%u(i), j, 1, m%Jac%u, m%Jac%u_perturb)
               call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
               call RD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
               call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_pos)
               call MV_Perturb(Vars%u(i), j, -1, m%Jac%u, m%Jac%u_perturb)
               call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
               call RD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
               call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_neg)
               call MV_ComputeCentralDiff(Vars%y, Vars%u(i)%Perturb, m%Jac%y_pos, m%Jac%y_neg, col)
               do iv = 1, size(Vars%y)
                  if (MV_HasFlagsAll(Vars%y(iv), VF_WriteOut)) &
                     dYdu(Vars%y(iv)%iLoc(1):Vars%y(iv)%iLoc(2), iCol) = col(Vars%y(iv)%iLoc(1):Vars%y(iv)%iLoc(2))
               end do
            end if
         end if
      end do
   end do

   if (present(dXddu)) then
      if (allocated(dXddu)) deallocate(dXddu)
   end if
   if (present(dZdu)) then
      if (allocated(dZdu)) deallocate(dZdu)
   end if

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
   function unitv(cc) result(e)
      integer(IntKi), intent(in) :: cc
      real(R8Ki)                 :: e(3)
      e = 0.0_R8Ki; e(cc) = 1.0_R8Ki
   end function
end subroutine RD_JacobianPInput

!----------------------------------------------------------------------------------------------------------------------------------
!> Finite-difference version of RD_JacobianPInput, used to verify the analytical Jacobians (driver JacCheck, unit tests).
subroutine RD_JacobianPInputFD(Vars, t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdu, dXdu)
   type(ModVarsType),                 intent(in   ) :: Vars
   real(DbKi),                        intent(in   ) :: t
   type(RD_InputType),                intent(inout) :: u
   type(RD_ParameterType),            intent(in   ) :: p
   type(RD_ContinuousStateType),      intent(in   ) :: x
   type(RD_DiscreteStateType),        intent(in   ) :: xd
   type(RD_ConstraintStateType),      intent(in   ) :: z
   type(RD_OtherStateType),           intent(in   ) :: OtherState
   type(RD_OutputType),               intent(inout) :: y
   type(RD_MiscVarType),              intent(inout) :: m
   integer(IntKi),                    intent(  out) :: ErrStat
   character(*),                      intent(  out) :: ErrMsg
   real(R8Ki), allocatable, optional, intent(inout) :: dYdu(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dXdu(:,:)

   integer(IntKi)                :: i, j, iCol
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_JacobianPInputFD'

   ErrStat = ErrID_None
   ErrMsg  = ''
   call RD_CopyInput(u, m%u_perturb, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
   call RD_VarsPackInput(Vars, u, m%Jac%u)

   if (present(dYdu)) then
      if (.not. allocated(dYdu)) then
         call AllocAry(dYdu, m%Jac%Ny, m%Jac%Nu, 'dYdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      do i = 1, size(Vars%u)
         do j = 1, Vars%u(i)%Num
            iCol = Vars%u(i)%iLoc(1) + j - 1
            call MV_Perturb(Vars%u(i), j, 1, m%Jac%u, m%Jac%u_perturb)
            call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call RD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_pos)
            call MV_Perturb(Vars%u(i), j, -1, m%Jac%u, m%Jac%u_perturb)
            call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call RD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_neg)
            call MV_ComputeCentralDiff(Vars%y, Vars%u(i)%Perturb, m%Jac%y_pos, m%Jac%y_neg, dYdu(:,iCol))
         end do
      end do
   end if

   if (present(dXdu) .and. m%Jac%Nx > 0) then
      if (.not. allocated(dXdu)) then
         call AllocAry(dXdu, m%Jac%Nx, m%Jac%Nu, 'dXdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      do i = 1, size(Vars%u)
         do j = 1, Vars%u(i)%Num
            iCol = Vars%u(i)%iLoc(1) + j - 1
            call MV_Perturb(Vars%u(i), j, 1, m%Jac%u, m%Jac%u_perturb)
            call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call RD_CalcContStateDeriv(t, m%u_perturb, p, x, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_pos)
            call MV_Perturb(Vars%u(i), j, -1, m%Jac%u, m%Jac%u_perturb)
            call RD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call RD_CalcContStateDeriv(t, m%u_perturb, p, x, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_neg)
            dXdu(:,iCol) = (m%Jac%x_pos - m%Jac%x_neg)/(2.0_R8Ki*Vars%u(i)%Perturb)
         end do
      end do
   end if

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine RD_JacobianPInputFD

!----------------------------------------------------------------------------------------------------------------------------------
!> Jacobians with respect to the continuous states, by central differences (Theory 9); orientation perturbed by composition.
subroutine RD_JacobianPContState(Vars, t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdx, dXdx, dXddx, dZdx)
   type(ModVarsType),                 intent(in   ) :: Vars
   real(DbKi),                        intent(in   ) :: t
   type(RD_InputType),                intent(in   ) :: u
   type(RD_ParameterType),            intent(in   ) :: p
   type(RD_ContinuousStateType),      intent(in   ) :: x
   type(RD_DiscreteStateType),        intent(in   ) :: xd
   type(RD_ConstraintStateType),      intent(in   ) :: z
   type(RD_OtherStateType),           intent(in   ) :: OtherState
   type(RD_OutputType),               intent(inout) :: y
   type(RD_MiscVarType),              intent(inout) :: m
   integer(IntKi),                    intent(  out) :: ErrStat
   character(*),                      intent(  out) :: ErrMsg
   real(R8Ki), allocatable, optional, intent(inout) :: dYdx(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dXdx(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dXddx(:,:)
   real(R8Ki), allocatable, optional, intent(inout) :: dZdx(:,:)

   integer(IntKi)                :: i, j, iCol, kb
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   character(*), parameter       :: RoutineName = 'RD_JacobianPContState'

   ErrStat = ErrID_None
   ErrMsg  = ''
   call RD_CopyContState(x, m%x_perturb, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
   call RD_VarsPackContState(Vars, x, m%Jac%x)

   if (present(dYdx)) then
      if (.not. allocated(dYdx)) then
         call AllocAry(dYdx, m%Jac%Ny, m%Jac%Nx, 'dYdx', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      do i = 1, size(Vars%x)
         do j = 1, Vars%x(i)%Num
            iCol = Vars%x(i)%iLoc(1) + j - 1
            call MV_Perturb(Vars%x(i), j, 1, m%Jac%x, m%Jac%x_perturb)
            call RD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call RD_CalcOutput(t, u, p, m%x_perturb, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_pos)
            call MV_Perturb(Vars%x(i), j, -1, m%Jac%x, m%Jac%x_perturb)
            call RD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call RD_CalcOutput(t, u, p, m%x_perturb, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_neg)
            call MV_ComputeCentralDiff(Vars%y, Vars%x(i)%Perturb, m%Jac%y_pos, m%Jac%y_neg, dYdx(:,iCol))
         end do
      end do
   end if

   if (present(dXdx) .and. m%Jac%Nx > 0) then
      if (.not. allocated(dXdx)) then
         call AllocAry(dXdx, m%Jac%Nx, m%Jac%Nx, 'dXdx', ErrStat2, ErrMsg2); if (Failed()) return
      end if
      do i = 1, size(Vars%x)
         do j = 1, Vars%x(i)%Num
            iCol = Vars%x(i)%iLoc(1) + j - 1
            call MV_Perturb(Vars%x(i), j, 1, m%Jac%x, m%Jac%x_perturb)
            call RD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call RD_CalcContStateDeriv(t, u, p, m%x_perturb, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_pos)
            call MV_Perturb(Vars%x(i), j, -1, m%Jac%x, m%Jac%x_perturb)
            call RD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call RD_CalcContStateDeriv(t, u, p, m%x_perturb, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call RD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_neg)
            dXdx(:,iCol) = (m%Jac%x_pos - m%Jac%x_neg)/(2.0_R8Ki*Vars%x(i)%Perturb)
         end do
      end do
      ! Orientation kinematics: dxdt returns w for the rotation rows, so the differences above
      ! miss the transport of the (left, global) rotation increment by the operating-point spin:
      ! d(eps)/dt = dw + w0 x eps  =>  A(eps,eps) = skew(w0). Zero at rest; the TC solver uses only
      ! the acceleration rows of dXdx, so the time-domain solution is unaffected.
      kb = 0
      do i = 1, size(Vars%x)
         if (Vars%x(i)%Field /= FieldOrientation) cycle
         kb = kb + 1
         iCol = Vars%x(i)%iLoc(1)
         dXdx(iCol:iCol+2, iCol:iCol+2) = dXdx(iCol:iCol+2, iCol:iCol+2) + SkewSymMat(x%w(:,kb))
      end do
   end if

   if (present(dXddx)) then
      if (allocated(dXddx)) deallocate(dXddx)
   end if
   if (present(dZdx)) then
      if (allocated(dZdx)) deallocate(dZdx)
   end if

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine RD_JacobianPContState

end module RigidDyn
