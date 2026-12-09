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
!> Standalone driver for RigidDyn: constant loads at each body RefPos, gravity, RK4 + projection (loose coupling path).
!!
!! Usage: rigiddyn_driver <driver input file>
!!
!! Driver input file:
!!   ------- RIGIDDYN DRIVER INPUT FILE -------
!!   <title>
!!   ------- INPUT CONFIGURATION -------
!!   "<file>"   RDInputFile  - RigidDyn primary input file (relative to this file)
!!   "<root>"   OutRootName  - Root name of the output files (relative to this file)
!!   9.80665    Gravity      - Gravitational acceleration (m/s^2)
!!   ------- SIMULATION -------
!!   10.0       TMax         - Simulation length (s)
!!   0.01       DT           - Time step (s); the RigidDyn input file DT must be "default" or equal to it
!!   1          OutDec       - Write every OutDec-th step (-)
!!   ------- LOADS (constant, at body RefPos, global axes) -------
!!   0          NLoads
!!   BodyID  Fx  Fy  Fz  Mx  My  Mz
!!   (-)     (N) (N) (N) (N-m) (N-m) (N-m)
!!   ------- CHECKS -------
!!   False      JacCheck     - Compare analytical and finite-difference input Jacobians at t = 0, write <root>.jac (flag)
program RigidDyn_Driver

   use NWTC_Library
   use VersionInfo
   use RigidDyn_Types
   use RigidDyn

   implicit none

   type(ProgDesc), parameter     :: DvrVer = ProgDesc('RigidDyn_Driver', '', '')

   type(RD_InitInputType)        :: InitInp
   type(RD_InitOutputType)       :: InitOut
   type(RD_InputType)            :: u(1)
   real(DbKi)                    :: uTimes(1)
   type(RD_ParameterType)        :: p
   type(RD_ContinuousStateType)  :: x
   type(RD_DiscreteStateType)    :: xd
   type(RD_ConstraintStateType)  :: z
   type(RD_OtherStateType)       :: OtherState
   type(RD_OutputType)           :: y
   type(RD_MiscVarType)          :: m

   type(FileInfoType)            :: FileInfo
   character(1024)               :: DvrFile, RDFile, OutRoot, PriPath
   real(DbKi)                    :: TMax, DT, DTmod, t
   real(R8Ki)                    :: Gravity
   integer(IntKi)                :: OutDec, NLoads, nSteps, n, i, k, CurLine, UnOut, ios
   logical                       :: JacCheck
   ! JacCheck relative tolerance (analytical vs central difference); looser in single precision, where the
   ! ReKi mesh inputs and outputs limit the finite-difference accuracy
   real(R8Ki), parameter         :: JacTol = max(1.0e-6_R8Ki, 100.0_R8Ki*epsilon(1.0_ReKi))
   real(R8Ki), allocatable       :: Loads(:,:)
   real(R8Ki)                    :: row(6)
   character(20)                 :: Fmt
   integer(IntKi)                :: ErrStat
   character(ErrMsgLen)          :: ErrMsg

   call NWTC_Init(ProgNameIn=DvrVer%Name)
   call DispCopyrightLicense(DvrVer%Name)
   call DispCompileRuntimeInfo(DvrVer%Name)

   if (command_argument_count() < 1) call ProgAbort('Syntax: rigiddyn_driver <driver input file>')
   call get_command_argument(1, DvrFile)
   call GetPath(DvrFile, PriPath)

   !------ Driver input file
   call ProcessComFile(DvrFile, FileInfo, ErrStat, ErrMsg); call Check()
   CurLine = 4
   call ParseVar(FileInfo, CurLine, 'RDInputFile', RDFile, ErrStat, ErrMsg); call Check()
   call ParseVar(FileInfo, CurLine, 'OutRootName', OutRoot, ErrStat, ErrMsg); call Check()
   call ParseVar(FileInfo, CurLine, 'Gravity', Gravity, ErrStat, ErrMsg); call Check()
   CurLine = CurLine + 1
   call ParseVar(FileInfo, CurLine, 'TMax', TMax, ErrStat, ErrMsg); call Check()
   call ParseVar(FileInfo, CurLine, 'DT', DT, ErrStat, ErrMsg); call Check()
   if (DT <= 0.0_DbKi) call ProgAbort('DT must be positive.')
   call ParseVar(FileInfo, CurLine, 'OutDec', OutDec, ErrStat, ErrMsg); call Check()
   CurLine = CurLine + 1
   call ParseVar(FileInfo, CurLine, 'NLoads', NLoads, ErrStat, ErrMsg); call Check()
   CurLine = CurLine + 2
   allocate(Loads(7, max(NLoads,0)))
   do i = 1, NLoads
      read(FileInfo%Lines(CurLine), *, iostat=ios) k, row
      if (ios /= 0) call ProgAbort('Error reading load row '//trim(Num2LStr(i))//' of '//trim(DvrFile))
      Loads(:,i) = [real(k,R8Ki), row]
      CurLine = CurLine + 1
   end do
   CurLine = CurLine + 1
   call ParseVar(FileInfo, CurLine, 'JacCheck', JacCheck, ErrStat, ErrMsg); call Check()
   if (PathIsRelative(RDFile))  RDFile  = trim(PriPath)//trim(RDFile)
   if (PathIsRelative(OutRoot)) OutRoot = trim(PriPath)//trim(OutRoot)
   OutDec = max(1, OutDec)

   !------ Initialize RigidDyn
   InitInp%InputFile    = RDFile
   InitInp%RootName     = trim(OutRoot)//'.RD'
   InitInp%Gravity      = Gravity
   InitInp%Linearize    = .false.
   InitInp%TightCoupled = .false.
   ! The driver DT governs: a "default" RigidDyn DT takes it, and a numeric one must equal it
   DTmod = DT
   call RD_Init(InitInp, u(1), p, x, xd, z, OtherState, y, m, DTmod, InitOut, ErrStat, ErrMsg); call Check()
   if (abs(DTmod - DT) > 1.0e-10_DbKi*DT) then
      call ProgAbort('The RigidDyn input file DT ('//trim(Num2LStr(DTmod))//' s) differs from the driver DT ('// &
                     trim(Num2LStr(DT))//' s). Set the RigidDyn DT to "default" to use the driver DT.')
   end if

   do i = 1, NLoads
      k = nint(Loads(1,i))
      if (k < 1 .or. k > p%NBody) call ProgAbort('Driver load row '//trim(Num2LStr(i))//': invalid BodyID.')
      u(1)%BodyLoads%Force(:,k)  = u(1)%BodyLoads%Force(:,k)  + real(Loads(2:4,i), ReKi)
      u(1)%BodyLoads%Moment(:,k) = u(1)%BodyLoads%Moment(:,k) + real(Loads(5:7,i), ReKi)
   end do

   if (JacCheck) call CheckJacobians()

   !------ Output file
   call GetNewUnit(UnOut, ErrStat, ErrMsg)
   call OpenFOutFile(UnOut, trim(OutRoot)//'.out', ErrStat, ErrMsg); call Check()
   ! Standard OpenFAST text-output layout: 6 header lines, channel names, channel units, data
   write(UnOut, '(A)') ''
   write(UnOut, '(A)') 'Predictions were generated on '//CurDate()//' at '//CurTime()//' using '//trim(GetNVD(RD_Ver))
   write(UnOut, '(A)') ''
   write(UnOut, '(A)') ''
   write(UnOut, '(A)') 'RigidDyn input file: '//trim(RDFile)
   write(UnOut, '(A)') ''
   write(UnOut, '(A)', advance='no') 'Time'
   do i = 1, p%NumOuts
      write(UnOut, '(A)', advance='no') tab//trim(InitOut%WriteOutputHdr(i))
   end do
   write(UnOut, '()')
   write(UnOut, '(A)', advance='no') '(s)'
   do i = 1, p%NumOuts
      write(UnOut, '(A)', advance='no') tab//trim(InitOut%WriteOutputUnt(i))
   end do
   write(UnOut, '()')
   Fmt = '(ES23.15E3)'

   !------ Time loop
   nSteps = nint(TMax/DT)
   t = 0.0_DbKi
   uTimes(1) = t
   call RD_CalcOutput(t, u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg); call Check()
   call WriteLine()
   do n = 0, nSteps - 1
      t = n*DT
      uTimes(1) = t
      call RD_UpdateStates(t, n, u, uTimes, p, x, xd, z, OtherState, m, ErrStat, ErrMsg); call Check()
      t = (n + 1)*DT
      call RD_CalcOutput(t, u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg); call Check()
      if (mod(n + 1, OutDec) == 0) call WriteLine()
   end do
   close(UnOut)

   call RD_End(u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg); call Check()
   call NormStop()

contains

   subroutine Check()
      if (ErrStat /= ErrID_None) then
         if (ErrStat >= AbortErrLev) then
            call ProgAbort(trim(ErrMsg))
         else
            call WrScr(trim(ErrMsg))
         end if
      end if
      ErrStat = ErrID_None
      ErrMsg  = ''
   end subroutine

   subroutine WriteLine()
      write(UnOut, Fmt, advance='no') t
      do i = 1, p%NumOuts
         write(UnOut, '(A)', advance='no') tab
         write(UnOut, Fmt, advance='no') y%WriteOutput(i)
      end do
      write(UnOut, '()')
   end subroutine

   !> Compare the analytical input Jacobians with central differences at the initial state; report to screen and <root>.jac.
   subroutine CheckJacobians()
      real(R8Ki), allocatable :: dYdu(:,:), dXdu(:,:), dYduFD(:,:), dXduFD(:,:), dYdx(:,:), dXdx(:,:)
      real(R8Ki)              :: eX, eY, sX, sY
      integer(IntKi)          :: UnJ
      if (InitOut%Vars%Nu == 0) then
         call WrScr('JacCheck: the model has no coupling inputs (no HD markers); nothing to check.')
         return
      end if
      call RD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, &
                             dYdu=dYdu, dXdu=dXdu); call Check()
      call RD_JacobianPInputFD(InitOut%Vars, 0.0_DbKi, u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, &
                               dYdu=dYduFD, dXdu=dXduFD); call Check()
      call RD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u(1), p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, &
                                 dYdx=dYdx, dXdx=dXdx); call Check()
      sX = max(maxval(abs(dXduFD)), tiny(1.0_R8Ki)); sY = max(maxval(abs(dYduFD)), tiny(1.0_R8Ki))
      eX = maxval(abs(dXdu - dXduFD))/sX
      eY = maxval(abs(dYdu - dYduFD))/sY
      call WrScr('JacCheck: max |dXdu - FD| / max|FD| = '//trim(Num2LStr(eX))//';  max |dYdu - FD| / max|FD| = '// &
                 trim(Num2LStr(eY)))
      call GetNewUnit(UnJ, ErrStat, ErrMsg)
      call OpenFOutFile(UnJ, trim(OutRoot)//'.jac', ErrStat, ErrMsg); call Check()
      write(UnJ, '(A,2I8)') 'Nx, Nu, Ny:', InitOut%Vars%Nx, InitOut%Vars%Nu
      write(UnJ, '(A,I8)')  'Ny:', InitOut%Vars%Ny
      write(UnJ, '(A,ES12.4)') 'dXdu relative error: ', eX
      write(UnJ, '(A,ES12.4)') 'dYdu relative error: ', eY
      call WrMat(UnJ, 'dXdu', dXdu); call WrMat(UnJ, 'dXdu_FD', dXduFD)
      call WrMat(UnJ, 'dYdu', dYdu); call WrMat(UnJ, 'dYdu_FD', dYduFD)
      call WrMat(UnJ, 'dXdx', dXdx); call WrMat(UnJ, 'dYdx', dYdx)
      close(UnJ)
      ! RD states and outputs are affine in the inputs, so central differences are exact to round-off;
      ! a larger mismatch is a defect in the analytical input Jacobian (fails the regression test)
      if (max(eX, eY) > JacTol) then
         ErrStat = ErrID_Fatal
         ErrMsg  = 'JacCheck: analytical and finite-difference input Jacobians differ by more than '// &
                   trim(Num2LStr(JacTol))//' (relative); see '//trim(OutRoot)//'.jac'
         call Check()
      end if
   end subroutine

   subroutine WrMat(UnJ, Name, A)
      integer(IntKi), intent(in) :: UnJ
      character(*),   intent(in) :: Name
      real(R8Ki),     intent(in) :: A(:,:)
      integer(IntKi)             :: r
      write(UnJ, '(A,2I8)') trim(Name), size(A,1), size(A,2)
      do r = 1, size(A,1)
         write(UnJ, '(*(ES24.15E3))') A(r,:)
      end do
   end subroutine

end program RigidDyn_Driver
