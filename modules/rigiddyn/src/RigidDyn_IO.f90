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
!> RigidDyn input file parsing and validation, output channel setup and evaluation, and the summary file.
module RigidDyn_IO

   use NWTC_Library
   use RigidDyn_Types
   use RigidDyn_Kin

   implicit none
   private

   type(ProgDesc), parameter, public :: RD_Ver = ProgDesc('RigidDyn', 'v1.00.00', '04-Dec-2026')

   integer(IntKi), parameter :: RD_MaxOutPts = 4000

   ! Output channel object kinds
   integer(IntKi), parameter :: OutK_Body = 1, OutK_Sensor = 2, OutK_Joint = 3, OutK_System = 4

   ! Output quantity names (upper case, without the RDB<n>/RDS<n>/RDJ<n> or RD prefix) and units
   character(8), parameter :: BodyQty(40) = [character(8) :: &
      'TDXI', 'TDYI', 'TDZI', 'ROLL', 'PITCH', 'YAW', 'Q0', 'Q1', 'Q2', 'Q3', &
      'TVXI', 'TVYI', 'TVZI', 'RVXI', 'RVYI', 'RVZI', 'RVXB', 'RVYB', 'RVZB', &
      'TAXI', 'TAYI', 'TAZI', 'RAXI', 'RAYI', 'RAZI', &
      'CGTDXI', 'CGTDYI', 'CGTDZI', 'CGTVXI', 'CGTVYI', 'CGTVZI', 'CGTAXI', 'CGTAYI', 'CGTAZI', &
      'LOCKFXI', 'LOCKFYI', 'LOCKFZI', 'LOCKMXI', 'LOCKMYI', 'LOCKMZI']
   character(10), parameter :: BodyUnt(40) = [character(10) :: &
      '(m)', '(m)', '(m)', '(deg)', '(deg)', '(deg)', '(-)', '(-)', '(-)', '(-)', &
      '(m/s)', '(m/s)', '(m/s)', '(deg/s)', '(deg/s)', '(deg/s)', '(deg/s)', '(deg/s)', '(deg/s)', &
      '(m/s^2)', '(m/s^2)', '(m/s^2)', '(deg/s^2)', '(deg/s^2)', '(deg/s^2)', &
      '(m)', '(m)', '(m)', '(m/s)', '(m/s)', '(m/s)', '(m/s^2)', '(m/s^2)', '(m/s^2)', &
      '(N)', '(N)', '(N)', '(N-m)', '(N-m)', '(N-m)']
   character(8), parameter :: SnsQty(21) = [character(8) :: &
      'TDXI', 'TDYI', 'TDZI', 'TVXI', 'TVYI', 'TVZI', 'TAXI', 'TAYI', 'TAZI', &
      'TVXB', 'TVYB', 'TVZB', 'TAXB', 'TAYB', 'TAZB', 'FSPXB', 'FSPYB', 'FSPZB', 'RVXB', 'RVYB', 'RVZB']
   character(10), parameter :: SnsUnt(21) = [character(10) :: &
      '(m)', '(m)', '(m)', '(m/s)', '(m/s)', '(m/s)', '(m/s^2)', '(m/s^2)', '(m/s^2)', &
      '(m/s)', '(m/s)', '(m/s)', '(m/s^2)', '(m/s^2)', '(m/s^2)', '(m/s^2)', '(m/s^2)', '(m/s^2)', &
      '(deg/s)', '(deg/s)', '(deg/s)']
   character(8), parameter :: JntQty(13) = [character(8) :: 'FX', 'FY', 'FZ', 'MX', 'MY', 'MZ', 'ANG', 'ANGVEL', 'SPLD', &
                                                            'DISP', 'VEL', 'DRVLD', 'DRVPWR']
   character(10), parameter :: JntUnt(13) = [character(10) :: '(N)', '(N)', '(N)', '(N-m)', '(N-m)', '(N-m)', &
                                                              '(deg)', '(deg/s)', '(N-m)', '(m)', '(m/s)', '(N-m)', '(W)']
   character(10), parameter :: SysQty(4) = [character(10) :: 'KINENERGY', 'POTENERGY', 'CNSTRPOS', 'CNSTRVEL']
   character(10), parameter :: SysUnt(4) = [character(10) :: '(J)', '(J)', '(-)', '(1/s)']

   character(4), parameter, public :: RD_CplName(RD_NCpl) = [character(4) :: 'HD', 'MD', 'ED']

   public :: RD_ParseInputFile, RD_ValidateInput, RD_SetOutParam, RD_CalcWriteOutput, RD_WriteSummary
   public :: RD_Energy, RD_DriveLoad

contains

!----------------------------------------------------------------------------------------------------------------------------------
!> Parse the primary input file (Plan 6). Angles are converted to radians here.
subroutine RD_ParseInputFile(InputFile, RootName, Interval, FileInfo, F, UnEc, ErrStat, ErrMsg)
   character(*),         intent(in   ) :: InputFile
   character(*),         intent(in   ) :: RootName
   real(DbKi),           intent(in   ) :: Interval
   type(FileInfoType),   intent(in   ) :: FileInfo
   type(RD_InputFile),   intent(inout) :: F
   integer(IntKi),       intent(  out) :: UnEc
   integer(IntKi),       intent(  out) :: ErrStat
   character(*),         intent(  out) :: ErrMsg

   integer(IntKi)        :: CurLine, i, id, ios, ib1, ib2
   real(R8Ki)            :: rv(16)
   logical               :: lv(3)
   character(ChanLen)    :: str
   character(1024)       :: PriPath
   integer(IntKi)        :: ErrStat2
   character(ErrMsgLen)  :: ErrMsg2
   character(*), parameter :: RoutineName = 'RD_ParseInputFile'

   ErrStat = ErrID_None
   ErrMsg  = ''
   UnEc    = -1

   !------ SIMULATION CONTROL
   CurLine = 4
   call ParseVar(FileInfo, CurLine, 'Echo', F%Echo, ErrStat2, ErrMsg2); if (Failed()) return
   if (F%Echo) then
      call OpenEcho(UnEc, trim(RootName)//'.ech', ErrStat2, ErrMsg2); if (Failed()) return
      write(UnEc, '(A)') 'Echo file for RigidDyn primary input file: '//trim(InputFile)
      do i = 1, 3
         write(UnEc, '(A)') trim(FileInfo%Lines(i))
      end do
      CurLine = 4
      call ParseVar(FileInfo, CurLine, 'Echo', F%Echo, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   end if
   call ParseVarWDefault(FileInfo, CurLine, 'DT', F%DT, Interval, ErrStat2, ErrMsg2, UnEc); if (Failed()) return

   !------ BODIES
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NBody', F%NBody, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (F%NBody < 1) then
      call SetErrStat(ErrID_Fatal, 'NBody must be at least 1.', ErrStat, ErrMsg, RoutineName); return
   end if
   allocate(F%BodyName(F%NBody), F%RefPos(3,F%NBody), F%Mass(F%NBody), F%CoG(3,F%NBody), F%InertiaRef(F%NBody), &
            F%Inertia(6,F%NBody), F%IC(12,F%NBody), F%BodyDOF(6,F%NBody), F%Damp(6,F%NBody), F%BodyCpl(RD_NCpl,F%NBody), F%BodyED(F%NBody), &
            stat=ios)
   if (ios /= 0) then
      call SetErrStat(ErrID_Fatal, 'Error allocating body arrays.', ErrStat, ErrMsg, RoutineName); return
   end if
   call SkipLines(2)
   do i = 1, F%NBody
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%BodyName(i), F%RefPos(:,i), F%Mass(i), F%CoG(:,i), F%InertiaRef(i)
      if (RowError('BODIES', 10)) return
   end do

   !------ INERTIA
   call SkipLines(3)
   do i = 1, F%NBody
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%Inertia(:,i)
      if (RowError('INERTIA', 7)) return
   end do

   !------ INITIAL CONDITIONS (deg -> rad)
   call SkipLines(3)
   do i = 1, F%NBody
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%IC(:,i)
      if (RowError('INITIAL CONDITIONS', 13)) return
      F%IC(4:6,i)   = F%IC(4:6,i)*D2R_D
      F%IC(10:12,i) = F%IC(10:12,i)*D2R_D
   end do

   !------ BODY DOFS (False locks the DOF at its initial value; Theory 5.2b)
   call SkipLines(3)
   do i = 1, F%NBody
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%BodyDOF(:,i)
      if (RowError('BODY DOFS', 7)) return
   end do

   !------ BODY DAMPING
   call SkipLines(3)
   do i = 1, F%NBody
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%Damp(:,i)
      if (RowError('BODY DAMPING', 7)) return
   end do

   !------ LINEAR BUSHINGS
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NBushing', F%NBushing, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NBushing', F%NBushing)) return
   allocate(F%Bushing(15, F%NBushing))
   call SkipLines(2)
   do i = 1, F%NBushing
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, ib1, rv(1:3), ib2, rv(4:12)
      if (RowError('LINEAR BUSHINGS', 15)) return
      F%Bushing(:,i) = [real(id,R8Ki), real(ib1,R8Ki), rv(1:3), real(ib2,R8Ki), rv(4:12)]
   end do

   !------ AXIAL SPRINGS
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NAxial', F%NAxial, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NAxial', F%NAxial)) return
   allocate(F%Axial(13, F%NAxial))
   call SkipLines(2)
   do i = 1, F%NAxial
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, ib1, rv(1:3), ib2, rv(4:9), lv(1)
      if (RowError('AXIAL SPRINGS', 13)) return
      F%Axial(:,i) = [real(id,R8Ki), real(ib1,R8Ki), rv(1:3), real(ib2,R8Ki), rv(4:9), merge(1.0_R8Ki, 0.0_R8Ki, lv(1))]
   end do

   !------ JOINTS
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NJoint', F%NJoint, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NJoint', F%NJoint)) return
   allocate(F%JointID(F%NJoint), F%JointType(F%NJoint), F%Joint(11, F%NJoint))
   call SkipLines(2)
   do i = 1, F%NJoint
      read(FileInfo%Lines(CurLine), *, iostat=ios) F%JointID(i), str, ib1, ib2, rv(1:9)
      id = F%JointID(i)
      if (RowError('JOINTS', 13)) return
      F%Joint(:,i) = [real(ib1,R8Ki), real(ib2,R8Ki), rv(1:9)]
      call Conv2UC(str)
      select case (trim(str))
      case ('SPHERICAL');  F%JointType(i) = RD_Jnt_Spherical
      case ('REVOLUTE');   F%JointType(i) = RD_Jnt_Revolute
      case ('UNIVERSAL');  F%JointType(i) = RD_Jnt_Universal
      case ('FIXED');      F%JointType(i) = RD_Jnt_Fixed
      case ('CYLINDRICAL'); F%JointType(i) = RD_Jnt_Cylindrical
      case ('PRISMATIC');  F%JointType(i) = RD_Jnt_Prismatic
      case default
         call SetErrStat(ErrID_Fatal, 'Joint '//trim(Num2LStr(id))//': unknown joint type "'//trim(str)// &
                         '". Valid types are SPHERICAL, REVOLUTE, UNIVERSAL, FIXED, CYLINDRICAL and PRISMATIC.', &
                         ErrStat, ErrMsg, RoutineName)
         return
      end select
   end do

   !------ JOINT SPRING-DAMPERS (X0 converted at parameter setup, where the joint type is known)
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NJntSpr', F%NJntSpr, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NJntSpr', F%NJntSpr)) return
   allocate(F%JntSpr(4, F%NJntSpr))
   call SkipLines(2)
   do i = 1, F%NJntSpr
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, rv(1:3)
      if (RowError('JOINT SPRING-DAMPERS', 4)) return
      F%JntSpr(:,i) = [real(id,R8Ki), rv(1:3)]
   end do

   !------ JOINT DRIVES (Theory 5.2c): drives prescribe speed only. Mode CONSTANT takes a speed value, Mode TABLE a quoted
   !       file name of a time-speed table. Speeds are converted at parameter setup, where the joint type is known.
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NJntDrv', F%NJntDrv, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NJntDrv', F%NJntDrv)) return
   allocate(F%JntDrv(F%NJntDrv))
   call SkipLines(2)
   call GetPath(InputFile, PriPath)
   do i = 1, F%NJntDrv
      associate (Dr => F%JntDrv(i))
         read(FileInfo%Lines(CurLine), *, iostat=ios) id, str, Dr%Source
         if (RowError('JOINT DRIVES', 3)) return
         Dr%JointID = id
         call Conv2UC(str)
         read(Dr%Source, *, iostat=ios) rv(1)
         select case (trim(str))
         case ('CONSTANT')
            if (ios /= 0) then
               call SetErrStat(ErrID_Fatal, 'Joint drive row '//trim(Num2LStr(i))//': Mode CONSTANT needs a speed value '// &
                               '(deg/s or m/s), not "'//trim(Dr%Source)//'". Use Mode TABLE for a time-speed table file.', &
                               ErrStat, ErrMsg, RoutineName)
               return
            end if
            Dr%Mode = RD_Drv_Constant
            Dr%NTab = 1
            allocate(Dr%TabT(1), Dr%TabV(1))
            Dr%TabT = 0.0_R8Ki
            Dr%TabV = rv(1)
         case ('TABLE')
            if (ios == 0) then
               call SetErrStat(ErrID_Fatal, 'Joint drive row '//trim(Num2LStr(i))//': Mode TABLE needs a quoted file name '// &
                               'of a time-speed table, not a number. Use Mode CONSTANT for a constant speed.', &
                               ErrStat, ErrMsg, RoutineName)
               return
            end if
            Dr%Mode = RD_Drv_Table
            call ReadSpeedFile(Dr, PriPath, ErrStat2, ErrMsg2); if (Failed()) return
         case default
            call SetErrStat(ErrID_Fatal, 'Joint drive row '//trim(Num2LStr(i))//': unknown Mode "'//trim(str)// &
                            '". Drives prescribe the joint speed; the valid modes are CONSTANT and TABLE.', &
                            ErrStat, ErrMsg, RoutineName)
            return
         end select
      end associate
   end do

   !------ MODULE COUPLING
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'HDPRPBody', F%HDPRPBody, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call SkipLines(2)
   do i = 1, F%NBody
      ! HD and MD flags, then the ElastoDyn rotor number (0 = not coupled)
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, F%BodyCpl(RD_Cpl_HD:RD_Cpl_MD,i), F%BodyED(i)
      if (RowError('MODULE COUPLING', 1 + RD_NCpl)) return
      F%BodyCpl(RD_Cpl_ED,i) = F%BodyED(i) /= 0
   end do

   !------ COUPLING MARKERS
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NMarker', F%NMarker, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NMarker', F%NMarker)) return
   allocate(F%Marker(5, F%NMarker), F%MarkerCpl(RD_NCpl, F%NMarker), F%MarkerED(F%NMarker))
   call SkipLines(2)
   do i = 1, F%NMarker
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, ib1, rv(1:3), F%MarkerCpl(RD_Cpl_HD:RD_Cpl_MD,i), F%MarkerED(i)
      if (RowError('COUPLING MARKERS', 5 + RD_NCpl)) return
      F%MarkerCpl(RD_Cpl_ED,i) = F%MarkerED(i) /= 0
      F%Marker(:,i) = [real(id,R8Ki), real(ib1,R8Ki), rv(1:3)]
   end do

   !------ SENSORS
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'NSensor', F%NSensor, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (CountError('NSensor', F%NSensor)) return
   allocate(F%Sensor(5, F%NSensor))
   call SkipLines(2)
   do i = 1, F%NSensor
      read(FileInfo%Lines(CurLine), *, iostat=ios) id, ib1, rv(1:3)
      if (RowError('SENSORS', 5)) return
      F%Sensor(:,i) = [real(id,R8Ki), real(ib1,R8Ki), rv(1:3)]
   end do

   !------ OUTPUT
   call SkipLines(1)
   call ParseVar(FileInfo, CurLine, 'SumPrint', F%SumPrint, ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call SkipLines(1)
   allocate(F%OutList(RD_MaxOutPts))
   call ReadOutputListFromFileInfo(FileInfo, CurLine, F%OutList, F%NumOuts, ErrStat2, ErrMsg2, UnEc); if (Failed()) return

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
      if (Failed .and. UnEc > 0) close(UnEc)
   end function

   subroutine SkipLines(n)
      integer(IntKi), intent(in) :: n
      integer(IntKi)             :: k
      do k = 1, n
         if (UnEc > 0 .and. CurLine <= FileInfo%NumLines) write(UnEc, '(A)') trim(FileInfo%Lines(CurLine))
         CurLine = CurLine + 1
      end do
   end subroutine

   !> Check a table row read: status, line availability and (for per-body tables) the sequential ID.
   logical function RowError(Table, nCol)
      character(*),   intent(in) :: Table
      integer(IntKi), intent(in) :: nCol
      character(1024)            :: where
      RowError = .false.
      if (CurLine > FileInfo%NumLines) then
         call SetErrStat(ErrID_Fatal, 'Premature end of the input file in table '//Table//'.', ErrStat, ErrMsg, RoutineName)
         RowError = .true.; return
      end if
      where = 'line '//trim(Num2LStr(FileInfo%FileLine(CurLine)))//' of '//trim(FileInfo%FileList(FileInfo%FileIndx(CurLine)))
      if (ios /= 0) then
         call SetErrStat(ErrID_Fatal, 'Error reading row '//trim(Num2LStr(i))//' of table '//Table//' ('// &
                         trim(Num2LStr(nCol))//' columns expected) at '//trim(where)//': "'// &
                         trim(FileInfo%Lines(CurLine))//'"', ErrStat, ErrMsg, RoutineName)
         RowError = .true.; return
      end if
      if (Table == 'BODIES' .or. Table == 'INERTIA' .or. Table == 'INITIAL CONDITIONS' .or. Table == 'BODY DOFS' .or. &
          Table == 'BODY DAMPING' .or. Table == 'MODULE COUPLING') then
         if (id /= i) then
            call SetErrStat(ErrID_Fatal, 'Table '//Table//': BodyID must be listed in order 1..NBody; found '// &
                            trim(Num2LStr(id))//' in row '//trim(Num2LStr(i))//' at '//trim(where)//'.', &
                            ErrStat, ErrMsg, RoutineName)
            RowError = .true.; return
         end if
      end if
      if (UnEc > 0) write(UnEc, '(A)') trim(FileInfo%Lines(CurLine))
      CurLine = CurLine + 1
   end function

   logical function CountError(Name, n)
      character(*),   intent(in) :: Name
      integer(IntKi), intent(in) :: n
      CountError = (n < 0)
      if (CountError) call SetErrStat(ErrID_Fatal, trim(Name)//' must not be negative.', ErrStat, ErrMsg, RoutineName)
   end function
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Read a joint drive speed table: two columns, time (s) and speed (deg/s or m/s), times strictly increasing. Lines before the
!! first numeric row are header lines; blank lines and lines starting with ! or # are skipped. A relative file name is taken
!! relative to the primary input file.
subroutine ReadSpeedFile(Dr, PriPath, ErrStat, ErrMsg)
   type(RD_DriveType),   intent(inout) :: Dr
   character(*),         intent(in   ) :: PriPath
   integer(IntKi),       intent(  out) :: ErrStat
   character(*),         intent(  out) :: ErrMsg

   integer(IntKi)          :: Un, ios, n, nLine
   character(2048)         :: line, FileName
   real(R8Ki)              :: tv(2)
   real(R8Ki), allocatable :: buf(:,:), tmp(:,:)
   character(*), parameter :: RoutineName = 'ReadSpeedFile'

   ErrStat = ErrID_None
   ErrMsg  = ''
   FileName = Dr%Source
   if (PathIsRelative(FileName)) FileName = trim(PriPath)//trim(Dr%Source)
   call GetNewUnit(Un, ErrStat, ErrMsg)
   call OpenFInpFile(Un, trim(FileName), ErrStat, ErrMsg)
   if (ErrStat >= AbortErrLev) return

   allocate(buf(2, 64))
   n = 0; nLine = 0
   do
      read(Un, '(A)', iostat=ios) line
      if (ios /= 0) exit
      nLine = nLine + 1
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '!' .or. line(1:1) == '#') cycle
      read(line, *, iostat=ios) tv
      if (ios /= 0) then
         if (n == 0) cycle          ! header line
         call Fatal('cannot read a time and a speed at line '//trim(Num2LStr(nLine))//': "'//trim(line)//'"'); return
      end if
      if (n > 0) then
         if (tv(1) <= buf(1,n)) then
            call Fatal('times must be strictly increasing (line '//trim(Num2LStr(nLine))//').'); return
         end if
      end if
      if (n == size(buf, 2)) then
         allocate(tmp(2, 2*n)); tmp(:,1:n) = buf; call move_alloc(tmp, buf)
      end if
      n = n + 1
      buf(:,n) = tv
   end do
   close(Un)
   if (n == 0) then
      call Fatal('no data rows found.'); return
   end if
   Dr%NTab = n
   allocate(Dr%TabT(n), Dr%TabV(n))
   Dr%TabT = buf(1,1:n)
   Dr%TabV = buf(2,1:n)

contains
   subroutine Fatal(Msg)
      character(*), intent(in) :: Msg
      call SetErrStat(ErrID_Fatal, 'Joint '//trim(Num2LStr(Dr%JointID))//' drive speed file "'//trim(FileName)//'": '// &
                      Msg, ErrStat, ErrMsg, RoutineName)
      close(Un)
   end subroutine
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Validate the input file data that does not need derived parameters.
subroutine RD_ValidateInput(F, ErrStat, ErrMsg)
   type(RD_InputFile),   intent(in   ) :: F
   integer(IntKi),       intent(  out) :: ErrStat
   character(*),         intent(  out) :: ErrMsg

   integer(IntKi)        :: i, j, ib1, ib2, ic
   real(R8Ki)            :: a1(3), a2(3)
   logical               :: anyHD
   character(*), parameter :: RoutineName = 'RD_ValidateInput'

   ErrStat = ErrID_None
   ErrMsg  = ''

   if (F%DT <= 0.0_DbKi) call Fatal('DT must be positive.')

   do i = 1, F%NBody
      if (F%Mass(i) <= 0.0_R8Ki) call Fatal('Body '//trim(Num2LStr(i))//': Mass must be positive.')
      if (F%InertiaRef(i) /= 0 .and. F%InertiaRef(i) /= 1) &
         call Fatal('Body '//trim(Num2LStr(i))//': InertiaRef must be 0 (CoG) or 1 (RefPos).')
      if (any(F%Damp(:,i) < 0.0_R8Ki)) call Fatal('Body '//trim(Num2LStr(i))//': body damping must not be negative.')
   end do

   ! Element IDs: output channels and other tables refer to them, so they must be unique; 0 is reserved (as for ground)
   call CheckIDs('Bushing',         nint(F%Bushing(1,:)))
   call CheckIDs('Axial spring',    nint(F%Axial(1,:)))
   call CheckIDs('Joint',           F%JointID)
   call CheckIDs('Coupling marker', nint(F%Marker(1,:)))
   call CheckIDs('Sensor',          nint(F%Sensor(1,:)))

   do i = 1, F%NBushing
      ib1 = nint(F%Bushing(2,i)); ib2 = nint(F%Bushing(6,i))
      call CheckPair('Bushing', nint(F%Bushing(1,i)), ib1, ib2)
      if (any(F%Bushing(10:15,i) < 0.0_R8Ki)) &
         call Fatal('Bushing '//trim(Num2LStr(nint(F%Bushing(1,i))))//': stiffness and damping must not be negative.')
   end do

   do i = 1, F%NAxial
      ib1 = nint(F%Axial(2,i)); ib2 = nint(F%Axial(6,i))
      call CheckPair('Axial spring', nint(F%Axial(1,i)), ib1, ib2)
      if (F%Axial(10,i) < 0.0_R8Ki .or. F%Axial(11,i) < 0.0_R8Ki) &
         call Fatal('Axial spring '//trim(Num2LStr(nint(F%Axial(1,i))))//': K and C must not be negative.')
   end do

   do i = 1, F%NJoint
      ib1 = nint(F%Joint(1,i)); ib2 = nint(F%Joint(2,i))
      call CheckPair('Joint', F%JointID(i), ib1, ib2)
      a1 = F%Joint(6:8,i); a2 = F%Joint(9:11,i)
      select case (F%JointType(i))
      case (RD_Jnt_Revolute, RD_Jnt_Cylindrical, RD_Jnt_Prismatic)
         if (TwoNorm(a1) < 1.0e-6_R8Ki) call Fatal('Joint '//trim(Num2LStr(F%JointID(i)))//': REVOLUTE, CYLINDRICAL and '// &
                                                   'PRISMATIC joints need a nonzero Ax1.')
      case (RD_Jnt_Universal)
         if (TwoNorm(a1) < 1.0e-6_R8Ki .or. TwoNorm(a2) < 1.0e-6_R8Ki) then
            call Fatal('Joint '//trim(Num2LStr(F%JointID(i)))//': UNIVERSAL needs nonzero Ax1 and Ax2.')
         else if (abs(dot_product(a1, a2))/(TwoNorm(a1)*TwoNorm(a2)) > 1.0e-4_R8Ki) then
            call Fatal('Joint '//trim(Num2LStr(F%JointID(i)))//': UNIVERSAL needs Ax1 perpendicular to Ax2.')
         end if
      end select
   end do

   do i = 1, F%NJntSpr
      j = JointIndex(nint(F%JntSpr(1,i)))
      if (j == 0) then
         call Fatal('Joint spring-damper row '//trim(Num2LStr(i))//': JointID '//trim(Num2LStr(nint(F%JntSpr(1,i))))// &
                    ' does not exist.')
      else if (F%JointType(j) /= RD_Jnt_Revolute .and. F%JointType(j) /= RD_Jnt_Prismatic) then
         call Fatal('Joint spring-damper row '//trim(Num2LStr(i))//': joint '//trim(Num2LStr(F%JointID(j)))// &
                    ' is not REVOLUTE or PRISMATIC. Spring-dampers are supported only on these single-DOF joints.')
      end if
      if (F%JntSpr(2,i) < 0.0_R8Ki .or. F%JntSpr(3,i) < 0.0_R8Ki) &
         call Fatal('Joint spring-damper row '//trim(Num2LStr(i))//': K and C must not be negative.')
      do ic = 1, i - 1
         if (nint(F%JntSpr(1,ic)) == nint(F%JntSpr(1,i))) &
            call Fatal('Joint '//trim(Num2LStr(nint(F%JntSpr(1,i))))//' has more than one spring-damper row.')
      end do
   end do

   do i = 1, F%NJntDrv
      j = JointIndex(F%JntDrv(i)%JointID)
      if (j == 0) then
         call Fatal('Joint drive row '//trim(Num2LStr(i))//': JointID '//trim(Num2LStr(F%JntDrv(i)%JointID))// &
                    ' does not exist.')
      else if (F%JointType(j) /= RD_Jnt_Revolute .and. F%JointType(j) /= RD_Jnt_Prismatic) then
         call Fatal('Joint drive row '//trim(Num2LStr(i))//': joint '//trim(Num2LStr(F%JointID(j)))// &
                    ' is not REVOLUTE or PRISMATIC. Drives are supported only on these single-DOF joints.')
      end if
      do ic = 1, i - 1
         if (F%JntDrv(ic)%JointID == F%JntDrv(i)%JointID) &
            call Fatal('Joint '//trim(Num2LStr(F%JntDrv(i)%JointID))//' has more than one drive row.')
      end do
   end do

   do i = 1, F%NMarker
      ib1 = nint(F%Marker(2,i))
      if (ib1 < 1 .or. ib1 > F%NBody) call Fatal('Coupling marker '//trim(Num2LStr(nint(F%Marker(1,i))))// &
                                                  ': BodyID must be between 1 and NBody.')
   end do
   do i = 1, F%NSensor
      ib1 = nint(F%Sensor(2,i))
      if (ib1 < 1 .or. ib1 > F%NBody) call Fatal('Sensor '//trim(Num2LStr(nint(F%Sensor(1,i))))// &
                                                  ': BodyID must be between 1 and NBody.')
   end do

   ! Coupling: ElastoDyn is not supported yet
   if (any(F%BodyED /= 0) .or. any(F%MarkerED /= 0)) &
      call Fatal('Coupling to ElastoDyn is not yet supported; set ED to 0 in the module coupling and coupling markers tables.')
   anyHD = any(F%BodyCpl(RD_Cpl_HD,:)) .or. any(F%MarkerCpl(RD_Cpl_HD,:))
   if (anyHD) then
      if (F%HDPRPBody < 1 .or. F%HDPRPBody > F%NBody) &
         call Fatal('HDPRPBody must be a body ID between 1 and NBody when any body couples to HydroDyn.')
   else if (F%HDPRPBody < 0 .or. F%HDPRPBody > F%NBody) then
      call Fatal('HDPRPBody must be 0 (none) or a body ID between 1 and NBody.')
   end if

contains
   subroutine Fatal(Msg)
      character(*), intent(in) :: Msg
      call SetErrStat(ErrID_Fatal, Msg, ErrStat, ErrMsg, RoutineName)
   end subroutine

   subroutine CheckIDs(What, IDs)
      character(*),   intent(in) :: What
      integer(IntKi), intent(in) :: IDs(:)
      integer(IntKi)             :: k, kk
      do k = 1, size(IDs)
         if (IDs(k) < 1) call Fatal(What//' ID '//trim(Num2LStr(IDs(k)))//' must be positive (0 is reserved).')
         do kk = 1, k - 1
            if (IDs(kk) == IDs(k)) call Fatal(What//' ID '//trim(Num2LStr(IDs(k)))//' is used more than once.')
         end do
      end do
   end subroutine

   subroutine CheckPair(What, id, b1, b2)
      character(*),   intent(in) :: What
      integer(IntKi), intent(in) :: id, b1, b2
      if (b1 < 0 .or. b1 > F%NBody .or. b2 < 0 .or. b2 > F%NBody) then
         call Fatal(What//' '//trim(Num2LStr(id))//': Body1 and Body2 must be between 0 (ground) and NBody.')
      else if (b1 == b2) then
         call Fatal(What//' '//trim(Num2LStr(id))//': Body1 and Body2 must differ.')
      end if
   end subroutine

   integer function JointIndex(id)
      integer(IntKi), intent(in) :: id
      integer(IntKi)             :: k
      JointIndex = 0
      do k = 1, F%NJoint
         if (F%JointID(k) == id) then
            JointIndex = k; return
         end if
      end do
   end function
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Interpret the requested output channels (Theory 7.3). A leading '-', '_' or 'M' negates the channel.
subroutine RD_SetOutParam(OutList, NumOuts, p, ErrStat, ErrMsg)
   character(ChanLen),     intent(in   ) :: OutList(:)
   integer(IntKi),         intent(in   ) :: NumOuts
   type(RD_ParameterType), intent(inout) :: p
   integer(IntKi),         intent(  out) :: ErrStat
   character(*),           intent(  out) :: ErrMsg

   integer(IntKi)        :: i, k, n, iq, pos, jt
   character(ChanLen)    :: up, rest
   logical               :: ok, HasPrefix
   character(*), parameter :: RoutineName = 'RD_SetOutParam'

   ErrStat = ErrID_None
   ErrMsg  = ''
   p%NumOuts = NumOuts
   allocate(p%OutParam(0:NumOuts), p%OutKind(NumOuts), p%OutObj(NumOuts), p%OutQty(NumOuts))
   p%OutParam(0)%Name  = 'Time'
   p%OutParam(0)%Units = '(s)'
   p%OutParam(0)%SignM = 1
   p%OutParam(0)%Indx  = 0

   do i = 1, NumOuts
      p%OutParam(i)%Name  = OutList(i)
      p%OutParam(i)%SignM = 1
      p%OutParam(i)%Indx  = i
      up = adjustl(OutList(i))
      call Conv2UC(up)
      if (up(1:1) == '-' .or. up(1:1) == '_' .or. up(1:1) == 'M') then
         p%OutParam(i)%SignM = -1
         up = up(2:)
      end if
      ! Every RigidDyn channel starts with "RD", so the names cannot clash with other modules' channels
      ! (e.g. HydroDyn's WAMIT-body channels B<n>Roll, B<n>TVxi, ... or AeroDyn's B<n>Pitch)
      HasPrefix = up(1:2) == 'RD'
      if (HasPrefix) up = up(3:)
      ok = .false.

      ! System channels
      do iq = 1, size(SysQty)
         if (trim(up) == trim(SysQty(iq))) then
            p%OutKind(i) = OutK_System; p%OutObj(i) = 0; p%OutQty(i) = iq; p%OutParam(i)%Units = SysUnt(iq)
            ok = .true.
         end if
      end do

      ! Body, sensor and joint channels: RD<letter><number><quantity> (prefix already removed)
      if (.not. ok .and. len_trim(up) > 2 .and. index('BSJ', up(1:1)) > 0) then
         pos = verify(up(2:), '0123456789') + 1     ! first non-digit after the letter
         if (pos > 2) then
            read(up(2:pos-1), *) n
            rest = up(pos:)
            select case (up(1:1))
            case ('B')
               if (n >= 1 .and. n <= p%NBody) then
                  do iq = 1, size(BodyQty)
                     if (trim(rest) == trim(BodyQty(iq))) then
                        if (iq >= 35 .and. p%NLockRow(n) == 0) exit   ! lock loads: only for bodies with locked DOFs
                        p%OutKind(i) = OutK_Body; p%OutObj(i) = n; p%OutQty(i) = iq; p%OutParam(i)%Units = BodyUnt(iq)
                        ok = .true.
                     end if
                  end do
               end if
            case ('S')
               ! Sensor channels refer to the sensor ID
               k = 0
               do iq = 1, p%NSensor
                  if (p%Sensor(iq)%ID == n) k = iq
               end do
               if (k > 0) then
                  do iq = 1, size(SnsQty)
                     if (trim(rest) == trim(SnsQty(iq))) then
                        p%OutKind(i) = OutK_Sensor; p%OutObj(i) = k; p%OutQty(i) = iq; p%OutParam(i)%Units = SnsUnt(iq)
                        ok = .true.
                     end if
                  end do
               end if
            case ('J')
               ! Joint channels refer to the joint ID
               k = 0
               do iq = 1, p%NJoint
                  if (p%Joint(iq)%ID == n) k = iq
               end do
               if (k > 0) then
                  do iq = 1, size(JntQty)
                     if (trim(rest) == trim(JntQty(iq))) then
                        jt = p%Joint(k)%JType
                        ! angle: revolute and cylindrical; slide: cylindrical and prismatic; spring load: needs a
                        ! spring-damper; drive load and power: needs a drive
                        if ((iq == 7 .or. iq == 8) .and. jt /= RD_Jnt_Revolute .and. jt /= RD_Jnt_Cylindrical) exit
                        if ((iq == 10 .or. iq == 11) .and. jt /= RD_Jnt_Cylindrical .and. jt /= RD_Jnt_Prismatic) exit
                        if (iq == 9 .and. .not. p%Joint(k)%HasSpr) exit
                        if (iq >= 12 .and. p%Joint(k)%iDrv == 0) exit
                        p%OutKind(i) = OutK_Joint; p%OutObj(i) = k; p%OutQty(i) = iq; p%OutParam(i)%Units = JntUnt(iq)
                        if ((iq == 9 .or. iq == 12) .and. jt == RD_Jnt_Prismatic) p%OutParam(i)%Units = '(N)'
                        ok = .true.
                     end if
                  end do
               end if
            end select
         end if
      end if

      if (ok .and. .not. HasPrefix) then
         rest = adjustl(OutList(i))
         if (p%OutParam(i)%SignM == -1) rest = rest(2:)
         p%OutParam(i)%Units = 'INVALID'
         p%OutParam(i)%SignM = 0
         call SetErrStat(ErrID_Fatal, trim(OutList(i))//' is not an available output channel. RigidDyn channel names '// &
                         'start with "RD" (e.g. RD'//trim(rest)//').', ErrStat, ErrMsg, RoutineName)
      else if (.not. ok) then
         p%OutParam(i)%Units = 'INVALID'
         p%OutParam(i)%SignM = 0
         call SetErrStat(ErrID_Fatal, trim(OutList(i))//' is not an available output channel.', ErrStat, ErrMsg, RoutineName)
      end if
   end do
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Kinetic and potential energy (gravity, bushings, axial springs, joint springs). m%R, m%rC must be current.
subroutine RD_Energy(p, x, m, KE, PE)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(R8Ki),                   intent(  out) :: KE, PE
   integer(IntKi)  :: k, i
   real(R8Ki)      :: Jg(3,3), pA(3), vA(3), aA(3), pB(3), vB(3), aB(3), rB1(3), RB1m(3,3), vB1(3), wB1(3), dbar(3), L
   KE = 0.0_R8Ki; PE = 0.0_R8Ki
   do k = 1, p%NBody
      Jg = matmul(m%R(:,:,k), matmul(p%Jbar(:,:,k), transpose(m%R(:,:,k))))
      KE = KE + 0.5_R8Ki*p%Mass(k)*dot_product(x%v(:,k), x%v(:,k)) + 0.5_R8Ki*dot_product(x%w(:,k), matmul(Jg, x%w(:,k)))
      PE = PE + p%Mass(k)*p%Gravity*m%rC(3,k)
   end do
   do i = 1, p%NBushing
      associate (b => p%Bushing(i))
         call RD_PointKin(b%B1, b%sBar1, x, m, pA, vA, aA)
         call RD_PointKin(b%B2, b%sBar2, x, m, pB, vB, aB)
         call RD_BodyState(b%B1, x, m, rB1, RB1m, vB1, wB1)
         dbar = matmul(transpose(RB1m), pB - pA) - b%dRef
         PE = PE + 0.5_R8Ki*sum(b%K*dbar**2)
      end associate
   end do
   do i = 1, p%NAxial
      associate (a => p%Axial(i))
         call RD_PointKin(a%B1, a%sBar1, x, m, pA, vA, aA)
         call RD_PointKin(a%B2, a%sBar2, x, m, pB, vB, aB)
         L = TwoNorm(pB - pA)
         if (.not. (a%TensOnly .and. L < a%L0)) PE = PE + 0.5_R8Ki*a%K*(L - a%L0)**2
      end associate
   end do
   do i = 1, p%NJoint
      if (.not. p%Joint(i)%HasSpr) cycle
      if (p%Joint(i)%JType == RD_Jnt_Prismatic) then
         PE = PE + 0.5_R8Ki*p%Joint(i)%SprK*(m%JntDisp(i) - p%Joint(i)%SprX0)**2
      else
         PE = PE + 0.5_R8Ki*p%Joint(i)%SprK*(m%JntAng(i) - p%Joint(i)%SprX0)**2
      end if
   end do
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Load of the drive of joint k on Body2 (Theory 5.2c): moment about the axis (revolute, N-m) or force along it (prismatic, N),
!! from the multiplier of the drive row. Positive drives the joint coordinate positive. Requires current m%G and m%Lam.
real(R8Ki) function RD_DriveLoad(p, x, m, k)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   integer(IntKi),               intent(in   ) :: k
   integer(IntKi)  :: r, c
   real(R8Ki)      :: fn(6), h(3), rr(3), Ri(3,3), vv(3), ww(3), sgn
   associate (J => p%Joint(k))
      r = p%Drive(J%iDrv)%iRow
      if (J%B2 > 0) then
         c = 6*(J%B2 - 1); sgn = 1.0_R8Ki
      else
         c = 6*(J%B1 - 1); sgn = -1.0_R8Ki     ! Body2 is ground: the reaction on Body1, reversed
      end if
      fn = -m%G(r, c+1:c+6)*m%Lam(r)
      call RD_BodyState(J%B1, x, m, rr, Ri, vv, ww)
      h = matmul(Ri, J%Ax1)
      if (J%JType == RD_Jnt_Revolute) then
         RD_DriveLoad = sgn*dot_product(h, fn(4:6))
      else
         RD_DriveLoad = sgn*dot_product(h, fn(1:3))
      end if
   end associate
end function

!----------------------------------------------------------------------------------------------------------------------------------
!> Evaluate the WriteOutput channels. Requires the misc state of RD_ComputeAcc at x (accelerations, multipliers, G, Phi).
subroutine RD_CalcWriteOutput(p, x, m, WriteOutput)
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_MiscVarType),         intent(in   ) :: m
   real(ReKi),                   intent(inout) :: WriteOutput(:)

   integer(IntKi)  :: i, k, iq, r1, r2, c
   real(R8Ki)      :: val, a(3), pos(3), vel(3), acc(3), wd(3), Rk(3,3), eul(3), q4(4), sBar(3)
   real(R8Ki)      :: fn(6), Ri(3,3), rr(3), vv(3), ww(3), FF(3), MM(3), KE, PE

   do i = 1, p%NumOuts
      val = 0.0_R8Ki
      k  = p%OutObj(i)
      iq = p%OutQty(i)
      select case (p%OutKind(i))
      case (OutK_Body)
         Rk = m%R(:,:,k)
         call PointMotion(k, p%sBarRef(:,k), a, pos, vel, acc, wd)
         select case (iq)
         case (1:3);   val = pos(iq) - p%RefPos(iq,k)
         case (4:6)
            eul = EulerExtractZYX(transpose(Rk))
            val = eul(iq-3)*R2D_D
         case (7:10)
            q4  = RD_Quat4FromQuat3(x%quat(:,k))
            val = q4(iq-6)
         case (11:13); val = vel(iq-10)
         case (14:16); val = x%w(iq-13,k)*R2D_D
         case (17:19)
            rr  = matmul(transpose(Rk), x%w(:,k))
            val = rr(iq-16)*R2D_D
         case (20:22); val = acc(iq-19)
         case (23:25); val = wd(iq-22)*R2D_D
         case (26:28); val = x%u(iq-25,k)
         case (29:31); val = x%v(iq-28,k)
         case (32:34); val = m%Acc(6*k-6+iq-31)
         case (35:40)
            ! Total load of the DOF locks on the body, at RefPos, global axes (Theory 5.2b)
            r1 = p%LockRow1(k); r2 = r1 + p%NLockRow(k) - 1; c = 6*(k - 1)
            fn = -matmul(transpose(m%G(r1:r2, c+1:c+6)), m%Lam(r1:r2))
            if (iq <= 37) then
               val = fn(iq-34)
            else
               MM  = fn(4:6) - RD_Cross(a, fn(1:3))
               val = MM(iq-37)
            end if
         end select

      case (OutK_Sensor)
         Rk = m%R(:,:,p%Sensor(k)%iBody)
         call PointMotion(p%Sensor(k)%iBody, p%Sensor(k)%sBar, a, pos, vel, acc, wd)
         select case (iq)
         case (1:3);   val = pos(iq) - p%Sensor(k)%PosRef(iq)
         case (4:6);   val = vel(iq-3)
         case (7:9);   val = acc(iq-6)
         case (10:12)
            rr = matmul(transpose(Rk), vel); val = rr(iq-9)
         case (13:15)
            rr = matmul(transpose(Rk), acc); val = rr(iq-12)
         case (16:18)
            rr = matmul(transpose(Rk), acc + [0.0_R8Ki, 0.0_R8Ki, p%Gravity]); val = rr(iq-15)
         case (19:21)
            rr = matmul(transpose(Rk), x%w(:,p%Sensor(k)%iBody)); val = rr(iq-18)*R2D_D
         end select

      case (OutK_Joint)
         associate (J => p%Joint(k))
            select case (iq)
            case (1:6)
               ! Load of Body1 on Body2 at the Body2 joint point, in Body1 axes (Theory 7.3). The Body1 and Body2
               ! joint points coincide except for sliding joints, whose P3 reactions act at the Body2 point.
               r1 = J%iRow1; r2 = J%iRow1 + J%nRow - 1
               if (J%B2 > 0) then
                  c  = 6*(J%B2 - 1)
                  fn = -matmul(transpose(m%G(r1:r2, c+1:c+6)), m%Lam(r1:r2))
                  a  = matmul(m%R(:,:,J%B2), J%sBar2)
                  FF = fn(1:3)
                  MM = fn(4:6) - RD_Cross(a, fn(1:3))
               else
                  c  = 6*(J%B1 - 1)
                  fn = -matmul(transpose(m%G(r1:r2, c+1:c+6)), m%Lam(r1:r2))
                  a  = J%sBar2 - m%rC(:,J%B1)     ! Body2 is ground: sBar2 is the global joint point
                  FF = -fn(1:3)
                  MM = -(fn(4:6) - RD_Cross(a, fn(1:3)))
               end if
               call RD_BodyState(J%B1, x, m, rr, Ri, vv, ww)
               FF = matmul(transpose(Ri), FF)
               MM = matmul(transpose(Ri), MM)
               if (iq <= 3) then
                  val = FF(iq)
               else
                  val = MM(iq-3)
               end if
            case (7); val = m%JntAng(k)*R2D_D
            case (8); val = m%JntAngVel(k)*R2D_D
            case (9);  val = m%JntSpLd(k)
            case (10); val = m%JntDisp(k)
            case (11); val = m%JntDispVel(k)
            case (12:13)
               ! Drive load on Body2 along/about the joint axis (Theory 5.2c), and the power it puts into the joint
               val = RD_DriveLoad(p, x, m, k)
               if (iq == 13) val = val*merge(m%JntAngVel(k), m%JntDispVel(k), J%JType == RD_Jnt_Revolute)
            end select
         end associate

      case (OutK_System)
         select case (iq)
         case (1:2)
            call RD_Energy(p, x, m, KE, PE)
            val = merge(KE, PE, iq == 1)
         case (3)
            if (p%NCnstr > 0) val = maxval(abs(m%Phi))
         case (4)
            if (p%NCnstr > 0) val = maxval(abs(matmul(m%G, m%VVec) - m%Nu))
         end select
      end select
      WriteOutput(i) = real(p%OutParam(i)%SignM*val, ReKi)
   end do

contains
   subroutine PointMotion(kb, sb, a_, pos_, vel_, acc_, wd_)
      integer(IntKi), intent(in)  :: kb
      real(R8Ki),     intent(in)  :: sb(3)
      real(R8Ki),     intent(out) :: a_(3), pos_(3), vel_(3), acc_(3), wd_(3)
      wd_  = m%Acc(6*kb-2:6*kb)
      a_   = matmul(m%R(:,:,kb), sb)
      pos_ = m%rC(:,kb) + a_
      vel_ = x%v(:,kb) + RD_Cross(x%w(:,kb), a_)
      acc_ = m%Acc(6*kb-5:6*kb-3) + RD_Cross(wd_, a_) + RD_Cross(x%w(:,kb), RD_Cross(x%w(:,kb), a_))
   end subroutine
end subroutine

!----------------------------------------------------------------------------------------------------------------------------------
!> Write the summary file <RootName>.sum (the caller's RootName ends in .RD).
subroutine RD_WriteSummary(RootName, p, x, OtherSt, InitCorr, nRedundant, ErrStat, ErrMsg)
   character(*),                 intent(in   ) :: RootName
   type(RD_ParameterType),       intent(in   ) :: p
   type(RD_ContinuousStateType), intent(in   ) :: x
   type(RD_OtherStateType),      intent(in   ) :: OtherSt
   real(R8Ki),                   intent(in   ) :: InitCorr(:,:)   !< per body: |dr|, rotation (rad), |dv|, |dw| of the IC projection
   integer(IntKi),               intent(in   ) :: nRedundant
   integer(IntKi),               intent(  out) :: ErrStat
   character(*),                 intent(  out) :: ErrMsg

   integer(IntKi)        :: Un, k, i, ic, r
   logical, allocatable  :: isActive(:)
   character(*), parameter :: JName(6) = [character(11) :: 'SPHERICAL', 'REVOLUTE', 'UNIVERSAL', 'FIXED', 'CYLINDRICAL', &
                                                           'PRISMATIC']
   character(*), parameter :: Fmt3 = '(A,3ES15.6)'
   character(*), parameter :: DOFName(6) = [character(5) :: 'Surge', 'Sway', 'Heave', 'Roll', 'Pitch', 'Yaw']
   character(64)           :: lockStr

   ErrStat = ErrID_None
   ErrMsg  = ''
   call GetNewUnit(Un, ErrStat, ErrMsg)
   call OpenFOutFile(Un, trim(RootName)//'.sum', ErrStat, ErrMsg)
   if (ErrStat >= AbortErrLev) return

   write(Un, '(A)') 'RigidDyn summary file'
   write(Un, '(A)') 'Generated by '//trim(GetNVD(RD_Ver))//' on '//CurDate()//' at '//CurTime()//'.'
   write(Un, '()')
   write(Un, '(A,ES15.6,A)') 'Time step (loose coupling / driver):  ', p%DT, ' s'
   write(Un, '(A,ES15.6,A)') 'Gravity:                              ', p%Gravity, ' m/s^2'
   write(Un, '(A,ES15.6,A)') 'Characteristic length Lc:             ', p%Lc, ' m'
   write(Un, '(A,L2)')       'Tight coupling (Baumgarte on):        ', p%TightCoupled
   write(Un, '(A,2ES15.6,A)')'Baumgarte alpha, beta:                ', p%BaumAlpha, p%BaumBeta, ' 1/s'
   write(Un, '()')

   write(Un, '(A)') '---------------- Bodies ----------------'
   do k = 1, p%NBody
      write(Un, '(A,I4,A,A)') 'Body ', k, ': ', trim(p%BodyName(k))
      write(Un, '(A,ES15.6)') '   Mass (kg):                       ', p%Mass(k)
      write(Un, Fmt3)         '   RefPos (m):                      ', p%RefPos(:,k)
      write(Un, Fmt3)         '   CoG, reference (m):              ', p%rCoGRef(:,k)
      write(Un, Fmt3)         '   Inertia about CoG, row 1 (kg-m2):', p%Jbar(1,:,k)
      write(Un, Fmt3)         '                      row 2        :', p%Jbar(2,:,k)
      write(Un, Fmt3)         '                      row 3        :', p%Jbar(3,:,k)
      write(Un, Fmt3)         '   Initial CoG position (m):        ', p%rCoGRef(:,k) + x%u(:,k)
      write(Un, Fmt3)         '   Initial CoG velocity (m/s):      ', x%v(:,k)
      write(Un, Fmt3)         '   Initial angular velocity (rad/s):', x%w(:,k)
      write(Un, '(A,4ES12.3)')'   IC projection |dr| (m), rot (deg), |dv| (m/s), |dw| (deg/s):', &
                                 InitCorr(1,k), InitCorr(2,k)*R2D_D, InitCorr(3,k), InitCorr(4,k)*R2D_D
      if (p%NLockRow(k) > 0) then
         lockStr = ''
         do i = 1, 6
            if (.not. p%BodyDOF(i,k)) lockStr = trim(lockStr)//' '//DOFName(i)
         end do
         write(Un, '(A,A,A,I6,A,I6)') '   Locked DOFs (at initial values):', trim(lockStr), ';  rows', p%LockRow1(k), ' -', &
                                       p%LockRow1(k) + p%NLockRow(k) - 1
      end if
   end do
   write(Un, '()')

   write(Un, '(A)') '---------------- Joints ----------------'
   write(Un, '(A,I6,A,I6,A,I6)') 'Constraint rows: ', p%NCnstr, '   independent (active): ', OtherSt%NActive, &
                                 '   redundant: ', nRedundant
   if (nRedundant > 0) write(Un, '(A)') '   NOTE: redundant rows make the joint reactions statically indeterminate; '// &
                                         'reported joint loads are one admissible distribution, in which the inactive rows carry no load.'
   allocate(isActive(max(1,p%NCnstr))); isActive = .false.
   if (OtherSt%NActive > 0) isActive(OtherSt%iActive(1:OtherSt%NActive)) = .true.
   do i = 1, p%NJoint
      associate (J => p%Joint(i))
         write(Un, '(A,I4,A,A,A,I3,A,I3,A,I4,A,I4)') 'Joint ', J%ID, ' (', trim(JName(J%JType)), ') Body1 =', J%B1, &
               '  Body2 =', J%B2, '  rows', J%iRow1, ' -', J%iRow1 + J%nRow - 1
         write(Un, Fmt3) '   Point (m):                       ', J%P
         if (J%JType /= RD_Jnt_Spherical .and. J%JType /= RD_Jnt_Fixed) write(Un, Fmt3) '   Ax1:                             ', J%Ax1
         if (J%JType == RD_Jnt_Universal) write(Un, Fmt3) '   Ax2:                             ', J%Ax2
         if (J%HasSpr) then
            if (J%JType == RD_Jnt_Prismatic) then
               write(Un, '(A,3ES15.6)') '   Spring-damper K, C, X0 (m):      ', J%SprK, J%SprC, J%SprX0
            else
               write(Un, '(A,3ES15.6)') '   Spring-damper K, C, X0 (rad):    ', J%SprK, J%SprC, J%SprX0
            end if
         end if
         if (J%iDrv > 0) then
            associate (Dr => p%Drive(J%iDrv))
               if (Dr%Mode == RD_Drv_Table) then
                  write(Un, '(A,A,A,I6)') '   Drive: TABLE speed from ', trim(Dr%Source), ';  row', Dr%iRow
               else
                  write(Un, '(A,A,A,I6)') '   Drive: CONSTANT speed ', trim(Dr%Source), ';  row', Dr%iRow
               end if
               if (.not. isActive(Dr%iRow)) write(Un, '(A,I6,A)') '   row ', Dr%iRow, ' (drive) is redundant (inactive)'
               if (J%JType == RD_Jnt_Prismatic) then
                  write(Un, '(A,I6,A,2ES15.6)') '   Drive table points:', Dr%NTab, ';  X0 (m), speed at t = 0 (m/s):    ', &
                                                Dr%X0, SpeedAt0(Dr)
               else
                  write(Un, '(A,I6,A,2ES15.6)') '   Drive table points:', Dr%NTab, ';  X0 (deg), speed at t = 0 (deg/s):', &
                                                Dr%X0*R2D_D, SpeedAt0(Dr)*R2D_D
               end if
            end associate
         end if
         do r = J%iRow1, J%iRow1 + J%nRow - 1
            if (.not. isActive(r)) write(Un, '(A,I6,A)') '   row ', r, ' is redundant (inactive)'
         end do
      end associate
   end do
   write(Un, '()')

   write(Un, '(A)') '---------------- Force elements ----------------'
   do i = 1, p%NBushing
      write(Un, '(A,I4,A,I3,A,I3,A,3ES12.4,A,3ES12.4)') 'Bushing ', p%Bushing(i)%ID, ': Body1 =', p%Bushing(i)%B1, &
            '  Body2 =', p%Bushing(i)%B2, '  K =', p%Bushing(i)%K, '  C =', p%Bushing(i)%C
   end do
   do i = 1, p%NAxial
      write(Un, '(A,I4,A,I3,A,I3,A,3ES12.4,A,L2)') 'Axial spring ', p%Axial(i)%ID, ': Body1 =', p%Axial(i)%B1, &
            '  Body2 =', p%Axial(i)%B2, '  K, C, L0 =', p%Axial(i)%K, p%Axial(i)%C, p%Axial(i)%L0, '  TensOnly =', p%Axial(i)%TensOnly
   end do
   write(Un, '()')

   write(Un, '(A)') '---------------- Coupling ----------------'
   do ic = 1, RD_NCpl
      write(Un, '(A,A,A,I6)') 'Module ', RD_CplName(ic), ': mesh nodes = ', p%Cpl(ic)%nNode
      do i = 1, p%Cpl(ic)%nNode
         r = p%Cpl(ic)%iMarker(i)
         write(Un, '(A,I5,A,I4,A,I5,A,3ES15.6)') '   node ', i, '  body ', p%Marker(r)%iBody, '  marker ID ', &
               p%Marker(r)%ID, '  position (m):', p%Marker(r)%PosRef
      end do
   end do
   write(Un, '(A,I4)') 'HydroDyn PRP body: ', p%HDPRPBody
   write(Un, '()')

   write(Un, '(A)') '---------------- Output channels ----------------'
   do i = 1, p%NumOuts
      write(Un, '(I6,2X,A,2X,A)') i, p%OutParam(i)%Name, p%OutParam(i)%Units
   end do
   close(Un)

contains
   real(R8Ki) function SpeedAt0(Dr)
      type(RD_DriveType), intent(in) :: Dr
      real(R8Ki)                     :: Xr, Ar
      call RD_DriveRef(Dr, 0.0_DbKi, Xr, SpeedAt0, Ar)
   end function
end subroutine

end module RigidDyn_IO
