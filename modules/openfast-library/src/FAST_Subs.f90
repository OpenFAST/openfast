!**********************************************************************************************************************************
! FAST_Solver.f90, FAST_Subs.f90, FAST_Lin.f90, and FAST_Mods.f90 make up the FAST glue code in the FAST Modularization Framework.
! FAST_Prog.f90, FAST_Library.f90, FAST_Prog.c are different drivers for this code.
!..................................................................................................................................
! LICENSING
! Copyright (C) 2013-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of FAST.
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
MODULE FAST_Subs

   use FAST_Types
   use FAST_ModTypes
   use FAST_ModGlue
   use VersionInfo
   use FAST_Funcs
   use FAST_Solver
   use FAST_Mapping, only: FAST_InitMappings, FlexTopo_ParseSpec, &
                           FlexTopo_ReadFstTables, FlexTopo_InitOrder, FlexTopo_MaxPortIdx, &
                           FlexTopo_ConnSrc, FlexTopo_HasConn, FlexTopo_Count, FlexTopo_OptAt, FlexTopo_HasOpt, &
                           FlexTopo_ParsePort, FlexTopo_ResolvePort, FlexTopo_OptRot, FlexTopo_CheckPorts, &
                           FlexTopo_OptAtNum, FlexTopo_MaxAtNum, &
                           InputFormat_Standard, InputFormat_FreeForm
   use AeroDisk, only: ADsk_Init
   use AeroDyn, only: AD_Init
   use BeamDyn, only: BD_Init
   use ElastoDyn, only: ED_Init
   use ExtLoads, only: ExtLd_Init
   use ExtPtfm_MCKF, only: ExtPtfm_Init
   use ExternalInflow, only: Init_ExtInfw
   use HydroDyn, only: HydroDyn_Init
   use InflowWind, only: InflowWind_Init
   use MAP, only: MAP_Init, MAP_Restart
   use SED, only: SED_Init
   use RigidDyn, only: RD_Init
   use MoorDyn, only: MD_Init
   use FEAMooring, only: FEAM_Init
   use OrcaFlexInterface, only: Orca_Init
   use IceFloe, only: IceFloe_Init
   use IceDyn, only: IceD_Init
   use SeaState, only: SeaSt_Init
   use SoilDyn, only: SlD_Init
   use SubDyn, only: SD_Init
   use ServoDyn, only: SrvD_Init, &
                       Cmpl4SFun, &
                       Cmpl4LV, &
                       TrimCase_none, &
                       TrimCase_pitch, &
                       TrimCase_torque, &
                       TrimCase_yaw

   IMPLICIT NONE

CONTAINS
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! INITIALIZATION ROUTINES
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!> a wrapper routine to call FAST_Initialize at the full-turbine simulation level (makes easier to write top-level driver)
SUBROUTINE FAST_InitializeAll_T( t_initial, TurbID, Turbine, ErrStat, ErrMsg, InFile, ExternInitData )
   REAL(DbKi),                        INTENT(IN   ) :: t_initial      !< initial time
   INTEGER(IntKi),                    INTENT(IN   ) :: TurbID         !< turbine Identifier (1-NumTurbines)
   TYPE(FAST_TurbineType),            INTENT(INOUT) :: Turbine        !< all data for one instance of a turbine
   INTEGER(IntKi),                    INTENT(  OUT) :: ErrStat        !< Error status of the operation
   CHARACTER(*),                      INTENT(  OUT) :: ErrMsg         !< Error message if ErrStat /= ErrID_None
   CHARACTER(*),             OPTIONAL,INTENT(IN   ) :: InFile         !< A CHARACTER string containing the name of the primary FAST input file (if not present, we'll get it from the command line)
   TYPE(FAST_ExternInitType),OPTIONAL,INTENT(IN   ) :: ExternInitData !< Initialization input data from an external source (Simulink)

   LOGICAL,                  PARAMETER              :: CompAeroMaps = .false.
   Turbine%TurbID = TurbID

   CALL FAST_InitializeAll( t_initial, Turbine%m_Glue, Turbine%p_FAST, Turbine%y_FAST, Turbine%m_FAST, &
               Turbine%ED, Turbine%SED, Turbine%RD, Turbine%BD, Turbine%SrvD, Turbine%AD, Turbine%ADsk, Turbine%ExtLd, Turbine%IfW, Turbine%ExtInfw, &
               Turbine%SeaSt, Turbine%HD, Turbine%SD, Turbine%ExtPtfm, Turbine%MAP, Turbine%FEAM, Turbine%MD, Turbine%Orca, &
               Turbine%IceF, Turbine%IceD, Turbine%SlD, CompAeroMaps, ErrStat, ErrMsg, InFile, ExternInitData )
   if(ErrStat >= AbortErrLev) return

   ! Initialize mappings between modules
   call FAST_InitMappings(Turbine%m_Glue%Mappings, Turbine%m_Glue%ModData, Turbine, ErrStat, ErrMsg)
   if(ErrStat >= AbortErrLev) return

   ! Initial motion, by the format of the primary input file
   select case (Turbine%p_FAST%InputFormat)
   case (InputFormat_Standard)
      ! the modules take their initial motion from each other during their initialization
   case (InputFormat_FreeForm)
      ! pass the initial motion through the model along the connections
      call FlexTopo_InitMotion(t_initial, Turbine, ErrStat, ErrMsg)
      if(ErrStat >= AbortErrLev) return
   case default
      call SetErrStat(ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, 'FAST_InitializeAll_T')
      return
   end select
   
   ! Initialize solver
   call FAST_SolverInit(Turbine%p_FAST, Turbine%p_Glue%TC, Turbine%m_Glue%TC, &
                        Turbine%m_Glue%ModData, Turbine%m_Glue%Mappings, Turbine, ErrStat, ErrMsg)
   if(ErrStat >= AbortErrLev) return

   ! Write initialization data to FAST summary file:
   if (Turbine%p_FAST%SumPrint)  then
      CALL FAST_WrSum(Turbine%p_FAST, Turbine%y_FAST, Turbine%m_Glue, ErrStat, ErrMsg)
      if(ErrStat >= AbortErrLev) return
   endif

   ! Initialize overall glue module for linearization
   if (Turbine%p_FAST%Linearize) then
      call ModGlue_Init(Turbine%p_Glue, Turbine%m_Glue, Turbine%y_Glue, &
                        Turbine%p_FAST, Turbine%m_FAST, Turbine, ErrStat, ErrMsg)
   end if

END SUBROUTINE FAST_InitializeAll_T
!----------------------------------------------------------------------------------------------------------------------------------
!> Free-form primary input file, second pass of the initialization: pass the initial motion through the model along the
!! connections, from the modules that no other module drives to those that drive nothing. For each module in turn:
!! transfer the motion of its source ports to its inputs, set the states that depend on that motion (BeamDyn,
!! HydroDyn), and compute its outputs if another module takes motion from it. The state routines of the modules are
!! the only calls here that change states; they act only where the states do not already agree with the inputs (or
!! where the option Reseed on the module row asks for it).
SUBROUTINE FlexTopo_InitMotion(t_initial, Turbine, ErrStat, ErrMsg)
   USE FAST_Mapping, only: FlexTopo_MotionOrder, FAST_InputSolve, FAST_ResetMappingReady
   USE BeamDyn, only: BD_InitStatesFromInput
   USE HydroDyn, only: HydroDyn_InitStatesFromInput
   USE MoorDyn, only: MD_InitStatesFromInput

   REAL(DbKi),               INTENT(IN   ) :: t_initial      !< initial time
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine        !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat        !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg         !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FlexTopo_InitMotion'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi), ALLOCATABLE             :: Order(:)
   LOGICAL, ALLOCATABLE                    :: IsSrc(:), IsDst(:)
   INTEGER(IntKi)                          :: i, j, iMod, k
   LOGICAL                                 :: Force, Changed, NeedIn
   CHARACTER(64)                           :: InstName
   CHARACTER(1024)                         :: Msg

   ErrStat = ErrID_None
   ErrMsg  = ""

   associate (Mods => Turbine%m_Glue%ModData, Maps => Turbine%m_Glue%Mappings)

      call FlexTopo_MotionOrder(Turbine%p_FAST, Mods, Order, IsSrc, IsDst, ErrStat2, ErrMsg2); if (Failed()) return

      Msg = ''
      call FAST_ResetMappingReady(Maps)
      do i = 1, size(Order)
         iMod = Order(i)
         k = Mods(iMod)%Ins

         ! Name and options of the module row
         InstName = TRIM(Mods(iMod)%Abbr)//TRIM(Num2LStr(k))
         Force = .false.
         do j = 1, size(Turbine%p_FAST%FlexInst)
            if (Turbine%p_FAST%FlexInst(j)%ModID == Mods(iMod)%ID .and. Turbine%p_FAST%FlexInst(j)%Ins == k) then
               InstName = Turbine%p_FAST%FlexInst(j)%Name
               Force = FlexTopo_HasOpt(Turbine%p_FAST, j, 'Reseed')
            end if
         end do

         ! The motion is passed to a module that passes it on, or that has states to set from it; any other module
         ! receives it in the solve at the initial time and is left alone here
         NeedIn = IsDst(iMod) .and. (IsSrc(iMod) .or. Mods(iMod)%ID == Module_BD .or. Mods(iMod)%ID == Module_HD .or. Mods(iMod)%ID == Module_MD)

         Changed = .false.
         if (NeedIn) then
            ! Motion of the source ports to the inputs
            call FAST_InputSolve(iMod, Mods, Maps, INPUT_CURR, Turbine, ErrStat2, ErrMsg2); if (Failed()) return

            ! States that depend on the initial motion
            select case (Mods(iMod)%ID)
            case (Module_BD)
               call BD_InitStatesFromInput(Turbine%BD%Input(INPUT_CURR, k), Turbine%BD%p(k), Turbine%BD%x(k, STATE_CURR), &
                                           Turbine%BD%OtherSt(k, STATE_CURR), Turbine%BD%y(k), Turbine%BD%m(k), &
                                           Force, Changed, ErrStat2, ErrMsg2); if (Failed()) return
            case (Module_HD)
               call HydroDyn_InitStatesFromInput(Turbine%HD%Input(INPUT_CURR, k), Turbine%HD%p(k), Turbine%HD%xd(k, STATE_CURR), &
                                                 Force, Changed, ErrStat2, ErrMsg2); if (Failed()) return
            case (Module_MD)
               call MD_InitStatesFromInput(Turbine%MD%Input(INPUT_CURR), Turbine%MD%p, Turbine%MD%x(STATE_CURR), &
                                           Turbine%MD%xd(STATE_CURR), Turbine%MD%z(STATE_CURR), Turbine%MD%OtherSt(STATE_CURR), &
                                           Turbine%MD%m, Force, Changed, ErrStat2, ErrMsg2); if (Failed()) return
            end select
            if (Changed) Msg = TRIM(Msg)//' '//TRIM(InstName)
         end if

         ! Outputs, for the modules that take their motion from this one
         if (IsSrc(iMod)) then
            call FAST_CalcOutput(Mods(iMod), Maps, t_initial, INPUT_CURR, STATE_CURR, Turbine, ErrStat2, ErrMsg2)
            if (Failed()) return
         end if
      end do
      call FAST_ResetMappingReady(Maps)

      if (LEN_TRIM(Msg) > 0) call WrScr(' Initial motion: states set from the connected ports for'//TRIM(Msg))

   end associate

CONTAINS
   LOGICAL FUNCTION Failed()
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   END FUNCTION Failed
END SUBROUTINE FlexTopo_InitMotion
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine to call Init routine for each module. This routine sets all of the init input data for each module.
SUBROUTINE FAST_InitializeAll( t_initial, m_Glue, p_FAST, y_FAST, m_FAST, ED, SED, RD, BD, SrvD, AD, ADsk, ExtLd, IfW, ExtInfw, SeaSt, HD, SD, ExtPtfm, &
                               MAPp, FEAM, MD, Orca, IceF, IceD, SlD, CompAeroMaps, ErrStat, ErrMsg, InFile, ExternInitData )

   use ElastoDyn_Parameters, only: Method_RK4

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   TYPE(Glue_MiscVarType),   INTENT(INOUT) :: m_Glue              !< Miscellaneous variables glue code
   TYPE(FAST_ParameterType), INTENT(INOUT) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST              !< Output variables for the glue code
   TYPE(FAST_MiscVarType),   INTENT(INOUT) :: m_FAST              !< Miscellaneous variables

   TYPE(ElastoDyn_Data),     INTENT(INOUT) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(INOUT) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(INOUT) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(INOUT) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(INOUT) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(INOUT) :: AD                  !< AeroDyn data
   TYPE(AeroDisk_Data),      INTENT(INOUT) :: ADsk                !< AeroDisk data
   TYPE(ExtLoads_Data),      INTENT(INOUT) :: ExtLd               !< ExtLoads data
   TYPE(InflowWind_Data),    INTENT(INOUT) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(INOUT) :: ExtInfw             !< ExternalInflow data
   TYPE(SeaState_Data),      INTENT(INOUT) :: SeaSt               !< SeaState data
   TYPE(HydroDyn_Data),      INTENT(INOUT) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(INOUT) :: SD                  !< SubDyn data
   TYPE(SoilDyn_Data),       INTENT(INOUT) :: SlD                 !< SoilDyn data
   TYPE(ExtPtfm_Data),       INTENT(INOUT) :: ExtPtfm             !< ExtPtfm_MCKF data
   TYPE(MAP_Data),           INTENT(INOUT) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(INOUT) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(INOUT) :: MD                  !< Data for the MoorDyn module
   TYPE(OrcaFlex_Data),      INTENT(INOUT) :: Orca                !< OrcaFlex interface data

   TYPE(IceFloe_Data),       INTENT(INOUT) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(INOUT) :: IceD                !< All the IceDyn data used in time-step loop

   LOGICAL,                  INTENT(IN   ) :: CompAeroMaps        !< Determines if simplifications are made to produce aero maps (not time-marching)

   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   CHARACTER(*), OPTIONAL,   INTENT(IN   ) :: InFile              !< A CHARACTER string containing the name of the primary FAST input file (if not present, we'll get it from the command line)

   TYPE(FAST_ExternInitType), OPTIONAL, INTENT(IN) :: ExternInitData !< Initialization input data from an external source (Simulink)

   ! local variables
   CHARACTER(1024)                         :: InputFile           !< A CHARACTER string containing the name of the primary FAST input file
   TYPE(FAST_InitData)                     :: Init                !< Initialization data for all modules


   REAL(ReKi)                              :: AirDens             ! air density for initialization/normalization of ExternalInflow data
   REAL(DbKi)                              :: dt_module           ! temporary variable for module time step
   REAL(DbKi)                              :: dt_IceD             ! tmp dt variable to ensure IceDyn doesn't specify different dt values for different legs (IceDyn instances)
   REAL(DbKi)                              :: dt_BD               ! tmp dt variable to ensure BeamDyn doesn't specify different dt values for different instances
   INTEGER(IntKi)                          :: ErrStat2
   INTEGER(IntKi)                          :: iSrvD1                                  ! first rotor that has a ServoDyn instance
   INTEGER(IntKi)                          :: IceDim              ! dimension we're pre-allocating for number of IceDyn legs/instances
   INTEGER(IntKi)                          :: i, j                ! generic loop counters
   INTEGER(IntKi)                          :: iRot                ! rotor index
   INTEGER(IntKi)                          :: k                   ! blade loop counter
   INTEGER(IntKi)                          :: InputAryLB          ! Input array lower bound
   INTEGER(IntKi)                          :: InputAryUB          ! Input array upper bound
   INTEGER(IntKi)                          :: StateAryLB          ! States array lower bound
   INTEGER(IntKi)                          :: StateAryUB          ! States array upper bound
   logical                                 :: CallStart

   REAL(R8Ki)                              :: theta(3)            ! angles for hub orientation matrix for aeromaps

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_InitializeAll'
   CHARACTER(ErrMsgLen)                    :: ErrMsg2


   !..........
   ErrStat = ErrID_None
   ErrMsg  = ""

   p_FAST%CompAeroMaps = CompAeroMaps

   m_FAST%ModulesInitialized = .false.                                  ! set once every module instance has been initialized
   y_FAST%UnSum = -1                                                    ! set the summary file unit to -1 to indicate it's not open
   y_FAST%UnOu  = -1                                                    ! set the text output file unit to -1 to indicate it's not open
   y_FAST%UnGra = -1                                                    ! set the binary graphics output file unit to -1 to indicate it's not open

   p_FAST%WrVTK = VTK_Unknown                                           ! set this so that we can potentially output VTK information on initialization error
   p_FAST%VTK_tWidth = 1                                                ! initialize in case of error before reading the full file
   p_FAST%n_VTKTime  = 1                                                ! initialize in case of error before reading the full file
   y_FAST%VTK_LastWaveIndx = 1                                          ! Start looking for wave data at the first index
   y_FAST%VTK_count = 0                                                 ! first VTK file has 0 as output
   y_FAST%n_Out = 0                                                     ! set the number of ouptut channels to 0 to indicate there's nothing to write to the binary file

      ! Get the current time
   CALL DATE_AND_TIME ( Values=m_FAST%StrtTime )                        ! Let's time the whole simulation
   CALL CPU_TIME ( m_FAST%UsrTime1 )                                    ! Initial time (this zeros the start time when used as a MATLAB function)
   m_FAST%UsrTime1 = MAX( 0.0_ReKi, m_FAST%UsrTime1 )                   ! CPU_TIME: If a meaningful time cannot be returned, a processor-dependent negative value is returned


   m_FAST%t_global        = t_initial - 20.                             ! initialize this to a number < t_initial for error message in ProgAbort
   p_FAST%TDesc           = ''
!   p_FAST%CheckHSSBrTrqC = .false.

   if (present(ExternInitData)) then
      CallStart = .not. ExternInitData%FarmIntegration
      if (ExternInitData%TurbIDforName >= 0) p_FAST%TDesc = 'T'//trim(num2lstr(ExternInitData%TurbIDforName))
   else
      CallStart = .true.
   end if


      ! Init NWTC_Library, display copyright and version information:
   if (CallStart) then
      AbortErrLev = ErrID_Fatal                                 ! Until we read otherwise from the FAST input file, we abort only on FATAL errors
      CALL FAST_ProgStart( FAST_Ver )
      p_FAST%WrSttsTime = .not. p_FAST%CompAeroMaps !.TRUE.
   else
      ! if we don't call the start data (e.g., from FAST.Farm), we won't override AbortErrLev either
      CALL DispNVD( FAST_Ver )
      p_FAST%WrSttsTime = .FALSE.
   end if

   IF (PRESENT(InFile)) THEN
      p_FAST%UseDWM = .FALSE.
      InputFile = InFile
   ELSE
      CALL GetInputFileName(InputFile,p_FAST%UseDWM,ErrStat2,ErrMsg2)
      if (Failed()) return
   END IF

   ! ... Open and read input files ...
   ! also, set applicable farm parameters and turbine reference position also for graphics output
   if (PRESENT(ExternInitData)) then
      p_FAST%FarmIntegration = ExternInitData%FarmIntegration
      p_FAST%TurbinePos = ExternInitData%TurbinePos
      p_FAST%WaveFieldMod = ExternInitData%WaveFieldMod

      if (ExternInitData%FarmIntegration) then ! we're integrating with FAST.Farm
         CALL FAST_Init( p_FAST, m_FAST, y_FAST, t_initial, InputFile, ErrStat2, ErrMsg2, ExternInitData%TMax, OverrideAbortLev=.false., RootName=ExternInitData%RootName )
      else
         CALL FAST_Init( p_FAST, m_FAST, y_FAST, t_initial, InputFile, ErrStat2, ErrMsg2, ExternInitData%TMax, ExternInitData%TurbIDforName, DTdriver=ExternInitData%DTdriver )  ! We have the name of the input file and the simulation length from somewhere else (e.g. Simulink)
      end if
      if (Failed()) return

   else
      p_FAST%TurbinePos = 0.0_ReKi
      p_FAST%WaveFieldMod = 0
      CALL FAST_Init( p_FAST, m_FAST, y_FAST, t_initial, InputFile, ErrStat2, ErrMsg2 )                       ! We have the name of the input file from somewhere else (e.g. Simulink)
      if (Failed()) return
   end if

   ! Allocate array to hold number of blades per rotor
   call AllocAry(p_FAST%RotNumBld, p_FAST%NRotors, "p_FAST%RotNumBld", ErrStat2, ErrMsg2); if (Failed()) return
   ! Flag for each rotor: it has a ServoDyn instance
   call AllocAry(p_FAST%RotSrvD, p_FAST%NRotors, "p_FAST%RotSrvD", ErrStat2, ErrMsg2); if (Failed()) return
   p_FAST%RotSrvD = .false.

   !----------------------------------------------------------------------------
   ! Module data arrays
   !----------------------------------------------------------------------------

   ! The module data input arrays store the inputs structures used for data 
   ! interpolation/extrapolation, those used for linearization, and
   ! those used as backups for the CFD interface outer loop iteration. Each
   ! input structure is at an index in a single array to facilitate copying
   ! the data with the FAST_CopyInput routine in FAST_Funcs. The upper bound
   ! is based on the interpolation order which stores order + 1 indices. The
   ! linearization and backup inputs are stored at negative indices with the 
   ! lower bound calculated as interpolation order + 2 + number of
   ! linearization times. For example, to backup all of the input history for
   ! a CFD step, one would copy indices (1,InterpOrder+1) to (-1,-InterpOrder-1).
   ! Index 0 (INPUT_TEMP) is used for temporary data storage and replaces `u` 
   ! in the previous code. Index 1 (INPUT_CURR) holds the current input used
   ! in the majority of the glue code. Index -(InterpOrder + 2) holds the copy
   ! of the inputs extrapolated to the next time step, which the solver saves
   ! at the start of a step so it can restart the step after a convergence
   ! failure (FAST_InputIndexSaved). When performing linearization, the input
   ! is copied from INPUT_CURR to the negative of (LinTime index + InterpOrder + 2)
   ! (FAST_InputIndexLin).
   !
   ! To summarize, the memory layout looks like the following:
   ! [NLinTime][1(saved)][InterpOrder + 1][0(INPUT_TEMP)][InterpOrder+1(INPUT_CURR, INPUT_PREV, ...)]

   ! Input array upper bound is interpolation order plus 1
   InputAryUB = p_FAST%InterpOrder + 1

   ! Input array lower bound is negative (sum of linearization times, upper bound,
   ! and one for the saved extrapolated inputs)
   InputAryLB = -(InputAryUB + 1 + max(p_FAST%NLinTimes, 2))

   ! Module state data is handled in a similar fashion except linearization
   ! data is stored after the four defined state times: STATE_CURR, STATE_PRED, 
   ! STATE_SAVED_CURR, and STATE_SAVED_PRED. At least two linearization states
   ! are saved so CalcSteady can use a minimum of 2 points for determining
   ! if the system has reached a steady state.

   ! Module data state arrays include data at linearization times after saved states
   StateAryLB = 1
   StateAryUB = NumStateTimes + max(p_FAST%NLinTimes, 2)

   !----------------------------------------------------------------------------
   ! Linearization
   !----------------------------------------------------------------------------

   y_FAST%Lin%WindSpeed = 0.0_ReKi

   !----------------------------------------------------------------------------
   ! Initialize ElastoDyn/SED (must be done first)
   !----------------------------------------------------------------------------

   select case (p_FAST%InputFormat)   ! module initialization by the format of the primary input file

   case (InputFormat_FreeForm)
      ! Free-form input file: module instances in the order given by the connection table
      call FlexTopo_InitModules()
      if (ErrStat >= AbortErrLev) return

   case (InputFormat_Standard)
      ! Standard input file: the modules selected by the module switches, in a fixed order. This branch runs down to
      ! the "case default" of this select construct; its code keeps the indentation it had before.

   select case (p_FAST%CompElast)

   case (Module_SED) ! Simplified-ElastoDyn

      allocate(SED%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("SED%Input")) return
      allocate(SED%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%InputTimes")) return
      allocate(SED%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%x")) return
      allocate(SED%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%xd")) return
      allocate(SED%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%z")) return
      allocate(SED%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%OtherSt")) return
 
      Init%InData_SED%Linearize = p_FAST%Linearize
      Init%InData_SED%InputFile = p_FAST%EDFile(1)
      Init%InData_SED%RootName  = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SED))
      Init%InData_SED%MirrorRotor = p_FAST%MirrorRotor(1)
   
      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL SED_Init( Init%InData_SED, SED%Input(1), SED%p, SED%x(STATE_CURR), SED%xd(STATE_CURR), SED%z(STATE_CURR), SED%OtherSt(STATE_CURR), &
                     SED%y, SED%m, dt_module, Init%OutData_SED, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! Add module to array of modules, return if errors occurred
      CALL MV_AddModule(m_Glue%ModData, Module_SED, 'SED', 1, dt_module, p_FAST%DT, &
                        Init%OutData_SED%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=1)
      if (Failed()) return
        
      ! Save number of blades
      p_FAST%RotNumBld(1) = Init%OutData_SED%NumBl

   case (Module_RD) ! RigidDyn

      allocate(RD%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("RD%Input")) return
      allocate(RD%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%InputTimes")) return
      allocate(RD%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%x")) return
      allocate(RD%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%xd")) return
      allocate(RD%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%z")) return
      allocate(RD%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%OtherSt")) return

      Init%InData_RD%InputFile    = p_FAST%EDFile(1)
      Init%InData_RD%RootName     = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_RD))
      Init%InData_RD%UseInputFile = .true.
      Init%InData_RD%Gravity      = p_FAST%Gravity
      Init%InData_RD%Linearize    = p_FAST%Linearize
      Init%InData_RD%TightCoupled = p_FAST%ModCoupling /= LooseCoupling

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL RD_Init( Init%InData_RD, RD%Input(1), RD%p, RD%x(STATE_CURR), RD%xd(STATE_CURR), RD%z(STATE_CURR), RD%OtherSt(STATE_CURR), &
                    RD%y, RD%m, dt_module, Init%OutData_RD, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! RigidDyn ports: port 1 exchanges motion and loads with HydroDyn and port 2 with MoorDyn. A port whose module is
      ! disabled, or that has no module assigned yet, would get no loads; an enabled module without its port exchanges
      ! no loads with RigidDyn
      if (RD%p%NPort >= RD_Port_HD .and. p_FAST%CompHydro /= Module_HD) &
         call SetErrStat(ErrID_Fatal, 'RigidDyn port '//trim(Num2LStr(RD_Port_HD))//' couples to HydroDyn, but CompHydro = 0.', &
                         ErrStat, ErrMsg, RoutineName)
      if (RD%p%NPort >= RD_Port_MD .and. p_FAST%CompMooring /= Module_MD) &
         call SetErrStat(ErrID_Fatal, 'RigidDyn port '//trim(Num2LStr(RD_Port_MD))//' couples to MoorDyn, but CompMooring /= 3.', &
                         ErrStat, ErrMsg, RoutineName)
      if (RD%p%NPort > max(RD_Port_HD, RD_Port_MD)) &
         call SetErrStat(ErrID_Fatal, 'RigidDyn has '//trim(Num2LStr(RD%p%NPort))//' ports. Port '//trim(Num2LStr(RD_Port_HD))// &
                         ' couples to HydroDyn and port '//trim(Num2LStr(RD_Port_MD))//' to MoorDyn; no module is '// &
                         'assigned to further ports yet.', ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return
      ! (written to screen: warnings returned from FAST_InitializeAll are overwritten by FAST_InitMappings)
      if (RD%p%NPort < RD_Port_HD .and. p_FAST%CompHydro == Module_HD) &
         call WrScr(' Warning: HydroDyn is enabled, but RigidDyn has no port '//trim(Num2LStr(RD_Port_HD))//' to couple to it.')
      if (RD%p%NPort < RD_Port_MD .and. p_FAST%CompMooring == Module_MD) &
         call WrScr(' Warning: MoorDyn is enabled, but RigidDyn has no port '//trim(Num2LStr(RD_Port_MD))//' to couple to it.')

      ! Add module to array of modules, return if errors occurred
      CALL MV_AddModule(m_Glue%ModData, Module_RD, 'RD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_RD%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=1)
      if (Failed()) return

      ! Initial pose of the body driving the HydroDyn PRP (surge, sway, heave, and ZYX Euler angles), for HD and MD
      ! initialization. The PRP is at the origin and maps to the nearest point of the HydroDyn port, so that body is the
      ! one owning the port point nearest the origin
      p_FAST%PlatformPosInit = 0.0_DbKi
      if (RD%p%NPort >= RD_Port_HD) then
         associate (Port => RD%p%Port(RD_Port_HD), Pos => RD%y%PortMotion(RD_Port_HD)%Position)
            ! The distance is computed as the mesh mapping does (CreateMapping_NearestNeighbor), so that both pick the same point
            p_FAST%PlatformPosInit = Init%OutData_RD%BodyInitPose(:, RD%p%PortPt(Port%iPt( &
                                     minloc(sqrt(Pos(1,:)**2 + Pos(2,:)**2 + Pos(3,:)**2), dim=1)))%iBody)
         end associate
      end if

   case (Module_ED, Module_BD) ! ElastoDyn
      
      ! Allocate module data arrays
      allocate(ED%Input       (InputAryLB:InputAryUB, p_FAST%NRotors), stat=ErrStat2); if (FailedAlloc("ED%Input")) return
      allocate(ED%InputTimes  (InputAryUB, p_FAST%NRotors           ), stat=ErrStat2); if (FailedAlloc("ED%InputTimes")) return
      allocate(ED%x           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%x")) return
      allocate(ED%xd          (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%xd")) return
      allocate(ED%z           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%z")) return
      allocate(ED%OtherSt     (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%OtherSt")) return
      allocate(ED%p           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%p")) return
      allocate(ED%y           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%y")) return
      allocate(ED%m           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%m")) return
      allocate(Init%OutData_ED(p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_ED")) return

      ! Loop through rotors in turbine
      do iRot = 1, p_FAST%NRotors
   
         ! Set initialization input
         Init%InData_ED%Linearize      = p_FAST%Linearize
         Init%InData_ED%CompAeroMaps   = p_FAST%CompAeroMaps
         Init%InData_ED%RotSpeed       = p_FAST%RotSpeedInit
         Init%InData_ED%InputFile      = p_FAST%EDFile(iRot)
      
         Init%InData_ED%RootName       = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_ED))
         ! With several rotors, each ElastoDyn instance writes its own files (<RootName>.ED<rotor>.sum, ...)
         if (p_FAST%NRotors > 1) Init%InData_ED%RootName = TRIM(Init%InData_ED%RootName)//TRIM(Num2LStr(iRot))
         Init%InData_ED%CompElast      = p_FAST%CompElast == Module_ED
         Init%InData_ED%Gravity        = p_FAST%Gravity
         Init%InData_ED%MHK            = p_FAST%MHK
         Init%InData_ED%WtrDpth        = p_FAST%WtrDpth
         Init%InData_ED%MirrorRotor    = p_FAST%MirrorRotor(iRot)
      
         ! Call module initialization routine
         dt_module = p_FAST%DT
         CALL ED_Init(Init%InData_ED, ED%Input(INPUT_CURR, iRot), ED%p(iRot), ED%x(iRot, STATE_CURR), &
                     ED%xd(iRot, STATE_CURR), ED%z(iRot, STATE_CURR), ED%OtherSt(iRot, STATE_CURR), &
                     ED%y(iRot), ED%m(iRot), dt_module, Init%OutData_ED(iRot), ErrStat2, ErrMsg2)
         if (Failed()) return
      
         ! Add module to array of modules, return if errors occurred
         CALL MV_AddModule(m_Glue%ModData, Module_ED, 'ED', iRot, dt_module, p_FAST%DT, &
                           Init%OutData_ED(iRot)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=iRot)
         if (Failed()) return

         ! Save number of blades for this rotor
         p_FAST%RotNumBld(iRot) = Init%OutData_ED(iRot)%NumBl

         ! Save the GearBox index
         p_FAST%GearBox_index = Init%OutData_ED(iRot)%GearBox_index

         ! Assign the initial positions for use by MoorDyn initialization
         p_FAST%PlatformPosInit = Init%OutData_ED(iRot)%PlatformPos
      
         ! If steady state calculation is enabled
         if (p_FAST%CalcSteady) then
            if (EqualRealNos(Init%OutData_ED(iRot)%RotSpeed, 0.0_ReKi)) then
               p_FAST%TrimCase = TrimCase_none
               p_FAST%NLinTimes = 1
               p_FAST%LinInterpOrder = 0 ! constant values
            elseif ( Init%OutData_ED(iRot)%isFixed_GenDOF ) then
               p_FAST%TrimCase = TrimCase_none
            end if
         end if
      end do

   end select ! SED/ED


   !----------------------------------------------------------------------------
   ! Initialize BeamDyn
   !----------------------------------------------------------------------------

   if (p_FAST%CompElast == Module_BD) then
      if (p_FAST%CompAeroMaps) then
         p_FAST%NumBD = 1                                   ! initialize number of BeamDyn instances = 1 blade for aero maps
      else
         p_FAST%NumBD = sum(Init%OutData_ED%NumBl)          ! initialize number of BeamDyn instances = number of blades
      end if
      ! Allocate array to map BeamDyn instance number to rotor number
      call AllocAry(p_FAST%BDRotMap, p_FAST%NumBD, "BDRotMap", ErrStat2, ErrMsg2); if (Failed()) return
      call AllocAry(p_FAST%BDBldMap, p_FAST%NumBD, "BDBldMap", ErrStat2, ErrMsg2); if (Failed()) return
      call AllocAry(p_FAST%BDRootFixed, p_FAST%NumBD, "BDRootFixed", ErrStat2, ErrMsg2); if (Failed()) return
      p_FAST%BDRootFixed = .false.   ! the root of every blade is connected to ElastoDyn
   else
      p_FAST%NumBD = 0
   end if

   ! Allocate module data arrays
   allocate(BD%Input        (InputAryLB:InputAryUB, p_FAST%NumBD), stat=ErrStat2); if (FailedAlloc("BD%Input")) return
   allocate(BD%InputTimes   (InputAryUB,            p_FAST%NumBD), stat=ErrStat2); if (FailedAlloc("BD%InputTimes")) return
   allocate(BD%x            (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%x")) return
   allocate(BD%xd           (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%xd")) return
   allocate(BD%z            (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%z")) return
   allocate(BD%OtherSt      (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%OtherSt")) return
   allocate(BD%p            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%p")) return
   allocate(BD%y            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%y")) return
   allocate(BD%m            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%m")) return
   allocate(Init%OutData_BD (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_BD")) return

   if (p_FAST%CompElast == Module_BD) then

      ! Set initialization input
      Init%InData_BD%DynamicSolve   = .TRUE.                                    ! FAST can only couple to BeamDyn when dynamic solve is used.
      Init%InData_BD%Linearize      = p_FAST%Linearize
      Init%InData_BD%CompAeroMaps   = p_FAST%CompAeroMaps
      Init%InData_BD%gravity        = [0.0_ReKi, 0.0_ReKi, -p_FAST%Gravity]     ! "Gravitational acceleration" m/s^2


      p_FAST%BD_OutputSibling = .true.

      j = 0
      do iRot = 1, p_FAST%NRotors

         ! Blade number in rotor
         DO k = 1, p_FAST%RotNumBld(iRot)
            j = j + 1                     ! BeamDyn instance number
            p_FAST%BDRotMap(j) = iRot     ! Set this rotor number for this instance
            p_FAST%BDBldMap(j) = k        ! Set this blade number for this instance

            Init%InData_BD%RootName     = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_BD))&
               &//'.R'//TRIM(Num2LStr(iRot))//'.B'//TRIM(Num2LStr(k))
            Init%InData_BD%InputFile    = p_FAST%BDBldFile(k, iRot)
            Init%InData_BD%MirrorRotor  = p_FAST%MirrorRotor(iRot)
            Init%InData_BD%GlbPos       = ED%y(iRot)%BladeRootMotion(k)%Position(:,1)          ! {:}    - - "Initial Position Vector of the local blade coordinate system"
            Init%InData_BD%GlbRot       = ED%y(iRot)%BladeRootMotion(k)%RefOrientation(:,:,1)  ! {:}{:} - - "Initial direction cosine matrix of the local blade coordinate system"

            ! These outputs are set in ElastoDyn only when BeamDyn is used:
            Init%InData_BD%RootDisp     = ED%y(iRot)%BladeRootMotion(k)%TranslationDisp(:,1)   ! {:}    - - "Initial root displacement"
            Init%InData_BD%RootOri      = ED%y(iRot)%BladeRootMotion(k)%Orientation(:,:,1)     ! {:}{:} - - "Initial root orientation"
            Init%InData_BD%RootVel(1:3) = ED%y(iRot)%BladeRootMotion(k)%TranslationVel(:,1)    ! {:}    - - "Initial root velocities and angular velocities"
            Init%InData_BD%RootVel(4:6) = ED%y(iRot)%BladeRootMotion(k)%RotationVel(:,1)       ! {:}    - - "Initial root velocities and angular velocities"

            ! Call module initialization routine
            dt_module = p_FAST%DT
            CALL BD_Init(Init%InData_BD, BD%Input(INPUT_CURR,j), BD%p(j), BD%x(j,STATE_CURR), BD%xd(j,STATE_CURR), BD%z(j,STATE_CURR), &
                        BD%OtherSt(j,STATE_CURR), BD%y(j), BD%m(j), dt_module, Init%OutData_BD(j), ErrStat2, ErrMsg2)
            if (Failed()) return

            ! We're going to do fewer computations if the BD input and output meshes that couple to AD are siblings (but it needs to be true for all instances):
            if (BD%p(j)%BldMotionNodeLoc /= BD_MESH_QP) p_FAST%BD_OutputSibling = .false.
            if (p_FAST%CompAeroMaps .and. BD%p(j)%BldMotionNodeLoc /= BD_MESH_FE) call SetErrStat(ErrID_Fatal, "BeamDyn aero maps must have outputs at FE nodes.", ErrStat, ErrMsg, RoutineName)

            ! Add module instance to array of modules, return on failure
            CALL MV_AddModule(m_Glue%ModData, Module_BD, 'BD', j, dt_module, &
                              p_FAST%DT, Init%OutData_BD(j)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=iRot)
            if (Failed()) return
            
         END DO
      end do
   END IF

   !----------------------------------------------------------------------------
   ! Initialize InflowWind
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(IfW%Input      (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("IfW%Input")) return
   allocate(IfW%InputTimes (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%InputTimes")) return
   allocate(IfW%x          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%x")) return
   allocate(IfW%xd         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%xd")) return
   allocate(IfW%z          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%z")) return
   allocate(IfW%OtherSt    (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%OtherSt")) return

   select case(p_FAST%CompInflow)
   case (Module_IfW)

      Init%InData_IfW%Linearize              = p_FAST%Linearize
      Init%InData_IfW%InputFileName          = p_FAST%InflowFile
      Init%InData_IfW%RootName               = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IfW))
      Init%InData_IfW%FilePassingMethod      = 0_IntKi               ! IfW will read input file
      Init%InData_IfW%FixedWindFileRootName  = .FALSE.
      Init%InData_IfW%OutputAccel            = p_FAST%MHK /= MHK_None
      Init%InData_IfW%MHK                    = p_FAST%MHK
      Init%InData_IfW%WtrDpth                = p_FAST%WtrDpth
      
      Init%InData_IfW%NumWindPoints          = 0
      IF (p_FAST%CompServo == Module_SrvD) THEN
         Init%InData_IfW%NumWindPoints = Init%InData_IfW%NumWindPoints + 1
      END IF

      ! lidar
      ! TODO: Expand IfW to support multiple hubs
      Init%InData_IfW%LidarEnabled                 = .true.          ! Lidar allowed with OF, but not FF
      select case (p_FAST%CompElast)
      case (Module_SED)
         Init%InData_IfW%HubPosition = SED%y%HubPtMotion%Position(:,1)
         Init%InData_IfW%RadAvg = Init%OutData_SED%BladeLength
      case (Module_ED)
         Init%InData_IfW%HubPosition = ED%y(1)%HubPtMotion%Position(:,1)
         Init%InData_IfW%RadAvg = Init%OutData_ED(1)%BladeLength
      case (Module_BD)
         Init%InData_IfW%HubPosition = ED%y(1)%HubPtMotion%Position(:,1)
         Init%InData_IfW%RadAvg = 0.0_ReKi
         do k = 1, p_FAST%NumBD
            Init%InData_IfW%RadAvg = Init%InData_IfW%RadAvg + TwoNorm(BD%y(k)%BldMotion%Position(:,1) - BD%y(k)%BldMotion%Position(:,BD%y(k)%BldMotion%Nnodes))
         end do
         Init%InData_IfW%RadAvg = Init%InData_IfW%RadAvg / p_FAST%NumBD
      case (Module_RD)
         ! No rotor: no hub for the lidar
         Init%InData_IfW%LidarEnabled = .false.
         Init%InData_IfW%HubPosition = 0.0_ReKi
      end select

      ! MHK: shift hub position from MSL frame to seabed frame for InflowWind
      if (p_FAST%MHK /= MHK_None) then
         Init%InData_IfW%HubPosition(3) = Init%InData_IfW%HubPosition(3) + p_FAST%WtrDpth
      end if

      IF (PRESENT(ExternInitData)) THEN
         Init%InData_IfW%Use4Dext = ExternInitData%FarmIntegration

         if (Init%InData_IfW%Use4Dext) then
            Init%InData_IfW%FDext%n      = ExternInitData%windGrid_n
            Init%InData_IfW%FDext%delta  = ExternInitData%windGrid_delta
            Init%InData_IfW%FDext%pZero  = ExternInitData%windGrid_pZero
            Init%InData_IfW%FDext%Vel   => ExternInitData%windGrid_data
         end if
      ELSE
         Init%InData_IfW%Use4Dext        = .false.
      END IF

      ! OLAF might be used in AD, in which case we need to allow out of bounds for some calcs. To do that
      ! the average values for the entire wind profile must be calculated and stored (we don't know if OLAF
      ! is used until after AD_Init below).
      if (p_FAST%CompAero == Module_AD) then
         Init%InData_IfW%BoxExceedAllow = .true.
      endif

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL InflowWind_Init(Init%InData_IfW, IfW%Input(1), IfW%p, IfW%x(STATE_CURR), IfW%xd(STATE_CURR), IfW%z(STATE_CURR),  &
                           IfW%OtherSt(STATE_CURR), IfW%y, IfW%m, dt_module, Init%OutData_IfW, ErrStat2, ErrMsg2)
      if (Failed()) return


      y_FAST%Lin%WindSpeed = Init%OutData_IfW%WindFileInfo%MWS

      ! Add module to list of modules, return on error
      CALL MV_AddModule(m_Glue%ModData, Module_IfW, 'IfW', 1, dt_module, p_FAST%DT, &
                        Init%OutData_IfW%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   case (Module_ExtInfw)
      ! ExtInfw requires initialization of AD first, so nothing executed here
   case default
      Init%OutData_IfW%WindFileInfo%MWS = 0.0_ReKi

   end select   ! CompInflow

   !----------------------------------------------------------------------------
   ! Initialize SeaStates
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(SeaSt%Input      (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("SeaSt%Input")) return
   allocate(SeaSt%InputTimes (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%InputTimes")) return
   allocate(SeaSt%x          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%x")) return
   allocate(SeaSt%xd         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%xd")) return
   allocate(SeaSt%z          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%z")) return
   allocate(SeaSt%OtherSt    (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%OtherSt")) return

   if ( p_FAST%CompSeaSt == Module_SeaSt ) then

      Init%InData_SeaSt%TMax          = p_FAST%TMax
      Init%InData_SeaSt%Gravity       = p_FAST%Gravity
      Init%InData_SeaSt%defWtrDens    = p_FAST%WtrDens
      Init%InData_SeaSt%defWtrDpth    = p_FAST%WtrDpth
      Init%InData_SeaSt%defMSL2SWL    = p_FAST%MSL2SWL
      Init%InData_SeaSt%MHK           = p_FAST%MHK
      Init%InData_SeaSt%UseInputFile  = .TRUE.
      Init%InData_SeaSt%Linearize     = p_FAST%Linearize
      Init%InData_SeaSt%hasIce        = p_FAST%CompIce /= Module_None
      Init%InData_SeaSt%InputFile     = p_FAST%SeaStFile
      Init%InData_SeaSt%OutRootName   = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SeaSt))
      Init%InData_SeaSt%WaveTimeShift = 0.0_DbKi         ! for phase shifting wave field in time (positive value only)

      ! these values support wave field handling
      Init%InData_SeaSt%WaveFieldMod  = p_FAST%WaveFieldMod
      Init%InData_SeaSt%PtfmLocationX = p_FAST%TurbinePos(1)
      Init%InData_SeaSt%PtfmLocationY = p_FAST%TurbinePos(2)

      
      IF ( p_FAST%MHK /= MHK_None .AND. p_FAST%CompInflow == Module_IfW) THEN ! MHK turbine with dynamic current
         ! Simulating an MHK turbine; load dynamic current from IfW
         Init%InData_SeaSt%CurrField    => Init%OutData_IfW%FlowField
         Init%InData_SeaSt%hasCurrField =  .TRUE.
      ELSE
         Init%InData_SeaSt%hasCurrField =  .FALSE.
      END IF

         ! wave field visualization
      if (p_FAST%WrVTK == VTK_Animate .and. p_FAST%VTK_Type == VTK_Surf) Init%InData_SeaSt%SurfaceVis = .true.

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL SeaSt_Init(Init%InData_SeaSt, SeaSt%Input(1), SeaSt%p,  SeaSt%x(STATE_CURR), SeaSt%xd(STATE_CURR), SeaSt%z(STATE_CURR), &
                      SeaSt%OtherSt(STATE_CURR), SeaSt%y, SeaSt%m, dt_module, Init%OutData_SeaSt, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to array, return on error
      call MV_AddModule(m_Glue%ModData, Module_SeaSt, 'SEA', 1, dt_module, p_FAST%DT, &
                        Init%OutData_SeaSt%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

      if (allocated(Init%OutData_SeaSt%WaveElevVisGrid)) then
         p_FAST%VTK_surface%NWaveElevPts(1) = size(Init%OutData_SeaSt%WaveElevVisX)
         p_FAST%VTK_surface%NWaveElevPts(2) = size(Init%OutData_SeaSt%WaveElevVisY)
      else
         p_FAST%VTK_surface%NWaveElevPts(1) = 0
         p_FAST%VTK_surface%NWaveElevPts(2) = 0
      endif

   end if

   !----------------------------------------------------------------------------
   ! Initialize AeroDyn / ADsk
   !----------------------------------------------------------------------------

   select case (p_FAST%CompAero)

   case (Module_AD, Module_ExtLd)

      ! Allocate module data arrays
      allocate(AD%Input           (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("AD%Input")) return
      allocate(AD%InputTimes      (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%InputTimes")) return
      allocate(AD%x               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%x")) return
      allocate(AD%xd              (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%xd")) return
      allocate(AD%z               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%z")) return
      allocate(AD%OtherSt         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%OtherSt")) return

      ! Set pointers to InflowWind FlowField
      IF (p_FAST%CompInflow == Module_IfW) Init%InData_AD%FlowField => Init%OutData_IfW%FlowField

      ! Allocate input data for NRotors
      allocate(Init%InData_AD%rotors(p_FAST%NRotors), stat=ErrStat2); 
      if (FailedAlloc("AD%Init%InData_AD%rotors("//Num2LStr(p_FAST%NRotors)//")")) return

      ! Loop through rotors
      do iRot = 1, p_FAST%NRotors

         ! Set number of blades in this rotor
         Init%InData_AD%rotors(iRot)%NumBlades  = p_FAST%RotNumBld(iRot)

         ! set initialization data for AD
         call AllocAry( Init%InData_AD%rotors(iRot)%BladeRootPosition,      3, Init%InData_AD%rotors(iRot)%NumBlades, 'Init%InData_AD%rotors(iRot)%BladeRootPosition', errStat2, ErrMsg2)
         if (Failed()) return

         call AllocAry( Init%InData_AD%rotors(iRot)%BladeRootOrientation,3, 3, Init%InData_AD%rotors(iRot)%NumBlades, 'Init%InData_AD%rotors(iRot)%BladeRootOrientation', errStat2, ErrMsg2)
         if (Failed()) return

         Init%InData_AD%Gravity            = p_FAST%Gravity
         Init%InData_AD%Linearize          = p_FAST%Linearize
         Init%InData_AD%CompAeroMaps       = p_FAST%CompAeroMaps
         Init%InData_AD%rotors(iRot)%RotSpeed = p_FAST%RotSpeedInit ! used only for aeromaps
         Init%InData_AD%rotors(iRot)%MirrorRotor = p_FAST%MirrorRotor(iRot)
         Init%InData_AD%InputFile          = p_FAST%AeroFile
         Init%InData_AD%RootName           = p_FAST%OutFileRoot
         Init%InData_AD%MHK                = p_FAST%MHK
         Init%InData_AD%CompSeaSt          = p_FAST%CompSeaSt /= Module_None
         if ( p_FAST%MHK == MHK_None ) then
            Init%InData_AD%defFldDens      = p_FAST%AirDens
         else
            Init%InData_AD%defFldDens      = p_FAST%WtrDens
         end if
         Init%InData_AD%defKinVisc         = p_FAST%KinVisc
         Init%InData_AD%defSpdSound        = p_FAST%SpdSound
         Init%InData_AD%defPatm            = p_FAST%Patm
         Init%InData_AD%defPvap            = p_FAST%Pvap
         Init%InData_AD%WtrDpth            = p_FAST%WtrDpth
         Init%InData_AD%MSL2SWL            = p_FAST%MSL2SWL

         ! Copy hub, nacelle, and blade root position and orientation from SED or ED
         if (p_FAST%CompElast == Module_SED) then

            Init%InData_AD%rotors(iRot)%HubPosition        = SED%y%HubPtMotion%Position(:,1)
            Init%InData_AD%rotors(iRot)%HubOrientation     = SED%y%HubPtMotion%RefOrientation(:,:,1)
            Init%InData_AD%rotors(iRot)%NacellePosition    = SED%y%NacelleMotion%Position(:,1)
            Init%InData_AD%rotors(iRot)%NacelleOrientation = SED%y%NacelleMotion%RefOrientation(:,:,1)
            do k = 1, p_FAST%RotNumBld(iRot)
               Init%InData_AD%rotors(iRot)%BladeRootPosition(:,k)      = SED%y%BladeRootMotion(k)%Position(:,1)
               Init%InData_AD%rotors(iRot)%BladeRootOrientation(:,:,k) = SED%y%BladeRootMotion(k)%RefOrientation(:,:,1)
            end do

         elseif (p_FAST%CompElast == Module_ED .or. p_FAST%CompElast == Module_BD) then

            Init%InData_AD%rotors(iRot)%HubPosition        = ED%y(iRot)%HubPtMotion%Position(:,1)
            Init%InData_AD%rotors(iRot)%HubOrientation     = ED%y(iRot)%HubPtMotion%RefOrientation(:,:,1)
            Init%InData_AD%rotors(iRot)%NacellePosition    = ED%y(iRot)%NacelleMotion%Position(:,1)
            Init%InData_AD%rotors(iRot)%NacelleOrientation = ED%y(iRot)%NacelleMotion%RefOrientation(:,:,1)
            do k = 1, p_FAST%RotNumBld(iRot)
               Init%InData_AD%rotors(iRot)%BladeRootPosition(:,k)      = ED%y(iRot)%BladeRootMotion(k)%Position(:,1)
               Init%InData_AD%rotors(iRot)%BladeRootOrientation(:,:,k) = ED%y(iRot)%BladeRootMotion(k)%RefOrientation(:,:,1)
            end do

         endif

         ! Note: not passing tail fin position and orientation at init
         Init%InData_AD%rotors(iRot)%AeroProjMod  = -1  ! -1 means AeroDyn will decide based on BEM_Mod

      end do

      ! Call module initialization subroutine to initialize all rotors
      dt_module = p_FAST%DT
      CALL AD_Init(Init%InData_AD, AD%Input(INPUT_CURR), AD%p, AD%x(STATE_CURR), AD%xd(STATE_CURR), AD%z(STATE_CURR), &
                    AD%OtherSt(STATE_CURR), AD%y, AD%m, dt_module, Init%OutData_AD, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Loop through rotors and add module for each one
      do iRot = p_FAST%NRotors, 1, -1
         CALL MV_AddModule(m_Glue%ModData, Module_AD, 'AD', iRot, dt_module, p_FAST%DT, &
                           Init%OutData_AD%rotors(iRot)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=iRot)
         if (Failed()) return
      end do

      ! Set AD pointers to WaveField if MHK turbine and SeaState is enabled
      if (p_FAST%MHK /= MHK_None .AND. p_FAST%CompSeaSt == Module_SeaSt) AD%p%WaveField => Init%OutData_SeaSt%WaveField

      ! If Aero Map is enabled, copy hub orientation for each blade
      if (p_FAST%CompAeroMaps) then
         CALL AllocAry(m_Glue%AM%HubOrientation, 3, 3, Init%InData_AD%rotors(1)%NumBlades, 'Hub orientation matrix', ErrStat2, ErrMsg2)
         if (Failed()) return

         theta = 0.0_R8Ki
         do k=1,Init%InData_AD%rotors(1)%NumBlades
            theta(1) = TwoPi_R8 * (k-1) / Init%InData_AD%rotors(1)%NumBlades
            m_Glue%AM%HubOrientation(:,:,k) = EulerConstruct(theta)
         end do
      end if

      AirDens = Init%OutData_AD%rotors(1)%AirDens

   case (Module_ADsk)

      ! Allocate module data arrays
      allocate(ADsk%Input           (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("ADsk%Input")) return
      allocate(ADsk%InputTimes      (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%InputTimes")) return
      allocate(ADsk%x               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%x")) return
      allocate(ADsk%xd              (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%xd")) return
      allocate(ADsk%z               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%z")) return
      allocate(ADsk%OtherSt         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%OtherSt")) return

      Init%InData_ADsk%InputFile       = p_FAST%AeroFile
      Init%InData_ADsk%RootName        = p_FAST%OutFileRoot
      Init%InData_ADsk%MirrorRotor     = p_FAST%MirrorRotor(1)
      
      ! NOTE: cone angle is not included in the RotorRad calculation!!!
      if (p_FAST%CompElast == Module_SED) then
         Init%InData_ADsk%RotorRad        = Init%OutData_SED%HubRad + Init%OutData_SED%BladeLength
         Init%InData_ADsk%HubPosition     = SED%y%HubPtMotion%Position(:,1)
         Init%InData_ADsk%HubOrientation  = SED%y%HubPtMotion%RefOrientation(:,:,1)
      else
         Init%InData_ADsk%RotorRad        = Init%OutData_ED(1)%HubRad + Init%OutData_ED(1)%BladeLength
         Init%InData_ADsk%HubPosition     = ED%y(1)%HubPtMotion%Position(:,1)
         Init%InData_ADsk%HubOrientation  = ED%y(1)%HubPtMotion%RefOrientation(:,:,1)
      endif

      Init%InData_ADsk%defAirDens      = p_FAST%AirDens
      Init%InData_ADsk%Linearize       = p_FAST%Linearize   ! NOTE: This module cannot be linearized 
      Init%InData_ADsk%UseInputFile    = .true. 
      !Init%InData_ADsk%PassedFileData  =                   ! Passing filename instead of file contents
      IF (p_FAST%CompInflow == Module_IfW) Init%InData_ADsk%FlowField => Init%OutData_IfW%FlowField

      ! Initialize module
      dt_module = p_FAST%DT
      CALL ADsk_Init( Init%InData_ADsk, ADsk%Input(1), ADsk%p, ADsk%x(STATE_CURR), ADsk%xd(STATE_CURR), ADsk%z(STATE_CURR), &
                    ADsk%OtherSt(STATE_CURR), ADsk%y, ADsk%m, dt_module, Init%OutData_ADsk, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! Add module to array, return on error
      call MV_AddModule(m_Glue%ModData, Module_ADsk, 'ADsk', 1, dt_module, p_FAST%DT, &
                        Init%OutData_ADsk%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=1)
      if (Failed()) return

      ! AeroDisk may override the AirDens value.  Store this to inform other modules
      AirDens = Init%OutData_ADsk%AirDens

   end select ! CompAero

   !----------------------------------------------------------------------------
   ! External Loads
   !----------------------------------------------------------------------------

   IF ((p_FAST%CompAero == Module_ExtLd) .and. PRESENT(ExternInitData)) THEN

      ! Initialize module
      dt_module = p_FAST%DT
      CALL ExtLd_SetInitInput(Init%InData_ExtLd, Init%OutData_ED(1), ED%y(1), &
                              Init%OutData_BD, BD%y(:), Init%OutData_AD, p_FAST, &
                              ExternInitData, ErrStat2, ErrMsg2)
      CALL ExtLd_Init(Init%InData_ExtLd, ExtLd%u, ExtLd%xd(1), ExtLd%p, ExtLd%y, ExtLd%m, &
                      dt_module, Init%OutData_ExtLd, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to list of modules, return on error
      CALL MV_AddModule(m_Glue%ModData, Module_ExtLd, 'ExtLd', 1, dt_module, p_FAST%DT, &
                        Init%OutData_ExtLd%Vars, .false., ErrStat2, ErrMsg2, iRotor=1)
      if (Failed()) return

      ! ExtLd may override the AirDens value.  Store this to inform other modules
      AirDens = Init%OutData_ExtLd%AirDens

   END IF

   ! If no aero enabled, set air density to zero
   IF ((p_FAST%CompAero == Module_None) .or. (p_FAST%CompAero == Module_Unknown)) THEN
      AirDens = 0.0_ReKi
   ENDIF

   !----------------------------------------------------------------------------
   ! ExtInfw
   ! Ideally this would be initialized in the same logic as InflowWind above.  
   ! However, AD outputs are required
   !----------------------------------------------------------------------------
   IF ( p_FAST%CompInflow == Module_ExtInfw ) THEN

      IF ( PRESENT(ExternInitData) ) THEN
         Init%InData_ExtInfw%NumActForcePtsBlade = ExternInitData%NumActForcePtsBlade
         Init%InData_ExtInfw%NumActForcePtsTower = ExternInitData%NumActForcePtsTower
      ELSE
         CALL SetErrStat( ErrID_Fatal, 'ExternalInflow integration can be used only with external input data (not the stand-alone executable).', ErrStat, ErrMsg, RoutineName )
         CALL Cleanup()
         RETURN
      END IF
      ! get blade and tower info from AD.  Assumption made that all blades have same spanwise characteristics
      Init%InData_ExtInfw%BladeLength = Init%OutData_AD%rotors(1)%BladeProps(1)%BlSpn(Init%OutData_AD%rotors(1)%BladeProps(1)%NumBlNds)
      if (allocated(Init%OutData_AD%rotors(1)%TwrElev)) then
         Init%InData_ExtInfw%TowerHeight     = Init%OutData_AD%rotors(1)%TwrElev(SIZE(Init%OutData_AD%rotors(1)%TwrElev)) - Init%OutData_AD%rotors(1)%TwrElev(1)   ! TwrElev is based on ground or MSL.  Need flexible tower length and first node
         Init%InData_ExtInfw%TowerBaseHeight = Init%OutData_AD%rotors(1)%TwrElev(1)
         ALLOCATE(Init%InData_ExtInfw%StructTwrHNodes( SIZE(Init%OutData_AD%rotors(1)%TwrElev)),  STAT=ErrStat2)
         Init%InData_ExtInfw%StructTwrHNodes(:) = Init%OutData_AD%rotors(1)%TwrElev(:)
      else
         Init%InData_ExtInfw%TowerHeight     = 0.0_ReKi
         Init%InData_ExtInfw%TowerBaseHeight = 0.0_ReKi
      endif
      ALLOCATE(Init%InData_ExtInfw%StructBldRNodes(Init%OutData_AD%rotors(1)%BladeProps(1)%NumBlNds),  STAT=ErrStat2)
      Init%InData_ExtInfw%StructBldRNodes(:) = Init%OutData_AD%rotors(1)%BladeProps(1)%BlSpn(:)
      IF (ErrStat2 /= 0) THEN
         CALL SetErrStat(ErrID_Fatal,"Error allocating ExtInfw%InitInput.",ErrStat,ErrMsg,RoutineName)
         CALL Cleanup()
         RETURN
      END IF

      ! Set node clustering type
      Init%InData_ExtInfw%NodeClusterType = ExternInitData%NodeClusterType
      
      ! Set up the data structures for integration with ExternalInflow
      CALL Init_ExtInfw(Init%InData_ExtInfw, p_FAST, AirDens, AD%Input(1), Init%OutData_AD, AD%y, ExtInfw, Init%OutData_ExtInfw, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to list of modules, return on error
      CALL MV_AddModule(m_Glue%ModData, Module_ExtInfw, 'ExtInfw', 1, p_FAST%DT, p_FAST%DT, &
                        Init%OutData_ExtInfw%Vars, .false., ErrStat2, ErrMsg2)
      if (Failed()) return

      !bjj: fix me!!! to do
      Init%OutData_IfW%WindFileInfo%MWS = 0.0_ReKi

      ! Set pointer to flowfield -- I would prefer that we did this through the AD_Init, but AD_InitOut results are required for ExtInfw_Init
      IF (p_FAST%CompAero == Module_AD) AD%p%FlowField => Init%OutData_ExtInfw%FlowField
   endif

   !----------------------------------------------------------------------------
   ! CompSoil (SoilDyn)
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(SlD%Input           (InputAryLB:InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("SlD%Input")) return
   allocate(SlD%InputTimes      (InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("SlD%InputTimes")) return
   allocate(SlD%x               (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%x")) return
   allocate(SlD%xd              (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%xd")) return
   allocate(SlD%z               (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%z")) return
   allocate(SlD%OtherSt         (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%OtherSt")) return
   allocate(SlD%p               (1), stat=ErrStat2); if (FailedAlloc("SlD%p")) return
   allocate(SlD%y               (1), stat=ErrStat2); if (FailedAlloc("SlD%y")) return
   allocate(SlD%m               (1), stat=ErrStat2); if (FailedAlloc("SlD%m")) return
   allocate(Init%OutData_SlD(1), stat=ErrStat2); if (FailedAlloc("Init%OutData_SlD")) return

   select case (p_FAST%CompSoil)

   ! SoilDyn
   case (Module_SlD)

      ! SoilDyn requires SubDyn
      if (p_FAST%CompSub /= Module_SD) then
         call SetErrStat(ErrID_Fatal, "SoilDyn requires SubDyn (CompSub = 1)", ErrStat, ErrMsg, RoutineName)
         return
      end if

      ! Initialization input
      Init%InData_SlD%InputFile = p_FAST%SoilFile
      Init%InData_SlD%RootName = p_FAST%OutFileRoot
      Init%InData_SlD%WtrDpth = p_FAST%WtrDpth

      ! Initialize SoilDyn
      dt_module = p_FAST%DT
      CALL SlD_Init(Init%InData_SlD, SlD%Input(1, 1), SlD%p(1), &
                    SlD%x(1, STATE_CURR), SlD%xd(1, STATE_CURR), &
                    SlD%z(1, STATE_CURR), SlD%OtherSt(1, STATE_CURR), &
                    SlD%y(1), SlD%m(1), dt_module, Init%OutData_SlD(1), ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Pass nonlinear flag to SubDyn: true only when REDWIN DLL is active (CalcOption=3)
      Init%InData_SD%SlDNonLinear = SlD%p(1)%UseREDWINinterface ! REDWIN DLL returning nonlinear soil reaction forces

      ! Add module to list of modules, return on error
      CALL MV_AddModule(m_Glue%ModData, Module_SlD, 'SlD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_SlD(1)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   end select

   !----------------------------------------------------------------------------
   ! CompSub (SubDyn or ExtPtfm)
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(SD%Input           (InputAryLB:InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("SD%Input")) return
   allocate(SD%InputTimes      (InputAryUB, 1           ), stat=ErrStat2); if (FailedAlloc("SD%InputTimes")) return
   allocate(SD%x               (1, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SD%x")) return
   allocate(SD%xd              (1, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SD%xd")) return
   allocate(SD%z               (1, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SD%z")) return
   allocate(SD%OtherSt         (1, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SD%OtherSt")) return
   allocate(SD%p               (1                       ), stat=ErrStat2); if (FailedAlloc("SD%p")) return
   allocate(SD%y               (1                       ), stat=ErrStat2); if (FailedAlloc("SD%y")) return
   allocate(SD%m               (1                       ), stat=ErrStat2); if (FailedAlloc("SD%m")) return
   allocate(Init%OutData_SD    (1                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_SD")) return

   ! Allocate module data arrays
   allocate(ExtPtfm%Input      (InputAryLB:InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("ExtPtfm%Input")) return
   allocate(ExtPtfm%InputTimes (InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("ExtPtfm%InputTimes")) return
   allocate(ExtPtfm%x          (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%x")) return
   allocate(ExtPtfm%xd         (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%xd")) return
   allocate(ExtPtfm%z          (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%z")) return
   allocate(ExtPtfm%OtherSt    (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%OtherSt")) return
   allocate(ExtPtfm%p          (1), stat=ErrStat2); if (FailedAlloc("ExtPtfm%p")) return
   allocate(ExtPtfm%y          (1), stat=ErrStat2); if (FailedAlloc("ExtPtfm%y")) return
   allocate(ExtPtfm%m          (1), stat=ErrStat2); if (FailedAlloc("ExtPtfm%m")) return
   allocate(Init%OutData_ExtPtfm(1), stat=ErrStat2); if (FailedAlloc("Init%OutData_ExtPtfm")) return

   select case (p_FAST%CompSub)

   case (Module_SD)

      Init%InData_SD%Linearize     = p_FAST%Linearize
      Init%InData_SD%g             = p_FAST%Gravity
      Init%InData_SD%SDInputFile   = p_FAST%SubFile
      Init%InData_SD%RootName      = p_FAST%OutFileRoot

      ! If SoilDyn is enabled
      if (p_FAST%CompSoil == Module_SlD) then

         ! Copy over the soil stiffness matrices
         if (allocated(SlD%p(1)%Stiffness)) then
            Init%InData_SD%SoilStiffness = SlD%p(1)%Stiffness
         endif

         ! Make a copy of the SoilMesh to pass over
         if (SlD%Input(INPUT_CURR, 1)%SoilMesh%Initialized) then
            call MeshCopy(SrcMesh  = SlD%y(1)%SoilMesh, &
                          DestMesh = Init%InData_SD%SoilMesh, &
                          CtrlCode = MESH_COUSIN, &
                          IOS      = COMPONENT_OUTPUT, &
                          ErrStat  = ErrStat2, &
                          ErrMess  = ErrMsg2) 
         endif
      endif

      ! Set the water depth
      if (p_FAST%CompHydro == Module_HD) then
         Init%InData_SD%WtrDpth = Init%OutData_SeaSt%WaveField%WtrDpth
      else
         Init%InData_SD%WtrDpth = 0.0_ReKi
      end if
      
      ! Used by driver to rotate structure around z
      Init%InData_SD%SubRotateZ    = 0.0
      
      ! "Interface points" where loads and motion will be transferred to and from
      Init%InData_SD%nTP           = p_FAST%NRotors
      call AllocAry(Init%InData_SD%TP_RefPoint, 3, p_FAST%NRotors, "TP_RefPoint", ErrStat2, ErrMsg2); if (Failed()) return
      do iRot = 1, p_FAST%NRotors
         Init%InData_SD%TP_RefPoint(:,iRot) = ED%y(iRot)%PlatformPtMesh%Position(:,1)
      end do

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL SD_Init(Init%InData_SD, SD%Input(1, 1), SD%p(1), &
                   SD%x(1, STATE_CURR), SD%xd(1, STATE_CURR), &
                   SD%z(1, STATE_CURR), SD%OtherSt(1, STATE_CURR), &
                   SD%y(1), SD%m(1), dt_module, Init%OutData_SD(1), ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, Module_SD, 'SD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_SD(1)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Assign the initial positions for use by MoorDyn initialization (this overwrites the PlatformPosInit from ED above)
      if (Init%OutData_SD(1)%SDHasRBDoF) then
         p_FAST%PlatformPosInit = Init%OutData_SD(1)%PlatformPos
      else if (.not.Init%OutData_SD(1)%IsFloating) then
         p_FAST%PlatformPosInit = 0.0_DbKi
      ! else
      !    Use PlatformPosInit from ED above
      end if

   case (Module_ExtPtfm)

      Init%InData_ExtPtfm%InputFile = p_FAST%SubFile
      Init%InData_ExtPtfm%RootName  = trim(p_FAST%OutFileRoot)//'.'//y_FAST%Module_Abrev(Module_ExtPtfm)
      Init%InData_ExtPtfm%Linearize = p_FAST%Linearize
      Init%InData_ExtPtfm%PtfmRefxt = ED%p(1)%PtfmRefxt
      Init%InData_ExtPtfm%PtfmRefyt = ED%p(1)%PtfmRefyt
      Init%InData_ExtPtfm%PtfmRefzt = ED%p(1)%PtfmRefzt ! Required

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL ExtPtfm_Init(Init%InData_ExtPtfm, ExtPtfm%Input(1, 1), ExtPtfm%p(1),  &
                        ExtPtfm%x(1, STATE_CURR), ExtPtfm%xd(1, STATE_CURR), &
                        ExtPtfm%z(1, STATE_CURR),  ExtPtfm%OtherSt(1, STATE_CURR), &
                        ExtPtfm%y(1), ExtPtfm%m(1), dt_module, Init%OutData_ExtPtfm(1), ErrStat2, ErrMsg2)
      if (Failed()) return
   
      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, MODULE_ExtPtfm, 'ExtPtfm', 1, dt_module, p_FAST%DT, &
                        Init%OutData_ExtPtfm(1)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   end select

   !----------------------------------------------------------------------------
   ! CompHydro (HydroDyn)
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(HD%Input             (InputAryLB:InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("HD%Input")) return
   allocate(HD%InputTimes        (InputAryUB, 1), stat=ErrStat2); if (FailedAlloc("HD%InputTimes")) return
   allocate(HD%x                 (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%x")) return
   allocate(HD%xd                (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%xd")) return
   allocate(HD%z                 (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%z")) return
   allocate(HD%OtherSt           (1, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%OtherSt")) return
   allocate(HD%p                 (1), stat=ErrStat2); if (FailedAlloc("HD%p")) return
   allocate(HD%y                 (1), stat=ErrStat2); if (FailedAlloc("HD%y")) return
   allocate(HD%m                 (1), stat=ErrStat2); if (FailedAlloc("HD%m")) return
   allocate(Init%OutData_HD(1), stat=ErrStat2); if (FailedAlloc("Init%OutData_HD")) return

   IF (p_FAST%CompHydro == Module_HD) THEN

      Init%InData_HD%Gravity       = p_FAST%Gravity
      Init%InData_HD%UseInputFile  = .TRUE.
      Init%InData_HD%InputFile     = p_FAST%HydroFile
      Init%InData_HD%OutRootName   = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_HD))
      Init%InData_HD%TMax          = p_FAST%TMax
      Init%InData_HD%Linearize     = p_FAST%Linearize

      ! Initial platform position; PlatformPos(1:3) is effectively the initial position of the HD origin
      if ( p_FAST%CompSub == Module_SD ) then
         if ( Init%OutData_SD(1)%IsFloating ) then
            if ( Init%OutData_SD(1)%SDHasRBDoF ) then
               Init%InData_HD%PlatformPos = Init%OutData_SD(1)%PlatformPos
            else
               Init%InData_HD%PlatformPos = Init%OutData_ED(1)%PlatformPos
            end if
         else
            Init%InData_HD%PlatformPos = 0.0
         endif
      else
         ! No substructure: single rotor, platform position from ED or RD
         Init%InData_HD%PlatformPos = p_FAST%PlatformPosInit
      end if

      ! If VTK output requested, set VisMeshes to true
      if (p_FAST%WrVTK /= VTK_None) Init%InData_HD%VisMeshes = .true.
      
      ! Set information from SeaState
      Init%InData_HD%InvalidWithSSExctn = Init%OutData_SeaSt%InvalidWithSSExctn
      Init%InData_HD%WaveField => Init%OutData_SeaSt%WaveField
            
      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL HydroDyn_Init(Init%InData_HD, HD%Input(1, 1), HD%p(1), &
                         HD%x(1, STATE_CURR), HD%xd(1, STATE_CURR), &
                         HD%z(1, STATE_CURR), HD%OtherSt(1, STATE_CURR), &
                         HD%y(1), HD%m(1), dt_module, Init%OutData_HD(1), ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module
      CALL MV_AddModule(m_Glue%ModData, Module_HD, 'HD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_HD(1)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   END IF   ! CompHydro

   !----------------------------------------------------------------------------
   ! CompMooring
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(MAPp%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("MAPp%Input")) return
   allocate(MAPp%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%InputTimes")) return
   allocate(MAPp%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%x")) return
   allocate(MAPp%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%xd")) return
   allocate(MAPp%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%z")) return

   ! Allocate module data arrays
   allocate(MD%Input         (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("MD%Input")) return
   allocate(MD%InputTimes    (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%InputTimes")) return
   allocate(MD%x             (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%x")) return
   allocate(MD%xd            (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%xd")) return
   allocate(MD%z             (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%z")) return
   allocate(MD%OtherSt       (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%OtherSt")) return

   ! Allocate module data arrays
   allocate(FEAM%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("FEAM%Input")) return
   allocate(FEAM%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%InputTimes")) return
   allocate(FEAM%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%x")) return
   allocate(FEAM%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%xd")) return
   allocate(FEAM%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%z")) return
   allocate(FEAM%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%OtherSt")) return

   ! Allocate module data arrays
   allocate(Orca%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("Orca%Input")) return
   allocate(Orca%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%InputTimes")) return
   allocate(Orca%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%x")) return
   allocate(Orca%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%xd")) return
   allocate(Orca%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%z")) return
   allocate(Orca%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%OtherSt")) return


   select case (p_FAST%CompMooring)

   case (Module_MAP) 

      !bjj: until we modify this, MAP requires HydroDyn to be used. (perhaps we could send air density from AeroDyn or something...)

      CALL WrScr(NewLine) !bjj: I'm printing two blank lines here because MAP seems to be writing over the last line on the screen.

      ! Init%InData_MAP%rootname        =  p_FAST%OutFileRoot        ! Output file name
      Init%InData_MAP%gravity           =  p_FAST%Gravity            ! This need to be according to g from driver
      Init%InData_MAP%sea_density       =  Init%OutData_SeaSt%WaveField%WtrDens    ! This needs to be set according to seawater density in SeaState

      ! differences for MAP++
      Init%InData_MAP%file_name         =  p_FAST%MooringFile        ! This needs to be set according to what is in the FAST input file.
      Init%InData_MAP%summary_file_name =  TRIM(p_FAST%OutFileRoot)//'.MAP.sum'        ! Output file name
      Init%InData_MAP%depth             = -Init%OutData_SeaSt%WaveField%WtrDpth    ! This need to be set according to the water depth in SeaState

      Init%InData_MAP%Linearize         = p_FAST%Linearize

      ! Initialize module
      dt_module = p_FAST%DT
      CALL MAP_Init(Init%InData_MAP, MAPp%Input(1), MAPp%p, &
                    MAPp%x(STATE_CURR), MAPp%xd(STATE_CURR), &
                    MAPp%z(STATE_CURR), MAPp%OtherSt, &
                    MAPp%y, MAPp%m, dt_module, Init%OutData_MAP, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, Module_MAP, 'MAP', 1, dt_module, p_FAST%DT, &
                        Init%OutData_MAP%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   case (Module_MD) 

      ! some new allocations needed with version that's compatible with farm-level use
      allocate(Init%InData_MD%PtfmInit     (6,1), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%PtfmInit")) return
      allocate(Init%InData_MD%TurbineRefPos(3,1), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%TurbineRefPos")) return

      Init%InData_MD%FileName  = p_FAST%MooringFile         ! This needs to be set according to what is in the FAST input file.
      Init%InData_MD%RootName  = p_FAST%OutFileRoot

      Init%InData_MD%PtfmInit(:,1)  = p_FAST%PlatformPosInit ! initial position of the platform (when a FAST module, MoorDyn just takes one row in this matrix)
      Init%InData_MD%FarmSize       = 0                           ! 0 here indicates normal FAST module use of MoorDyn, for a single turbine
      Init%InData_MD%TurbineRefPos(:,1) = 0.0_DbKi                ! for normal FAST use, the global reference frame is at 0,0,0
      Init%InData_MD%g         = p_FAST%Gravity                   ! This need to be according to g used in ElastoDyn
      Init%InData_MD%rhoW      = Init%OutData_SeaSt%WaveField%WtrDens       ! This needs to be set according to seawater density in SeaState
      Init%InData_MD%WtrDepth  = Init%OutData_SeaSt%WaveField%WtrDpth       ! This need to be set according to the water depth in SeaState
      Init%InData_MD%Tmax      = p_FAST%TMax                      ! expected simulation duration (used by MoorDyn for wave kinematics preprocesing)

      Init%InData_MD%Linearize = p_FAST%Linearize
      if (p_FAST%WrVTK /= VTK_None) Init%InData_MD%VisMeshes = .true.

      ! Assign the seastate pointer here
      Init%InData_MD%WaveField => Init%OutData_SeaSt%WaveField

      ! RigidDyn: the coupled objects may sit on different bodies, so pass the mesh of the MoorDyn port at its initial pose
      ! instead of relying on the single platform pose in PtfmInit
      if (allocated(RD%Input)) then
         if (RD%p%NPort >= RD_Port_MD) then
            allocate(Init%InData_MD%CplInitMotion(1), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%CplInitMotion")) return
            call MeshCopy(RD%y%PortMotion(RD_Port_MD), Init%InData_MD%CplInitMotion(1), MESH_NEWCOPY, ErrStat2, ErrMsg2)
            if (Failed()) return
         end if
      end if

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL MD_Init(Init%InData_MD, MD%Input(INPUT_CURR), MD%p, &
                   MD%x(STATE_CURR), MD%xd(STATE_CURR), &
                   MD%z(STATE_CURR), MD%OtherSt(STATE_CURR), &
                   MD%y, MD%m, dt_module, Init%OutData_MD, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! The Standard format connects one coupling mesh. Numbered ports are connected by the table of the FreeForm format.
      if (MD%p%nTurbines > 1) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2  = 'The MoorDyn input file uses '//trim(Num2LStr(MD%p%nTurbines))//' ports (Port<N> attachments). '// &
                    'The Standard input format connects port 1 only; numbered ports need the FreeForm input format.'
         if (Failed()) return
      end if

      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, Module_MD, 'MD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_MD%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
      if (Failed()) return

   case (Module_FEAM) 

      Init%InData_FEAM%InputFile   = p_FAST%MooringFile         ! This needs to be set according to what is in the FAST input file.
      Init%InData_FEAM%RootName    = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_FEAM))

      Init%InData_FEAM%PtfmInit    = Init%OutData_ED(1)%PlatformPos     ! ED%x(STATE_CURR)%QT(1:6)   ! initial position of the platform !bjj: this should come from Init%OutData_ED, not x_ED
      Init%InData_FEAM%NStepWave   = 1                               ! an arbitrary number > 0 (to set the size of the wave data, which currently contains all zero values)
      Init%InData_FEAM%gravity     = p_FAST%Gravity                  ! This need to be according to g from driver
      Init%InData_FEAM%WtrDens     = Init%OutData_SeaSt%WaveField%WtrDens    ! This needs to be set according to seawater density in SeaState
      ! Init%InData_FEAM%depth     = Init%OutData_SeaSt%WaveField%WtrDpth    ! This need to be set according to the water depth in SeaState

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL FEAM_Init(Init%InData_FEAM, FEAM%Input(INPUT_CURR), FEAM%p, &
                     FEAM%x(STATE_CURR), FEAM%xd(STATE_CURR), FEAM%z(STATE_CURR), &
                     FEAM%OtherSt(STATE_CURR), FEAM%y, FEAM%m, dt_module, &
                     Init%OutData_FEAM, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, Module_FEAM, 'FEAM', 1, dt_module, p_FAST%DT, &
                        Init%OutData_FEAM%Vars, .false., ErrStat2, ErrMsg2)
      if (Failed()) return

   case (Module_Orca) 

      Init%InData_Orca%InputFile = p_FAST%MooringFile
      Init%InData_Orca%RootName  = p_FAST%OutFileRoot
      Init%InData_Orca%TMax      = p_FAST%TMax

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL Orca_Init(Init%InData_Orca, Orca%Input(INPUT_CURR), Orca%p,  &
                     Orca%x(STATE_CURR), Orca%xd(STATE_CURR), &
                     Orca%z(STATE_CURR), Orca%OtherSt(STATE_CURR), &
                     Orca%y, Orca%m, dt_module, Init%OutData_Orca, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! Add module to glue code
      CALL MV_AddModule(m_Glue%ModData, Module_Orca, 'Orca', 1, dt_module, p_FAST%DT, &
                        Init%OutData_Orca%Vars, .false., ErrStat2, ErrMsg2)
      if (Failed()) return

   END select

   !----------------------------------------------------------------------------
   ! CompIce (IceD and IceF)
   !----------------------------------------------------------------------------

   !-------------------------------------
   ! Initialize IceFloe
   !-------------------------------------

   ! Allocate module data arrays
   allocate(IceF%Input            (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("IceF%Input")) return
   allocate(IceF%InputTimes       (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%InputTimes")) return
   allocate(IceF%x                (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%x")) return
   allocate(IceF%xd               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%xd")) return
   allocate(IceF%z                (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%z")) return
   allocate(IceF%OtherSt          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%OtherSt")) return

   IF (p_FAST%CompIce == Module_IceF) THEN

      Init%InData_IceF%InputFile     = p_FAST%IceFile
      Init%InData_IceF%RootName      = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceF))
      Init%InData_IceF%simLength     = p_FAST%TMax  !bjj: IceFloe stores this as single-precision (ReKi) TMax is DbKi
      Init%InData_IceF%MSL2SWL       = Init%OutData_SeaSt%WaveField%MSL2SWL
      Init%InData_IceF%gravity       = p_FAST%Gravity

      ! Call module initialization routine
      dt_module = p_FAST%DT
      CALL IceFloe_Init( Init%InData_IceF, IceF%Input(INPUT_CURR), IceF%p,  IceF%x(STATE_CURR), IceF%xd(STATE_CURR), IceF%z(STATE_CURR), &
                         IceF%OtherSt(STATE_CURR), IceF%y, IceF%m, dt_module, Init%OutData_IceF, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! Add module to list of modules
      CALL MV_AddModule(m_Glue%ModData, Module_IceF, 'IceF', 1, dt_module, p_FAST%DT, &
                        Init%OutData_IceF%Vars, .false., ErrStat2, ErrMsg2)
      if (Failed()) return

   end if

   !-------------------------------------
   ! Initialize IceDyn
   !-------------------------------------

   ! We need this to be allocated (else we have issues passing nonallocated arrays and using the first index of Input(),
   !   but we don't need the space of IceD_MaxLegs if we're not using it.
   IceDim = 1
   IF (p_FAST%CompIce == Module_IceD) IceDim = IceD_MaxLegs

   ! Allocate module data arrays
   allocate(IceD%Input       (InputAryLB:InputAryUB, IceDim    ), stat=ErrStat2); if (FailedAlloc("IceD%Input")) return
   allocate(IceD%InputTimes  (InputAryUB,            IceDim    ), stat=ErrStat2); if (FailedAlloc("IceD%InputTimes")) return
   allocate(IceD%x           (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%x")) return
   allocate(IceD%xd          (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%xd")) return
   allocate(IceD%z           (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%z")) return
   allocate(IceD%OtherSt     (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%OtherSt")) return
   allocate(IceD%p           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%p")) return
   allocate(IceD%y           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%y")) return
   allocate(IceD%m           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%m")) return

   IF (p_FAST%CompIce == Module_IceD) THEN

      Init%InData_IceD%InputFile     = p_FAST%IceFile
      Init%InData_IceD%RootName      = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceD))//'1'
      Init%InData_IceD%MSL2SWL       = Init%OutData_SeaSt%WaveField%MSL2SWL
      Init%InData_IceD%WtrDens       = Init%OutData_SeaSt%WaveField%WtrDens
      Init%InData_IceD%gravity       = p_FAST%Gravity
      Init%InData_IceD%TMax          = p_FAST%TMax
      Init%InData_IceD%LegNum        = 1

      ! Call module initialization
      dt_module = p_FAST%DT
      CALL IceD_Init( Init%InData_IceD, IceD%Input(1,1), IceD%p(1),  IceD%x(1,STATE_CURR), IceD%xd(1,STATE_CURR), IceD%z(1,STATE_CURR), &
                      IceD%OtherSt(1,STATE_CURR), IceD%y(1), IceD%m(1), dt_module, Init%OutData_IceD, ErrStat2, ErrMsg2 )
      if (Failed()) return

      ! Add module to list of modules
      CALL MV_AddModule(m_Glue%ModData, Module_IceD, 'IceD', 1, dt_module, p_FAST%DT, &
                        Init%OutData_IceD%Vars, .false., ErrStat2, ErrMsg2)
      if (Failed()) return

      ! now initialize IceD for additional legs (if necessary)
      dt_IceD           = dt_module
      p_FAST%numIceLegs = Init%OutData_IceD%numLegs

      IF (p_FAST%numIceLegs > IceD_MaxLegs) THEN
         CALL SetErrStat(ErrID_Fatal,'IceDyn-FAST coupling is supported for up to '//TRIM(Num2LStr(IceD_MaxLegs))//' legs, but ' &
                           //TRIM(Num2LStr(p_FAST%numIceLegs))//' legs were specified.',ErrStat,ErrMsg,RoutineName)
      END IF

      ! Loop through Icelegs
      DO i = 2, p_FAST%numIceLegs  ! basically, we just need IceDyn to set up its meshes for inputs/outputs and possibly initial values for states

         Init%InData_IceD%LegNum = i
         Init%InData_IceD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceD))//TRIM(Num2LStr(i))

         ! Call module initialization routine
         dt_module = p_FAST%DT
         CALL IceD_Init( Init%InData_IceD, IceD%Input(1,i), IceD%p(i),  IceD%x(i,STATE_CURR), IceD%xd(i,STATE_CURR), IceD%z(i,STATE_CURR), &
                            IceD%OtherSt(i,STATE_CURR), IceD%y(i), IceD%m(i), dt_IceD, Init%OutData_IceD, ErrStat2, ErrMsg2 )
         if (Failed()) return

         !bjj: we're going to force this to have the same timestep because I don't want to have to deal with n IceD modules with n timesteps.
         IF (.NOT. EqualRealNos(dt_module, dt_IceD)) THEN
            CALL SetErrStat(ErrID_Fatal,"All instances of IceDyn (one per support-structure leg) must be the same",ErrStat,ErrMsg,RoutineName)
            return
         END IF

         ! Add module to list of modules
         CALL MV_AddModule(m_Glue%ModData, Module_IceD, 'IceD', i, dt_module, p_FAST%DT, &
                           Init%OutData_IceD%Vars, .false., ErrStat2, ErrMsg2)
         if (Failed()) return
      END DO

   END IF

   !----------------------------------------------------------------------------
   ! CompServo (ServoDyn)
   !----------------------------------------------------------------------------

   ! Allocate module data arrays
   allocate(SrvD%Input       (InputAryLB:InputAryUB, p_FAST%NRotors), stat=ErrStat2); if (FailedAlloc("SrvD%Input")) return
   allocate(SrvD%InputTimes  (InputAryUB, p_FAST%NRotors           ), stat=ErrStat2); if (FailedAlloc("SrvD%InputTimes")) return
   allocate(SrvD%x           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%x")) return
   allocate(SrvD%xd          (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%xd")) return
   allocate(SrvD%z           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%z")) return
   allocate(SrvD%OtherSt     (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%OtherSt")) return
   allocate(SrvD%p           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%p")) return
   allocate(SrvD%y           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%y")) return
   allocate(SrvD%m           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%m")) return
   allocate(Init%OutData_SrvD(p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_SrvD")) return

   IF ( p_FAST%CompServo == Module_SrvD ) THEN

      ! Loop through the number of rotors
      do iRot = 1, p_FAST%NRotors

         Init%InData_SrvD%InputFile     = p_FAST%ServoFile(iRot)
         Init%InData_SrvD%RootName      = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SrvD))
         ! With several rotors, each ServoDyn instance writes its own files (<RootName>.SrvD<rotor>.sum, ...) and
         ! hands its own root name to its controller
         if (p_FAST%NRotors > 1) Init%InData_SrvD%RootName = TRIM(Init%InData_SrvD%RootName)//TRIM(Num2LStr(iRot))
         Init%InData_SrvD%TightED       = (p_FAST%ModCoupling == TightCouplingFixed) .or. (p_FAST%ModCoupling == TightCouplingAdaptive)
         Init%InData_SrvD%NumBl         = p_FAST%RotNumBld(iRot)
         Init%InData_SrvD%Gravity       = [0.0_ReKi, 0.0_ReKi, -p_FAST%Gravity]       ! "Gravitational acceleration vector" m/s^2
         Init%InData_SrvD%TMax          = p_FAST%TMax
         Init%InData_SrvD%AirDens       = AirDens
         Init%InData_SrvD%AvgWindSpeed  = Init%OutData_IfW%WindFileInfo%MWS
         Init%InData_SrvD%Linearize     = p_FAST%Linearize
         Init%InData_SrvD%TrimCase      = p_FAST%TrimCase
         Init%InData_SrvD%TrimGain      = p_FAST%TrimGain
         Init%InData_SrvD%InterpOrder   = p_FAST%InterpOrder

         if (allocated(Init%InData_SrvD%BlPitchInit))          deallocate(Init%InData_SrvD%BlPitchInit)
         if (allocated(Init%InData_SrvD%BladeRootRefPos))      deallocate(Init%InData_SrvD%BladeRootRefPos)
         if (allocated(Init%InData_SrvD%BladeRootTransDisp))   deallocate(Init%InData_SrvD%BladeRootTransDisp)
         if (allocated(Init%InData_SrvD%BladeRootRefOrient))   deallocate(Init%InData_SrvD%BladeRootRefOrient)
         if (allocated(Init%InData_SrvD%BladeRootOrient))      deallocate(Init%InData_SrvD%BladeRootOrient)
         
         call AllocAry(Init%InData_SrvD%BlPitchInit,              p_FAST%RotNumBld(iRot), 'Init%InData_SrvD%BlPitchInit',        ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(Init%InData_SrvD%BladeRootRefPos,       3, p_FAST%RotNumBld(iRot), 'Init%InData_SrvD%BladeRootRefPos',    ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(Init%InData_SrvD%BladeRootTransDisp,    3, p_FAST%RotNumBld(iRot), 'Init%InData_SrvD%BladeRootTransDisp', ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(Init%InData_SrvD%BladeRootRefOrient, 3, 3, p_FAST%RotNumBld(iRot), 'Init%InData_SrvD%BladeRootRefOrient', ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(Init%InData_SrvD%BladeRootOrient,    3, 3, p_FAST%RotNumBld(iRot), 'Init%InData_SrvD%BladeRootOrient',    ErrStat2, ErrMsg2); if (Failed()) return

         if (p_FAST%CompElast == Module_SED) then
            Init%InData_SrvD%NacRefPos(1:3)        = SED%y%NacelleMotion%Position(1:3,1)
            Init%InData_SrvD%NacTransDisp(1:3)     = SED%y%NacelleMotion%TranslationDisp(1:3,1)     ! R8Ki
            Init%InData_SrvD%NacRefOrient(1:3,1:3) = SED%y%NacelleMotion%RefOrientation(1:3,1:3,1)  ! R8Ki
            Init%InData_SrvD%NacOrient(1:3,1:3)    = SED%y%NacelleMotion%Orientation(1:3,1:3,1)     ! R8Ki
            Init%InData_SrvD%TwrBaseRefPos         = 0.0_ReKi
            Init%InData_SrvD%TwrBaseTransDisp      = 0.0_R8Ki
            Init%InData_SrvD%TwrBaseRefOrient      = 0.0_R8Ki
            Init%InData_SrvD%TwrBaseOrient         = 0.0_R8Ki
            Init%InData_SrvD%PtfmRefPos(1:3)       = SED%y%PlatformPtMesh%Position(1:3,1)
            Init%InData_SrvD%PtfmTransDisp(1:3)    = SED%y%PlatformPtMesh%TranslationDisp(1:3,1)    ! R8Ki
            Init%InData_SrvD%PtfmRefOrient(1:3,1:3)= SED%y%PlatformPtMesh%RefOrientation(1:3,1:3,1) ! R8Ki
            Init%InData_SrvD%PtfmOrient(1:3,1:3)   = SED%y%PlatformPtMesh%Orientation(1:3,1:3,1)    ! R8Ki
            Init%InData_SrvD%RotSpeedRef           = Init%OutData_SED%RotSpeed
            Init%InData_SrvD%BlPitchInit           = Init%OutData_SED%BlPitch
         else
            Init%InData_SrvD%NacRefPos(1:3)        = ED%y(iRot)%NacelleMotion%Position(1:3,1)
            Init%InData_SrvD%NacTransDisp(1:3)     = ED%y(iRot)%NacelleMotion%TranslationDisp(1:3,1)     ! R8Ki
            Init%InData_SrvD%NacRefOrient(1:3,1:3) = ED%y(iRot)%NacelleMotion%RefOrientation(1:3,1:3,1)  ! R8Ki
            Init%InData_SrvD%NacOrient(1:3,1:3)    = ED%y(iRot)%NacelleMotion%Orientation(1:3,1:3,1)     ! R8Ki
            Init%InData_SrvD%TwrBaseRefPos         = Init%OutData_ED(iRot)%TwrBaseRefPos
            Init%InData_SrvD%TwrBaseTransDisp      = Init%OutData_ED(iRot)%TwrBaseTransDisp              ! R8Ki
            Init%InData_SrvD%TwrBaseRefOrient      = Init%OutData_ED(iRot)%TwrBaseRefOrient              ! R8Ki
            Init%InData_SrvD%TwrBaseOrient         = Init%OutData_ED(iRot)%TwrBaseOrient                 ! R8Ki
            Init%InData_SrvD%PtfmRefPos(1:3)       = ED%y(iRot)%PlatformPtMesh%Position(1:3,1)
            Init%InData_SrvD%PtfmTransDisp(1:3)    = ED%y(iRot)%PlatformPtMesh%TranslationDisp(1:3,1)    ! R8Ki
            Init%InData_SrvD%PtfmRefOrient(1:3,1:3)= ED%y(iRot)%PlatformPtMesh%RefOrientation(1:3,1:3,1) ! R8Ki
            Init%InData_SrvD%PtfmOrient(1:3,1:3)   = ED%y(iRot)%PlatformPtMesh%Orientation(1:3,1:3,1)    ! R8Ki
            Init%InData_SrvD%RotSpeedRef           = Init%OutData_ED(iRot)%RotSpeed
            Init%InData_SrvD%BlPitchInit           = Init%OutData_ED(iRot)%BlPitch
         endif

         ! Set blade root info -- used for Blade StC.  Set from SED even though SED is not compatible -- we won't know
         !  if the BStC was used until after calling SrvD_Init.
         select case (p_FAST%CompElast)
         case (Module_SED)
            do k = 1, p_FAST%RotNumBld(iRot)
               Init%InData_SrvD%BladeRootRefPos(:,k)     = SED%y%BladeRootMotion(k)%Position(:,1)
               Init%InData_SrvD%BladeRootTransDisp(:,k)  = SED%y%BladeRootMotion(k)%TranslationDisp(:,1)
               Init%InData_SrvD%BladeRootRefOrient(:,:,k)= SED%y%BladeRootMotion(k)%RefOrientation(:,:,1)
               Init%InData_SrvD%BladeRootOrient(:,:,k)   = SED%y%BladeRootMotion(k)%Orientation(:,:,1)
            end do
         case (Module_ED, Module_BD)
            do k = 1, p_FAST%RotNumBld(iRot)
               Init%InData_SrvD%BladeRootRefPos(:,k)     = ED%y(iRot)%BladeRootMotion(k)%Position(:,1)
               Init%InData_SrvD%BladeRootTransDisp(:,k)  = ED%y(iRot)%BladeRootMotion(k)%TranslationDisp(:,1)
               Init%InData_SrvD%BladeRootRefOrient(:,:,k)= ED%y(iRot)%BladeRootMotion(k)%RefOrientation(:,:,1)
               Init%InData_SrvD%BladeRootOrient(:,:,k)   = ED%y(iRot)%BladeRootMotion(k)%Orientation(:,:,1)
            end do
         end select

         ! TODO: update for multiple ServoDyn instances
         IF ( p_FAST%CompInflow == Module_IfW ) THEN !assign the number of gates to ServD
            Init%InData_SrvD%SensorType    = IfW%p%lidar%SensorType
            Init%InData_SrvD%NumBeam       = IfW%p%lidar%NumBeam
            Init%InData_SrvD%NumPulseGate  = IfW%p%lidar%NumPulseGate
         END IF

         ! Set cable controls inputs (if requested by other modules)  -- There is probably a nicer way to do this, but this will work for now.
         call SetSrvDCableControls(1, .true.)
         if (ErrStat >= AbortErrLev) return

         ! Call module initialization routine
         dt_module = p_FAST%DT
         CALL SrvD_Init(Init%InData_SrvD, SrvD%Input(INPUT_CURR, iRot), SrvD%p(iRot), &
                        SrvD%x(iRot, STATE_CURR), SrvD%xd(iRot, STATE_CURR), &
                        SrvD%z(iRot, STATE_CURR), SrvD%OtherSt(iRot, STATE_CURR), &
                        SrvD%y(iRot), SrvD%m(iRot), dt_module, Init%OutData_SrvD(iRot), ErrStat2, ErrMsg2 )
         if (Failed()) return
         p_FAST%RotSrvD(iRot) = .true.

         IF ( p_FAST%CompInflow == Module_IfW ) THEN ! assign the number of gates to ServD
            Init%InData_SrvD%SensorType    = IfW%p%lidar%SensorType
            Init%InData_SrvD%NumBeam       = IfW%p%lidar%NumBeam
            Init%InData_SrvD%NumPulseGate  = IfW%p%lidar%NumPulseGate
         else
            Init%InData_SrvD%SensorType    = 0
            Init%InData_SrvD%NumBeam       = 0
            Init%InData_SrvD%NumPulseGate  = 0
         END IF

         ! Add module to list of modules
         CALL MV_AddModule(m_Glue%ModData, Module_SrvD, 'SrvD', iRot, dt_module, p_FAST%DT, &
                           Init%OutData_SrvD(iRot)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=iRot)
         if (Failed()) return

         !! initialize SrvD%y%ElecPwr and SrvD%y%GenTq because they are one timestep different (used as input for the next step)?

         ! ........................
         ! some checks for AeroDyn and ElastoDyn inputs with the high-speed shaft brake hack in ElastoDyn:
         ! (DO NOT COPY THIS CODE!)
         ! ........................
         
         ! bjj: this is a hack to get high-speed shaft braking in FAST v8
         IF ( Init%OutData_SrvD(iRot)%UseHSSBrake ) THEN
            IF ( ED%p(iRot)%method == Method_RK4 ) THEN ! bjj: should be using ElastoDyn's Method_ABM4 Method_AB4 parameters
               CALL SetErrStat(ErrID_Fatal,'ElastoDyn must use the AB4 or ABM4 integration method to implement high-speed shaft braking.',ErrStat,ErrMsg,RoutineName)
            ENDIF
         END IF ! Init%OutData_SrvD(iRot)%UseHSSBrake
         
         ! SED module is not compatible with structural controls
         if (p_FAST%CompElast == Module_SED) then
            if (allocated(SrvD%Input(INPUT_CURR, iRot)%BStCMotionMesh)) call SetErrStat(ErrID_Fatal,'Blade Structural Controls (BStC) from ServoDyn are not compatible with the Simplified-ElastoDyn module (SED).',ErrStat,ErrMsg,RoutineName)
            if (allocated(SrvD%Input(INPUT_CURR, iRot)%NStCMotionMesh)) call SetErrStat(ErrID_Fatal,'Nacelle Structural Controls (NStC) from ServoDyn are not compatible with the Simplified-ElastoDyn module (SED).',ErrStat,ErrMsg,RoutineName)
            if (allocated(SrvD%Input(INPUT_CURR, iRot)%TStCMotionMesh)) call SetErrStat(ErrID_Fatal,'Tower Structural Controls (TStC) from ServoDyn are not compatible with the Simplified-ElastoDyn module (SED).',ErrStat,ErrMsg,RoutineName)
            if (allocated(SrvD%Input(INPUT_CURR, iRot)%SStCMotionMesh)) call SetErrStat(ErrID_Fatal,'Substructure Structural Controls (SStC) from ServoDyn are not compatible with the Simplified-ElastoDyn module (SED).',ErrStat,ErrMsg,RoutineName)
         endif
         if (ErrStat >= AbortErrLev) return

      end do
      
   END IF

   case default
      call SetErrStat(ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName)
      return

   end select  ! module initialization by the format of the primary input file

   ! Every module instance has been initialized, so all of their meshes exist (used by the VTK output on an error exit)
   m_FAST%ModulesInitialized = .true.


   !----------------------------------------------------------------------------
   ! Set up output for glue code 
   ! (must be done after all modules are initialized so we have their WriteOutput information)
   !----------------------------------------------------------------------------

   CALL FAST_InitOutput(p_FAST, y_FAST, Init, ErrStat2, ErrMsg2)
   if (Failed()) return

   !----------------------------------------------------------------------------
   ! Initialize data for VTK output
   !----------------------------------------------------------------------------

   if ( p_FAST%WrVTK > VTK_None ) then
      ! TODO: support multiple ElastoDyns
      if (allocated(Init%OutData_ED)) then
         call SetVTKParameters(p_FAST, Init%OutData_ED(1), Init%OutData_SED, Init%OutData_AD, Init%OutData_SeaSt, Init%OutData_HD, ED, SED, RD, BD, AD, HD, ErrStat2, ErrMsg2)
      else
         call SetVTKParameters(p_FAST, InitOutData_SED=Init%OutData_SED, InitOutData_AD=Init%OutData_AD, &
                               InitOutData_SeaSt=Init%OutData_SeaSt, InitOutData_HD=Init%OutData_HD, &
                               ED=ED, SED=SED, RD=RD, BD=BD, AD=AD, HD=HD, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      end if
         call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
   end if

   !----------------------------------------------------------------------------
   ! Other misc variables initialized
   !----------------------------------------------------------------------------

   m_FAST%t_global        = t_initial

   ! Initialize external inputs for first step
   if ( p_FAST%CompServo == MODULE_SrvD ) then
      iSrvD1 = FAST_FirstSrvDRotor(p_FAST)   ! the external inputs start from those of the first rotor that has a ServoDyn instance

      m_FAST%ExternInput%GenTrq     = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalGenTrq !0.0_ReKi
      m_FAST%ExternInput%ElecPwr    = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalElecPwr
      m_FAST%ExternInput%YawPosCom  = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalYawPosCom
      m_FAST%ExternInput%YawRateCom = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalYawRateCom
      m_FAST%ExternInput%HSSBrFrac  = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalHSSBrFrac

      do i=1,SIZE(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalBlPitchCom)
         m_FAST%ExternInput%BlPitchCom(i) = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalBlPitchCom(i)
      end do

      do i=1,SIZE(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalBlAirfoilCom)
         m_FAST%ExternInput%BlAirfoilCom(i) = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalBlAirfoilCom(i)
      end do

         ! Cable Controls (only 20 channels are passed to simulink, but may be less or more in SrvD)
      if (allocated(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaL)) then
         do i=1,min(SIZE(m_FAST%ExternInput%CableDeltaL),SIZE(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaL))
            m_FAST%ExternInput%CableDeltaL(i) = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaL(i)
         end do
      else  ! Initialize to zero for consistency
         m_FAST%ExternInput%CableDeltaL = 0.0_Reki
      endif
      if (allocated(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaLdot)) then
         do i=1,min(SIZE(m_FAST%ExternInput%CableDeltaLdot),SIZE(SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaLdot))
            m_FAST%ExternInput%CableDeltaLdot(i) = SrvD%Input(INPUT_CURR,iSrvD1)%ExternalCableDeltaLdot(i)
         end do
      else  ! Initialize to zero for consistency
         m_FAST%ExternInput%CableDeltaLdot = 0.0_Reki
      endif
   end if

   !----------------------------------------------------------------------------
   ! Cleanup
   !----------------------------------------------------------------------------

   ! Deallocate arrays that are no longer used
   CALL Cleanup()

CONTAINS

   SUBROUTINE Cleanup()
      ! Destroy initialization data
      CALL FAST_DestroyInitData( Init, ErrStat2, ErrMsg2 ) 
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   END SUBROUTINE Cleanup

   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
      if (Failed) call Cleanup()
   end function Failed

   logical function FailedAlloc(txt)
      character(*), intent(in) :: txt
      if (ErrStat2 /= 0) then
         call SetErrStat(ErrID_Fatal, "Could not allocate "//txt, ErrStat, ErrMsg, RoutineName)
         call Cleanup()
      endif
      FailedAlloc = ErrStat >= AbortErrLev
   end function FailedAlloc

   SUBROUTINE SetSrvDCableControls(iSD, UseMD)
      INTEGER(IntKi), INTENT(IN) :: iSD      !< SubDyn instance that takes the cable commands of this ServoDyn instance (0: none)
      LOGICAL,        INTENT(IN) :: UseMD    !< MoorDyn takes the cable commands of this ServoDyn instance
      LOGICAL                    :: SDRqst, MDRqst
      ! There is probably a better method for doint this, but this will work for now.  Kind of an ugly bit of hacking.
      SDRqst = .false.
      if (iSD > 0) SDRqst = allocated(Init%OutData_SD(iSD)%CableCChanRqst)
      MDRqst = UseMD .and. allocated(Init%OutData_MD%CableCChanRqst)
      if (allocated(Init%InData_SrvD%CableControlRequestor)) deallocate(Init%InData_SrvD%CableControlRequestor)   ! of the previous ServoDyn instance
      Init%InData_SrvD%NumCableControl = 0
      if (SDRqst) then
         Init%InData_SrvD%NumCableControl = max(Init%InData_SrvD%NumCableControl, size(Init%OutData_SD(iSD)%CableCChanRqst))
      endif
      if (MDRqst) then
         Init%InData_SrvD%NumCableControl = max(Init%InData_SrvD%NumCableControl, size(Init%OutData_MD%CableCChanRqst))
      endif
      ! Set an array listing which modules requested which channels.
      !     They may not all be requested, so check the arrays returned from them during initialization.
      if (Init%InData_SrvD%NumCableControl > 0) then
         call AllocAry(Init%InData_SrvD%CableControlRequestor, Init%InData_SrvD%NumCableControl, 'CableControlRequestor', ErrStat2, ErrMsg2)
            call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if (ErrStat >= abortErrLev) then ! make sure allocatable arrays are valid before setting them
            call Cleanup()
            return
         endif
         !  Fill a string array that we pass to SrvD containing info about which module is using which of the
         !  requested channels.  This is not strictly necessary, but will greatly simplify troubleshooting erros
         !  with the setup later.
         Init%InData_SrvD%CableControlRequestor = ''
         do I=1,Init%InData_SrvD%NumCableControl
            ! SD -- lots of logic here since we don't know if SD did the requesting of the channels
            if (SDRqst) then
               if (I <= size(Init%OutData_SD(iSD)%CableCChanRqst)) then
                  if (Init%OutData_SD(iSD)%CableCChanRqst(I)) then
                     if (len_trim(Init%InData_SrvD%CableControlRequestor(I))>0) Init%InData_SrvD%CableControlRequestor(I) = trim(Init%InData_SrvD%CableControlRequestor(I))//', '
                     Init%InData_SrvD%CableControlRequestor(I) = trim(Init%InData_SrvD%CableControlRequestor(I))//trim(y_FAST%Module_Ver( Module_SD )%Name)
                  endif
               endif
            endif
            ! MD -- lots of logic here since we don't know if MD did the requesting of the channels
            if (MDRqst) then
               if (I <= size(Init%OutData_MD%CableCChanRqst)) then
                  if (Init%OutData_MD%CableCChanRqst(I)) then
                     if (len_trim(Init%InData_SrvD%CableControlRequestor(I))>0) Init%InData_SrvD%CableControlRequestor(I) = trim(Init%InData_SrvD%CableControlRequestor(I))//', '
                     Init%InData_SrvD%CableControlRequestor(I) = trim(Init%InData_SrvD%CableControlRequestor(I))//trim(y_FAST%Module_Ver( Module_MD )%Name)
                  endif
               endif
            endif
         enddo
      endif

      !  Now that we actually know which channels are requested, resize the arrays sent into SD and MD.  They can both handle
      !  larger and sparse arrays. They will simply ignore the channels they aren't looking for.,
      if (Init%InData_SrvD%NumCableControl > 0) then
         !  SD has one array (CableDeltaL)
         if (allocated(SD%Input) .and. iSD > 0) then
            if (allocated(SD%Input(1, iSD)%CableDeltaL)) then
               if (size(SD%Input(1, iSD)%CableDeltaL)<Init%InData_SrvD%NumCableControl) then
                  deallocate(SD%Input(1, iSD)%CableDeltaL)
                  call AllocAry(SD%Input(1, iSD)%CableDeltaL,Init%InData_SrvD%NumCableControl,'SD%Input(1, iSD)%CableDeltaL', ErrStat2, ErrMsg2)
                     call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                  if (ErrStat >= abortErrLev) then ! make sure allocatable arrays are valid before setting them
                     call Cleanup()
                     return
                  endif
                  SD%Input(1, iSD)%CableDeltaL = 0.0_ReKi
               endif
            endif
         endif
         ! Resize the MD arrays as needed -- They may have requested different inputs, but we are passing larger arrays if necessary.
         !  MD has two arrays (DeltaL, DeltaLdot)
         if (allocated(MD%Input) .and. UseMD) then
            if (allocated(MD%Input(1)%DeltaL)) then
               if (size(MD%Input(1)%DeltaL)<Init%InData_SrvD%NumCableControl) then
                  deallocate(MD%Input(1)%DeltaL)
                  call AllocAry(MD%Input(1)%DeltaL,Init%InData_SrvD%NumCableControl,'MD%Input(1)%DeltaL', ErrStat2, ErrMsg2)
                     call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                  if (ErrStat >= abortErrLev) then ! make sure allocatable arrays are valid before setting them
                     call Cleanup()
                     return
                  endif
                  MD%Input(1)%DeltaL = 0.0_ReKi
               endif
            endif
         endif
         if (allocated(MD%Input) .and. UseMD) then
            if (allocated(MD%Input(1)%DeltaLdot)) then
               if (size(MD%Input(1)%DeltaLdot)<Init%InData_SrvD%NumCableControl) then
                  deallocate(MD%Input(1)%DeltaLdot)
                  call AllocAry(MD%Input(1)%DeltaLdot,Init%InData_SrvD%NumCableControl,'MD%Input(1)%DeltaLdot', ErrStat2, ErrMsg2)
                     call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                  if (ErrStat >= abortErrLev) then ! make sure allocatable arrays are valid before setting them
                     call Cleanup()
                     return
                  endif
                  MD%Input(1)%DeltaLdot = 0.0_ReKi
               endif
            endif
         endif
      endif
   END SUBROUTINE SetSrvDCableControls

   !-------------------------------------------------------------------------------------------------------------------------------
   !> Experimental free-form input file: initialize the module instances of the module table, in the order given
   !! by the connection table and the fixed rules (FlexTopo_InitOrder). Each instance takes the reference pose and the
   !! initial motion of its ports from the source port it is connected to. The module switches (Comp*) are not used.
   SUBROUTINE FlexTopo_InitModules()
      INTEGER(IntKi)            :: Order(size(p_FAST%FlexInst)), nOrder, iOrd, iInst, iRow
      INTEGER(IntKi)            :: nED, nBD, nAD, nSD, iSD, nHD, iHD, nExtPtfm, iExtPtfm, nSlD, iSlD, jSlD, Ins2, r, b, jj, kk, ii, Ins, Idx, nBl
      INTEGER(IntKi)            :: ADRotor(size(p_FAST%FlexInst))   ! rotor that each AeroDyn rotor belongs to (number of its ElastoDyn instance); 0 for none
      LOGICAL                   :: Found, HasAt, HasRot, HasRoot
      REAL(ReKi)                :: AtPos(3)
      REAL(R8Ki)                :: AtRot(3,3), LinkLen
      REAL(DbKi)                :: Pose6(6)
      CHARACTER(128)            :: Src, Abbr, PortName, SDName, HDName, ExtPtfmName
      TYPE(MeshType), POINTER   :: Mesh

      nED = FlexTopo_Count(p_FAST, Module_ED)
      nBD = FlexTopo_Count(p_FAST, Module_BD)
      nAD = FlexTopo_Count(p_FAST, Module_AD)
      nSD = max(1, FlexTopo_Count(p_FAST, Module_SD))     ! the SubDyn data are always allocated, as in the Standard input format
      nHD = max(1, FlexTopo_Count(p_FAST, Module_HD))     ! likewise the HydroDyn data
      nExtPtfm = max(1, FlexTopo_Count(p_FAST, Module_ExtPtfm))     ! and the ExtPtfm data
      nSlD = max(1, FlexTopo_Count(p_FAST, Module_SlD))     ! and the SoilDyn data
      p_FAST%NRotors = nED
      if (nED == 0) p_FAST%NRotors = min(1, FlexTopo_Count(p_FAST, Module_SED))
      p_FAST%NumBD = nBD
      IceDim = 1
      if (FlexTopo_Count(p_FAST, Module_IceD) > 0) IceDim = IceD_MaxLegs

      ! For now only ElastoDyn, BeamDyn, AeroDyn rotors, ServoDyn, SubDyn, HydroDyn, ExtPtfm and SoilDyn can have several instances
      do iRow = 1, size(p_FAST%FlexInst)
         select case (p_FAST%FlexInst(iRow)%ModID)
         case (Module_ED, Module_BD, Module_AD, Module_SrvD, Module_SD, Module_HD, Module_ExtPtfm, Module_SlD)
         case default
            if (p_FAST%FlexInst(iRow)%Ins > 1) then
               call SetErrStat(ErrID_Fatal, 'Module instance "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'": only one instance of this module type '// &
                               'is supported for now', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
         end select
      end do

      ! Module data arrays (as the legacy path allocates them, also for modules that are not used)
      if (nED > 0) then
         allocate(ED%Input       (InputAryLB:InputAryUB, p_FAST%NRotors), stat=ErrStat2); if (FailedAlloc("ED%Input")) return
         allocate(ED%InputTimes  (InputAryUB, p_FAST%NRotors           ), stat=ErrStat2); if (FailedAlloc("ED%InputTimes")) return
         allocate(ED%x           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%x")) return
         allocate(ED%xd          (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%xd")) return
         allocate(ED%z           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%z")) return
         allocate(ED%OtherSt     (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ED%OtherSt")) return
         allocate(ED%p           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%p")) return
         allocate(ED%y           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%y")) return
         allocate(ED%m           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("ED%m")) return
         allocate(Init%OutData_ED(p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_ED")) return
      end if
      allocate(BD%Input        (InputAryLB:InputAryUB, p_FAST%NumBD), stat=ErrStat2); if (FailedAlloc("BD%Input")) return
      allocate(BD%InputTimes   (InputAryUB,            p_FAST%NumBD), stat=ErrStat2); if (FailedAlloc("BD%InputTimes")) return
      allocate(BD%x            (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%x")) return
      allocate(BD%xd           (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%xd")) return
      allocate(BD%z            (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%z")) return
      allocate(BD%OtherSt      (p_FAST%NumBD,         StateAryUB   ), stat=ErrStat2); if (FailedAlloc("BD%OtherSt")) return
      allocate(BD%p            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%p")) return
      allocate(BD%y            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%y")) return
      allocate(BD%m            (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("BD%m")) return
      allocate(Init%OutData_BD (p_FAST%NumBD                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_BD")) return
      allocate(IfW%Input      (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("IfW%Input")) return
      allocate(IfW%InputTimes (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%InputTimes")) return
      allocate(IfW%x          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%x")) return
      allocate(IfW%xd         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%xd")) return
      allocate(IfW%z          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%z")) return
      allocate(IfW%OtherSt    (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IfW%OtherSt")) return
      allocate(SeaSt%Input      (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("SeaSt%Input")) return
      allocate(SeaSt%InputTimes (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%InputTimes")) return
      allocate(SeaSt%x          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%x")) return
      allocate(SeaSt%xd         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%xd")) return
      allocate(SeaSt%z          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%z")) return
      allocate(SeaSt%OtherSt    (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SeaSt%OtherSt")) return
      if (nAD > 0) then
         allocate(AD%Input           (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("AD%Input")) return
         allocate(AD%InputTimes      (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%InputTimes")) return
         allocate(AD%x               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%x")) return
         allocate(AD%xd              (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%xd")) return
         allocate(AD%z               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%z")) return
         allocate(AD%OtherSt         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("AD%OtherSt")) return
      end if
      allocate(SlD%Input           (InputAryLB:InputAryUB, nSlD), stat=ErrStat2); if (FailedAlloc("SlD%Input")) return
      allocate(SlD%InputTimes      (InputAryUB, nSlD), stat=ErrStat2); if (FailedAlloc("SlD%InputTimes")) return
      allocate(SlD%x               (nSlD, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%x")) return
      allocate(SlD%xd              (nSlD, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%xd")) return
      allocate(SlD%z               (nSlD, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%z")) return
      allocate(SlD%OtherSt         (nSlD, StateAryUB), stat=ErrStat2); if (FailedAlloc("SlD%OtherSt")) return
      allocate(SlD%p               (nSlD), stat=ErrStat2); if (FailedAlloc("SlD%p")) return
      allocate(SlD%y               (nSlD), stat=ErrStat2); if (FailedAlloc("SlD%y")) return
      allocate(SlD%m               (nSlD), stat=ErrStat2); if (FailedAlloc("SlD%m")) return
      allocate(Init%OutData_SlD(nSlD), stat=ErrStat2); if (FailedAlloc("Init%OutData_SlD")) return
      allocate(SD%Input           (InputAryLB:InputAryUB, nSD), stat=ErrStat2); if (FailedAlloc("SD%Input")) return
      allocate(SD%InputTimes      (InputAryUB, nSD          ), stat=ErrStat2); if (FailedAlloc("SD%InputTimes")) return
      allocate(SD%x               (nSD, StateAryUB          ), stat=ErrStat2); if (FailedAlloc("SD%x")) return
      allocate(SD%xd              (nSD, StateAryUB          ), stat=ErrStat2); if (FailedAlloc("SD%xd")) return
      allocate(SD%z               (nSD, StateAryUB          ), stat=ErrStat2); if (FailedAlloc("SD%z")) return
      allocate(SD%OtherSt         (nSD, StateAryUB          ), stat=ErrStat2); if (FailedAlloc("SD%OtherSt")) return
      allocate(SD%p               (nSD                     ), stat=ErrStat2); if (FailedAlloc("SD%p")) return
      allocate(SD%y               (nSD                     ), stat=ErrStat2); if (FailedAlloc("SD%y")) return
      allocate(SD%m               (nSD                     ), stat=ErrStat2); if (FailedAlloc("SD%m")) return
      allocate(Init%OutData_SD    (nSD                     ), stat=ErrStat2); if (FailedAlloc("Init%OutData_SD")) return
      allocate(ExtPtfm%Input      (InputAryLB:InputAryUB, nExtPtfm), stat=ErrStat2); if (FailedAlloc("ExtPtfm%Input")) return
      allocate(ExtPtfm%InputTimes (InputAryUB, nExtPtfm), stat=ErrStat2); if (FailedAlloc("ExtPtfm%InputTimes")) return
      allocate(ExtPtfm%x          (nExtPtfm, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%x")) return
      allocate(ExtPtfm%xd         (nExtPtfm, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%xd")) return
      allocate(ExtPtfm%z          (nExtPtfm, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%z")) return
      allocate(ExtPtfm%OtherSt    (nExtPtfm, StateAryUB), stat=ErrStat2); if (FailedAlloc("ExtPtfm%OtherSt")) return
      allocate(ExtPtfm%p          (nExtPtfm), stat=ErrStat2); if (FailedAlloc("ExtPtfm%p")) return
      allocate(ExtPtfm%y          (nExtPtfm), stat=ErrStat2); if (FailedAlloc("ExtPtfm%y")) return
      allocate(ExtPtfm%m          (nExtPtfm), stat=ErrStat2); if (FailedAlloc("ExtPtfm%m")) return
      allocate(Init%OutData_ExtPtfm(nExtPtfm), stat=ErrStat2); if (FailedAlloc("Init%OutData_ExtPtfm")) return
      allocate(HD%Input             (InputAryLB:InputAryUB, nHD), stat=ErrStat2); if (FailedAlloc("HD%Input")) return
      allocate(HD%InputTimes        (InputAryUB, nHD), stat=ErrStat2); if (FailedAlloc("HD%InputTimes")) return
      allocate(HD%x                 (nHD, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%x")) return
      allocate(HD%xd                (nHD, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%xd")) return
      allocate(HD%z                 (nHD, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%z")) return
      allocate(HD%OtherSt           (nHD, StateAryUB), stat=ErrStat2); if (FailedAlloc("HD%OtherSt")) return
      allocate(HD%p                 (nHD), stat=ErrStat2); if (FailedAlloc("HD%p")) return
      allocate(HD%y                 (nHD), stat=ErrStat2); if (FailedAlloc("HD%y")) return
      allocate(HD%m                 (nHD), stat=ErrStat2); if (FailedAlloc("HD%m")) return
      allocate(Init%OutData_HD(nHD), stat=ErrStat2); if (FailedAlloc("Init%OutData_HD")) return
      allocate(MAPp%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("MAPp%Input")) return
      allocate(MAPp%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%InputTimes")) return
      allocate(MAPp%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%x")) return
      allocate(MAPp%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%xd")) return
      allocate(MAPp%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MAPp%z")) return
      allocate(MD%Input         (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("MD%Input")) return
      allocate(MD%InputTimes    (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%InputTimes")) return
      allocate(MD%x             (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%x")) return
      allocate(MD%xd            (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%xd")) return
      allocate(MD%z             (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%z")) return
      allocate(MD%OtherSt       (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("MD%OtherSt")) return
      allocate(FEAM%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("FEAM%Input")) return
      allocate(FEAM%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%InputTimes")) return
      allocate(FEAM%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%x")) return
      allocate(FEAM%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%xd")) return
      allocate(FEAM%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%z")) return
      allocate(FEAM%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("FEAM%OtherSt")) return
      allocate(Orca%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("Orca%Input")) return
      allocate(Orca%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%InputTimes")) return
      allocate(Orca%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%x")) return
      allocate(Orca%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%xd")) return
      allocate(Orca%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%z")) return
      allocate(Orca%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("Orca%OtherSt")) return
      allocate(IceF%Input            (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("IceF%Input")) return
      allocate(IceF%InputTimes       (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%InputTimes")) return
      allocate(IceF%x                (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%x")) return
      allocate(IceF%xd               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%xd")) return
      allocate(IceF%z                (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%z")) return
      allocate(IceF%OtherSt          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("IceF%OtherSt")) return
      allocate(IceD%Input       (InputAryLB:InputAryUB, IceDim    ), stat=ErrStat2); if (FailedAlloc("IceD%Input")) return
      allocate(IceD%InputTimes  (InputAryUB,            IceDim    ), stat=ErrStat2); if (FailedAlloc("IceD%InputTimes")) return
      allocate(IceD%x           (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%x")) return
      allocate(IceD%xd          (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%xd")) return
      allocate(IceD%z           (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%z")) return
      allocate(IceD%OtherSt     (IceDim,                StateAryUB), stat=ErrStat2); if (FailedAlloc("IceD%OtherSt")) return
      allocate(IceD%p           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%p")) return
      allocate(IceD%y           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%y")) return
      allocate(IceD%m           (IceDim                           ), stat=ErrStat2); if (FailedAlloc("IceD%m")) return
      allocate(SrvD%Input       (InputAryLB:InputAryUB, p_FAST%NRotors), stat=ErrStat2); if (FailedAlloc("SrvD%Input")) return
      allocate(SrvD%InputTimes  (InputAryUB, p_FAST%NRotors           ), stat=ErrStat2); if (FailedAlloc("SrvD%InputTimes")) return
      allocate(SrvD%x           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%x")) return
      allocate(SrvD%xd          (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%xd")) return
      allocate(SrvD%z           (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%z")) return
      allocate(SrvD%OtherSt     (p_FAST%NRotors, StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SrvD%OtherSt")) return
      allocate(SrvD%p           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%p")) return
      allocate(SrvD%y           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%y")) return
      allocate(SrvD%m           (p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("SrvD%m")) return
      allocate(Init%OutData_SrvD(p_FAST%NRotors                       ), stat=ErrStat2); if (FailedAlloc("Init%OutData_SrvD")) return
      if (FlexTopo_Count(p_FAST, Module_SED) > 0) then
         allocate(SED%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("SED%Input")) return
         allocate(SED%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%InputTimes")) return
         allocate(SED%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%x")) return
         allocate(SED%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%xd")) return
         allocate(SED%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%z")) return
         allocate(SED%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("SED%OtherSt")) return
      end if
      if (FlexTopo_Count(p_FAST, Module_RD) > 0) then
         allocate(RD%Input       (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("RD%Input")) return
         allocate(RD%InputTimes  (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%InputTimes")) return
         allocate(RD%x           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%x")) return
         allocate(RD%xd          (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%xd")) return
         allocate(RD%z           (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%z")) return
         allocate(RD%OtherSt     (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("RD%OtherSt")) return
      end if
      if (FlexTopo_Count(p_FAST, Module_ADsk) > 0) then
         allocate(ADsk%Input           (InputAryLB:InputAryUB), stat=ErrStat2); if (FailedAlloc("ADsk%Input")) return
         allocate(ADsk%InputTimes      (InputAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%InputTimes")) return
         allocate(ADsk%x               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%x")) return
         allocate(ADsk%xd              (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%xd")) return
         allocate(ADsk%z               (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%z")) return
         allocate(ADsk%OtherSt         (StateAryUB           ), stat=ErrStat2); if (FailedAlloc("ADsk%OtherSt")) return
      end if
      if (nBD > 0) then
         call AllocAry(p_FAST%BDRotMap, p_FAST%NumBD, "BDRotMap", ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(p_FAST%BDBldMap, p_FAST%NumBD, "BDBldMap", ErrStat2, ErrMsg2); if (Failed()) return
         call AllocAry(p_FAST%BDRootFixed, p_FAST%NumBD, "BDRootFixed", ErrStat2, ErrMsg2); if (Failed()) return
         p_FAST%BDRotMap = 0
         p_FAST%BDBldMap = 0
         p_FAST%BDRootFixed = .false.
      end if
      p_FAST%BD_OutputSibling = .true.
      p_FAST%PlatformPosInit = 0.0_DbKi
      Init%OutData_IfW%WindFileInfo%MWS = 0.0_ReKi
      AirDens = 0.0_ReKi
      p_FAST%VTK_surface%NWaveElevPts = 0

      call FlexTopo_InitOrder(p_FAST, Order, nOrder, ErrStat2, ErrMsg2); if (Failed()) return

      do iOrd = 1, nOrder
         iInst = Order(iOrd)

         select case (p_FAST%FlexInst(iInst)%ModID)

         !-------------------------------------------------------------------------
         case (Module_ED)

            r = p_FAST%FlexInst(iInst)%Ins
            Init%InData_ED%Linearize = p_FAST%Linearize
            Init%InData_ED%CompAeroMaps = p_FAST%CompAeroMaps
            Init%InData_ED%RotSpeed = p_FAST%RotSpeedInit
            Init%InData_ED%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_ED%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_ED))
            ! With several rotors, each ElastoDyn instance writes its own files (<RootName>.ED<rotor>.sum, ...)
            if (p_FAST%NRotors > 1) Init%InData_ED%RootName = TRIM(Init%InData_ED%RootName)//TRIM(Num2LStr(r))
            ! The blades are in ElastoDyn unless a BeamDyn instance is connected to a blade root of this instance
            Init%InData_ED%CompElast = .not. FlexTopo_HasConn(p_FAST, 'ED'//TRIM(Num2LStr(r))//'.BLADEROOT', 'BD')
            Init%InData_ED%Gravity = p_FAST%Gravity
            Init%InData_ED%MHK = p_FAST%MHK
            Init%InData_ED%WtrDpth = p_FAST%WtrDpth
            Init%InData_ED%MirrorRotor = p_FAST%MirrorRotor(r)

            dt_module = p_FAST%DT
            CALL ED_Init(Init%InData_ED, ED%Input(INPUT_CURR, r), ED%p(r), ED%x(r, STATE_CURR), &
                         ED%xd(r, STATE_CURR), ED%z(r, STATE_CURR), ED%OtherSt(r, STATE_CURR), &
                         ED%y(r), ED%m(r), dt_module, Init%OutData_ED(r), ErrStat2, ErrMsg2)
            if (Failed()) return

            ! Numbered ports of this instance in the connection table: one BladeRoot port for each blade, and one Blade
            ! port for each blade unless the blades are modeled by BeamDyn instances
            call FlexTopo_CheckPorts(p_FAST, Module_ED, r, 'BLADEROOT', Init%OutData_ED(r)%NumBl, 'ElastoDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'"', &
                                     'named BladeRoot, one for each of its blades', '', ErrStat2, ErrMsg2, Quiet=.true.)
            if (Failed()) return
            if (ED%p(r)%BD4Blades) then
               ! The blades of an ElastoDyn instance are all BeamDyn instances or all in ElastoDyn: with BeamDyn on one
               ! blade root, ElastoDyn models none of the blades, so every blade root must carry a BeamDyn instance
               do b = 1, Init%OutData_ED(r)%NumBl
                  if (.not. FlexTopo_HasConn(p_FAST, 'ED'//TRIM(Num2LStr(r))//'.BLADEROOT('//TRIM(Num2LStr(b))//')', 'BD')) then
                     call SetErrStat(ErrID_Fatal, 'ElastoDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" has a BeamDyn instance on some '// &
                                     'of its blade roots but none on BladeRoot('//TRIM(Num2LStr(b))//'). The blades of an ElastoDyn instance '// &
                                     'are either all BeamDyn instances or all modeled by ElastoDyn.', ErrStat, ErrMsg, RoutineName)
                     call Cleanup(); return
                  end if
               end do
               call FlexTopo_CheckPorts(p_FAST, Module_ED, r, 'BLADE', 0, 'ElastoDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'"', &
                                        'named Blade, because its blades are modeled by BeamDyn instances', '', ErrStat2, ErrMsg2, Quiet=.true.)
            else
               call FlexTopo_CheckPorts(p_FAST, Module_ED, r, 'BLADE', Init%OutData_ED(r)%NumBl, 'ElastoDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'"', &
                                        'named Blade, one for each of its blades', '', ErrStat2, ErrMsg2, Quiet=.true.)
            end if
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_ED, 'ED', r, dt_module, p_FAST%DT, &
                              Init%OutData_ED(r)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=r)
            if (Failed()) return

            p_FAST%RotNumBld(r) = Init%OutData_ED(r)%NumBl
            p_FAST%GearBox_index = Init%OutData_ED(r)%GearBox_index
            p_FAST%PlatformPosInit = Init%OutData_ED(r)%PlatformPos

            if (p_FAST%CalcSteady) then
               if (EqualRealNos(Init%OutData_ED(r)%RotSpeed, 0.0_ReKi)) then
                  p_FAST%TrimCase = TrimCase_none
                  p_FAST%NLinTimes = 1
                  p_FAST%LinInterpOrder = 0
               elseif ( Init%OutData_ED(r)%isFixed_GenDOF ) then
                  p_FAST%TrimCase = TrimCase_none
               end if
            end if

         !-------------------------------------------------------------------------
         case (Module_BD)

            jj = p_FAST%FlexInst(iInst)%Ins
            Init%InData_BD%DynamicSolve = .TRUE.
            Init%InData_BD%Linearize = p_FAST%Linearize
            Init%InData_BD%CompAeroMaps = p_FAST%CompAeroMaps
            Init%InData_BD%gravity = [0.0_ReKi, 0.0_ReKi, -p_FAST%Gravity]
            Init%InData_BD%InputFile = p_FAST%FlexInst(iInst)%File

            ! The root is driven by the source port it is connected to. Without a connection the root is clamped at the
            ! reference position given under Options, and the beam is a cantilever.
            call FlexTopo_ConnSrc(p_FAST, 'BD'//TRIM(Num2LStr(jj))//'.ROOT', Src, HasRoot)
            if (.not. HasRoot .and. .not. FlexTopo_OptAt(p_FAST, iInst, AtPos)) then
               call SetErrStat(ErrID_Fatal, 'BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" has no connection into its Root port '// &
                               'and no reference position. Connect the root, or clamp it by giving its position under Options in the '// &
                               'module table ("at x y z").', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if

            ! A blade of a rotor if the source is an ElastoDyn blade root
            r = 0
            b = 0
            if (HasRoot) then
               call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
               if (TRIM(Abbr) == 'ED' .and. TRIM(PortName) == 'BLADEROOT') then
                  r = Ins
                  b = Idx
               end if
            end if
            p_FAST%BDRotMap(jj) = r
            p_FAST%BDBldMap(jj) = b
            p_FAST%BDRootFixed(jj) = .not. HasRoot   ! a root without a connection is clamped at its reference pose
            do kk = 1, jj - 1
               if (r > 0 .and. p_FAST%BDRotMap(kk) == r .and. p_FAST%BDBldMap(kk) == b) then
                  call SetErrStat(ErrID_Fatal, 'BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" is connected to blade root '// &
                                  TRIM(Num2LStr(b))//' of ElastoDyn instance '//TRIM(Num2LStr(r))//', which already carries another '// &
                                  'BeamDyn instance. A blade root can carry one BeamDyn blade.', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
            end do
            if (r > 0) then
               Init%InData_BD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_BD))&
                                         &//'.R'//TRIM(Num2LStr(r))//'.B'//TRIM(Num2LStr(b))
               Init%InData_BD%MirrorRotor = p_FAST%MirrorRotor(r)
            else
               Init%InData_BD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_BD))//TRIM(Num2LStr(jj))
               Init%InData_BD%MirrorRotor = .false.
            end if

            ! Reference pose of the root: the one given under Options ("at x y z", and "rot roll pitch yaw" in degrees),
            ! otherwise that of the source port. Without a given pose the module of the source port must be initialized
            ! already (fixed order of the first pass) and the port must be a single point. With a given pose and a source
            ! that is not initialized yet, the beam starts at rest in its reference pose; the second pass of the
            ! initialization (FlexTopo_InitMotion) then sets its states from the motion of the source port.
            HasAt = FlexTopo_OptAt(p_FAST, iInst, AtPos)
            HasRot = FlexTopo_OptRot(p_FAST, iInst, AtRot)
            if (HasRot .and. .not. HasAt) then
               call SetErrStat(ErrID_Fatal, 'BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": option "rot" needs the reference '// &
                               'position ("at x y z") as well', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            nullify(Mesh)
            if (HasRoot) then
               if (FlexTopo_SrcReady(Src)) then
                  call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
               end if
            end if
            if (.not. HasAt) then
               if (.not. associated(Mesh)) then
                  call SetErrStat(ErrID_Fatal, 'BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" cannot be initialized automatically: '// &
                                  'the module that drives its root ('//TRIM(Src)//') is initialized after it. Provide a reference '// &
                                  'position for "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" under Options in the module table ("at x y z").', &
                                  ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               else if (Mesh%Nnodes > 1) then
                  call SetErrStat(ErrID_Fatal, 'BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" cannot be initialized automatically: '// &
                                  'the port that drives its root ('//TRIM(Src)//') has several nodes. Provide a reference '// &
                                  'position for "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" under Options in the module table ("at x y z").', &
                                  ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
            end if

            if (HasAt) then
               Init%InData_BD%GlbPos = AtPos
               Init%InData_BD%GlbRot = AtRot
               if (associated(Mesh)) then
                  ! Joined by a rigid link to the nearest node of the source port, whose initial motion it takes
                  call FlexTopo_RigidLinkMotion(Mesh, AtPos, Init%InData_BD%RootDisp, Init%InData_BD%RootOri, Init%InData_BD%RootVel, LinkLen)
                  if (HasRot) Init%InData_BD%RootOri = MATMUL(AtRot, Init%InData_BD%RootOri)
                  if (LinkLen > 1.0E-3_R8Ki) call WrScr(' BeamDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": its reference position is '// &
                                                       TRIM(Num2LStr(LinkLen))//' m from port '//TRIM(Src)//'; the two are joined by a rigid link.')
               else
                  Init%InData_BD%RootDisp = 0.0_R8Ki
                  Init%InData_BD%RootOri = AtRot
                  Init%InData_BD%RootVel = 0.0_R8Ki
               end if
            else
               Init%InData_BD%GlbPos = Mesh%Position(:,1)
               Init%InData_BD%GlbRot = Mesh%RefOrientation(:,:,1)
               Init%InData_BD%RootDisp = Mesh%TranslationDisp(:,1)
               Init%InData_BD%RootOri = Mesh%Orientation(:,:,1)
               Init%InData_BD%RootVel(1:3) = Mesh%TranslationVel(:,1)
               Init%InData_BD%RootVel(4:6) = Mesh%RotationVel(:,1)
            end if

            dt_module = p_FAST%DT
            CALL BD_Init(Init%InData_BD, BD%Input(INPUT_CURR,jj), BD%p(jj), BD%x(jj,STATE_CURR), BD%xd(jj,STATE_CURR), BD%z(jj,STATE_CURR), &
                         BD%OtherSt(jj,STATE_CURR), BD%y(jj), BD%m(jj), dt_module, Init%OutData_BD(jj), ErrStat2, ErrMsg2)
            if (Failed()) return

            if (BD%p(jj)%BldMotionNodeLoc /= BD_MESH_QP) p_FAST%BD_OutputSibling = .false.
            if (p_FAST%CompAeroMaps .and. BD%p(jj)%BldMotionNodeLoc /= BD_MESH_FE) then
               call SetErrStat(ErrID_Fatal, "BeamDyn aero maps must have outputs at FE nodes.", ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if

            if (r > 0) then
               CALL MV_AddModule(m_Glue%ModData, Module_BD, 'BD', jj, dt_module, &
                                 p_FAST%DT, Init%OutData_BD(jj)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=r)
            else
               CALL MV_AddModule(m_Glue%ModData, Module_BD, 'BD', jj, dt_module, &
                                 p_FAST%DT, Init%OutData_BD(jj)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            end if
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_IfW)

            Init%InData_IfW%Linearize = p_FAST%Linearize
            Init%InData_IfW%InputFileName = p_FAST%FlexInst(iInst)%File
            Init%InData_IfW%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IfW))
            Init%InData_IfW%FilePassingMethod = 0_IntKi
            Init%InData_IfW%FixedWindFileRootName = .FALSE.
            Init%InData_IfW%OutputAccel = p_FAST%MHK /= MHK_None
            Init%InData_IfW%MHK = p_FAST%MHK
            Init%InData_IfW%WtrDpth = p_FAST%WtrDpth

            Init%InData_IfW%NumWindPoints = 0
            IF (FlexTopo_Count(p_FAST, Module_SrvD) > 0) Init%InData_IfW%NumWindPoints = Init%InData_IfW%NumWindPoints + 1

            ! Hub position and rotor radius of the first rotor (fixed rule)
            Init%InData_IfW%LidarEnabled = .true.
            if (nED > 0) then
               Init%InData_IfW%HubPosition = ED%y(1)%HubPtMotion%Position(:,1)
               Init%InData_IfW%RadAvg = Init%OutData_ED(1)%BladeLength
               if (nBD > 0) then
                  if (any(p_FAST%BDRotMap > 0)) then
                     Init%InData_IfW%RadAvg = 0.0_ReKi
                     do kk = 1, p_FAST%NumBD
                        if (p_FAST%BDRotMap(kk) == 0) cycle
                        Init%InData_IfW%RadAvg = Init%InData_IfW%RadAvg + TwoNorm(BD%y(kk)%BldMotion%Position(:,1) - BD%y(kk)%BldMotion%Position(:,BD%y(kk)%BldMotion%Nnodes))
                     end do
                     Init%InData_IfW%RadAvg = Init%InData_IfW%RadAvg / count(p_FAST%BDRotMap > 0)
                  end if
               end if
            else if (FlexTopo_Count(p_FAST, Module_SED) > 0) then
               Init%InData_IfW%HubPosition = SED%y%HubPtMotion%Position(:,1)
               Init%InData_IfW%RadAvg = Init%OutData_SED%BladeLength
            else
               Init%InData_IfW%LidarEnabled = .false.
               Init%InData_IfW%HubPosition = 0.0_ReKi
            end if

            if (p_FAST%MHK /= MHK_None) then
               Init%InData_IfW%HubPosition(3) = Init%InData_IfW%HubPosition(3) + p_FAST%WtrDpth
            end if

            IF (PRESENT(ExternInitData)) THEN
               Init%InData_IfW%Use4Dext = ExternInitData%FarmIntegration
               if (Init%InData_IfW%Use4Dext) then
                  Init%InData_IfW%FDext%n      = ExternInitData%windGrid_n
                  Init%InData_IfW%FDext%delta  = ExternInitData%windGrid_delta
                  Init%InData_IfW%FDext%pZero  = ExternInitData%windGrid_pZero
                  Init%InData_IfW%FDext%Vel   => ExternInitData%windGrid_data
               end if
            ELSE
               Init%InData_IfW%Use4Dext = .false.
            END IF

            if (nAD > 0) Init%InData_IfW%BoxExceedAllow = .true.

            dt_module = p_FAST%DT
            CALL InflowWind_Init(Init%InData_IfW, IfW%Input(1), IfW%p, IfW%x(STATE_CURR), IfW%xd(STATE_CURR), IfW%z(STATE_CURR), &
                                 IfW%OtherSt(STATE_CURR), IfW%y, IfW%m, dt_module, Init%OutData_IfW, ErrStat2, ErrMsg2)
            if (Failed()) return

            y_FAST%Lin%WindSpeed = Init%OutData_IfW%WindFileInfo%MWS

            CALL MV_AddModule(m_Glue%ModData, Module_IfW, 'IfW', 1, dt_module, p_FAST%DT, &
                              Init%OutData_IfW%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_AD)      ! all AeroDyn rotors (one row each) are initialized together

            IF (FlexTopo_Count(p_FAST, Module_IfW) > 0) Init%InData_AD%FlowField => Init%OutData_IfW%FlowField

            allocate(Init%InData_AD%rotors(nAD), stat=ErrStat2); if (FailedAlloc("Init%InData_AD%rotors")) return

            Init%InData_AD%Gravity = p_FAST%Gravity
            Init%InData_AD%Linearize = p_FAST%Linearize
            Init%InData_AD%CompAeroMaps = p_FAST%CompAeroMaps
            Init%InData_AD%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_AD%RootName = p_FAST%OutFileRoot
            Init%InData_AD%MHK = p_FAST%MHK
            Init%InData_AD%CompSeaSt = FlexTopo_Count(p_FAST, Module_SeaSt) > 0
            if ( p_FAST%MHK == MHK_None ) then
               Init%InData_AD%defFldDens = p_FAST%AirDens
            else
               Init%InData_AD%defFldDens = p_FAST%WtrDens
            end if
            Init%InData_AD%defKinVisc = p_FAST%KinVisc
            Init%InData_AD%defSpdSound = p_FAST%SpdSound
            Init%InData_AD%defPatm = p_FAST%Patm
            Init%InData_AD%defPvap = p_FAST%Pvap
            Init%InData_AD%WtrDpth = p_FAST%WtrDpth
            Init%InData_AD%MSL2SWL = p_FAST%MSL2SWL

            do iRow = 1, size(p_FAST%FlexInst)
               if (p_FAST%FlexInst(iRow)%ModID /= Module_AD) cycle
               r = p_FAST%FlexInst(iRow)%Ins

               ! Number of blades: the highest BladeRoot port of this rotor in the connection table
               nBl = FlexTopo_MaxPortIdx(p_FAST, Module_AD, r, 'BLADEROOT')
               if (nBl < 1 .or. nBl > 3) then
                  call SetErrStat(ErrID_Fatal, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'" must have one to three blades: '// &
                                  'connect its ports BladeRoot(1) to BladeRoot(n), with n from 1 to 3 (the highest connected is '// &
                                  TRIM(Num2LStr(nBl))//').', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
               call FlexTopo_CheckPorts(p_FAST, Module_AD, r, 'BLADE', nBl, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'"', &
                                        'named Blade, one for each of its blades (the highest BladeRoot port that is connected)', &
                                        '', ErrStat2, ErrMsg2, Quiet=.true.)
               if (Failed()) return
               Init%InData_AD%rotors(r)%NumBlades = nBl
               call AllocAry(Init%InData_AD%rotors(r)%BladeRootPosition, 3, nBl, 'BladeRootPosition', ErrStat2, ErrMsg2); if (Failed()) return
               call AllocAry(Init%InData_AD%rotors(r)%BladeRootOrientation, 3, 3, nBl, 'BladeRootOrientation', ErrStat2, ErrMsg2); if (Failed()) return

               Init%InData_AD%rotors(r)%RotSpeed = p_FAST%RotSpeedInit
               Init%InData_AD%rotors(r)%MirrorRotor = .false.
               Init%InData_AD%rotors(r)%AeroProjMod = -1
               if (FlexTopo_HasOpt(p_FAST, iRow, 'LiftingLine')) Init%InData_AD%rotors(r)%AeroProjMod = APM_LiftingLine

               ! Reference pose of the hub, the nacelle and the blade roots from their source ports
               call FlexTopo_ADConnSrc(r, 'HUB', Src, Found)
               if (.not. Found) then
                  call SetErrStat(ErrID_Fatal, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'" has no connection into its Hub port', &
                                  ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
               call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
               Init%InData_AD%rotors(r)%HubPosition = Mesh%Position(:,1)
               Init%InData_AD%rotors(r)%HubOrientation = Mesh%RefOrientation(:,:,1)

               ! The rotor that this AeroDyn rotor belongs to: that of the ElastoDyn (or Simplified-ElastoDyn) instance whose
               ! hub it is connected to; 0 if it is connected to anything else. What a rotor shares (the mirror flag, the
               ! airfoil commands of its ServoDyn instance) follows this connection, not the number of the AeroDyn row
               call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
               ADRotor(r) = 0
               if (TRIM(Abbr) == 'ED' .and. TRIM(PortName) == 'HUB') ADRotor(r) = Ins
               if (ADRotor(r) > 0) then
                  Init%InData_AD%rotors(r)%MirrorRotor = p_FAST%MirrorRotor(ADRotor(r))
                  ! The airfoil commands of the controller are per blade of the ElastoDyn instance
                  if (nBl /= p_FAST%RotNumBld(ADRotor(r))) then
                     call SetErrStat(ErrID_Fatal, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'" is on the hub of ElastoDyn instance '// &
                                     TRIM(Num2LStr(ADRotor(r)))//', which has '//TRIM(Num2LStr(p_FAST%RotNumBld(ADRotor(r))))// &
                                     ' blades, but '//TRIM(Num2LStr(nBl))//' of its BladeRoot ports are connected. The two '// &
                                     'numbers must be equal.', ErrStat, ErrMsg, RoutineName)
                     call Cleanup(); return
                  end if
               end if

               call FlexTopo_ADConnSrc(r, 'NACELLE', Src, Found)
               if (.not. Found) then
                  call SetErrStat(ErrID_Fatal, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'" has no connection into its Nacelle port', &
                                  ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
               call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
               Init%InData_AD%rotors(r)%NacellePosition = Mesh%Position(:,1)
               Init%InData_AD%rotors(r)%NacelleOrientation = Mesh%RefOrientation(:,:,1)

               do kk = 1, nBl
                  call FlexTopo_ConnSrc(p_FAST, 'AD'//TRIM(Num2LStr(r))//'.BLADEROOT('//TRIM(Num2LStr(kk))//')', Src, Found)
                  if (.not. Found) then
                     call SetErrStat(ErrID_Fatal, 'AeroDyn rotor "'//TRIM(p_FAST%FlexInst(iRow)%Name)//'" has no connection into BladeRoot('// &
                                     TRIM(Num2LStr(kk))//')', ErrStat, ErrMsg, RoutineName)
                     call Cleanup(); return
                  end if
                  call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
                  Init%InData_AD%rotors(r)%BladeRootPosition(:,kk) = Mesh%Position(:,1)
                  Init%InData_AD%rotors(r)%BladeRootOrientation(:,:,kk) = Mesh%RefOrientation(:,:,1)
               end do

               ! Option "at x y z": the whole rotor placed upright at this position
               HasAt = FlexTopo_OptAt(p_FAST, iRow, AtPos)
               if (HasAt) then
                  Init%InData_AD%rotors(r)%HubPosition = AtPos
                  Init%InData_AD%rotors(r)%NacellePosition = AtPos
                  Init%InData_AD%rotors(r)%HubOrientation = 0.0_R8Ki
                  Init%InData_AD%rotors(r)%NacelleOrientation = 0.0_R8Ki
                  Init%InData_AD%rotors(r)%BladeRootOrientation = 0.0_R8Ki
                  do ii = 1, 3
                     Init%InData_AD%rotors(r)%HubOrientation(ii, ii) = 1.0_R8Ki
                     Init%InData_AD%rotors(r)%NacelleOrientation(ii, ii) = 1.0_R8Ki
                     Init%InData_AD%rotors(r)%BladeRootOrientation(ii, ii, :) = 1.0_R8Ki
                  end do
                  do kk = 1, nBl
                     Init%InData_AD%rotors(r)%BladeRootPosition(:, kk) = AtPos
                  end do
               end if
            end do

            dt_module = p_FAST%DT
            CALL AD_Init(Init%InData_AD, AD%Input(INPUT_CURR), AD%p, AD%x(STATE_CURR), AD%xd(STATE_CURR), AD%z(STATE_CURR), &
                         AD%OtherSt(STATE_CURR), AD%y, AD%m, dt_module, Init%OutData_AD, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! The instance number is the AeroDyn rotor; the rotor number is the rotor it belongs to (0 for none)
            do r = nAD, 1, -1
               CALL MV_AddModule(m_Glue%ModData, Module_AD, 'AD', r, dt_module, p_FAST%DT, &
                                 Init%OutData_AD%rotors(r)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=ADRotor(r))
               if (Failed()) return
            end do

            if (p_FAST%MHK /= MHK_None .AND. FlexTopo_Count(p_FAST, Module_SeaSt) > 0) AD%p%WaveField => Init%OutData_SeaSt%WaveField

            if (p_FAST%CompAeroMaps) then
               CALL AllocAry(m_Glue%AM%HubOrientation, 3, 3, Init%InData_AD%rotors(1)%NumBlades, 'Hub orientation matrix', ErrStat2, ErrMsg2)
               if (Failed()) return
               theta = 0.0_R8Ki
               do kk = 1, Init%InData_AD%rotors(1)%NumBlades
                  theta(1) = TwoPi_R8 * (kk-1) / Init%InData_AD%rotors(1)%NumBlades
                  m_Glue%AM%HubOrientation(:,:,kk) = EulerConstruct(theta)
               end do
            end if

            AirDens = Init%OutData_AD%rotors(1)%AirDens

         !-------------------------------------------------------------------------
         case (Module_SrvD)    ! attached, by the existing rules, to the ElastoDyn instance with the same number

            r = p_FAST%FlexInst(iInst)%Ins
            iRot = r

            Init%InData_SrvD%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_SrvD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SrvD))
            ! With several rotors, each ServoDyn instance writes its own files (<RootName>.SrvD<rotor>.sum, ...) and
            ! hands its own root name to its controller
            if (p_FAST%NRotors > 1) Init%InData_SrvD%RootName = TRIM(Init%InData_SrvD%RootName)//TRIM(Num2LStr(r))
            Init%InData_SrvD%TightED = (p_FAST%ModCoupling == TightCouplingFixed) .or. (p_FAST%ModCoupling == TightCouplingAdaptive)
            Init%InData_SrvD%NumBl = p_FAST%RotNumBld(r)
            Init%InData_SrvD%Gravity = [0.0_ReKi, 0.0_ReKi, -p_FAST%Gravity]
            Init%InData_SrvD%TMax = p_FAST%TMax
            Init%InData_SrvD%AirDens = AirDens
            Init%InData_SrvD%AvgWindSpeed = Init%OutData_IfW%WindFileInfo%MWS
            Init%InData_SrvD%Linearize = p_FAST%Linearize
            Init%InData_SrvD%TrimCase = p_FAST%TrimCase
            Init%InData_SrvD%TrimGain = p_FAST%TrimGain
            Init%InData_SrvD%InterpOrder = p_FAST%InterpOrder

            if (allocated(Init%InData_SrvD%BlPitchInit)) deallocate(Init%InData_SrvD%BlPitchInit)
            if (allocated(Init%InData_SrvD%BladeRootRefPos)) deallocate(Init%InData_SrvD%BladeRootRefPos)
            if (allocated(Init%InData_SrvD%BladeRootTransDisp)) deallocate(Init%InData_SrvD%BladeRootTransDisp)
            if (allocated(Init%InData_SrvD%BladeRootRefOrient)) deallocate(Init%InData_SrvD%BladeRootRefOrient)
            if (allocated(Init%InData_SrvD%BladeRootOrient)) deallocate(Init%InData_SrvD%BladeRootOrient)

            call AllocAry(Init%InData_SrvD%BlPitchInit, p_FAST%RotNumBld(r), 'Init%InData_SrvD%BlPitchInit', ErrStat2, ErrMsg2); if (Failed()) return
            call AllocAry(Init%InData_SrvD%BladeRootRefPos, 3, p_FAST%RotNumBld(r), 'Init%InData_SrvD%BladeRootRefPos', ErrStat2, ErrMsg2); if (Failed()) return
            call AllocAry(Init%InData_SrvD%BladeRootTransDisp, 3, p_FAST%RotNumBld(r), 'Init%InData_SrvD%BladeRootTransDisp', ErrStat2, ErrMsg2); if (Failed()) return
            call AllocAry(Init%InData_SrvD%BladeRootRefOrient, 3, 3, p_FAST%RotNumBld(r), 'Init%InData_SrvD%BladeRootRefOrient', ErrStat2, ErrMsg2); if (Failed()) return
            call AllocAry(Init%InData_SrvD%BladeRootOrient, 3, 3, p_FAST%RotNumBld(r), 'Init%InData_SrvD%BladeRootOrient', ErrStat2, ErrMsg2); if (Failed()) return

            if (nED == 0) then      ! attached to Simplified-ElastoDyn
               Init%InData_SrvD%NacRefPos(1:3) = SED%y%NacelleMotion%Position(1:3,1)
               Init%InData_SrvD%NacTransDisp(1:3) = SED%y%NacelleMotion%TranslationDisp(1:3,1)
               Init%InData_SrvD%NacRefOrient(1:3,1:3) = SED%y%NacelleMotion%RefOrientation(1:3,1:3,1)
               Init%InData_SrvD%NacOrient(1:3,1:3) = SED%y%NacelleMotion%Orientation(1:3,1:3,1)
               Init%InData_SrvD%TwrBaseRefPos = 0.0_ReKi
               Init%InData_SrvD%TwrBaseTransDisp = 0.0_R8Ki
               Init%InData_SrvD%TwrBaseRefOrient = 0.0_R8Ki
               Init%InData_SrvD%TwrBaseOrient = 0.0_R8Ki
               Init%InData_SrvD%PtfmRefPos(1:3) = SED%y%PlatformPtMesh%Position(1:3,1)
               Init%InData_SrvD%PtfmTransDisp(1:3) = SED%y%PlatformPtMesh%TranslationDisp(1:3,1)
               Init%InData_SrvD%PtfmRefOrient(1:3,1:3)= SED%y%PlatformPtMesh%RefOrientation(1:3,1:3,1)
               Init%InData_SrvD%PtfmOrient(1:3,1:3) = SED%y%PlatformPtMesh%Orientation(1:3,1:3,1)
               Init%InData_SrvD%RotSpeedRef = Init%OutData_SED%RotSpeed
               Init%InData_SrvD%BlPitchInit = Init%OutData_SED%BlPitch
               do kk = 1, p_FAST%RotNumBld(r)
                  Init%InData_SrvD%BladeRootRefPos(:,kk) = SED%y%BladeRootMotion(kk)%Position(:,1)
                  Init%InData_SrvD%BladeRootTransDisp(:,kk) = SED%y%BladeRootMotion(kk)%TranslationDisp(:,1)
                  Init%InData_SrvD%BladeRootRefOrient(:,:,kk)= SED%y%BladeRootMotion(kk)%RefOrientation(:,:,1)
                  Init%InData_SrvD%BladeRootOrient(:,:,kk) = SED%y%BladeRootMotion(kk)%Orientation(:,:,1)
               end do
            else
               Init%InData_SrvD%NacRefPos(1:3) = ED%y(r)%NacelleMotion%Position(1:3,1)
               Init%InData_SrvD%NacTransDisp(1:3) = ED%y(r)%NacelleMotion%TranslationDisp(1:3,1)
               Init%InData_SrvD%NacRefOrient(1:3,1:3) = ED%y(r)%NacelleMotion%RefOrientation(1:3,1:3,1)
               Init%InData_SrvD%NacOrient(1:3,1:3) = ED%y(r)%NacelleMotion%Orientation(1:3,1:3,1)
               Init%InData_SrvD%TwrBaseRefPos = Init%OutData_ED(r)%TwrBaseRefPos
               Init%InData_SrvD%TwrBaseTransDisp = Init%OutData_ED(r)%TwrBaseTransDisp
               Init%InData_SrvD%TwrBaseRefOrient = Init%OutData_ED(r)%TwrBaseRefOrient
               Init%InData_SrvD%TwrBaseOrient = Init%OutData_ED(r)%TwrBaseOrient
               Init%InData_SrvD%PtfmRefPos(1:3) = ED%y(r)%PlatformPtMesh%Position(1:3,1)
               Init%InData_SrvD%PtfmTransDisp(1:3) = ED%y(r)%PlatformPtMesh%TranslationDisp(1:3,1)
               Init%InData_SrvD%PtfmRefOrient(1:3,1:3)= ED%y(r)%PlatformPtMesh%RefOrientation(1:3,1:3,1)
               Init%InData_SrvD%PtfmOrient(1:3,1:3) = ED%y(r)%PlatformPtMesh%Orientation(1:3,1:3,1)
               Init%InData_SrvD%RotSpeedRef = Init%OutData_ED(r)%RotSpeed
               Init%InData_SrvD%BlPitchInit = Init%OutData_ED(r)%BlPitch

               do kk = 1, p_FAST%RotNumBld(r)
                  Init%InData_SrvD%BladeRootRefPos(:,kk) = ED%y(r)%BladeRootMotion(kk)%Position(:,1)
                  Init%InData_SrvD%BladeRootTransDisp(:,kk) = ED%y(r)%BladeRootMotion(kk)%TranslationDisp(:,1)
                  Init%InData_SrvD%BladeRootRefOrient(:,:,kk)= ED%y(r)%BladeRootMotion(kk)%RefOrientation(:,:,1)
                  Init%InData_SrvD%BladeRootOrient(:,:,kk) = ED%y(r)%BladeRootMotion(kk)%Orientation(:,:,1)
               end do
            end if

            IF (FlexTopo_Count(p_FAST, Module_IfW) > 0) THEN
               Init%InData_SrvD%SensorType = IfW%p%lidar%SensorType
               Init%InData_SrvD%NumBeam = IfW%p%lidar%NumBeam
               Init%InData_SrvD%NumPulseGate = IfW%p%lidar%NumPulseGate
            END IF

            call SetSrvDCableControls(p_FAST%FlexInst(iInst)%InsSD, p_FAST%FlexInst(iInst)%InsMD > 0)
            if (ErrStat >= AbortErrLev) return

            dt_module = p_FAST%DT
            CALL SrvD_Init(Init%InData_SrvD, SrvD%Input(INPUT_CURR, r), SrvD%p(r), &
                           SrvD%x(r, STATE_CURR), SrvD%xd(r, STATE_CURR), &
                           SrvD%z(r, STATE_CURR), SrvD%OtherSt(r, STATE_CURR), &
                           SrvD%y(r), SrvD%m(r), dt_module, Init%OutData_SrvD(r), ErrStat2, ErrMsg2 )
            if (Failed()) return
            p_FAST%RotSrvD(r) = .true.

            IF (FlexTopo_Count(p_FAST, Module_IfW) > 0) THEN
               Init%InData_SrvD%SensorType = IfW%p%lidar%SensorType
               Init%InData_SrvD%NumBeam = IfW%p%lidar%NumBeam
               Init%InData_SrvD%NumPulseGate = IfW%p%lidar%NumPulseGate
            else
               Init%InData_SrvD%SensorType = 0
               Init%InData_SrvD%NumBeam = 0
               Init%InData_SrvD%NumPulseGate = 0
            END IF

            CALL MV_AddModule(m_Glue%ModData, Module_SrvD, 'SrvD', r, dt_module, p_FAST%DT, &
                              Init%OutData_SrvD(r)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=r)
            if (Failed()) return

            IF ( Init%OutData_SrvD(r)%UseHSSBrake .and. nED > 0 ) THEN
               IF ( ED%p(r)%method == Method_RK4 ) THEN
                  CALL SetErrStat(ErrID_Fatal,'ElastoDyn must use the AB4 or ABM4 integration method to implement high-speed shaft braking.',ErrStat,ErrMsg,RoutineName)
               ENDIF
            END IF
            if (nED == 0) then
               if (allocated(SrvD%Input(INPUT_CURR, r)%BStCMotionMesh) .or. allocated(SrvD%Input(INPUT_CURR, r)%NStCMotionMesh) .or. &
                   allocated(SrvD%Input(INPUT_CURR, r)%TStCMotionMesh) .or. allocated(SrvD%Input(INPUT_CURR, r)%SStCMotionMesh)) &
                  call SetErrStat(ErrID_Fatal,'Structural controls from ServoDyn are not compatible with the Simplified-ElastoDyn module (SED)',ErrStat,ErrMsg,RoutineName)
            end if
            if (ErrStat >= AbortErrLev) return

         !-------------------------------------------------------------------------
         case (Module_SED)

            Init%InData_SED%Linearize = p_FAST%Linearize
            Init%InData_SED%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_SED%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SED))
            Init%InData_SED%MirrorRotor = p_FAST%MirrorRotor(1)

            dt_module = p_FAST%DT
            CALL SED_Init( Init%InData_SED, SED%Input(1), SED%p, SED%x(STATE_CURR), SED%xd(STATE_CURR), SED%z(STATE_CURR), SED%OtherSt(STATE_CURR), &
                           SED%y, SED%m, dt_module, Init%OutData_SED, ErrStat2, ErrMsg2 )
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_SED, 'SED', 1, dt_module, p_FAST%DT, &
                              Init%OutData_SED%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=1)
            if (Failed()) return

            p_FAST%RotNumBld(1) = Init%OutData_SED%NumBl

         !-------------------------------------------------------------------------
         case (Module_RD)

            Init%InData_RD%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_RD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_RD))
            Init%InData_RD%UseInputFile = .true.
            Init%InData_RD%Gravity = p_FAST%Gravity
            Init%InData_RD%Linearize = p_FAST%Linearize
            Init%InData_RD%TightCoupled = p_FAST%ModCoupling /= LooseCoupling

            dt_module = p_FAST%DT
            CALL RD_Init( Init%InData_RD, RD%Input(1), RD%p, RD%x(STATE_CURR), RD%xd(STATE_CURR), RD%z(STATE_CURR), RD%OtherSt(STATE_CURR), &
                          RD%y, RD%m, dt_module, Init%OutData_RD, ErrStat2, ErrMsg2 )
            if (Failed()) return

            ! The connection table says what each port couples to; here only the port numbers are checked
            call FlexTopo_CheckPorts(p_FAST, Module_RD, 1, 'PORT', RD%p%NPort, 'RigidDyn', 'in its PORT POINTS table', &
                                     'No loads act on its points.', ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_RD, 'RD', 1, dt_module, p_FAST%DT, &
                              Init%OutData_RD%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=1)
            if (Failed()) return

            ! Initial position of the platform: the body behind the port that drives HydroDyn's reference point
            p_FAST%PlatformPosInit = 0.0_DbKi
            call FlexTopo_ConnSrc(p_FAST, 'HD1.PRP', Src, Found)
            if (Found) then
               call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
               if (TRIM(Abbr) == 'RD') then
                  call FlexTopo_SrcPose6(Src, p_FAST%PlatformPosInit); if (Failed()) return
               end if
            end if

         !-------------------------------------------------------------------------
         case (Module_SeaSt)

            Init%InData_SeaSt%TMax = p_FAST%TMax
            Init%InData_SeaSt%Gravity = p_FAST%Gravity
            Init%InData_SeaSt%defWtrDens = p_FAST%WtrDens
            Init%InData_SeaSt%defWtrDpth = p_FAST%WtrDpth
            Init%InData_SeaSt%defMSL2SWL = p_FAST%MSL2SWL
            Init%InData_SeaSt%MHK = p_FAST%MHK
            Init%InData_SeaSt%UseInputFile = .TRUE.
            Init%InData_SeaSt%Linearize = p_FAST%Linearize
            Init%InData_SeaSt%hasIce = FlexTopo_Count(p_FAST, Module_IceF) + FlexTopo_Count(p_FAST, Module_IceD) > 0
            Init%InData_SeaSt%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_SeaSt%OutRootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_SeaSt))
            Init%InData_SeaSt%WaveTimeShift = 0.0_DbKi
            Init%InData_SeaSt%WaveFieldMod = p_FAST%WaveFieldMod
            Init%InData_SeaSt%PtfmLocationX = p_FAST%TurbinePos(1)
            Init%InData_SeaSt%PtfmLocationY = p_FAST%TurbinePos(2)

            IF ( p_FAST%MHK /= MHK_None .AND. FlexTopo_Count(p_FAST, Module_IfW) > 0) THEN
               Init%InData_SeaSt%CurrField => Init%OutData_IfW%FlowField
               Init%InData_SeaSt%hasCurrField = .TRUE.
            ELSE
               Init%InData_SeaSt%hasCurrField = .FALSE.
            END IF

            if (p_FAST%WrVTK == VTK_Animate .and. p_FAST%VTK_Type == VTK_Surf) Init%InData_SeaSt%SurfaceVis = .true.

            dt_module = p_FAST%DT
            CALL SeaSt_Init(Init%InData_SeaSt, SeaSt%Input(1), SeaSt%p, SeaSt%x(STATE_CURR), SeaSt%xd(STATE_CURR), SeaSt%z(STATE_CURR), &
                            SeaSt%OtherSt(STATE_CURR), SeaSt%y, SeaSt%m, dt_module, Init%OutData_SeaSt, ErrStat2, ErrMsg2)
            if (Failed()) return

            call MV_AddModule(m_Glue%ModData, Module_SeaSt, 'SEA', 1, dt_module, p_FAST%DT, &
                              Init%OutData_SeaSt%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

            if (allocated(Init%OutData_SeaSt%WaveElevVisGrid)) then
               p_FAST%VTK_surface%NWaveElevPts(1) = size(Init%OutData_SeaSt%WaveElevVisX)
               p_FAST%VTK_surface%NWaveElevPts(2) = size(Init%OutData_SeaSt%WaveElevVisY)
            else
               p_FAST%VTK_surface%NWaveElevPts(1) = 0
               p_FAST%VTK_surface%NWaveElevPts(2) = 0
            endif

         !-------------------------------------------------------------------------
         case (Module_ADsk)

            ! AeroDisk is handled by instance number so that several instances can be allowed later; for now there is one
            Init%InData_ADsk%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_ADsk%RootName = p_FAST%OutFileRoot

            ! AeroDisk acts on the hub of an ElastoDyn instance: hub pose, rotor radius and mirror flag come from it
            call FlexTopo_ConnSrc(p_FAST, 'ADSK'//TRIM(Num2LStr(p_FAST%FlexInst(iInst)%Ins))//'.HUB', Src, Found)
            if (.not. Found) then
               call SetErrStat(ErrID_Fatal, 'AeroDisk instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" has no connection into its Hub port', &
                               ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
            if (TRIM(Abbr) /= 'ED' .or. TRIM(PortName) /= 'HUB') then
               call SetErrStat(ErrID_Fatal, 'The Hub port of AeroDisk instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" must be connected to the '// &
                               'Hub port of an ElastoDyn instance', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            if (ED%p(Ins)%BD4Blades) then
               call SetErrStat(ErrID_Fatal, 'AeroDisk instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" cannot be used on an ElastoDyn instance '// &
                               'whose blades are BeamDyn instances', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
            Init%InData_ADsk%HubPosition = Mesh%Position(:,1)
            Init%InData_ADsk%HubOrientation = Mesh%RefOrientation(:,:,1)
            Init%InData_ADsk%RotorRad = Init%OutData_ED(Ins)%HubRad + Init%OutData_ED(Ins)%BladeLength
            Init%InData_ADsk%MirrorRotor = p_FAST%MirrorRotor(Ins)

            Init%InData_ADsk%defAirDens = p_FAST%AirDens
            Init%InData_ADsk%Linearize = p_FAST%Linearize
            Init%InData_ADsk%UseInputFile = .true.
            IF (FlexTopo_Count(p_FAST, Module_IfW) > 0) Init%InData_ADsk%FlowField => Init%OutData_IfW%FlowField

            dt_module = p_FAST%DT
            CALL ADsk_Init( Init%InData_ADsk, ADsk%Input(1), ADsk%p, ADsk%x(STATE_CURR), ADsk%xd(STATE_CURR), ADsk%z(STATE_CURR), &
                            ADsk%OtherSt(STATE_CURR), ADsk%y, ADsk%m, dt_module, Init%OutData_ADsk, ErrStat2, ErrMsg2 )
            if (Failed()) return

            call MV_AddModule(m_Glue%ModData, Module_ADsk, 'ADsk', 1, dt_module, p_FAST%DT, &
                              Init%OutData_ADsk%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, iRotor=Ins)   ! the rotor of the ElastoDyn instance it is on
            if (Failed()) return

            AirDens = Init%OutData_ADsk%AirDens

         !-------------------------------------------------------------------------
         case (Module_SlD)     ! before SubDyn, which takes the soil stiffness from it

            if (FlexTopo_Count(p_FAST, Module_SD) == 0) then
               call SetErrStat(ErrID_Fatal, "SoilDyn requires a SubDyn instance", ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if

            iSlD = p_FAST%FlexInst(iInst)%Ins

            ! SoilDyn hands its stiffness to the SubDyn instance that drives its Soil port
            call FlexTopo_ConnSrc(p_FAST, 'SLD'//TRIM(Num2LStr(iSlD))//'.SOIL', Src, Found)
            Abbr = ''
            if (Found) call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2)
            if (TRIM(Abbr) /= 'SD') then
               call SetErrStat(ErrID_Fatal, 'SoilDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" needs a connection from a SubDyn instance '// &
                               'into its Soil port', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if

            ! A SubDyn instance takes the soil stiffness of one SoilDyn instance only
            do jSlD = 1, iSlD - 1
               call FlexTopo_ConnSrc(p_FAST, 'SLD'//TRIM(Num2LStr(jSlD))//'.SOIL', Src, Found)
               if (.not. Found) cycle
               call FlexTopo_ParseSpec(Src, Abbr, Ins2, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
               if (TRIM(Abbr) == 'SD' .and. Ins2 == Ins) then
                  call SetErrStat(ErrID_Fatal, 'SoilDyn instances '//TRIM(Num2LStr(jSlD))//' and '//TRIM(Num2LStr(iSlD))//' are both connected to SubDyn instance '// &
                                  TRIM(Num2LStr(Ins))//'; a SubDyn instance takes the soil stiffness of one SoilDyn instance only', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
            end do

            Init%InData_SlD%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_SlD%RootName = p_FAST%OutFileRoot
            Init%InData_SlD%WtrDpth = p_FAST%WtrDpth

            dt_module = p_FAST%DT
            CALL SlD_Init(Init%InData_SlD, SlD%Input(1, iSlD), SlD%p(iSlD), &
                          SlD%x(iSlD, STATE_CURR), SlD%xd(iSlD, STATE_CURR), &
                          SlD%z(iSlD, STATE_CURR), SlD%OtherSt(iSlD, STATE_CURR), &
                          SlD%y(iSlD), SlD%m(iSlD), dt_module, Init%OutData_SlD(iSlD), ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_SlD, 'SlD', iSlD, dt_module, p_FAST%DT, &
                              Init%OutData_SlD(iSlD)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_SD)

            iSD = p_FAST%FlexInst(iInst)%Ins
            SDName = 'SD'//TRIM(Num2LStr(iSD))

            ! The initialization input is used again for each instance
            call SD_DestroyInitInput(Init%InData_SD, ErrStat2, ErrMsg2); if (Failed()) return

            Init%InData_SD%Linearize = p_FAST%Linearize
            Init%InData_SD%g = p_FAST%Gravity
            Init%InData_SD%SDInputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_SD%RootName = p_FAST%OutFileRoot
            Init%InData_SD%InstNum = 0       ! output files <root>.SD.* with one instance, <root>.SD1.*, <root>.SD2.* with several
            if (FlexTopo_Count(p_FAST, Module_SD) > 1) Init%InData_SD%InstNum = iSD

            ! Soil stiffness from SoilDyn, for the SubDyn instance that drives the Soil port
            Init%InData_SD%SlDNonLinear = .false.
            Found = .false.
            do jSlD = 1, FlexTopo_Count(p_FAST, Module_SlD)
               call FlexTopo_ConnSrc(p_FAST, 'SLD'//TRIM(Num2LStr(jSlD))//'.SOIL', Src, Found)
               if (Found) then
                  call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
                  Found = TRIM(Abbr) == 'SD' .and. Ins == iSD
               end if
               if (Found) exit      ! jSlD is the SoilDyn instance of this SubDyn instance
            end do
            if (Found) then
               Init%InData_SD%SlDNonLinear = SlD%p(jSlD)%UseREDWINinterface
               if (allocated(SlD%p(jSlD)%Stiffness)) then
                  Init%InData_SD%SoilStiffness = SlD%p(jSlD)%Stiffness
               endif
               if (SlD%Input(INPUT_CURR, jSlD)%SoilMesh%Initialized) then
                  call MeshCopy(SrcMesh  = SlD%y(jSlD)%SoilMesh, &
                                DestMesh = Init%InData_SD%SoilMesh, &
                                CtrlCode = MESH_COUSIN, &
                                IOS      = COMPONENT_OUTPUT, &
                                ErrStat  = ErrStat2, &
                                ErrMess  = ErrMsg2)
               endif
            endif

            if (FlexTopo_Count(p_FAST, Module_HD) > 0) then
               Init%InData_SD%WtrDpth = Init%OutData_SeaSt%WaveField%WtrDpth
            else
               Init%InData_SD%WtrDpth = 0.0_ReKi
            end if

            Init%InData_SD%SubRotateZ = 0.0

            ! Reference position of each transition piece: the one given under Options ("at(k) x y z"), which takes
            ! precedence, otherwise that of the source port it is connected to. Without a given position the module of
            ! the source port must be initialized already (fixed order of the first pass) and the port must be a
            ! single point. With a given position and a source that is not initialized yet, the second pass of the
            ! initialization (FlexTopo_InitMotion) sets the motion of the transition piece from the source port.
            ! A SubDyn instance without a connected transition piece stands alone: fixed at its reaction joints without
            ! interface joints, or floating on its own rigid-body motion. SubDyn compares the number with its input file.
            nBl = FlexTopo_MaxPortIdx(p_FAST, Module_SD, iSD, 'TP')
            ! Every transition piece up to the highest connected one must be connected. This is checked before anything is
            ! sized by that number, so that a mistyped large number is reported as a missing connection.
            do kk = 1, nBl
               call FlexTopo_ConnSrc(p_FAST, TRIM(SDName)//'.TP('//TRIM(Num2LStr(kk))//')', Src, Found)
               if (.not. Found) then
                  call SetErrStat(ErrID_Fatal, 'SubDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" has no connection into TP('// &
                                  TRIM(Num2LStr(kk))//')', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
            end do
            if (FlexTopo_MaxAtNum(p_FAST, iInst) > nBl) then
               call SetErrStat(ErrID_Fatal, 'SubDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": option "at('// &
                               TRIM(Num2LStr(FlexTopo_MaxAtNum(p_FAST, iInst)))//')" gives the reference position of a '// &
                               'transition piece that has no connection (connected transition pieces: '// &
                               TRIM(Num2LStr(nBl))//')', ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            Init%InData_SD%nTP = nBl
            call AllocAry(Init%InData_SD%TP_RefPoint, 3, nBl, "TP_RefPoint", ErrStat2, ErrMsg2); if (Failed()) return
            do kk = 1, nBl
               if (FlexTopo_OptAtNum(p_FAST, iInst, kk, AtPos)) then
                  Init%InData_SD%TP_RefPoint(:,kk) = AtPos
                  cycle
               end if
               call FlexTopo_ConnSrc(p_FAST, TRIM(SDName)//'.TP('//TRIM(Num2LStr(kk))//')', Src, Found)
               nullify(Mesh)
               if (FlexTopo_SrcReady(Src)) then
                  call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
               end if
               if (.not. associated(Mesh)) then
                  call SetErrStat(ErrID_Fatal, 'SubDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": the reference position of TP('// &
                                  TRIM(Num2LStr(kk))//') cannot be set automatically: the module that drives it ('//TRIM(Src)// &
                                  ') is initialized after SubDyn. Provide the position under Options in the module table ("at('// &
                                  TRIM(Num2LStr(kk))//') x y z").', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               else if (Mesh%Nnodes /= 1) then
                  call SetErrStat(ErrID_Fatal, 'SubDyn instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": the reference position of TP('// &
                                  TRIM(Num2LStr(kk))//') cannot be set automatically: the port that drives it ('//TRIM(Src)// &
                                  ') is not a single point. Provide the position under Options in the module table ("at('// &
                                  TRIM(Num2LStr(kk))//') x y z").', ErrStat, ErrMsg, RoutineName)
                  call Cleanup(); return
               end if
               Init%InData_SD%TP_RefPoint(:,kk) = Mesh%Position(:,1)
            end do

            dt_module = p_FAST%DT
            CALL SD_Init(Init%InData_SD, SD%Input(1, iSD), SD%p(iSD), &
                         SD%x(iSD, STATE_CURR), SD%xd(iSD, STATE_CURR), &
                         SD%z(iSD, STATE_CURR), SD%OtherSt(iSD, STATE_CURR), &
                         SD%y(iSD), SD%m(iSD), dt_module, Init%OutData_SD(iSD), ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_SD, 'SD', iSD, dt_module, p_FAST%DT, &
                              Init%OutData_SD(iSD)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! The initial pose of a module that this instance drives is taken from the source end of its connection
            ! (FlexTopo_SrcPose6), not from one platform pose of the model

         !-------------------------------------------------------------------------
         case (Module_ExtPtfm)

            iExtPtfm = p_FAST%FlexInst(iInst)%Ins
            ExtPtfmName = 'EXTPTFM'//TRIM(Num2LStr(iExtPtfm))
            Init%InData_ExtPtfm%InputFile = p_FAST%FlexInst(iInst)%File
            ! Output files <root>.ExtPtfm.* with one instance, <root>.ExtPtfm1.*, <root>.ExtPtfm2.* with several
            Init%InData_ExtPtfm%RootName = trim(p_FAST%OutFileRoot)//'.'//y_FAST%Module_Abrev(Module_ExtPtfm)
            if (FlexTopo_Count(p_FAST, Module_ExtPtfm) > 1) Init%InData_ExtPtfm%RootName = TRIM(Init%InData_ExtPtfm%RootName)//TRIM(Num2LStr(iExtPtfm))
            Init%InData_ExtPtfm%Linearize = p_FAST%Linearize

            ! Reference position from the source port of the platform of this instance
            call FlexTopo_ConnSrc(p_FAST, TRIM(ExtPtfmName)//'.PLATFORM', Src, Found)
            if (.not. Found) then
               call SetErrStat(ErrID_Fatal, 'ExtPtfm instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'" has no connection into its Platform port', &
                               ErrStat, ErrMsg, RoutineName)
               call Cleanup(); return
            end if
            call FlexTopo_SrcMesh(Src, Mesh); if (Failed()) return
            Init%InData_ExtPtfm%PtfmRefxt = Mesh%Position(1,1)
            Init%InData_ExtPtfm%PtfmRefyt = Mesh%Position(2,1)
            Init%InData_ExtPtfm%PtfmRefzt = Mesh%Position(3,1)

            dt_module = p_FAST%DT
            CALL ExtPtfm_Init(Init%InData_ExtPtfm, ExtPtfm%Input(1, iExtPtfm), ExtPtfm%p(iExtPtfm), &
                              ExtPtfm%x(iExtPtfm, STATE_CURR), ExtPtfm%xd(iExtPtfm, STATE_CURR), &
                              ExtPtfm%z(iExtPtfm, STATE_CURR), ExtPtfm%OtherSt(iExtPtfm, STATE_CURR), &
                              ExtPtfm%y(iExtPtfm), ExtPtfm%m(iExtPtfm), dt_module, Init%OutData_ExtPtfm(iExtPtfm), ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, MODULE_ExtPtfm, 'ExtPtfm', iExtPtfm, dt_module, p_FAST%DT, &
                              Init%OutData_ExtPtfm(iExtPtfm)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_HD)

            iHD = p_FAST%FlexInst(iInst)%Ins
            HDName = 'HD'//TRIM(Num2LStr(iHD))
            call HydroDyn_DestroyInitInput(Init%InData_HD, ErrStat2, ErrMsg2); if (Failed()) return
            Init%InData_HD%Gravity = p_FAST%Gravity
            Init%InData_HD%UseInputFile = .TRUE.
            Init%InData_HD%InputFile = p_FAST%FlexInst(iInst)%File
            ! Output files <root>.HD.* with one instance, <root>.HD1.*, <root>.HD2.* with several
            Init%InData_HD%OutRootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_HD))
            if (FlexTopo_Count(p_FAST, Module_HD) > 1) Init%InData_HD%OutRootName = TRIM(Init%InData_HD%OutRootName)//TRIM(Num2LStr(iHD))
            Init%InData_HD%TMax = p_FAST%TMax
            Init%InData_HD%Linearize = p_FAST%Linearize

            ! Initial position of the platform from the instance that drives the reference point
            call FlexTopo_ConnSrc(p_FAST, TRIM(HDName)//'.PRP', Src, Found)
            if (.not. Found) call FlexTopo_ConnSrc(p_FAST, TRIM(HDName)//'.WAMIT', Src, Found)
            if (.not. Found) call FlexTopo_ConnSrc(p_FAST, TRIM(HDName)//'.MORISON', Src, Found)
            Pose6 = 0.0_DbKi
            if (Found) then
               call FlexTopo_SrcPose6(Src, Pose6); if (Failed()) return
            end if
            Init%InData_HD%PlatformPos = Pose6

            if (p_FAST%WrVTK /= VTK_None) Init%InData_HD%VisMeshes = .true.

            ! All HydroDyn instances use the one sea state; they do not interact hydrodynamically
            Init%InData_HD%InvalidWithSSExctn = Init%OutData_SeaSt%InvalidWithSSExctn
            Init%InData_HD%WaveField => Init%OutData_SeaSt%WaveField

            dt_module = p_FAST%DT
            CALL HydroDyn_Init(Init%InData_HD, HD%Input(1, iHD), HD%p(iHD), &
                               HD%x(iHD, STATE_CURR), HD%xd(iHD, STATE_CURR), &
                               HD%z(iHD, STATE_CURR), HD%OtherSt(iHD, STATE_CURR), &
                               HD%y(iHD), HD%m(iHD), dt_module, Init%OutData_HD(iHD), ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_HD, 'HD', iHD, dt_module, p_FAST%DT, &
                              Init%OutData_HD(iHD)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_MAP)

            CALL WrScr(NewLine)

            Init%InData_MAP%gravity = p_FAST%Gravity
            Init%InData_MAP%file_name = p_FAST%FlexInst(iInst)%File
            Init%InData_MAP%summary_file_name = TRIM(p_FAST%OutFileRoot)//'.MAP.sum'
            ! Water density and depth from SeaState if the model has one, else from the primary input file
            if (FlexTopo_Count(p_FAST, Module_SeaSt) > 0) then
               Init%InData_MAP%sea_density = Init%OutData_SeaSt%WaveField%WtrDens
               Init%InData_MAP%depth = -Init%OutData_SeaSt%WaveField%WtrDpth
            else
               Init%InData_MAP%sea_density = p_FAST%WtrDens
               Init%InData_MAP%depth = -p_FAST%WtrDpth
            end if
            Init%InData_MAP%Linearize = p_FAST%Linearize

            dt_module = p_FAST%DT
            CALL MAP_Init(Init%InData_MAP, MAPp%Input(1), MAPp%p, &
                          MAPp%x(STATE_CURR), MAPp%xd(STATE_CURR), &
                          MAPp%z(STATE_CURR), MAPp%OtherSt, &
                          MAPp%y, MAPp%m, dt_module, Init%OutData_MAP, ErrStat2, ErrMsg2)
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_MAP, 'MAP', 1, dt_module, p_FAST%DT, &
                              Init%OutData_MAP%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_MD)

            Init%InData_MD%FileName = p_FAST%FlexInst(iInst)%File
            Init%InData_MD%RootName = p_FAST%OutFileRoot
            ! MoorDyn takes its number of ports from its own input file, which is not known here. As a hint for its
            ! initialization, it is given the initial pose of the ports that the connection table drives, as far as these
            ! are numbered without a gap: "MD1.Port(1)", "MD1.Port(2)", ... A port without a pose starts at its
            ! reference position, and FlexTopo_InitMotion then sets the states from the motion of the connected port.
            ii = 0
            do
               call FlexTopo_ConnSrc(p_FAST, 'MD1.PORT('//trim(Num2LStr(ii + 1))//')', Src, Found)
               if (.not. Found) exit
               ii = ii + 1
            end do
            ! Option for checking the second pass: MoorDyn is not told the initial pose here and starts at its
            ! reference position, so that FlexTopo_InitMotion has to set its states from the connected ports
            if (FlexTopo_HasOpt(p_FAST, iInst, 'NoInitPose')) ii = 0
            allocate(Init%InData_MD%PtfmInit (6,max(1,ii)), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%PtfmInit")) return
            allocate(Init%InData_MD%TurbineRefPos(3,1), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%TurbineRefPos")) return
            allocate(Init%InData_MD%CplInitMotion(max(1,ii)), stat=ErrStat2); if (FailedAlloc("Init%InData_MD%CplInitMotion")) return
            Init%InData_MD%PtfmInit = 0.0_ReKi
            do kk = 1, ii
               call FlexTopo_ConnSrc(p_FAST, 'MD1.PORT('//trim(Num2LStr(kk))//')', Src, Found)
               ! Initial position of the platform from the instance that drives the coupled objects of this port
               call FlexTopo_SrcPose6(Src, Pose6); if (Failed()) return
               Init%InData_MD%PtfmInit(:,kk) = Pose6
               ! RigidDyn hands over the initial motion of the port that drives the coupled objects: they may sit on
               ! different bodies, which the single pose cannot describe
               call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2); if (Failed()) return
               if (TRIM(Abbr) == 'RD' .and. TRIM(PortName) == 'PORT' .and. Idx >= 1 .and. Idx <= RD%p%NPort) then
                  call MeshCopy(RD%y%PortMotion(Idx), Init%InData_MD%CplInitMotion(kk), MESH_NEWCOPY, ErrStat2, ErrMsg2)
                  if (Failed()) return
               end if
            end do
            Init%InData_MD%FarmSize = 0
            Init%InData_MD%TurbineRefPos(:,1) = 0.0_DbKi
            Init%InData_MD%g = p_FAST%Gravity
            ! Water density and depth from SeaState if the model has one, else from the primary input file
            if (FlexTopo_Count(p_FAST, Module_SeaSt) > 0) then
               Init%InData_MD%rhoW = Init%OutData_SeaSt%WaveField%WtrDens
               Init%InData_MD%WtrDepth = Init%OutData_SeaSt%WaveField%WtrDpth
            else
               Init%InData_MD%rhoW = p_FAST%WtrDens
               Init%InData_MD%WtrDepth = p_FAST%WtrDpth
            end if
            Init%InData_MD%Tmax = p_FAST%TMax
            Init%InData_MD%Linearize = p_FAST%Linearize
            if (p_FAST%WrVTK /= VTK_None) Init%InData_MD%VisMeshes = .true.

            ! Without SeaState MoorDyn has no wave field; its water-kinematics options that need one stop with a message
            nullify(Init%InData_MD%WaveField)
            if (FlexTopo_Count(p_FAST, Module_SeaSt) > 0) Init%InData_MD%WaveField => Init%OutData_SeaSt%WaveField

            dt_module = p_FAST%DT
            CALL MD_Init(Init%InData_MD, MD%Input(INPUT_CURR), MD%p, &
                         MD%x(STATE_CURR), MD%xd(STATE_CURR), &
                         MD%z(STATE_CURR), MD%OtherSt(STATE_CURR), &
                         MD%y, MD%m, dt_module, Init%OutData_MD, ErrStat2, ErrMsg2 )
            if (Failed()) return

            ! The connection table says what each port couples to; here only the port numbers are checked. A model
            ! without coupled objects has one port with a placeholder node, which needs no connection.
            call FlexTopo_CheckPorts(p_FAST, Module_MD, 1, 'PORT', MD%p%nTurbines, 'MoorDyn', 'in its input file (Port<N> attachments)', &
                                     'Its coupled objects stay at their reference position.', ErrStat2, ErrMsg2, &
                                     Skip=(MD%p%nCpldBodies + MD%p%nCpldRods + MD%p%nCpldPoints == 0))
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_MD, 'MD', 1, dt_module, p_FAST%DT, &
                              Init%OutData_MD%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_IceF)

            Init%InData_IceF%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_IceF%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceF))
            Init%InData_IceF%simLength = p_FAST%TMax
            Init%InData_IceF%MSL2SWL = Init%OutData_SeaSt%WaveField%MSL2SWL
            Init%InData_IceF%gravity = p_FAST%Gravity

            dt_module = p_FAST%DT
            CALL IceFloe_Init( Init%InData_IceF, IceF%Input(INPUT_CURR), IceF%p, IceF%x(STATE_CURR), IceF%xd(STATE_CURR), IceF%z(STATE_CURR), &
                               IceF%OtherSt(STATE_CURR), IceF%y, IceF%m, dt_module, Init%OutData_IceF, ErrStat2, ErrMsg2 )
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_IceF, 'IceF', 1, dt_module, p_FAST%DT, &
                              Init%OutData_IceF%Vars, .false., ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case (Module_IceD)    ! one row; one instance of the module for each leg of the support structure

            Init%InData_IceD%InputFile = p_FAST%FlexInst(iInst)%File
            Init%InData_IceD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceD))//'1'
            Init%InData_IceD%MSL2SWL = Init%OutData_SeaSt%WaveField%MSL2SWL
            Init%InData_IceD%WtrDens = Init%OutData_SeaSt%WaveField%WtrDens
            Init%InData_IceD%gravity = p_FAST%Gravity
            Init%InData_IceD%TMax = p_FAST%TMax
            Init%InData_IceD%LegNum = 1

            dt_module = p_FAST%DT
            CALL IceD_Init( Init%InData_IceD, IceD%Input(1,1), IceD%p(1), IceD%x(1,STATE_CURR), IceD%xd(1,STATE_CURR), IceD%z(1,STATE_CURR), &
                            IceD%OtherSt(1,STATE_CURR), IceD%y(1), IceD%m(1), dt_module, Init%OutData_IceD, ErrStat2, ErrMsg2 )
            if (Failed()) return

            CALL MV_AddModule(m_Glue%ModData, Module_IceD, 'IceD', 1, dt_module, p_FAST%DT, &
                              Init%OutData_IceD%Vars, .false., ErrStat2, ErrMsg2)
            if (Failed()) return

            dt_IceD = dt_module
            p_FAST%numIceLegs = Init%OutData_IceD%numLegs

            IF (p_FAST%numIceLegs > IceD_MaxLegs) THEN
               CALL SetErrStat(ErrID_Fatal,'IceDyn-FAST coupling is supported for up to '//TRIM(Num2LStr(IceD_MaxLegs))//' legs, but ' &
                               //TRIM(Num2LStr(p_FAST%numIceLegs))//' legs were specified.',ErrStat,ErrMsg,RoutineName)
            END IF

            DO ii = 2, p_FAST%numIceLegs
               Init%InData_IceD%LegNum = ii
               Init%InData_IceD%RootName = TRIM(p_FAST%OutFileRoot)//'.'//TRIM(y_FAST%Module_Abrev(Module_IceD))//TRIM(Num2LStr(ii))

               dt_module = p_FAST%DT
               CALL IceD_Init( Init%InData_IceD, IceD%Input(1,ii), IceD%p(ii), IceD%x(ii,STATE_CURR), IceD%xd(ii,STATE_CURR), IceD%z(ii,STATE_CURR), &
                               IceD%OtherSt(ii,STATE_CURR), IceD%y(ii), IceD%m(ii), dt_IceD, Init%OutData_IceD, ErrStat2, ErrMsg2 )
               if (Failed()) return

               IF (.NOT. EqualRealNos(dt_module, dt_IceD)) THEN
                  CALL SetErrStat(ErrID_Fatal,"All instances of IceDyn (one per support-structure leg) must be the same",ErrStat,ErrMsg,RoutineName)
                  return
               END IF

               CALL MV_AddModule(m_Glue%ModData, Module_IceD, 'IceD', ii, dt_module, p_FAST%DT, &
                                 Init%OutData_IceD%Vars, .false., ErrStat2, ErrMsg2)
               if (Failed()) return
            END DO

            ! One port for each leg, "IceD1.Leg(1)", "IceD1.Leg(2)", ...; the number of legs is set in the IceDyn input file
            call FlexTopo_CheckPorts(p_FAST, Module_IceD, 0, 'LEG', p_FAST%numIceLegs, 'IceDyn', 'in its input file (NumLegs)', &
                                     'The ice loads of that leg are not applied.', ErrStat2, ErrMsg2)
            if (Failed()) return

         !-------------------------------------------------------------------------
         case default
            call SetErrStat(ErrID_Fatal, 'Module instance "'//TRIM(p_FAST%FlexInst(iInst)%Name)//'": this module type is not yet supported '// &
                            'by the free-form input file', ErrStat, ErrMsg, RoutineName)
            call Cleanup(); return

         end select
      end do

      call FlexTopo_SortModules()

   END SUBROUTINE FlexTopo_InitModules

   !> Put the module list in the order in which the legacy path builds it, whatever order the modules were initialized
   !! in. The order of the mappings and of the solver's module lists then does not depend on the initialization order.
   SUBROUTINE FlexTopo_SortModules()
      TYPE(ModDataType), ALLOCATABLE :: Sorted(:)
      INTEGER(IntKi), ALLOCATABLE    :: Key(:), Perm(:)
      INTEGER(IntKi)                 :: n3, i3, j3, k3

      if (.not. allocated(m_Glue%ModData)) return
      n3 = size(m_Glue%ModData)
      allocate(Key(n3), Perm(n3), Sorted(n3))
      do i3 = 1, n3
         select case (m_Glue%ModData(i3)%ID)
         case (Module_SED, Module_RD, Module_ED);                 k3 = 1
         case (Module_BD);                                        k3 = 2
         case (Module_IfW);                                       k3 = 3
         case (Module_SeaSt);                                     k3 = 4
         case (Module_AD, Module_ADsk);                           k3 = 5
         case (Module_SlD);                                       k3 = 7
         case (Module_SD);                                        k3 = 8
         case (Module_ExtPtfm);                                   k3 = 9
         case (Module_HD);                                        k3 = 10
         case (Module_MAP, Module_MD, Module_FEAM, Module_Orca);  k3 = 11
         case (Module_IceF);                                      k3 = 12
         case (Module_IceD);                                      k3 = 13
         case (Module_SrvD);                                      k3 = 14
         case default;                                            k3 = 20
         end select
         Key(i3) = 1000*k3 + i3          ! modules of one rank keep their order
         Perm(i3) = i3
      end do
      do i3 = 2, n3
         k3 = Perm(i3)
         j3 = i3 - 1
         do while (j3 >= 1)
            if (Key(Perm(j3)) <= Key(k3)) exit
            Perm(j3 + 1) = Perm(j3)
            j3 = j3 - 1
         end do
         Perm(j3 + 1) = k3
      end do
      do i3 = 1, n3
         Sorted(i3) = m_Glue%ModData(Perm(i3))
         Sorted(i3)%iMod = i3
      end do
      call move_alloc(Sorted, m_Glue%ModData)
   END SUBROUTINE FlexTopo_SortModules

   !> Source port that drives a point of AeroDyn rotor r
   SUBROUTINE FlexTopo_ADConnSrc(r, Port, Src, Found)
      INTEGER(IntKi), INTENT(IN   ) :: r
      CHARACTER(*),   INTENT(IN   ) :: Port
      CHARACTER(*),   INTENT(  OUT) :: Src
      LOGICAL,        INTENT(  OUT) :: Found
      call FlexTopo_ConnSrc(p_FAST, 'AD'//TRIM(Num2LStr(r))//'.'//Port, Src, Found)
   END SUBROUTINE FlexTopo_ADConnSrc

   !> Initial position of the rigid-body reference behind a source port (three displacements and three rotation angles),
   !! as the module that owns the port reports it at initialization. A SubDyn instance without rigid-body states of its
   !! own, and ExtPtfm, pass on the position of the instance that drives them. For a RigidDyn port it is the initial
   !! position of the body that owns the point of that port nearest the global origin.
   RECURSIVE SUBROUTINE FlexTopo_SrcPose6(Spec, Pose, Depth)
      CHARACTER(*), INTENT(IN   ) :: Spec
      REAL(DbKi),   INTENT(  OUT) :: Pose(6)
      INTEGER(IntKi), OPTIONAL, INTENT(IN) :: Depth   !< number of modules the lookup has passed through (absent on the first call)
      CHARACTER(128)              :: Abbr, PortName, Src2
      INTEGER(IntKi)              :: Ins, Idx, nDepth
      LOGICAL                     :: Found2

      Pose = 0.0_DbKi
      ! The lookup follows the connections from module to module. It cannot pass through more modules than the model has
      ! unless the connections form a closed chain, which FlexTopo_MotionOrder reports only later, in the second pass.
      nDepth = 0
      if (present(Depth)) nDepth = Depth
      if (nDepth > size(p_FAST%FlexInst)) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Circular motion connections: the initial pose of port "'//TRIM(Spec)//'" is taken from a module that takes '// &
                   'its own motion from that port, through other modules, so the initial motion has no starting point.'
         return
      end if
      call FlexTopo_ParseSpec(Spec, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2)
      if (ErrStat2 >= AbortErrLev) return

      select case (TRIM(Abbr))
      case ('ED')
         Pose = Init%OutData_ED(Ins)%PlatformPos
      case ('RD')
         if (TRIM(PortName) == 'PORT' .and. Idx >= 1 .and. Idx <= RD%p%NPort) then
            associate (Port => RD%p%Port(Idx), Pos => RD%y%PortMotion(Idx)%Position)
               ! The distance is computed as the mesh mapping does (CreateMapping_NearestNeighbor), so that both pick the same point
               Pose = Init%OutData_RD%BodyInitPose(:, RD%p%PortPt(Port%iPt( &
                      minloc(sqrt(Pos(1,:)**2 + Pos(2,:)**2 + Pos(3,:)**2), dim=1)))%iBody)
            end associate
         end if
      case ('SD')
         if (Ins < 1 .or. Ins > size(Init%OutData_SD)) return
         if (Init%OutData_SD(Ins)%SDHasRBDoF) then
            Pose = Init%OutData_SD(Ins)%PlatformPos
         else if (Init%OutData_SD(Ins)%IsFloating) then
            call FlexTopo_ConnSrc(p_FAST, 'SD'//TRIM(Num2LStr(Ins))//'.TP(1)', Src2, Found2)
            if (Found2) call FlexTopo_SrcPose6(Src2, Pose, nDepth + 1)
         end if
      case ('EXTPTFM')
         call FlexTopo_ConnSrc(p_FAST, 'EXTPTFM'//TRIM(Num2LStr(Ins))//'.PLATFORM', Src2, Found2)
         if (Found2) call FlexTopo_SrcPose6(Src2, Pose, nDepth + 1)
      end select
   END SUBROUTINE FlexTopo_SrcPose6

   !> Motion mesh of a source port, given as "Module.Port" with the module abbreviation and instance number
   SUBROUTINE FlexTopo_SrcMesh(Spec, Mesh)
      CHARACTER(*),            INTENT(IN   ) :: Spec
      TYPE(MeshType), POINTER, INTENT(  OUT) :: Mesh
      INTEGER(IntKi)                         :: iMod, Ins, Idx
      CHARACTER(128)                         :: PortName
      LOGICAL                                :: IsSrc, HasLoad, Found
      TYPE(DatLoc)                           :: MotionDL, LoadDL

      nullify(Mesh)
      call FlexTopo_ParsePort(Spec, m_Glue%ModData, iMod, Ins, PortName, Idx, ErrStat2, ErrMsg2)
      if (ErrStat2 >= AbortErrLev) then
         ErrMsg2 = TRIM(ErrMsg2)//' (a source port must belong to a module instance that is initialized earlier)'
         return
      end if
      call FlexTopo_ResolvePort(m_Glue%ModData(iMod), PortName, Idx, IsSrc, HasLoad, MotionDL, LoadDL, Found)
      if (.not. Found .or. .not. IsSrc) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Port "'//TRIM(Spec)//'" is not a source port that supplies motion'
         return
      end if
      select case (m_Glue%ModData(iMod)%ID)
      case (Module_ED)
         Mesh => ED_OutputMeshPointer(ED%y(Ins), MotionDL)
      case (Module_BD)
         Mesh => BD_OutputMeshPointer(BD%y(Ins), MotionDL)
      case (Module_SED)
         Mesh => SED_OutputMeshPointer(SED%y, MotionDL)
      case (Module_RD)
         Mesh => RD_OutputMeshPointer(RD%y, MotionDL)
      case (Module_SD)
         Mesh => SD_OutputMeshPointer(SD%y(Ins), MotionDL)
      case (Module_ExtPtfm)
         Mesh => ExtPtfm_OutputMeshPointer(ExtPtfm%y(Ins), MotionDL)
      end select
      if (.not. associated(Mesh)) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Port "'//TRIM(Spec)//'" cannot yet supply a pose at initialization on the free-form path'
      end if
   END SUBROUTINE FlexTopo_SrcMesh

   !> True if the module instance that owns this source port has been initialized
   LOGICAL FUNCTION FlexTopo_SrcReady(Spec)
      CHARACTER(*), INTENT(IN   ) :: Spec
      CHARACTER(128)              :: Abbr3, PortName3, ModAbbr
      INTEGER(IntKi)              :: Ins3, Idx3, i3, ErrStat3
      CHARACTER(ErrMsgLen)        :: ErrMsg3

      FlexTopo_SrcReady = .false.
      if (.not. allocated(m_Glue%ModData)) return
      call FlexTopo_ParseSpec(Spec, Abbr3, Ins3, PortName3, Idx3, ErrStat3, ErrMsg3)
      if (ErrStat3 >= AbortErrLev) return
      do i3 = 1, size(m_Glue%ModData)
         ModAbbr = m_Glue%ModData(i3)%Abbr
         call Conv2UC(ModAbbr)
         if (TRIM(ModAbbr) == TRIM(Abbr3) .and. m_Glue%ModData(i3)%Ins == Ins3) FlexTopo_SrcReady = .true.
      end do
   END FUNCTION FlexTopo_SrcReady

   !> Initial motion of a point at global reference position Pos that is rigidly linked to the nearest node of a motion
   !! mesh; Dist is the length of the link
   SUBROUTINE FlexTopo_RigidLinkMotion(Mesh, Pos, Disp, Ori, Vel, Dist)
      TYPE(MeshType), INTENT(IN   ) :: Mesh
      REAL(ReKi),     INTENT(IN   ) :: Pos(3)
      REAL(R8Ki),     INTENT(  OUT) :: Disp(3)
      REAL(R8Ki),     INTENT(  OUT) :: Ori(3,3)
      REAL(ReKi),     INTENT(  OUT) :: Vel(6)
      REAL(R8Ki),     INTENT(  OUT) :: Dist
      REAL(R8Ki)                    :: RefPosP(3), RefOriP(3,3), DispP(3), OriP(3,3), VelP(3), OmgP(3)
      REAL(R8Ki)                    :: R(3,3), r0(3), rr(3), d
      INTEGER(IntKi)                :: iNode, i3

      iNode = 1
      Dist = HUGE(Dist)
      do i3 = 1, Mesh%Nnodes
         d = TwoNorm(REAL(Pos, R8Ki) - Mesh%Position(:,i3))
         if (d < Dist) then
            Dist = d
            iNode = i3
         end if
      end do
      RefPosP = Mesh%Position(:,iNode)
      RefOriP = Mesh%RefOrientation(:,:,iNode)
      DispP   = Mesh%TranslationDisp(:,iNode)
      OriP    = Mesh%Orientation(:,:,iNode)
      VelP    = Mesh%TranslationVel(:,iNode)
      OmgP    = Mesh%RotationVel(:,iNode)
      R  = MATMUL(TRANSPOSE(OriP), RefOriP)
      r0 = REAL(Pos, R8Ki) - RefPosP
      rr = MATMUL(R, r0)
      Disp     = DispP + rr - r0
      Ori      = TRANSPOSE(R)
      Vel(1:3) = REAL(VelP + cross_product(OmgP, rr), ReKi)
      Vel(4:6) = REAL(OmgP, ReKi)
   END SUBROUTINE FlexTopo_RigidLinkMotion

END SUBROUTINE FAST_InitializeAll

!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine is called at the start (or restart) of a FAST program (or FAST.Farm). It initializes the NWTC subroutine library,
!! displays the copyright notice, and displays some version information (including addressing scheme and precision).
SUBROUTINE FAST_ProgStart(ThisProgVer)
   TYPE(ProgDesc), INTENT(IN) :: ThisProgVer     !< program name/date/version description

   TYPE(ProgDesc) :: NewProgVer       !< program name/date/version description

   NewProgVer = ThisProgVer
   if (LEN_TRIM(ProgName)>0) then ! add this for steady-state solver
      NewProgVer%Name = ProgName
   end if

   ! ... Initialize NWTC Library
   ! sets the pi constants, open console for output, etc...
   CALL NWTC_Init( ProgNameIN=NewProgVer%Name, EchoLibVer=.FALSE. )

   ! Display the copyright notice and compile info:
   CALL DispCopyrightLicense( ThisProgVer%Name )
   CALL DispCompileRuntimeInfo( ThisProgVer%Name )

END SUBROUTINE FAST_ProgStart
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine gets the name of the FAST input file from the command line. It also returns a logical indicating if this there
!! was a "DWM" argument after the file name.
SUBROUTINE GetInputFileName(InputFile,UseDWM,ErrStat,ErrMsg)
   CHARACTER(*),             INTENT(OUT)           :: InputFile         !< A CHARACTER string containing the name of the primary FAST input file (if not present, we'll get it from the command line)
   LOGICAL,                  INTENT(OUT)           :: UseDWM            !< whether the last argument from the command line is "DWM"
   INTEGER(IntKi),           INTENT(OUT)           :: ErrStat           !< Error status
   CHARACTER(*),             INTENT(OUT)           :: ErrMsg            !< Error message

   INTEGER(IntKi)                                  :: ErrStat2          ! local error stat
   CHARACTER(1024)                                 :: LastArg           ! A second command-line argument that will allow DWM module to be used in AeroDyn
   CHARACTER(1024)                                 :: Flag              ! Put this here in case we are calling steady-state solver (so it doesn't error out about the flag)

   ErrStat = ErrID_None
   ErrMsg = ''

   UseDWM = .FALSE.  ! by default, we're not going to use the DWM module
   InputFile = ""  ! initialize to empty string to make sure it's input from the command line
   CALL CheckArgs( InputFile, ErrStat2, LastArg, Flag )  ! if ErrStat2 /= ErrID_None, we'll ignore and deal with the problem when we try to read the input file

   IF (LEN_TRIM(InputFile) == 0) THEN ! no input file was specified
      ErrStat = ErrID_Fatal
      ErrMsg  = 'The required input file was not specified on the command line.'
      RETURN
   END IF

   IF (LEN_TRIM(LastArg) > 0) THEN ! see if DWM was specified as the second option
      CALL Conv2UC( LastArg )
      IF ( TRIM(LastArg) == "DWM" ) THEN
         UseDWM    = .TRUE.
      END IF
   END IF

END SUBROUTINE GetInputFileName
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine checks for command-line arguments, gets the root name of the input files
!! (including full path name), and creates the names of the output files.
SUBROUTINE FAST_Init( p, m_FAST, y_FAST, t_initial, InputFile, ErrStat, ErrMsg, TMax, TurbID, OverrideAbortLev, RootName, DTdriver )

      IMPLICIT                        NONE

   ! Passed variables

   TYPE(FAST_ParameterType), INTENT(INOUT)         :: p                 !< The parameter data for the FAST (glue-code) simulation
   TYPE(FAST_MiscVarType),   INTENT(INOUT)         :: m_FAST            !< Miscellaneous variables
   TYPE(FAST_OutputFileType),INTENT(INOUT)         :: y_FAST            !< The output data for the FAST (glue-code) simulation
   REAL(DbKi),               INTENT(IN)            :: t_initial         !< the beginning time of the simulation
   INTEGER(IntKi),           INTENT(OUT)           :: ErrStat           !< Error status
   CHARACTER(*),             INTENT(OUT)           :: ErrMsg            !< Error message
   CHARACTER(*),             INTENT(IN)            :: InputFile         !< A CHARACTER string containing the name of the primary FAST input file (if not present, we'll get it from the command line)
   REAL(DbKi),               INTENT(IN), OPTIONAL  :: TMax              !< the length of the simulation (from Simulink or FAST.Farm)
   INTEGER(IntKi),           INTENT(IN), OPTIONAL  :: TurbID            !< an ID for naming the tubine output file
   LOGICAL,                  INTENT(IN), OPTIONAL  :: OverrideAbortLev  !< whether or not we should override the abort error level (e.g., FAST.Farm)
   CHARACTER(*),             INTENT(IN), OPTIONAL  :: RootName          !< A CHARACTER string containing the root name of FAST output files, overriding normal naming convention
   REAL(DbKi),               INTENT(IN), OPTIONAL  :: DTdriver          !< Driver program time step

      ! Local variables

   INTEGER                      :: i                                    ! loop counter
   !CHARACTER(1024)              :: DirName                              ! A CHARACTER string containing the path of the current working directory


   LOGICAL                      :: OverrideAbortErrLev
   CHARACTER(*), PARAMETER      :: RoutineName = "FAST_Init"

   INTEGER(IntKi)               :: ErrStat2
   CHARACTER(ErrMsgLen)         :: ErrMsg2

      ! Initialize some variables
   ErrStat = ErrID_None
   ErrMsg = ''

   IF (PRESENT(OverrideAbortLev)) THEN
      OverrideAbortErrLev = OverrideAbortLev
   ELSE
      OverrideAbortErrLev = .true.
   END IF



   !...............................................................................................................................
   ! Set the root name of the output files based on the input file name
   !...............................................................................................................................

   if (present(RootName)) then
      p%OutFileRoot = RootName
   else
         ! Determine the root name of the primary file (will be used for output files)
      CALL GetRoot( InputFile, p%OutFileRoot )
      IF ( Cmpl4SFun )  p%OutFileRoot = TRIM( p%OutFileRoot )//'.SFunc'
      IF ( PRESENT(TurbID) ) THEN
         IF ( TurbID > 0 ) THEN
            p%OutFileRoot = TRIM( p%OutFileRoot )//'.T'//TRIM(Num2LStr(TurbID))
         END IF
      END IF

   end if
   p%VTK_OutFileRoot = p%OutFileRoot !initialize this here in case of error before it is set later


   !...............................................................................................................................
   ! Initialize the module name/date/version info:
   !...............................................................................................................................

   y_FAST%Module_Ver( Module_Glue   ) = FAST_Ver

   DO i=2,NumModules
      y_FAST%Module_Ver(i)%Date = 'unknown date'
      y_FAST%Module_Ver(i)%Ver  = 'unknown version'
   END DO
   y_FAST%Module_Ver( Module_IfW    )%Name = 'InflowWind'
   y_FAST%Module_Ver( Module_ExtInfw)%Name = 'ExternalInflow integration'
   y_FAST%Module_Ver( Module_ED     )%Name = 'ElastoDyn'
   y_FAST%Module_Ver( Module_SED    )%Name = 'Simplified-ElastoDyn'
   y_FAST%Module_Ver( Module_RD     )%Name = 'RigidDyn'
   y_FAST%Module_Ver( Module_BD     )%Name = 'BeamDyn'
   y_FAST%Module_Ver( Module_AD     )%Name = 'AeroDyn'
   y_FAST%Module_Ver( Module_ADsk   )%Name = 'AeroDisk'
   y_FAST%Module_Ver( Module_ExtLd  )%Name = 'ExtLoads'
   y_FAST%Module_Ver( Module_SrvD   )%Name = 'ServoDyn'
   y_FAST%Module_Ver( Module_SeaSt  )%Name = 'SeaState'
   y_FAST%Module_Ver( Module_HD     )%Name = 'HydroDyn'
   y_FAST%Module_Ver( Module_SD     )%Name = 'SubDyn'
   y_FAST%Module_Ver( Module_ExtPtfm)%Name = 'ExtPtfm_MCKF'
   y_FAST%Module_Ver( Module_MAP    )%Name = 'MAP'
   y_FAST%Module_Ver( Module_FEAM   )%Name = 'FEAMooring'
   y_FAST%Module_Ver( Module_MD     )%Name = 'MoorDyn'
   y_FAST%Module_Ver( Module_Orca   )%Name = 'OrcaFlexInterface'
   y_FAST%Module_Ver( Module_IceF   )%Name = 'IceFloe'
   y_FAST%Module_Ver( Module_IceD   )%Name = 'IceDyn'
   y_FAST%Module_Ver( Module_SlD    )%Name = 'SoilDyn'
         
   y_FAST%Module_Abrev( Module_Glue   ) = 'FAST'
   y_FAST%Module_Abrev( Module_IfW    ) = 'IfW'
   y_FAST%Module_Abrev( Module_ExtInfw) = 'ExtInfw'
   y_FAST%Module_Abrev( Module_ED     ) = 'ED'
   y_FAST%Module_Abrev( Module_SED    ) = 'SED'
   y_FAST%Module_Abrev( Module_RD     ) = 'RD'
   y_FAST%Module_Abrev( Module_BD     ) = 'BD'
   y_FAST%Module_Abrev( Module_AD     ) = 'AD'
   y_FAST%Module_Abrev( Module_ADsk   ) = 'ADsk'
   y_FAST%Module_Abrev( Module_ExtLd  ) = 'ExtLd'
   y_FAST%Module_Abrev( Module_SrvD   ) = 'SrvD'
   y_FAST%Module_Abrev( Module_SeaSt  ) = 'SEA'
   y_FAST%Module_Abrev( Module_HD     ) = 'HD'
   y_FAST%Module_Abrev( Module_SD     ) = 'SD'
   y_FAST%Module_Abrev( Module_ExtPtfm) = 'ExtPtfm'
   y_FAST%Module_Abrev( Module_MAP    ) = 'MAP'
   y_FAST%Module_Abrev( Module_FEAM   ) = 'FEAM'
   y_FAST%Module_Abrev( Module_MD     ) = 'MD'
   y_FAST%Module_Abrev( Module_Orca   ) = 'Orca'
   y_FAST%Module_Abrev( Module_IceF   ) = 'IceF'
   y_FAST%Module_Abrev( Module_IceD   ) = 'IceD'
   y_FAST%Module_Abrev( Module_SlD    ) = 'SlD'
   
   p%BD_OutputSibling = .false.

   !...............................................................................................................................
   ! Read the primary file for the glue code:
   !...............................................................................................................................
   IF (p%CompAeroMaps) THEN
      CALL FAST_ReadSteadyStateFile( InputFile, p, m_FAST, ErrStat2, ErrMsg2 )
   ELSE
      p%KMax = 1                 ! after more checking, we may put this in the input file...
      p%tolerSquared = 1         ! not used for time-marching simulation
      CALL FAST_ReadPrimaryFile( InputFile, p, m_FAST, OverrideAbortErrLev, ErrStat2, ErrMsg2 )
   END IF
   CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

      ! make sure some linearization variables are consistant
   if (.not. p%Linearize)  p%CalcSteady = .false.
   if (.not. p%CalcSteady) p%TrimCase = TrimCase_none
   m_FAST%Lin%FoundSteady = .false.
   p%LinInterpOrder = p%InterpOrder ! 1 ! always use linear (or constant) interpolation on rotor?

      ! overwrite TMax if necessary)
   IF (PRESENT(TMax)) THEN
      p%TMax = TMax
      !p%TMax = MAX( TMax, p%TMax )
   END IF

   IF (PRESENT(DTdriver)) THEN
      IF (DTdriver == -1.0_DbKi) THEN
         ! DTdriver wasn't set, so don't use it
      ELSE IF (  ABS( NINT(DTdriver/p%DT) * p%DT - DTdriver ) .lt. 0.001 ) THEN
         p%DT_Out = NINT(DTdriver/p%DT) * p%DT
         p%n_DT_Out = NINT(DTdriver/p%DT)
      ELSE
         CALL SetErrStat( ErrID_Fatal, 'DTdriver specified '//TRIM ( Num2LStr( DTdriver ) )//' is not an integral multiple of FAST time step '//TRIM ( Num2LStr( p%DT ) ), ErrStat, ErrMsg, RoutineName )
      END IF
   END IF

   IF ( ErrStat >= AbortErrLev ) RETURN


   !IF (p%CompIce == Module_IceF) p%KMax = 2
   p%SizeJac_Opt1 = 0  ! initialize this vector to zero; after we figure out what size the ED/SD/HD/BD meshes are, we'll fill this

   p%numIceLegs = 0           ! initialize number of support-structure legs in contact with ice (IceDyn will set this later)

   p%NumBD = 0               ! initialize number of BeamDyn instances (will be set later)

   p%n_TMax_m1  = CEILING( ( (p%TMax - t_initial) / p%DT ) ) - 1 ! We're going to go from step 0 to n_TMax (thus the -1 here)


   if (p%CompAeroMaps) then
      p%TChanLen = MinChanLen
      p%OutFmt_t = 'F'//trim(num2lstr( p%TChanLen ))//'.0' ! 'F10.0'
   else
      if (p%TMax < 1.0_DbKi) then !log10(0) is undefined (gives floating point divide-by-zero error)
         p%TChanLen = MinChanLen
      else
         p%TChanLen = max( MinChanLen, int(log10(p%TMax))+7 )
      end if
      p%OutFmt_t = 'F'//trim(num2lstr( p%TChanLen ))//'.4' ! 'F10.4'
   end if


   !...............................................................................................................................
   ! Do some error checking on the inputs (validation):
   !...............................................................................................................................
   call ValidateInputData(p, m_FAST, ErrStat2, ErrMsg2)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )


   IF ( ErrStat >= AbortErrLev ) RETURN


   RETURN
END SUBROUTINE FAST_Init
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine validates FAST data.
SUBROUTINE ValidateInputData(p, m_FAST, ErrStat, ErrMsg)

   TYPE(FAST_ParameterType), INTENT(INOUT)         :: p                 !< The parameter data for the FAST (glue-code) simulation
   TYPE(FAST_MiscVarType),   INTENT(IN   )         :: m_FAST            !< The misc data for the FAST (glue-code) simulation
   INTEGER(IntKi),           INTENT(  OUT)         :: ErrStat           !< Error status
   CHARACTER(*),             INTENT(  OUT)         :: ErrMsg            !< Error message

   REAL(DbKi)                                      :: TmpTime           ! A temporary variable for error checking

   INTEGER(IntKi)                                  :: i
   INTEGER(IntKi)                                  :: ErrStat2
   CHARACTER(ErrMsgLen)                            :: ErrMsg2
   CHARACTER(*), PARAMETER                         :: RoutineName='ValidateInputData'

   ErrStat = ErrID_None
   ErrMsg  = ""


   IF ( p%TMax < 0.0_DbKi  )  THEN
      CALL SetErrStat( ErrID_Fatal, 'TMax must not be a negative number.', ErrStat, ErrMsg, RoutineName )
   ELSE IF ( p%TMax < p%TStart )  THEN
      CALL SetErrStat( ErrID_Fatal, 'TMax ('//trim(num2lstr(p%TMax))//') should be greater than TStart ('//trim(num2lstr(p%TStart))//') in the OpenFAST input file.', ErrStat, ErrMsg, RoutineName )
   END IF

   IF ( p%n_ChkptTime < p%n_TMax_m1 ) THEN
      if (.NOT. p%WrBinOutFile) CALL SetErrStat( ErrID_Severe, 'It is highly recommended that time-marching output files be generated in binary format when generating checkpoint files.', ErrStat, ErrMsg, RoutineName )
      if (p%CompMooring==MODULE_Orca) CALL SetErrStat( ErrID_Fatal, 'Restart capability for OrcaFlexInterface is not supported. Set ChkptTime larger than TMax.', ErrStat, ErrMsg, RoutineName )
      ! also check for other features that aren't supported with restart (like ServoDyn's user-defined control routines)
   END IF

   IF ( p%DT <= 0.0_DbKi )  THEN
      CALL SetErrStat( ErrID_Fatal, 'DT must be greater than 0.', ErrStat, ErrMsg, RoutineName )
   ELSE ! Test DT and TMax to ensure numerical stability -- HINT: see the use of OnePlusEps
      TmpTime = p%TMax*EPSILON(p%DT)
      IF ( p%DT <= TmpTime ) THEN
         CALL SetErrStat( ErrID_Fatal, 'DT must be greater than '//TRIM ( Num2LStr( TmpTime ) )//' seconds.', ErrStat, ErrMsg, RoutineName )
      END IF
   END IF

   ! Validate module coupling method
   if ((p%ModCoupling < 1) .or. (p%ModCoupling > 3)) then
      call SetErrStat( ErrID_Fatal, 'ModCoupling must be 1 (loose), 2 (tight with fixed Jacobian updates), or 3 (tight with automatic Jacobian updates).', ErrStat, ErrMsg, RoutineName)
   end if

   IF (p%tolerSquared < EPSILON(p%tolerSquared)) THEN
      CALL SetErrStat( ErrID_Fatal, 'Toler must be larger than sqrt(epsilon).', ErrStat, ErrMsg, RoutineName )
   END IF

   IF (p%KMax < 1) THEN
      CALL SetErrStat( ErrID_Fatal, 'MaxIter must be at least 1.', ErrStat, ErrMsg, RoutineName )
   END IF

   IF ( (p%RelaxFactor <= 0.0_DbKi) .or. (p%RelaxFactor > 1.0_DbKi) ) THEN
      CALL SetErrStat( ErrID_Fatal, 'RelaxFactor must be positive and less than or equal to 1.', ErrStat, ErrMsg, RoutineName )
   END IF

      ! Check that InputFileData%OutFmt is a valid format specifier and will fit over the column headings
   CALL ChkRealFmtStr( p%OutFmt, 'OutFmt', p%FmtWidth, ErrStat2, ErrMsg2 )
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   IF ( p%WrTxtOutFile .and. p%FmtWidth < MinChanLen ) CALL SetErrStat( ErrID_Warn, 'OutFmt produces a column width of '// &
         TRIM(Num2LStr(p%FmtWidth))//'), which may be too small.', ErrStat, ErrMsg, RoutineName )

   IF ( p%WrTxtOutFile .AND. p%TChanLen > ChanLen  )  THEN ! ( p%TMax > 9999.999_DbKi )
      CALL SetErrStat( ErrID_Warn, 'TMax is too large for a '//trim(num2lstr(ChanLen))//'-character time column in text tabular (time-marching) output files.'// &
                                   ' Postprocessors with this limitation may not work.', ErrStat, ErrMsg, RoutineName )
   END IF

   IF ( p%TStart      <  0.0_DbKi ) CALL SetErrStat( ErrID_Fatal, 'TStart must not be less than 0 seconds.', ErrStat, ErrMsg, RoutineName )
!  IF ( p%SttsTime    <= 0.0_DbKi ) CALL SetErrStat( ErrID_Fatal, 'SttsTime must be greater than 0 seconds.', ErrStat, ErrMsg, RoutineName )
   IF ( p%n_SttsTime  < 1_IntKi   ) CALL SetErrStat( ErrID_Fatal, 'SttsTime must be greater than 0 seconds.', ErrStat, ErrMsg, RoutineName )
   IF ( p%n_ChkptTime < 1_IntKi   ) CALL SetErrStat( ErrID_Fatal, 'ChkptTime must be greater than 0 seconds.', ErrStat, ErrMsg, RoutineName )
   IF ( p%KMax        < 1_IntKi   ) CALL SetErrStat( ErrID_Fatal, 'KMax must be greater than 0.', ErrStat, ErrMsg, RoutineName )

   ! Rules on which modules can be used together. The Standard format assumes the wind-turbine topology. In the free-form
   ! format the connection table defines the topology, so only what a module or a feature itself needs is checked.
   select case (p%InputFormat)
   case (InputFormat_Standard)
      call ValidateModules_Standard(p, ErrStat, ErrMsg)
   case (InputFormat_FreeForm)
      call FlexTopo_ValidateModules(p, ErrStat, ErrMsg)
   case default
      call SetErrStat(ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName)
   end select

   IF (p%MHK /= MHK_None .and. p%MHK /= MHK_FixedBottom .and. p%MHK /= MHK_Floating) CALL SetErrStat( ErrID_Fatal, 'MHK switch is invalid. Set MHK to 0, 1, or 2 in the FAST input file.', ErrStat, ErrMsg, RoutineName )

   ! IF (p%MHK /= MHK_None .and. p%CompSeaSt == Module_SeaSt .and. p%CompInflow /= Module_IfW) CALL SetErrStat( ErrID_Fatal, 'InflowWind must be activated for MHK turbines when SeaState is used.', ErrStat, ErrMsg, RoutineName )

   IF (p%Gravity < 0.0_ReKi) CALL SetErrStat( ErrID_Fatal, 'Gravity must not be negative.', ErrStat, ErrMsg, RoutineName )

   IF (p%WtrDpth < 0.0_ReKi) CALL SetErrStat( ErrID_Fatal, 'WtrDpth must not be negative.', ErrStat, ErrMsg, RoutineName )

!   IF ( p%InterpOrder < 0 .OR. p%InterpOrder > 2 ) THEN
   IF ( p%InterpOrder < 1 .OR. p%InterpOrder > 2 ) THEN
      if (.not. p%CompAeroMaps) CALL SetErrStat( ErrID_Fatal, 'InterpOrder must be 1 or 2.', ErrStat, ErrMsg, RoutineName ) ! 5/13/14 bjj: MAS and JMJ compromise for certain integrators is that InterpOrder cannot be 0
      p%InterpOrder = 1    ! Avoid problems in error handling by setting this to 0
   END IF

   IF ( p%NumCrctn < 0_IntKi ) THEN
      CALL SetErrStat( ErrID_Fatal, 'NumCrctn must be 0 or greater.', ErrStat, ErrMsg, RoutineName )
   END IF

   if ( p%WrVTK == VTK_Unknown ) then
      call SetErrStat(ErrID_Fatal, 'WrVTK must be 0 (none), 1 (initialization only), 2 (animation), or 3 (mode shapes).', ErrStat, ErrMsg, RoutineName)
   else
      if ( p%VTK_type == VTK_Unknown ) then
         call SetErrStat(ErrID_Fatal, 'VTK_type must be 1 (surfaces), 2 (basic meshes:lines/points), or 3 (all meshes).', ErrStat, ErrMsg, RoutineName)
         ! note I'm not going to write that 4 (old) is an option
      end if

      if (p%WrVTK == VTK_ModeShapes .and. .not. p%Linearize) then
         call SetErrStat(ErrID_Fatal, 'WrVTK cannot be 3 (mode shapes) when Linearize is false. (Mode shapes require linearization analysis.)', ErrStat, ErrMsg, RoutineName)
      end if
   end if

   if (p%Linearize) then

      if (p%CalcSteady) then
         if (p%NLinTimes < 1) call SetErrStat(ErrID_Fatal,'NLinTimes must be at least 1 for linearization analysis.',ErrStat, ErrMsg, RoutineName)
         if (p%TrimCase /= TrimCase_yaw .and. p%TrimCase /= TrimCase_torque .and. p%TrimCase /= TrimCase_pitch) then
            call SetErrStat(ErrID_Fatal,'TrimCase must be either 1, 2, or 3.',ErrStat, ErrMsg, RoutineName)
         end if

         if (p%TrimTol <= epsilon(p%TrimTol)) call SetErrStat(ErrID_Fatal,'TrimTol must be larger than '//trim(num2lstr(epsilon(p%TrimTol)))//'.',ErrStat, ErrMsg, RoutineName)
         if (p%Twr_Kdmp < 0.0_ReKi) call SetErrStat(ErrID_Fatal,'Twr_Kdmp must not be negative.',ErrStat, ErrMsg, RoutineName)
         if (p%Bld_Kdmp < 0.0_ReKi) call SetErrStat(ErrID_Fatal,'Bld_Kdmp must not be negative.',ErrStat, ErrMsg, RoutineName)
      else

         if (.not. allocated(m_FAST%Lin%LinTimes)) then
            call SetErrStat(ErrID_Fatal, 'NLinTimes must be at least 1 for linearization analysis.',ErrStat, ErrMsg, RoutineName)
         else
            do i=1,p%NLinTimes
               if (m_FAST%Lin%LinTimes(i) < 0) call SetErrStat(ErrID_Fatal,'LinTimes must be positive values.',ErrStat, ErrMsg, RoutineName)
            end do
            do i=2,p%NLinTimes
               if (m_FAST%Lin%LinTimes(i) <= m_FAST%Lin%LinTimes(i-1)) call SetErrStat(ErrID_Fatal,'LinTimes must be unique values entered in increasing order.',ErrStat, ErrMsg, RoutineName)
            end do

            if (m_FAST%Lin%LinTimes(p%NLinTimes) > p%TMax) call SetErrStat(ErrID_Info, 'Tmax is less than the last linearization time. Linearization analysis will not be performed after TMax.',ErrStat, ErrMsg, RoutineName)
         end if

      end if

      if (p%LinInputs < LIN_NONE .or. p%LinInputs > LIN_ALL) call SetErrStat(ErrID_Fatal,'LinInputs must be 0, 1, or 2.',ErrStat, ErrMsg, RoutineName)
      if (p%LinOutputs < LIN_NONE .or. p%LinOutputs > LIN_ALL) call SetErrStat(ErrID_Fatal,'LinOutputs must be 0, 1, or 2.',ErrStat, ErrMsg, RoutineName)

      if (p%LinOutJac) then
         if ( p%LinInputs /= LIN_ALL .or. p%LinOutputs /= LIN_ALL) then
            call SetErrStat(ErrID_Info,'LinOutJac can be used only when LinInputs=LinOutputs=2.',ErrStat, ErrMsg, RoutineName)
            p%LinOutJac = .false.
         end if
      end if

      ! now, make sure we haven't asked for any modules that we can't yet linearize:
      if (p%CompAero == MODULE_ADsk) call SetErrStat(ErrID_Fatal,'Linearization is not implemented for the AeroDisk module.',ErrStat, ErrMsg, RoutineName)
      if (p%CompInflow == MODULE_ExtInfw) call SetErrStat(ErrID_Fatal,'Linearization is not implemented for the ExternalInflow coupling.',ErrStat, ErrMsg, RoutineName)
      if (p%CompMooring /= MODULE_None .and. p%CompMooring == MODULE_FEAM) call SetErrStat(ErrID_Fatal,'Linearization is not implemented for the FEAMooring mooring module.',ErrStat, ErrMsg, RoutineName)
      if (p%CompIce /= MODULE_None) call SetErrStat(ErrID_Fatal,'Linearization is not implemented for any of the ice loading modules.',ErrStat, ErrMsg, RoutineName)

   end if

   !...............................................................................................................................

      ! temporary check on p_FAST%DT_out

   IF ( .NOT. EqualRealNos( p%DT_out, p%DT ) ) THEN
      IF ( p%DT_out < p%DT ) THEN
         CALL SetErrStat( ErrID_Fatal, 'DT_out must be at least DT ('//TRIM(Num2LStr(p%DT))//' s).', ErrStat, ErrMsg, RoutineName )
      ELSEIF ( .NOT. EqualRealNos( p%DT_out, p%DT * p%n_DT_Out )  ) THEN
         CALL SetErrStat( ErrID_Fatal, 'DT_out must be an integer multiple of DT.', ErrStat, ErrMsg, RoutineName )
      END IF
   END IF

   if (p%CompAeroMaps) then

      if (p%NumSSCases < 0) then
         CALL SetErrStat( ErrID_Fatal, 'NumSSCases must be at least 1 to compute steady-state solve.', ErrStat, ErrMsg, RoutineName )
      else
         do i=1,p%NumSSCases
            if (p%RotSpeed(i) < 0.0_ReKi) then
               CALL SetErrStat( ErrID_Fatal, 'RotSpeed must be positive for the steady-state solver.', ErrStat, ErrMsg, RoutineName )
            end if
         end do

         do i=1,p%NumSSCases
            if (p%WS_TSR(i) < EPSILON(p%WS_TSR(1))) then
               CALL SetErrStat( ErrID_Fatal, 'WindSpeed and TSR must be positive numbers for the steady-state solver.', ErrStat, ErrMsg, RoutineName ) ! at least, they can't be zero!
            end if
         end do

      end if

   end if

      ! FAST.Farm drives one OpenFAST instance per turbine, and every rotor reference in
      ! FASTWrapper is rotors(1). A multi-rotor instance would therefore simulate the
      ! first rotor and silently ignore the rest, which is worse than refusing it.
      ! FASTWrapper is the only thing that sets FarmIntegration.
   if (p%FarmIntegration .and. p%NRotors > 1) then
      CALL SetErrStat( ErrID_Fatal, 'Only one rotor per OpenFAST instance is supported with FAST.Farm.', ErrStat, ErrMsg, RoutineName )
   end if

      ! Combinations not yet supported with a mirrored (counter-clockwise) rotor. Each of
      ! these is removed as the corresponding module is worked through.
   if (allocated(p%MirrorRotor)) then
      if (any(p%MirrorRotor)) then
         if (p%Linearize)                     CALL SetErrStat( ErrID_Fatal, 'MirrorRotor is not yet supported with linearization.', ErrStat, ErrMsg, RoutineName )
         if (p%CompAeroMaps)                  CALL SetErrStat( ErrID_Fatal, 'MirrorRotor is not yet supported with the steady-state (aero map) solver.', ErrStat, ErrMsg, RoutineName )
         if (p%CompAero  == Module_ExtLd)     CALL SetErrStat( ErrID_Fatal, 'MirrorRotor is not yet supported with ExtLoads.', ErrStat, ErrMsg, RoutineName )
      end if
   end if

END SUBROUTINE ValidateInputData


!----------------------------------------------------------------------------------------------------------------------------------
!> This routine holds the rules of the Standard input format on which modules can be used together. The rules are those
!! of ValidateInputData, moved here without change; errors are reported under that routine's name.
SUBROUTINE ValidateModules_Standard(p, ErrStat, ErrMsg)

   TYPE(FAST_ParameterType), INTENT(IN   )         :: p                 !< The parameter data for the FAST (glue-code) simulation
   INTEGER(IntKi),           INTENT(INOUT)         :: ErrStat           !< Error status
   CHARACTER(*),             INTENT(INOUT)         :: ErrMsg            !< Error message

   CHARACTER(*), PARAMETER                         :: RoutineName='ValidateInputData'

   IF (p%CompElast   == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompElast must be 1 (ElastoDyn), 2 (BeamDyn), 3 (Simplified-ElastoDyn), or 4 (RigidDyn).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompAero    == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompAero must be 0 (None), 1 (AeroDisk), 2 (AeroDyn), or 3 (ExtLoads).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompServo   == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompServo must be 0 (None) or 1 (ServoDyn).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompSeaSt   == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompSeaSt must be 0 (None) or 1 (SeaState).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompHydro   == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompHydro must be 0 (None) or 1 (HydroDyn).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompSub     == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompSub must be 0 (None), 1 (SubDyn), or 2 (ExtPtfm_MCKF).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompMooring == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompMooring must be 0 (None), 1 (MAP), 2 (FEAMooring), 3 (MoorDyn), or 4 (OrcaFlex).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompIce     == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompIce must be 0 (None) or 1 (IceFloe).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompSoil    == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompSoil must be 0 (None) or 1 (coupled to SubDyn).', ErrStat, ErrMsg, RoutineName )

      ! NOTE: If future modules consume SeaState data, then their checks should be added to this routine. 12/1/21 GJH
   if (p%CompHydro == Module_HD .and. p%CompSeaSt == Module_None) then
      CALL SetErrStat( ErrID_Fatal, 'SeaState must be used when HydroDyn is used. Set CompSeaSt = 1 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   end if

   IF (p%CompSoil == Module_Unknown) CALL SetErrStat( ErrID_Fatal, 'CompSoil must be 0 (None) or 1 (coupled to SubDyn).', ErrStat, ErrMsg, RoutineName )
   IF (p%CompHydro /= Module_HD) THEN
      IF (p%CompMooring == Module_MAP) THEN
         CALL SetErrStat( ErrID_Fatal, 'HydroDyn must be used when MAP is used. Set CompHydro > 0 or CompMooring = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ELSEIF (p%CompMooring == Module_FEAM) THEN
         CALL SetErrStat( ErrID_Fatal, 'HydroDyn must be used when FEAMooring is used. Set CompHydro > 0 or CompMooring = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ELSEIF (p%CompMooring == Module_MD) THEN
         CALL SetErrStat( ErrID_Fatal, 'HydroDyn must be used when MoorDyn is used. Set CompHydro > 0 or CompMooring = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      END IF
   ELSE
      IF (p%CompMooring == Module_Orca) CALL SetErrStat( ErrID_Fatal, 'HydroDyn cannot be used if OrcaFlex is used. Set CompHydro = 0 or CompMooring < 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! IF (p%CompSub == Module_ExtPtfm) CALL SetErrStat( ErrID_Fatal, 'HydroDyn cannot be used if ExtPtfm_MCKF is used. Set CompHydro = 0 or CompSub < 2 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   END IF

   ! SED cannot be used with certain modules
   if (p%CompElast == Module_SED) then
      if (p%CompSub == Module_SD)         call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with SubDyn.  Set CompSub == 0 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      if (p%CompHydro == Module_HD)       call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with HydroDyn.  Set CompHydro == 0 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      if (p%CompIce /= Module_None)       call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with any ice modules.  Set CompIce == 0 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      if (p%CompMooring /= Module_None)   call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with any mooring modules.  Set CompMooring == 0 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      if (p%MHK == 1 .or. p%MHK == 2)     call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with an MHK turbine. Set MHK == 0 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      if (p%CompInflow == Module_ExtInfw) call SetErrStat( ErrID_Fatal, 'Simplified-ElastoDyn (SED) cannot be used with ExtInfw.  Set CompInflow /= 2 or CompElast /= 3 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   endif

   ! A turbine without a rotor is only possible with RigidDyn
   if (p%NRotors == 0 .and. p%CompElast /= Module_RD) call SetErrStat( ErrID_Fatal, 'NRotors == 0 requires CompElast == 4 (RigidDyn).', ErrStat, ErrMsg, RoutineName )

   ! RigidDyn replaces the turbine structure with rigid bodies: no rotor, tower, or substructure
   if (p%CompElast == Module_RD) then
      ! AeroDyn/AeroDisk/ExtLoads attach to the ED rotor, nacelle and tower meshes; RD has none (the RD AeroDisk coupling mesh exists but is not mapped yet)
      if (p%CompAero /= Module_None)      call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with an aerodynamics module.  Set CompAero == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! ServoDyn controls and StCs act on ED rotor, nacelle, tower and platform quantities
      if (p%CompServo /= Module_None)     call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with ServoDyn.  Set CompServo == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! SubDyn/ExtPtfm connect to the ED platform reference point; RD bodies already model the platform
      if (p%CompSub /= Module_None)       call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with SubDyn or ExtPtfm.  Set CompSub == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! IceFloe/IceDyn require SubDyn, which is rejected above
      if (p%CompIce /= Module_None)       call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with any ice modules.  Set CompIce == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! MAP++, FEAMooring and OrcaFlex take one platform pose (ED PlatformPtMesh); only MoorDyn maps to RD's coupling points
      if (p%CompMooring /= Module_None .and. p%CompMooring /= Module_MD) &
                                          call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) can only be used with MoorDyn.  Set CompMooring == 0 or 3, or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! ExtInfw exchanges velocities at the ED/AD rotor and tower points with an external CFD code
      if (p%CompInflow == Module_ExtInfw) call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with ExtInfw.  Set CompInflow /= 2 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! RD has no rotor, so no rotor-indexed module instances (ED, BD, AD, SrvD) should be set up
      if (p%NRotors /= 0)                 call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) has no rotor.  Set NRotors == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! MHK options (rotor buoyancy, cavitation check, submerged rotor inflow) assume an ED/AD rotor
      if (p%MHK /= MHK_None)              call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with an MHK turbine.  Set MHK == 0 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! FAST.Farm needs the hub position and rotor-disk quantities from ED/AD
      if (p%FarmIntegration)              call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with FAST.Farm.', ErrStat, ErrMsg, RoutineName )
      ! CalcSteady trims rotor speed and blade pitch using ED rotor states
      if (p%CalcSteady)                   call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with CalcSteady.  Set CalcSteady == False or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      ! The old VTK writer reads the ED input meshes directly
      if (p%WrVTK /= VTK_None .and. p%VTK_Type == VTK_Old) &
                                          call SetErrStat( ErrID_Fatal, 'RigidDyn (RD) cannot be used with the old VTK format.  Set VTK_type /= 4 or CompElast /= 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   endif
   IF (p%CompMooring == Module_Orca .and. p%CompSub /= Module_None) CALL SetErrStat( ErrID_Fatal, 'SubDyn and ExtPtfm cannot be used if OrcaFlex is used. Set CompSub = 0 or CompMooring < 4 in the FAST input file.', ErrStat, ErrMsg, RoutineName )


   IF (p%CompIce == Module_IceF) THEN
      IF (p%CompSub   /= Module_SD) CALL SetErrStat( ErrID_Fatal, 'SubDyn must be used when IceFloe is used. Set CompSub = 1 or CompIce = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      IF (p%CompHydro /= Module_HD) CALL SetErrStat( ErrID_Fatal, 'HydroDyn must be used when IceFloe is used. Set CompHydro > 0 or CompIce = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   ELSEIF (p%CompIce == Module_IceD) THEN
      IF (p%CompSub   /= Module_SD) CALL SetErrStat( ErrID_Fatal, 'SubDyn must be used when IceDyn is used. Set CompSub = 1 or CompIce = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
      IF (p%CompHydro /= Module_HD) CALL SetErrStat( ErrID_Fatal, 'HydroDyn must be used when IceDyn is used. Set CompHydro > 0 or CompIce = 0 in the FAST input file.', ErrStat, ErrMsg, RoutineName )
   END IF

   IF (p%CompElast == Module_BD .and. p%CompAero == Module_ADsk) CALL SetErrStat( ErrID_Fatal, 'AeroDisk cannot be used when BeamDyn is used. Change CompAero or CompElast in the FAST input file.', ErrStat, ErrMsg, RoutineName )

   IF ((p%CompSoil == Module_SlD) .and. (p%CompSub /= Module_SD)) CALL SetErrStat( ErrID_Fatal, 'SoilDyn cannot be used without SubDyn.  Change CompSub or CompSoil in the FAST input file.', ErrStat, ErrMsg, RoutineName )

   ! No method at the moment for getting disk average velocity from ExtInfw
   if (p%CompAero == Module_ADsk .and. p%CompInflow == MODULE_ExtInfw) call SetErrStat( ErrID_Fatal, 'AeroDisk cannot be used with ExtInflow or the library interface', ErrStat, ErrMsg, RoutineName ) 

   if ((p%CompAero == Module_ExtLd) .and. (p%CompInflow /= Module_IfW) ) call SetErrStat(ErrID_Fatal, 'Inflow module must be used when ExtLoads is used. Change CompAero or CompInflow in the OpenFAST input file.', ErrStat, ErrMsg, RoutineName)

   IF (p%CompAero == Module_ADsk .and. p%MHK /= MHK_None) CALL SetErrStat( ErrID_Fatal, 'AeroDisk cannot be used with an MHK turbine. Change CompAero or MHK in the FAST input file.', ErrStat, ErrMsg, RoutineName )

   if (p%NRotors > 1) then
      if (p%CompSub /= Module_SD) then
         call SetErrStat(ErrID_Fatal, 'SubDyn must be used when multiple rotors are present. Set CompSub = 1 in the FAST input file.', ErrStat, ErrMsg, RoutineName)
      end if
      if (p%CompAero /= Module_Unknown .and. p%CompAero /= Module_None .and. p%CompAero /= Module_AD) then
         call SetErrStat(ErrID_Fatal, 'CompAero must be 0 (None) or 2 (AeroDyn) when multiple rotors are present.', ErrStat, ErrMsg, RoutineName)
      end if
   end if

END SUBROUTINE ValidateModules_Standard
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine holds the rules of the free-form input format on which modules can be used together. The connection table
!! defines the topology, so the rules of the Standard format that assume the wind-turbine topology (ValidateModules_Standard)
!! do not apply. Only what a module or a feature itself needs is checked; a module instance that nothing is connected to
!! is an independent part of the model.
SUBROUTINE FlexTopo_ValidateModules(p, ErrStat, ErrMsg)

   TYPE(FAST_ParameterType), INTENT(IN   )         :: p                 !< The parameter data for the FAST (glue-code) simulation
   INTEGER(IntKi),           INTENT(INOUT)         :: ErrStat           !< Error status
   CHARACTER(*),             INTENT(INOUT)         :: ErrMsg            !< Error message

   CHARACTER(*), PARAMETER                         :: RoutineName='FlexTopo_ValidateModules'

   ! Module types and features that the free-form format does not support
   if (FlexTopo_Count(p, Module_FEAM) > 0) call SetErrStat(ErrID_Fatal, 'FEAMooring is not supported by the free-form input format.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_Orca) > 0) call SetErrStat(ErrID_Fatal, 'OrcaFlex is not supported by the free-form input format.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_SED)  > 0) call SetErrStat(ErrID_Fatal, 'Simplified-ElastoDyn is not supported by the free-form input format; use the Standard format.', ErrStat, ErrMsg, RoutineName)
   if (p%CompAeroMaps)                  call SetErrStat(ErrID_Fatal, 'Aero maps are not supported by the free-form input format; use the Standard format.', ErrStat, ErrMsg, RoutineName)
   if (p%FarmIntegration)               call SetErrStat(ErrID_Fatal, 'The free-form input format cannot be used with FAST.Farm.', ErrStat, ErrMsg, RoutineName)
   if (p%WrVTK /= VTK_None .and. p%VTK_Type == VTK_Old) &
                                        call SetErrStat(ErrID_Fatal, 'The old VTK format is not supported by the free-form input format.', ErrStat, ErrMsg, RoutineName)

   ! The solver steps the structural modules, HydroDyn and MoorDyn; the other module types only supply data or loads to
   ! them, so a model of those alone has nothing to solve for
   if (FlexTopo_Count(p, Module_ED) + FlexTopo_Count(p, Module_RD) + FlexTopo_Count(p, Module_BD) + FlexTopo_Count(p, Module_SD) + &
       FlexTopo_Count(p, Module_ExtPtfm) + FlexTopo_Count(p, Module_HD) + FlexTopo_Count(p, Module_MD) == 0) &
      call SetErrStat(ErrID_Fatal, 'The model needs at least one instance of ElastoDyn, RigidDyn, BeamDyn, SubDyn, ExtPtfm, HydroDyn '// &
                      'or MoorDyn. The other module types cannot be simulated on their own.', ErrStat, ErrMsg, RoutineName)

   ! No structural module is required: any module whose motion nothing drives is a starting point of the model, for example
   ! a SubDyn instance without a connected transition piece or a BeamDyn instance with a clamped root. The connection table
   ! and the checks of the initial motion (FlexTopo_InitOrder) decide whether the model can be built.

   ! One module type of each class; several instances of that type can be used where the module allows it
   if (FlexTopo_Count(p, Module_SD)   > 0 .and. FlexTopo_Count(p, Module_ExtPtfm) > 0) call SetErrStat(ErrID_Fatal, 'SubDyn and ExtPtfm cannot be used in the same model.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_MAP)  > 0 .and. FlexTopo_Count(p, Module_MD)      > 0) call SetErrStat(ErrID_Fatal, 'MAP and MoorDyn cannot be used in the same model.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_IceF) > 0 .and. FlexTopo_Count(p, Module_IceD)    > 0) call SetErrStat(ErrID_Fatal, 'IceFloe and IceDyn cannot be used in the same model.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_AD)   > 0 .and. FlexTopo_Count(p, Module_ADsk)    > 0) call SetErrStat(ErrID_Fatal, 'AeroDyn and AeroDisk cannot be used in the same model.', ErrStat, ErrMsg, RoutineName)

   ! Modules that take data from another module at initialization
   if (FlexTopo_Count(p, Module_SeaSt) == 0) then
      if (FlexTopo_Count(p, Module_HD)   > 0) call SetErrStat(ErrID_Fatal, 'HydroDyn needs a SeaState instance in the module table.', ErrStat, ErrMsg, RoutineName)
      if (FlexTopo_Count(p, Module_IceF) > 0) call SetErrStat(ErrID_Fatal, 'IceFloe needs a SeaState instance in the module table.', ErrStat, ErrMsg, RoutineName)
      if (FlexTopo_Count(p, Module_IceD) > 0) call SetErrStat(ErrID_Fatal, 'IceDyn needs a SeaState instance in the module table.', ErrStat, ErrMsg, RoutineName)
   end if
   if (FlexTopo_Count(p, Module_SlD) > 0 .and. FlexTopo_Count(p, Module_SD) == 0) &
      call SetErrStat(ErrID_Fatal, 'SoilDyn needs a SubDyn instance in the module table.', ErrStat, ErrMsg, RoutineName)

   ! Features that use the rotor of an ElastoDyn instance
   if (FlexTopo_Count(p, Module_ED) == 0) then
      if (p%MHK /= MHK_None)               call SetErrStat(ErrID_Fatal, 'An MHK turbine (MHK /= 0) needs an ElastoDyn instance in the module table.', ErrStat, ErrMsg, RoutineName)
      if (p%CalcSteady)                    call SetErrStat(ErrID_Fatal, 'CalcSteady needs an ElastoDyn instance in the module table.', ErrStat, ErrMsg, RoutineName)
      if (FlexTopo_Count(p, Module_ADsk) > 0) call SetErrStat(ErrID_Fatal, 'AeroDisk needs an ElastoDyn instance in the module table: it acts on the hub of one.', ErrStat, ErrMsg, RoutineName)
   end if

   ! Limits of single modules
   if (FlexTopo_Count(p, Module_ADsk) > 1)                         call SetErrStat(ErrID_Fatal, 'For now a model can have one AeroDisk instance.', ErrStat, ErrMsg, RoutineName)
   if (FlexTopo_Count(p, Module_ADsk) > 0 .and. p%MHK /= MHK_None) call SetErrStat(ErrID_Fatal, 'AeroDisk cannot be used with an MHK turbine (MHK /= 0).', ErrStat, ErrMsg, RoutineName)

END SUBROUTINE FlexTopo_ValidateModules
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine initializes the output for the glue code, including writing the header for the primary output file.
SUBROUTINE FAST_InitOutput( p_FAST, y_FAST, Init, ErrStat, ErrMsg )

   TYPE(FAST_ParameterType),     INTENT(IN)      :: p_FAST     !< Glue-code simulation parameters
   TYPE(FAST_OutputFileType),    INTENT(INOUT)   :: y_FAST     !< Glue-code simulation outputs
   TYPE(FAST_InitData),          INTENT(IN)      :: Init       !< Initialization data for all modules

   INTEGER(IntKi),               INTENT(OUT)     :: ErrStat    !< Error status
   CHARACTER(*),                 INTENT(OUT)     :: ErrMsg     !< Error message corresponding to ErrStat

   INTEGER(IntKi)                                :: i, j, K    ! Generic index for DO loops.
   INTEGER(IntKi)                                :: iRot       ! Rotor index for DO loops.
   INTEGER(IntKi)                                :: indxNext   ! The index of the next value to be written to an array
   INTEGER(IntKi)                                :: NumOuts    ! number of channels to be written to the output file(s)
   INTEGER(B8Ki)                                 :: AllOutData_bytes ! total bytes required for AllOutData array
   character(10)                                 :: Prefix     ! Output header prefix

   !......................................................
   ! Set the description lines to be printed in the output file
   !......................................................
   
   y_FAST%FileDescLines(1)  = 'Predictions were generated on '//CurDate()//' at '//CurTime()//' using '//TRIM(GetVersion(FAST_Ver, Cmpl4SFun, Cmpl4LV))
   y_FAST%FileDescLines(2)  = 'linked with ' //' '//TRIM(GetNVD(NWTC_Ver            ))  ! we'll get the rest of the linked modules in the section below
   y_FAST%FileDescLines(3)  = 'Description from the FAST input file: '//TRIM(p_FAST%FTitle)

   !......................................................
   ! We'll fill out the rest of FileDescLines(2),
   ! and save the module version info for later use, too:
   !......................................................

   IF ( p_FAST%CompElast == Module_SED )  THEN
      y_FAST%Module_Ver( Module_SED ) = Init%OutData_SED%Ver
      y_FAST%FileDescLines(2) = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_SED )  ))
   ELSE IF ( p_FAST%CompElast == Module_RD )  THEN
      y_FAST%Module_Ver( Module_RD ) = Init%OutData_RD%Ver
      y_FAST%FileDescLines(2) = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_RD )  ))
   ELSE IF ( allocated(Init%OutData_ED) )  THEN
      y_FAST%Module_Ver( Module_ED ) = Init%OutData_ED(1)%Ver
      y_FAST%FileDescLines(2) = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_ED )  ))
   END IF

   ! Free-form input format: RigidDyn can be used next to ElastoDyn, and BeamDyn without ElastoDyn
   IF ( p_FAST%CompElast /= Module_RD .and. FlexTopo_Count(p_FAST, Module_RD) > 0 )  THEN
      y_FAST%Module_Ver( Module_RD ) = Init%OutData_RD%Ver
      y_FAST%FileDescLines(2) = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_RD )  ))
   END IF

   IF ( p_FAST%CompElast == Module_BD .or. FlexTopo_Count(p_FAST, Module_BD) > 0 )  THEN
      y_FAST%Module_Ver( Module_BD ) = Init%OutData_BD(1)%Ver ! call copy routine for this type if it every uses dynamic memory
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_BD )))
   END IF


   IF ( p_FAST%CompInflow == Module_IfW )  THEN
      y_FAST%Module_Ver( Module_IfW ) = Init%OutData_IfW%Ver ! call copy routine for this type if it every uses dynamic memory
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_IfW )))
   ELSEIF ( p_FAST%CompInflow == Module_ExtInfw )  THEN
      y_FAST%Module_Ver( Module_ExtInfw ) = Init%OutData_ExtInfw%Ver ! call copy routine for this type if it every uses dynamic memory
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_ExtInfw )))
   END IF

   IF ( p_FAST%CompAero == Module_AD .OR. p_FAST%CompAero == Module_ExtLd)  THEN
      y_FAST%Module_Ver( Module_AD  ) = Init%OutData_AD%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_AD  ) ))
   ELSEIF ( p_FAST%CompAero == Module_ADsk )  THEN
      y_FAST%Module_Ver( Module_ADsk  ) = Init%OutData_ADsk%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_ADsk  ) ))
   END IF

   IF ( p_FAST%CompServo == Module_SrvD ) THEN
      y_FAST%Module_Ver( Module_SrvD ) = Init%OutData_SrvD(FAST_FirstSrvDRotor(p_FAST))%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_SrvD )))
   END IF

   IF ( p_FAST%CompSeaSt == Module_SeaSt ) THEN
      y_FAST%Module_Ver( Module_SeaSt )   = Init%OutData_SeaSt%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_SeaSt )))
   END IF

   IF ( p_FAST%CompHydro == Module_HD ) THEN
      y_FAST%Module_Ver( Module_HD )   = Init%OutData_HD(1)%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_HD )))
   END IF

   IF ( p_FAST%CompSub == Module_SD .or. FlexTopo_Count(p_FAST, Module_SD) > 0 ) THEN
      y_FAST%Module_Ver( Module_SD )   = Init%OutData_SD(1)%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_SD )))
   END IF
   IF ( p_FAST%CompSub == Module_ExtPtfm .or. FlexTopo_Count(p_FAST, Module_ExtPtfm) > 0 ) THEN
      y_FAST%Module_Ver( Module_ExtPtfm )   = Init%OutData_ExtPtfm(1)%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_ExtPtfm )))
   END IF

   IF ( p_FAST%CompMooring == Module_MAP ) THEN
      y_FAST%Module_Ver( Module_MAP )   = Init%OutData_MAP%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_MAP )))
   ELSEIF ( p_FAST%CompMooring == Module_MD ) THEN
      y_FAST%Module_Ver( Module_MD )   = Init%OutData_MD%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_MD )))
   ELSEIF ( p_FAST%CompMooring == Module_FEAM ) THEN
      y_FAST%Module_Ver( Module_FEAM )   = Init%OutData_FEAM%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_FEAM )))
   ELSEIF ( p_FAST%CompMooring == Module_Orca ) THEN
      y_FAST%Module_Ver( Module_Orca )   = Init%OutData_Orca%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_Orca)))
   END IF

   IF ( p_FAST%CompIce == Module_IceF ) THEN
      y_FAST%Module_Ver( Module_IceF )   = Init%OutData_IceF%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_IceF )))
   ELSEIF ( p_FAST%CompIce == Module_IceD ) THEN
      y_FAST%Module_Ver( Module_IceD )   = Init%OutData_IceD%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_IceD )))   
   END IF      

   IF ( p_FAST%CompSoil == Module_SlD ) THEN
      y_FAST%Module_Ver( Module_SlD )   = Init%OutData_SlD(1)%Ver
      y_FAST%FileDescLines(2)  = TRIM(y_FAST%FileDescLines(2) ) //'; '//TRIM(GetNVD(y_FAST%Module_Ver( Module_SlD )))
   END IF

   !......................................................
   ! Set the number of output columns from each module
   !......................................................
   y_FAST%numOuts = 0    ! Initialize entire array

   if (allocated(Init%OutData_BD)) then
      do i = 1, p_FAST%NumBD
         if (allocated(Init%OutData_BD(i)%WriteOutputHdr))  y_FAST%numOuts(Module_BD)        = y_FAST%numOuts(Module_BD) + size(Init%OutData_BD(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_ED)) then
      do i = 1, p_FAST%NRotors
         if (allocated(Init%OutData_ED(i)%WriteOutputHdr))  y_FAST%numOuts(Module_ED)        = y_FAST%numOuts(Module_ED) + size(Init%OutData_ED(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_AD%rotors)) then
      do i = 1, size(Init%OutData_AD%rotors)
         if (allocated(Init%OutData_AD%rotors(i)%WriteOutputHdr)) y_FAST%numOuts(Module_AD)  = y_FAST%numOuts(Module_AD) + size(Init%OutData_AD%rotors(i)%WriteOutputHdr)
      end do
   endif
   if (allocated(Init%OutData_SrvD)) then
      do i = 1, p_FAST%NRotors
         if (allocated(Init%OutData_SrvD(i)%WriteOutputHdr))  y_FAST%numOuts(Module_SrvD)    = y_FAST%numOuts(Module_SrvD) + size(Init%OutData_SrvD(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_SED%WriteOutputHdr))       y_FAST%numOuts(Module_SED)       = size(Init%OutData_SED%WriteOutputHdr)
   if (allocated(Init%OutData_RD%WriteOutputHdr))        y_FAST%numOuts(Module_RD)        = size(Init%OutData_RD%WriteOutputHdr)
   if (allocated(Init%OutData_IfW%WriteOutputHdr))       y_FAST%numOuts(Module_IfW)       = size(Init%OutData_IfW%WriteOutputHdr)
   if (allocated(Init%OutData_ExtInfw%WriteOutputHdr))   y_FAST%numOuts(Module_ExtInfw)   = size(Init%OutData_ExtInfw%WriteOutputHdr)
   if (allocated(Init%OutData_ADsk%WriteOutputHdr))      y_FAST%numOuts(Module_ADsk)      = size(Init%OutData_ADsk%WriteOutputHdr)
   if (allocated(Init%OutData_SeaSt%WriteOutputHdr))     y_FAST%numOuts(Module_SeaSt)     = size(Init%OutData_SeaSt%WriteOutputHdr)
   if (allocated(Init%OutData_HD)) then
      do i = 1, size(Init%OutData_HD)
         if (allocated(Init%OutData_HD(i)%WriteOutputHdr))  y_FAST%numOuts(Module_HD)        = y_FAST%numOuts(Module_HD) + size(Init%OutData_HD(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_SD)) then
      do i = 1, size(Init%OutData_SD)
         if (allocated(Init%OutData_SD(i)%WriteOutputHdr))  y_FAST%numOuts(Module_SD)        = y_FAST%numOuts(Module_SD) + size(Init%OutData_SD(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_ExtPtfm)) then
      do i = 1, size(Init%OutData_ExtPtfm)
         if (allocated(Init%OutData_ExtPtfm(i)%WriteOutputHdr))  y_FAST%numOuts(Module_ExtPtfm)  = y_FAST%numOuts(Module_ExtPtfm) + size(Init%OutData_ExtPtfm(i)%WriteOutputHdr)
      end do
   end if
   if (allocated(Init%OutData_MAP%WriteOutputHdr))       y_FAST%numOuts(Module_MAP)       = size(Init%OutData_MAP%WriteOutputHdr)
   if (allocated(Init%OutData_FEAM%WriteOutputHdr))      y_FAST%numOuts(Module_FEAM)      = size(Init%OutData_FEAM%WriteOutputHdr)
   if (allocated(Init%OutData_MD%WriteOutputHdr))        y_FAST%numOuts(Module_MD)        = size(Init%OutData_MD%WriteOutputHdr)
   if (allocated(Init%OutData_Orca%WriteOutputHdr))      y_FAST%numOuts(Module_Orca)      = size(Init%OutData_Orca%WriteOutputHdr)
   if (allocated(Init%OutData_IceF%WriteOutputHdr))      y_FAST%numOuts(Module_IceF)      = size(Init%OutData_IceF%WriteOutputHdr)
   if (allocated(Init%OutData_IceD%WriteOutputHdr))      y_FAST%numOuts(Module_IceD)      = size(Init%OutData_IceD%WriteOutputHdr) * p_FAST%numIceLegs
   if (allocated(Init%OutData_SlD)) then
      do i = 1, size(Init%OutData_SlD)
         if (allocated(Init%OutData_SlD(i)%WriteOutputHdr))  y_FAST%numOuts(Module_SlD)       = y_FAST%numOuts(Module_SlD) + size(Init%OutData_SlD(i)%WriteOutputHdr)
      end do
   end if

   !......................................................
   ! Initialize the output channel names and units
   !......................................................
   if (p_FAST%CompAeroMaps) then
      y_FAST%numOuts(Module_Glue) = 1 + size(y_FAST%DriverWriteOutput)
   else
      y_FAST%numOuts(Module_Glue) = 4 ! time, ConvIter, ConvError, NumUJac
      if (p_FAST%CalcSteady) y_FAST%numOuts(Module_Glue) = y_FAST%numOuts(Module_Glue) + 1
   end if


   NumOuts   = SUM( y_FAST%numOuts )

   CALL AllocAry( y_FAST%ChannelNames,NumOuts, 'ChannelNames', ErrStat, ErrMsg )
      IF ( ErrStat /= ErrID_None ) RETURN
   CALL AllocAry( y_FAST%ChannelUnits,NumOuts, 'ChannelUnits', ErrStat, ErrMsg )
      IF ( ErrStat /= ErrID_None ) RETURN

      ! Glue outputs:
   if (p_FAST%CompAeroMaps) then
      y_FAST%ChannelNames(1) = 'Case'
      y_FAST%ChannelUnits(1) = '(-)'

      y_FAST%ChannelNames(SS_Indx_Pitch+1) = 'Pitch'
      y_FAST%ChannelUnits(SS_Indx_Pitch+1) = '(deg)'

      y_FAST%ChannelNames(SS_Indx_TSR+1) = 'TSR'
      y_FAST%ChannelUnits(SS_Indx_TSR+1) = '(-)'

      y_FAST%ChannelNames(SS_Indx_RotSpeed+1) = 'RotorSpeed'
      y_FAST%ChannelUnits(SS_Indx_RotSpeed+1) = '(RPM)'

      y_FAST%ChannelNames(SS_Indx_Err+1) = 'AvgError'
      y_FAST%ChannelUnits(SS_Indx_Err+1) = '(-)'

      y_FAST%ChannelNames(SS_Indx_Iter+1) = 'Iterations'
      y_FAST%ChannelUnits(SS_Indx_Iter+1) = '(-)'

      y_FAST%ChannelNames(SS_Indx_WS+1) = 'WindSpeed'
      y_FAST%ChannelUnits(SS_Indx_WS+1) = '(m/s)'
   else
      y_FAST%ChannelNames(1) = 'Time'
      y_FAST%ChannelUnits(1) = '(s)'

      y_FAST%ChannelNames(2) = 'ConvIter'
      y_FAST%ChannelUnits(2) = '(-)'

      y_FAST%ChannelNames(3) = 'ConvError'
      y_FAST%ChannelUnits(3) = '(-)'

      y_FAST%ChannelNames(4) = 'NumUJac'
      y_FAST%ChannelUnits(4) = '(-)'

      if (p_FAST%CalcSteady) then
         y_FAST%ChannelNames(5) = 'CSError'
         y_FAST%ChannelUnits(5) = '(-)'
      end if
   end if

   ! Initialize next index number
   indxNext = y_FAST%numOuts(Module_Glue) + 1

   ! ExternalInflow
   do i = 1, y_FAST%numOuts(Module_ExtInfw) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_ExtInfw%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_ExtInfw%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! InflowWind
   do i = 1, y_FAST%numOuts(Module_IfW) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_IfW%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_IfW%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! ElastoDyn
   if (y_FAST%numOuts(Module_ED) > 0) then
      prefix = ''
      do iRot = 1, p_FAST%NRotors
         if (.not. allocated(Init%OutData_ED(iRot)%WriteOutputHdr)) cycle
         if (p_FAST%NRotors > 1) prefix = 'R'//Num2LStr(iRot)
         do i = 1, size(Init%OutData_ED(iRot)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_ED(iRot)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_ED(iRot)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! Simplified-ElastoDyn
   do i = 1, y_FAST%numOuts(Module_SED) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_SED%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_SED%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! RigidDyn
   do i = 1, y_FAST%numOuts(Module_RD)
      y_FAST%ChannelNames(indxNext) = Init%OutData_RD%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_RD%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! BeamDyn
   if (y_FAST%numOuts(Module_BD) > 0) then
      select case (p_FAST%InputFormat)
      case (InputFormat_Standard)      ! the instances are the blades of the rotors, in order
         k = 0
         do iRot = 1, p_FAST%NRotors
            do i = 1, Init%OutData_ED(iRot)%NumBl
               k = k + 1
               if (.not. allocated(Init%OutData_BD(k)%WriteOutputHdr)) cycle
               prefix = 'B'//Num2LStr(i)
               if (p_FAST%NRotors > 1) prefix = 'R'//trim(Num2LStr(iRot))//prefix
               do j = 1, size(Init%OutData_BD(k)%WriteOutputHdr)
                  y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_BD(k)%WriteOutputHdr(j)
                  y_FAST%ChannelUnits(indxNext) = Init%OutData_BD(k)%WriteOutputUnt(j)
                  indxNext = indxNext + 1
               end do
            end do
         end do
      case (InputFormat_FreeForm)      ! by instance: a blade of a rotor is named as in the Standard input format,
                                       ! any other instance by its instance number
         do k = 1, p_FAST%NumBD
            if (.not. allocated(Init%OutData_BD(k)%WriteOutputHdr)) cycle
            if (p_FAST%BDRotMap(k) > 0) then
               prefix = 'B'//Num2LStr(p_FAST%BDBldMap(k))
               if (p_FAST%NRotors > 1) prefix = 'R'//trim(Num2LStr(p_FAST%BDRotMap(k)))//prefix
            else
               prefix = 'X'//Num2LStr(k)
            end if
            do j = 1, size(Init%OutData_BD(k)%WriteOutputHdr)
               y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_BD(k)%WriteOutputHdr(j)
               y_FAST%ChannelUnits(indxNext) = Init%OutData_BD(k)%WriteOutputUnt(j)
               indxNext = indxNext + 1
            end do
         end do
      case default
         ErrStat = ErrID_Fatal
         ErrMsg = 'Unknown InputFormat of the primary input file.'
         RETURN
      end select
   end if

   ! AeroDyn
   if (y_FAST%numOuts(Module_AD) > 0) then
      prefix = ''
      do iRot = 1, size(Init%OutData_AD%rotors)
         if (.not. allocated(Init%OutData_AD%rotors(iRot)%WriteOutputHdr)) cycle
         if (p_FAST%NRotors > 1 .or. iRot > p_FAST%NRotors) prefix = 'R'//Num2LStr(iRot)
         do i = 1, size(Init%OutData_AD%rotors(iRot)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_AD%rotors(iRot)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_AD%rotors(iRot)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! AeroDisk
   do i = 1, y_FAST%numOuts(Module_ADsk) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_ADsk%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_ADsk%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! ServoDyn
   if (y_FAST%numOuts(Module_SrvD) > 0) then
      prefix = ''
      do iRot = 1, p_FAST%NRotors
         if (.not. allocated(Init%OutData_SrvD(iRot)%WriteOutputHdr)) cycle
         if (p_FAST%NRotors > 1) prefix = 'R'//Num2LStr(iRot)
         do i = 1, size(Init%OutData_SrvD(iRot)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_SrvD(iRot)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_SrvD(iRot)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! SeaState
   do i = 1, y_FAST%numOuts(Module_SeaSt) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_SeaSt%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_SeaSt%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! HydroDyn: with several instances the channel names of instance k start with "H<k>"
   if (y_FAST%numOuts(Module_HD) > 0) then
      prefix = ''
      do j = 1, size(Init%OutData_HD)
         if (.not. allocated(Init%OutData_HD(j)%WriteOutputHdr)) cycle
         if (size(Init%OutData_HD) > 1) prefix = 'H'//Num2LStr(j)
         do i = 1, size(Init%OutData_HD(j)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_HD(j)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_HD(j)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! SubDyn: with several instances the channel names of instance k start with "S<k>"
   if (y_FAST%numOuts(Module_SD) > 0) then
      prefix = ''
      do j = 1, size(Init%OutData_SD)
         if (.not. allocated(Init%OutData_SD(j)%WriteOutputHdr)) cycle
         if (size(Init%OutData_SD) > 1) prefix = 'S'//Num2LStr(j)
         do i = 1, size(Init%OutData_SD(j)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_SD(j)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_SD(j)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! ExtPtfm_MCKF: with several instances the channel names of instance k start with "P<k>"
   if (y_FAST%numOuts(Module_ExtPtfm) > 0) then
      prefix = ''
      do j = 1, size(Init%OutData_ExtPtfm)
         if (.not. allocated(Init%OutData_ExtPtfm(j)%WriteOutputHdr)) cycle
         if (size(Init%OutData_ExtPtfm) > 1) prefix = 'P'//Num2LStr(j)
         do i = 1, size(Init%OutData_ExtPtfm(j)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_ExtPtfm(j)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_ExtPtfm(j)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! MAP
   do i = 1, y_FAST%numOuts(Module_MAP) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_MAP%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_MAP%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! MoorDyn
   do i = 1, y_FAST%numOuts(Module_MD) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_MD%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_MD%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! FEAMooring
   do i = 1, y_FAST%numOuts(Module_FEAM) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_FEAM%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_FEAM%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! OrcaFlex
   do i = 1, y_FAST%numOuts(Module_Orca) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_Orca%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_Orca%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! IceFloe
   do i = 1, y_FAST%numOuts(Module_IceF) 
      y_FAST%ChannelNames(indxNext) = Init%OutData_IceF%WriteOutputHdr(i)
      y_FAST%ChannelUnits(indxNext) = Init%OutData_IceF%WriteOutputUnt(i)
      indxNext = indxNext + 1
   end do

   ! IceDyn
   if (y_FAST%numOuts(Module_IceD) > 0) THEN 
      do i = 1, p_FAST%numIceLegs
         do j = 1, size(Init%OutData_IceD%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = TRIM(Init%OutData_IceD%WriteOutputHdr(j))//'L'//TRIM(Num2Lstr(i))  !bjj: do we want this "Lx" at the end?
            y_FAST%ChannelUnits(indxNext) = Init%OutData_IceD%WriteOutputUnt(j)
            indxNext = indxNext + 1
         end do
      end do
   end if

   ! SoilDyn: with several instances the channel names of instance k start with "G<k>"
   if (y_FAST%numOuts(Module_SlD) > 0) then
      prefix = ''
      do j = 1, size(Init%OutData_SlD)
         if (.not. allocated(Init%OutData_SlD(j)%WriteOutputHdr)) cycle
         if (size(Init%OutData_SlD) > 1) prefix = 'G'//Num2LStr(j)
         do i = 1, size(Init%OutData_SlD(j)%WriteOutputHdr)
            y_FAST%ChannelNames(indxNext) = trim(prefix)//Init%OutData_SlD(j)%WriteOutputHdr(i)
            y_FAST%ChannelUnits(indxNext) = Init%OutData_SlD(j)%WriteOutputUnt(i)
            indxNext = indxNext + 1
         end do
      end do
   end if

   !......................................................
   ! Open the text output file and print the headers
   !......................................................

   IF (p_FAST%WrTxtOutFile) THEN

      y_FAST%ActualChanLen = max( MinChanLen, p_FAST%FmtWidth )
      DO i=1,NumOuts
         y_FAST%ActualChanLen = max( y_FAST%ActualChanLen, LEN_TRIM(y_FAST%ChannelNames(i)) )
         y_FAST%ActualChanLen = max( y_FAST%ActualChanLen, LEN_TRIM(y_FAST%ChannelUnits(i)) )
      ENDDO ! I


      !$OMP critical(fileopen_critical)
      CALL GetNewUnit( y_FAST%UnOu, ErrStat, ErrMsg )
      IF ( ErrStat < AbortErrLev ) then
         CALL OpenFOutFile ( y_FAST%UnOu, TRIM(p_FAST%OutFileRoot)//'.out', ErrStat, ErrMsg )
      ENDIF
      !$OMP end critical(fileopen_critical)
      IF ( ErrStat >= AbortErrLev ) RETURN

         ! Add some file information:

      WRITE (y_FAST%UnOu,'(/,A)')  TRIM( y_FAST%FileDescLines(1) )
      WRITE (y_FAST%UnOu,'(1X,A)') TRIM( y_FAST%FileDescLines(2) )
      WRITE (y_FAST%UnOu,'()' )    !print a blank line
      WRITE (y_FAST%UnOu,'(A)'   ) TRIM( y_FAST%FileDescLines(3) )
      WRITE (y_FAST%UnOu,'()' )    !print a blank line


         !......................................................
         ! Write the names of the output parameters on one line:
         !......................................................
      if (p_FAST%Delim /= " ") then ! trim trailing spaces if not space delimited:

         CALL WrFileNR ( y_FAST%UnOu, trim(y_FAST%ChannelNames(1)) ) ! first one is time, with a special format

         DO i=2,NumOuts
            CALL WrFileNR ( y_FAST%UnOu, p_FAST%Delim//trim(y_FAST%ChannelNames(i)) )
         ENDDO ! I
      else

         CALL WrFileNR ( y_FAST%UnOu, y_FAST%ChannelNames(1)(1:p_FAST%TChanLen) ) ! first one is time, with a special format

         DO i=2,NumOuts
            CALL WrFileNR ( y_FAST%UnOu, p_FAST%Delim//y_FAST%ChannelNames(i)(1:y_FAST%ActualChanLen) )
         ENDDO ! I
      end if

      WRITE (y_FAST%UnOu,'()')

         !......................................................
         ! Write the units of the output parameters on one line:
         !......................................................

      if (p_FAST%Delim /= " ") then

         CALL WrFileNR ( y_FAST%UnOu, trim(y_FAST%ChannelUnits(1)) )

         DO i=2,NumOuts
            CALL WrFileNR ( y_FAST%UnOu, p_FAST%Delim//trim(y_FAST%ChannelUnits(i)) )
         ENDDO ! I
      else

         CALL WrFileNR ( y_FAST%UnOu, y_FAST%ChannelUnits(1)(1:p_FAST%TChanLen) )

         DO i=2,NumOuts
            CALL WrFileNR ( y_FAST%UnOu, p_FAST%Delim//y_FAST%ChannelUnits(i)(1:y_FAST%ActualChanLen) )
         ENDDO ! I
      end if

      WRITE (y_FAST%UnOu,'()')

   END IF

   !......................................................
   ! Allocate data for binary output file
   !......................................................
   IF (p_FAST%WrBinOutFile) THEN

         ! calculate the size of the array of outputs we need to store
      !IF (p_FAST%CompAeroMaps) y_FAST%NOutSteps = p_FAST%NumTSR * p_FAST%NumPitch
      y_FAST%NOutSteps = CEILING ( (p_FAST%TMax - p_FAST%TStart) / p_FAST%DT_OUT ) + 1

         ! Check that the AllOutData array size will not exceed memory limits
      AllOutData_bytes = int(NumOuts-1, B8Ki) * int(y_FAST%NOutSteps, B8Ki) * int(BYTES_IN_REAL, B8Ki)
      IF ( AllOutData_bytes > 2147483647_B8Ki ) THEN  ! 2 GB limit
         ErrStat = ErrID_Fatal
         ErrMsg = 'The AllOutData array would require '//TRIM(Num2LStr(AllOutData_bytes))// &
                  ' bytes of memory ('//TRIM(Num2LStr(AllOutData_bytes/(1024_B8Ki*1024_B8Ki)))//' MB).'// &
                  ' This exceeds the 2 GB limit for binary output stored in memory.'// &
                  ' Reduce TMax, increase DT_Out, reduce output channels, or switch to text output (OutFileFmt=1).'// &
                  ' (NumOutChans='//TRIM(Num2LStr(NumOuts-1))//', NOutSteps='//TRIM(Num2LStr(y_FAST%NOutSteps))//')'
         RETURN
      END IF

      CALL AllocAry( y_FAST%AllOutData, NumOuts-1, y_FAST%NOutSteps, 'AllOutData', ErrStat, ErrMsg ) ! this does not include the time channel (or case number for steady-state solve)
      IF ( ErrStat >= AbortErrLev ) RETURN
      y_FAST%AllOutData = 0.0_ReKi

      IF ( p_FAST%WrBinMod == FileFmtID_WithTime ) THEN   ! we store the entire time array
         CALL AllocAry( y_FAST%TimeData, y_FAST%NOutSteps, 'TimeData', ErrStat, ErrMsg )
         IF ( ErrStat >= AbortErrLev ) RETURN
      ELSE
         CALL AllocAry( y_FAST%TimeData, 2_IntKi, 'TimeData', ErrStat, ErrMsg )
         IF ( ErrStat >= AbortErrLev ) RETURN

         y_FAST%TimeData(1) = 0.0_DbKi           ! This is the first output time, which we will set later
         y_FAST%TimeData(2) = p_FAST%DT_out      ! This is the (constant) time between subsequent writes to the output file
      END IF

      y_FAST%n_Out = 0  !number of steps actually written to the file

   END IF

   y_FAST%VTK_count = 0  ! first VTK file has 0 as output

RETURN
END SUBROUTINE FAST_InitOutput
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine reads in the primary FAST input file, does some validation, and places the values it reads in the
!!   parameter structure (p). It prints to an echo file if requested.
SUBROUTINE FAST_ReadPrimaryFile( InputFile, p, m_FAST, OverrideAbortErrLev, ErrStat, ErrMsg )

   TYPE(FAST_ParameterType), INTENT(INOUT) :: p                               !< The parameter data for the FAST (glue-code) simulation
   TYPE(FAST_MiscVarType),   INTENT(INOUT) :: m_FAST                          !< Miscellaneous variables
   CHARACTER(*),             INTENT(IN)    :: InputFile                       !< Name of the file containing the primary input data
   LOGICAL,                  INTENT(IN)    :: OverrideAbortErrLev             !< Determines if we should override AbortErrLev
   INTEGER(IntKi),           INTENT(OUT)   :: ErrStat                         !< Error status
   CHARACTER(*),             INTENT(OUT)   :: ErrMsg                          !< Error message

   REAL(DbKi)                    :: TmpRate                                   ! temporary variable to read VTK_fps before converting to #steps based on DT
   REAL(DbKi)                    :: TmpTime                                   ! temporary variable to read SttsTime and ChkptTime before converting to #steps based on DT
   INTEGER(IntKi)                :: I, j, iRot                                ! loop counter
   INTEGER(IntKi)                :: UnIn                                      ! Unit number for reading file
   INTEGER(IntKi)                :: UnEc                                      ! I/O unit for echo file. If > 0, file is open for writing.

   INTEGER(IntKi)                :: IOS                                       ! Temporary Error status
   INTEGER(IntKi)                :: ErrStat2                                  ! Temporary Error status
   INTEGER(IntKi)                :: OutFileFmt                                ! An integer that indicates what kind of tabular output should be generated (1=text, 2=binary, 3=both)
   LOGICAL                       :: Echo                                      ! Determines if an echo file should be written
   LOGICAL                       :: TabDelim                                  ! Determines if text output should be delimited by tabs (true) or space (false)
   CHARACTER(ErrMsgLen)          :: ErrMsg2                                   ! Temporary Error message
   CHARACTER(1024)               :: PriPath                                   ! Path name of the primary file
   CHARACTER(1024)               :: InputFormatLine                         ! Line 3 of the file: the InputFormat line
   CHARACTER(64)                 :: InputFormatWords(2)                     ! First two words of the InputFormat line

   CHARACTER(10)                 :: AbortLevel                                ! String that indicates which error level should be used to abort the program: WARNING, SEVERE, or FATAL
   CHARACTER(30)                 :: Line                                      ! string for default entry in input file

   CHARACTER(*),   PARAMETER     :: RoutineName = 'FAST_ReadPrimaryFile'


      ! Initialize some variables:
   UnEc = -1
   Echo = .FALSE.                        ! Don't echo until we've read the "Echo" flag
   CALL GetPath( InputFile, PriPath )    ! Input files will be relative to the path where the primary input file is located.


      ! Get an available unit number for the file.

   !$OMP critical(fileopen_critical)
   CALL GetNewUnit( UnIn, ErrStat, ErrMsg )
   if ( ErrStat < AbortErrLev ) then
      ! Open the Primary input file.
      CALL OpenFInpFile ( UnIn, InputFile, ErrStat2, ErrMsg2 )
      CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
   endif
   !$OMP end critical(fileopen_critical)
   if (Failed()) return

   p%NumSSCases = 0
   p%RotSpeedInit = 0.0_ReKi

   ! Read the lines up/including to the "Echo" simulation control variable
   ! If echo is FALSE, don't write these lines to the echo file.
   ! If Echo is TRUE, rewind and write on the second try.

   DO I = 1, 2

      !-------------------------- HEADER ---------------------------------------------

      CALL ReadCom( UnIn, InputFile, 'File header: Module Version (line 1)', ErrStat2, ErrMsg2, UnEc )
      if (Failed()) return

      CALL ReadStr( UnIn, InputFile, p%FTitle, 'FTitle', 'File Header: File Description (line 2)', ErrStat2, ErrMsg2, UnEc )
      if (Failed()) return

      !---------------------- SIMULATION CONTROL --------------------------------------

         ! InputFormat - Format of this file (switch) {Standard: module switches and input files; FreeForm (experimental):
         ! module and connection tables}. The line is required and comes before the first section.
      READ (UnIn, '(A)', IOSTAT=ErrStat2) InputFormatLine
      IF (ErrStat2 /= 0) THEN
         CALL SetErrStat( ErrID_Fatal, 'Error reading line 3 of "'//TRIM(InputFile)//'".', ErrStat, ErrMsg, RoutineName )
         call cleanup()
         RETURN
      END IF
      IF (UnEc > 0) WRITE (UnEc, '(A)') TRIM(InputFormatLine)
      CALL Conv2UC(InputFormatLine)
      InputFormatWords = ''
      CALL GetWords(InputFormatLine, InputFormatWords, 2)
      IF (TRIM(InputFormatWords(2)) /= 'INPUTFORMAT') THEN
         CALL SetErrStat( ErrID_Fatal, 'Line 3 of "'//TRIM(InputFile)//'" must be the InputFormat line: '// &
                          '"Standard  InputFormat" or "FreeForm  InputFormat".', ErrStat, ErrMsg, RoutineName )
         call cleanup()
         RETURN
      END IF
      SELECT CASE (TRIM(InputFormatWords(1)))
      CASE ('STANDARD')
         p%InputFormat = InputFormat_Standard
      CASE ('FREEFORM')
         p%InputFormat = InputFormat_FreeForm
      CASE DEFAULT
         CALL SetErrStat( ErrID_Fatal, 'InputFormat on line 3 of "'//TRIM(InputFile)//'" must be Standard or FreeForm.', &
                          ErrStat, ErrMsg, RoutineName )
         call cleanup()
         RETURN
      END SELECT

      CALL ReadCom( UnIn, InputFile, 'Section Header: Simulation Control', ErrStat2, ErrMsg2, UnEc )
      if (Failed()) return

         ! Echo - Echo input data to <RootName>.ech (flag):
      CALL ReadVar( UnIn, InputFile, Echo, "Echo", "Echo input data to <RootName>.ech (flag)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

      ! If echo was not requested or this is the second time reading this file, exit the loop
      IF (.NOT. Echo .OR. I > 1) EXIT

         ! Otherwise, open the echo file, then rewind the input file and echo everything we've read

      CALL OpenEcho ( UnEc, TRIM(p%OutFileRoot)//'.ech', ErrStat2, ErrMsg2, FAST_Ver )
      if (Failed()) return

      IF ( UnEc > 0 )  WRITE (UnEc,'(/,A,/)')  'Data from '//TRIM(FAST_Ver%Name)//' primary input file "'//TRIM( InputFile )//'":'

      REWIND( UnIn, IOSTAT=ErrStat2 )
         IF (ErrStat2 /= 0_IntKi ) THEN
            CALL SetErrStat( ErrID_Fatal, 'Error rewinding file "'//TRIM(InputFile)//'".',ErrStat,ErrMsg,RoutineName)
            call cleanup()
            RETURN
         END IF

   END DO

   if (.not. p%CompAeroMaps) then
      CALL WrScr( TRIM(FAST_Ver%Name)//' input file heading:' )
      CALL WrScr( '    '//TRIM( p%FTitle ) )
      CALL WrScr('')
   end if

      ! AbortLevel - Error level when simulation should abort:
   CALL ReadVar( UnIn, InputFile, AbortLevel, "AbortLevel", "Error level when simulation should abort (string)", &
                        ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

   IF (OverrideAbortErrLev) THEN
   ! Let's set the abort level here.... knowing that everything before this aborted only on FATAL errors!
      CALL Conv2UC( AbortLevel ) !convert to upper case
      SELECT CASE( TRIM(AbortLevel) )
         CASE ( "WARNING" )
            AbortErrLev = ErrID_Warn
         CASE ( "SEVERE" )
            AbortErrLev = ErrID_Severe
         CASE ( "FATAL" )
            AbortErrLev = ErrID_Fatal
         CASE DEFAULT
            CALL SetErrStat( ErrID_Fatal, 'Invalid AbortLevel specified in FAST input file. '// &
                              'Valid entries are "WARNING", "SEVERE", or "FATAL".',ErrStat,ErrMsg,RoutineName)
            call cleanup()
            RETURN
      END SELECT
   END IF

      ! TMax - Total run time (s):
   CALL ReadVar( UnIn, InputFile, p%TMax, "TMax", "Total run time (s)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! DT - Recommended module time step (s):
   CALL ReadVar( UnIn, InputFile, p%DT, "DT", "Recommended module time step (s)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

   if ( EqualRealNos(p%DT, 0.0_DbKi) ) then
      ! add a fatal error here because we're going to divide by DT later in this routine:
      CALL SetErrStat( ErrID_Fatal, 'DT cannot be zero.', ErrStat, ErrMsg, RoutineName)
      call cleanup()
      return
   end if

      ! ModCoupling - Module coupling method (switch) {1=loose; 2=tight with fixed Jacobian updates (DT_UJac); 3=tight with automatic Jacobian updates}
   CALL ReadVar( UnIn, InputFile, p%ModCoupling, "ModCoupling", "Module coupling method (switch) "//&
                  "{1=loose; 2=tight with fixed Jacobian updates (DT_UJac); 3=tight with automatic Jacobian updates}", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! InterpOrder - Interpolation order for inputs and outputs {0=nearest neighbor ,1=linear, 2=quadratic}
   CALL ReadVar( UnIn, InputFile, p%InterpOrder, "InterpOrder", "Interpolation order "//&
                   "for inputs and outputs {0=nearest neighbor ,1=linear, 2=quadratic} (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! NumCrctn - Number of predictor-corrector iterations {1=explicit calculation, i.e., no corrections}
   CALL ReadVar( UnIn, InputFile, p%NumCrctn, "NumCrctn", "Number of corrections"//&
                   "{0=explicit calculation, i.e., no corrections} (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! RhoInf - Numerical damping parameter for tight coupling generalized-alpha integrator (-) [0.0 to 1.0]
   CALL ReadVar( UnIn, InputFile, p%RhoInf, "RhoInf", "Numerical damping parameter "//&
                     "for tight coupling generalized-alpha integrator (-) [0.0 to 1.0]", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! ConvTol - Convergence iteration error tolerance for tight coupling generalized alpha integrator (-)
   CALL ReadVar( UnIn, InputFile, p%ConvTol, "ConvTol", "Convergence iteration error tolerance for tight coupling generalized alpha integrator (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! MaxConvIter - Maximum number of convergence interations for tight coupling generalized alpha integrator (-)
   CALL ReadVar( UnIn, InputFile, p%MaxConvIter, "MaxConvIter", "Maximum number of convergence iterations "//&
                     "for tight coupling generalized alpha integrator (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! AutoRelax - Adaptive under-relaxation (flag)
   CALL ReadVarWDefault( UnIn, InputFile, p%AutoRelax, "AutoRelax", "Adaptive under-relaxation (flag)", .true., ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! RelaxFactor - Constant or initial under-relaxation factor for the iterative solver (-) [>0 and <=1]
   if (p%AutoRelax) then
      CALL ReadVarWDefault( UnIn, InputFile, p%RelaxFactor, "RelaxFactor", "Constant or initial under-relaxation factor for the iterative solver (-) [>0 and <=1]", 0.3_R8Ki, ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return
   else
      CALL ReadVarWDefault( UnIn, InputFile, p%RelaxFactor, "RelaxFactor", "Constant or initial under-relaxation factor for the iterative solver (-) [>0 and <=1]", 0.7_R8Ki, ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return
   endif

      ! DT_UJac - Time between calls to get Jacobians (s)
   CALL ReadVar( UnIn, InputFile, p%DT_UJac, "DT_UJac", "Time between calls to get Jacobians (s)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! UJacSclFact - Scaling factor used in Jacobians (-)
   CALL ReadVar( UnIn, InputFile, p%UJacSclFact, "UJacSclFact", "Scaling factor used in Jacobians (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

   !---------------------- FEATURE SWITCHES AND FLAGS --------------------------------

      ! Read section header
   CALL ReadCom( UnIn, InputFile, 'Section Header: Feature Switches and Flags', ErrStat2, ErrMsg2, UnEc )
   if (Failed()) return

   SELECT CASE (p%InputFormat)
   CASE (InputFormat_Standard)
      ! NRotors - Number of rotors in turbine
   CALL ReadVar( UnIn, InputFile, p%NRotors, "NRotors", "Number of rotors on turbine (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! Return error if NRotors < 0 (NRotors = 0 is only valid with RigidDyn; checked in ValidateInputData)
   if (p%NRotors < 0) then
      call SetErrStat(ErrID_Fatal, "NRotors must be >= 0", ErrStat, ErrMsg, RoutineName)
      return
   end if

      ! CompElast - Compute structural dynamics (switch) {1=ElastoDyn; 2=ElastoDyn + BeamDyn for blades}:
   CALL ReadVar( UnIn, InputFile, p%CompElast, "CompElast", "Compute structural dynamics (switch) {1=ElastoDyn; 2=ElastoDyn + BeamDyn for blades; 3=Simplified-ElastoDyn; 4=RigidDyn}", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompElast)
   case (1)
      p%CompElast = Module_ED
   case (2)
      p%CompElast = Module_BD
   case (3)
      p%CompElast = Module_SED
   case (4)
      p%CompElast = Module_RD
   case default
      p%CompElast = Module_Unknown
   end select

      ! CompInflow - inflow wind velocities (switch) {0=still air; 1=InflowWind}:
   CALL ReadVar( UnIn, InputFile, p%CompInflow, "CompInflow", "inflow wind velocities (switch) {0=still air; 1=InflowWind}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompInflow)
   case (0)
      p%CompInflow = Module_NONE
   case (1)
      p%CompInflow = Module_IfW
   case (2)
      p%CompInflow = Module_ExtInfw
   case default
      p%CompInflow = Module_Unknown
   end select

      ! CompAero - Compute aerodynamic loads (switch) {0=None; 1=AeroDisk; 2=AeroDyn; 3=ExtLoads}:
   CALL ReadVar( UnIn, InputFile, p%CompAero, "CompAero", "Compute aerodynamic loads (switch) {0=None; 1=AeroDisk; 2=AeroDyn; 3=ExtLoads}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompAero)
   case (0)
      p%CompAero = Module_NONE
   case (1)
      p%CompAero = Module_ADsk
   case (2)
      p%CompAero = Module_AD
   case (3)
      p%CompAero = Module_ExtLd
   case default
      p%CompAero = Module_Unknown
   end select

      ! CompServo - Compute control and electrical-drive dynamics (switch) {0=None; 1=ServoDyn}:
   CALL ReadVar( UnIn, InputFile, p%CompServo, "CompServo", "Compute control and electrical-drive dynamics (switch) {0=None; 1=ServoDyn}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case(p%CompServo)
   case (0)
      p%CompServo = Module_NONE
   case (1)
      p%CompServo = Module_SrvD
   case default
      p%CompServo = Module_Unknown
   end select

      ! CompSeaSt - Compute sea state information (switch) {0=None; 1=SeaState}:
   CALL ReadVar( UnIn, InputFile, p%CompSeaSt, "CompSeaSt", "Compute sea state information (switch) {0=None; 1=SeaState}}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case(p%CompSeaSt)
   case (0)
      p%CompSeaSt = Module_NONE
   case (1)
      p%CompSeaSt = Module_SeaSt
   case default
      p%CompSeaSt = Module_Unknown
   end select

      ! CompHydro - Compute hydrodynamic loads (switch) {0=None; 1=HydroDyn}:
   CALL ReadVar( UnIn, InputFile, p%CompHydro, "CompHydro", "Compute hydrodynamic loads (switch) {0=None; 1=HydroDyn}", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

   ! immediately convert to values used inside the code:
   select case (p%CompHydro)
   case (0)
      p%CompHydro = Module_NONE
   case (1)
      p%CompHydro = Module_HD
   case default
      p%CompHydro = Module_Unknown
   end select

      ! CompSub - Compute sub-structural dynamics (switch) {0=None; 1=SubDyn; 2=ExtPtfm_MCKF}:
   CALL ReadVar( UnIn, InputFile, p%CompSub, "CompSub", "Compute sub-structural dynamics (switch) {0=None; 1=SubDyn}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompSub)
   case (0)
      p%CompSub = Module_NONE
   case (1)
      p%CompSub = Module_SD
   case (2)
      p%CompSub = Module_ExtPtfm
   case default
      p%CompSub = Module_Unknown
   end select

      ! CompMooring - Compute mooring line dynamics (flag):
   CALL ReadVar( UnIn, InputFile, p%CompMooring, "CompMooring", "Compute mooring system (switch) {0=None; 1=MAP; 2=FEAMooring; 3=MoorDyn; 4=OrcaFlex}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompMooring)
   case (0)
      p%CompMooring = Module_NONE
   case (1)
      p%CompMooring = Module_MAP
   case (2)
      p%CompMooring = Module_FEAM
   case (3)
      p%CompMooring = Module_MD
   case (4)
      p%CompMooring = Module_Orca
   case default
      p%CompMooring = Module_Unknown
   end select

      ! CompIce - Compute ice loads (switch) {0=None; 1=IceFloe}:
   CALL ReadVar( UnIn, InputFile, p%CompIce, "CompIce", "Compute ice loads (switch) {0=None; 1=IceFloe}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompIce)
   case (0)
      p%CompIce = Module_NONE
   case (1)
      p%CompIce = Module_IceF
   case (2)
      p%CompIce = Module_IceD
   case default
      p%CompIce = Module_Unknown
   end select

      ! CompSoil - Compute sub-structural dynamics (switch) {0=None; 1=SoilDyn; 2=ExtPtfm_MCKF}:
   CALL ReadVar( UnIn, InputFile, p%CompSoil, "CompSoil", "Compute soil-structural dynamics (switch) {0=None; 1=SoilDyn}", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

      ! immediately convert to values used inside the code:
   select case (p%CompSoil)
   case (0)
      p%CompSoil = Module_NONE
   case (1)
      p%CompSoil = Module_SlD
   case default
      p%CompSoil = Module_Unknown
   end select
   CASE (InputFormat_FreeForm)
         ! Free-form input file: no module switches; the module instances are read from the module table
      p%NRotors = 0
      p%CompElast = Module_None
      p%CompInflow = Module_None
      p%CompAero = Module_None
      p%CompServo = Module_None
      p%CompSeaSt = Module_None
      p%CompHydro = Module_None
      p%CompSub = Module_None
      p%CompMooring = Module_None
      p%CompIce = Module_None
      p%CompSoil = Module_None
   CASE DEFAULT
      CALL SetErrStat( ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName )
      call cleanup()
      RETURN
   END SELECT

      ! MHK - MHK turbine type (switch) {0=Not an MHK turbine; 1=Fixed MHK turbine; 2=Floating MHK turbine}:
   CALL ReadVar( UnIn, InputFile, p%MHK, "MHK", "MHK turbine type (switch) {0=Not an MHK turbine; 1=Fixed MHK turbine; 2=Floating MHK turbine}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

   SELECT CASE (p%InputFormat)
   CASE (InputFormat_Standard)
      ! Allocate array of rotor mirror flags
   call AllocAry(p%MirrorRotor, p%NRotors, "p%MirrorRotor", ErrStat2, ErrMsg2); if (Failed()) return

      ! Read list of rotor mirror flags
   CALL ReadAry( UnIn, InputFile, p%MirrorRotor, p%NRotors, "MirrorRotor", "Flag to reverse rotor rotation direction [1 to NRotors] {F=Normal, T=Mirror}", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return
   CASE (InputFormat_FreeForm)
         ! Free-form input file: no MirrorRotor line; the flags are set with the module table below
   CASE DEFAULT
      CALL SetErrStat( ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName )
      call cleanup()
      RETURN
   END SELECT

   !---------------------- ENVIRONMENTAL CONDITIONS --------------------------------

      ! Read section header
   CALL ReadCom( UnIn, InputFile, 'Section Header: Environmental Conditions', ErrStat2, ErrMsg2, UnEc )
         if (Failed()) return

      ! Gravity - Gravitational acceleration (m/s^2):
   CALL ReadVar( UnIn, InputFile, p%Gravity, "Gravity", "Gravitational acceleration (m/s^2)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! AirDens - Air density (kg/m^3):
   CALL ReadVar( UnIn, InputFile, p%AirDens, "AirDens", "Air density (kg/m^3)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! WtrDens - Water density (kg/m^3):
   CALL ReadVar( UnIn, InputFile, p%WtrDens, "WtrDens", "Water density (kg/m^3)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! KinVisc - Kinematic viscosity of working fluid (m^2/s):
   CALL ReadVar( UnIn, InputFile, p%KinVisc, "KinVisc", "Kinematic viscosity of working fluid (m^2/s)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! SpdSound - Speed of sound in working fluid (m/s):
   CALL ReadVar( UnIn, InputFile, p%SpdSound, "SpdSound", "Speed of sound in working fluid (m/s)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! Patm - Atmospheric pressure (Pa):
   CALL ReadVar( UnIn, InputFile, p%Patm, "Patm", "Atmospheric pressure (Pa)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! Pvap - Vapour pressure of working fluid (Pa):
   CALL ReadVar( UnIn, InputFile, p%Pvap, "Pvap", "Vapour pressure of working fluid (Pa)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! WtrDpth - Water depth (m):
   CALL ReadVar( UnIn, InputFile, p%WtrDpth, "WtrDpth", "Water depth (m)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

         ! MSL2SWL - Offset between still-water level and mean sea level (m):
   CALL ReadVar( UnIn, InputFile, p%MSL2SWL, "MSL2SWL", "Offset between still-water level and mean sea level (m)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return

   !---------------------- INPUT FILES ---------------------------------------------

   SELECT CASE (p%InputFormat)
   CASE (InputFormat_Standard)
      ! Allocate file path arrays that depend on number of rotors (at least one: the first set is always read,
      ! and with NRotors = 0 EDFile(1) holds the RigidDyn input file)
   call AllocAry(p%EDFile, max(1, p%NRotors), "p%EDFile", ErrStat2, ErrMsg2); if (Failed()) return
   call AllocAry(p%BDBldFile, MaxBladesBD, max(1, p%NRotors), "p%BDBldFile", ErrStat2, ErrMsg2); if (Failed()) return
   call AllocAry(p%ServoFile, max(1, p%NRotors), "p%ServoFile", ErrStat2, ErrMsg2); if (Failed()) return

      ! Read section header
   CALL ReadCom( UnIn, InputFile, 'Section Header: Input Files', ErrStat2, ErrMsg2, UnEc )
   if (Failed()) return

      ! EDFile - Name of file containing ElastoDyn input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%EDFile(1), "EDFile", "Name of file containing ElastoDyn input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%EDFile(1) ) ) p%EDFile(1) = TRIM(PriPath)//TRIM(p%EDFile(1))

   DO i = 1, MaxBladesBD
         ! BDBldFile - Name of file containing BeamDyn blade input parameters (-):
      CALL ReadVar( UnIn, InputFile, p%BDBldFile(i,1), "BDBldFile("//TRIM(num2LStr(i))//")", "Name of file containing BeamDyn blade "//trim(num2lstr(i))//"input parameters (-)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return
      IF ( PathIsRelative( p%BDBldFile(i,1) ) ) p%BDBldFile(i,1) = TRIM(PriPath)//TRIM(p%BDBldFile(i,1))
   END DO

      ! InflowFile - Name of file containing inflow wind input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%InflowFile, "InflowFile", "Name of file containing inflow wind input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%InflowFile ) ) p%InflowFile = TRIM(PriPath)//TRIM(p%InflowFile)

      ! AeroFile - Name of file containing aerodynamic input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%AeroFile, "AeroFile", "Name of file containing aerodynamic input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%AeroFile ) ) p%AeroFile = TRIM(PriPath)//TRIM(p%AeroFile)

      ! ServoFile - Name of file containing control and electrical-drive input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%ServoFile(1), "ServoFile(1)", "Name of file containing control and electrical-drive input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%ServoFile(1) ) ) p%ServoFile(1) = TRIM(PriPath)//TRIM(p%ServoFile(1))

      ! SeaStFile - Name of file containing sea state input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%SeaStFile, "SeaStFile", "Name of file containing sea state input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%SeaStFile ) ) p%SeaStFile = TRIM(PriPath)//TRIM(p%SeaStFile)

      ! HydroFile - Name of file containing hydrodynamic input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%HydroFile, "HydroFile", "Name of file containing hydrodynamic input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%HydroFile ) ) p%HydroFile = TRIM(PriPath)//TRIM(p%HydroFile)

      ! SubFile - Name of file containing sub-structural input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%SubFile, "SubFile", "Name of file containing sub-structural input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%SubFile ) ) p%SubFile = TRIM(PriPath)//TRIM(p%SubFile)

      ! MooringFile - Name of file containing mooring system input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%MooringFile, "MooringFile", "Name of file containing mooring system input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%MooringFile ) ) p%MooringFile = TRIM(PriPath)//TRIM(p%MooringFile)

      ! IceFile - Name of file containing ice input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%IceFile, "IceFile", "Name of file containing ice input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%IceFile ) ) p%IceFile = TRIM(PriPath)//TRIM(p%IceFile)

      ! SoilFile - Name of file containing soil-structural input parameters (-):
   CALL ReadVar( UnIn, InputFile, p%SoilFile, "SoilFile", "Name of file containing soil-structural input parameters (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return
   IF ( PathIsRelative( p%SoilFile ) ) p%SoilFile = TRIM(PriPath)//TRIM(p%SoilFile)

   ! Read subsequent rotor input files
   do iRot = 2, p%NRotors

         ! Read section header
      CALL ReadCom( UnIn, InputFile, 'Section Header: Rotor '//TRIM(num2LStr(iRot))//' Input Files', ErrStat2, ErrMsg2, UnEc )
      if (Failed()) return

         ! EDFile - Name of file containing ElastoDyn input parameters (-):
      CALL ReadVar( UnIn, InputFile, p%EDFile(iRot), "EDFile", "Name of file containing ElastoDyn input parameters for rotor "//TRIM(num2LStr(iRot))//" (-)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return
      IF ( PathIsRelative( p%EDFile(iRot) ) ) p%EDFile(iRot) = TRIM(PriPath)//TRIM(p%EDFile(iRot))

         ! BDBldFile - Name of file containing BeamDyn blade input parameters (-):
      DO i = 1, MaxBladesBD
         CALL ReadVar( UnIn, InputFile, p%BDBldFile(i,iRot), "BDBldFile("//TRIM(num2LStr(i))//")", "Name of file containing BeamDyn blade "//trim(num2lstr(i))//"input parameters for rotor "//TRIM(num2LStr(iRot))//" (-)", ErrStat2, ErrMsg2, UnEc)
         if (Failed()) return
         IF ( PathIsRelative( p%BDBldFile(i,iRot) ) ) p%BDBldFile(i,iRot) = TRIM(PriPath)//TRIM(p%BDBldFile(i,iRot))
      END DO

         ! ServoFile - Name of file containing control and electrical-drive input parameters (-):
      CALL ReadVar( UnIn, InputFile, p%ServoFile(iRot), "ServoFile", "Name of file containing control and electrical-drive input parameters for rotor "//TRIM(num2LStr(iRot))//" (-)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return
      IF ( PathIsRelative( p%ServoFile(iRot) ) ) p%ServoFile(iRot) = TRIM(PriPath)//TRIM(p%ServoFile(iRot))

   end do
   CASE (InputFormat_FreeForm)
         ! Free-form input file: the module instances and the connection table
      CALL FlexTopo_ReadFstTables(p, UnIn, InputFile, PriPath, UnEc, ErrStat2, ErrMsg2 )
      if (Failed()) return

         ! Counts, file names and presence of the module types. The code shared with the legacy path after the
         ! initialization (output channels, summary file, visualization, signal rules) still tests the module switches,
         ! so they are filled here as presence flags; the initialization and the wiring do not use them.
      p%NRotors = FlexTopo_Count(p, Module_ED)
      IF (p%NRotors == 0) p%NRotors = MIN(1, FlexTopo_Count(p, Module_SED))
      call AllocAry(p%MirrorRotor, p%NRotors, "p%MirrorRotor", ErrStat2, ErrMsg2); if (Failed()) return
      call AllocAry(p%EDFile, max(1, p%NRotors), "p%EDFile", ErrStat2, ErrMsg2); if (Failed()) return
      call AllocAry(p%BDBldFile, MaxBladesBD, max(1, p%NRotors), "p%BDBldFile", ErrStat2, ErrMsg2); if (Failed()) return
      call AllocAry(p%ServoFile, max(1, p%NRotors), "p%ServoFile", ErrStat2, ErrMsg2); if (Failed()) return
      p%MirrorRotor = .FALSE.
      p%EDFile = ''
      p%BDBldFile = ''
      p%ServoFile = ''
      p%InflowFile = ''
      p%AeroFile = ''
      p%SeaStFile = ''
      p%HydroFile = ''
      p%SubFile = ''
      p%MooringFile = ''
      p%IceFile = ''
      p%SoilFile = ''
      DO i = 1, size(p%FlexInst)
         SELECT CASE (p%FlexInst(i)%ModID)
         CASE (Module_ED)
            p%EDFile(p%FlexInst(i)%Ins) = p%FlexInst(i)%File
            p%MirrorRotor(p%FlexInst(i)%Ins) = FlexTopo_HasOpt(p, i, 'Mirror')
         CASE (Module_IfW)
            p%InflowFile = p%FlexInst(i)%File
         CASE (Module_AD)
            p%AeroFile = p%FlexInst(i)%File
         CASE (Module_SrvD)
            p%ServoFile(p%FlexInst(i)%Ins) = p%FlexInst(i)%File
         CASE (Module_SED, Module_RD)
            p%EDFile(1) = p%FlexInst(i)%File
            IF (p%FlexInst(i)%ModID == Module_SED) p%MirrorRotor(1) = FlexTopo_HasOpt(p, i, 'Mirror')
         CASE (Module_ADsk)
            p%AeroFile = p%FlexInst(i)%File
         CASE (Module_SeaSt)
            p%SeaStFile = p%FlexInst(i)%File
         CASE (Module_HD)
            p%HydroFile = p%FlexInst(i)%File
         CASE (Module_SD, Module_ExtPtfm)
            p%SubFile = p%FlexInst(i)%File
         CASE (Module_MAP, Module_MD, Module_FEAM, Module_Orca)
            p%MooringFile = p%FlexInst(i)%File
         CASE (Module_IceF, Module_IceD)
            p%IceFile = p%FlexInst(i)%File
         CASE (Module_SlD)
            p%SoilFile = p%FlexInst(i)%File
         END SELECT
      END DO
      IF (FlexTopo_Count(p, Module_ED) > 0) p%CompElast = Module_ED
      IF (FlexTopo_Count(p, Module_ED) > 0 .AND. FlexTopo_Count(p, Module_BD) > 0) p%CompElast = Module_BD
      IF (FlexTopo_Count(p, Module_IfW) > 0) p%CompInflow = Module_IfW
      IF (FlexTopo_Count(p, Module_AD) > 0) p%CompAero = Module_AD
      IF (FlexTopo_Count(p, Module_SrvD) > 0) p%CompServo = Module_SrvD
      IF (FlexTopo_Count(p, Module_ED) == 0 .AND. FlexTopo_Count(p, Module_SED) > 0) p%CompElast = Module_SED
      IF (FlexTopo_Count(p, Module_ED) == 0 .AND. FlexTopo_Count(p, Module_SED) == 0 .AND. FlexTopo_Count(p, Module_RD) > 0) p%CompElast = Module_RD
      IF (FlexTopo_Count(p, Module_ADsk) > 0) p%CompAero = Module_ADsk
      IF (FlexTopo_Count(p, Module_SeaSt) > 0) p%CompSeaSt = Module_SeaSt
      IF (FlexTopo_Count(p, Module_HD) > 0) p%CompHydro = Module_HD
      IF (FlexTopo_Count(p, Module_SD) > 0) p%CompSub = Module_SD
      IF (FlexTopo_Count(p, Module_ExtPtfm) > 0) p%CompSub = Module_ExtPtfm
      IF (FlexTopo_Count(p, Module_MAP) > 0) p%CompMooring = Module_MAP
      IF (FlexTopo_Count(p, Module_MD) > 0) p%CompMooring = Module_MD
      IF (FlexTopo_Count(p, Module_FEAM) > 0) p%CompMooring = Module_FEAM
      IF (FlexTopo_Count(p, Module_Orca) > 0) p%CompMooring = Module_Orca
      IF (FlexTopo_Count(p, Module_IceF) > 0) p%CompIce = Module_IceF
      IF (FlexTopo_Count(p, Module_IceD) > 0) p%CompIce = Module_IceD
      IF (FlexTopo_Count(p, Module_SlD) > 0) p%CompSoil = Module_SlD
   CASE DEFAULT
      CALL SetErrStat( ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName )
      call cleanup()
      RETURN
   END SELECT

   !---------------------- OUTPUT --------------------------------------------------

   CALL ReadCom( UnIn, InputFile, 'Section Header: Output', ErrStat2, ErrMsg2, UnEc )
   if (Failed()) return

      ! SumPrint - Print summary data to <RootName>.sum (flag):
   CALL ReadVar( UnIn, InputFile, p%SumPrint, "SumPrint", "Print summary data to <RootName>.sum (flag)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! SttsTime - Amount of time between screen status messages (s):
   CALL ReadVar( UnIn, InputFile, TmpTime, "SttsTime", "Amount of time between screen status messages (s)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      IF (TmpTime > p%TMax) THEN
         p%n_SttsTime = HUGE(p%n_SttsTime)
      ELSE
         p%n_SttsTime = NINT( TmpTime / p%DT )
      END IF

      ! ChkptTime - Amount of time between creating checkpoint files for potential restart (s):
   CALL ReadVar( UnIn, InputFile, TmpTime, "ChkptTime", "Amount of time between creating checkpoint files for potential restart (s)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      IF (TmpTime > p%TMax) THEN
         p%n_ChkptTime = HUGE(p%n_ChkptTime)
      ELSE
         p%n_ChkptTime = NINT( TmpTime / p%DT )
      END IF

      ! DT_Out - Time step for tabular output (s):
   CALL ReadVar( UnIn, InputFile, Line, "DT_Out", "Time step for tabular output (s)", ErrStat2, ErrMsg2, UnEc)
   !CALL ReadVar( UnIn, InputFile, p%DT_Out, "DT_Out", "Time step for tabular output (s)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

      CALL Conv2UC( Line )
      IF ( INDEX(Line, "DEFAULT" ) == 1 ) THEN
         p%DT_Out = p%DT
      ELSE
         ! If it's not "default", read this variable; otherwise use the value in p%DT
         READ( Line, *, IOSTAT=IOS) p%DT_Out
            CALL CheckIOS ( IOS, InputFile, 'DT_Out', NumType, ErrStat2, ErrMsg2 )
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if ( ErrStat >= AbortErrLev ) then
               call cleanup()
               RETURN
            end if
      END IF

      p%n_DT_Out = NINT( p%DT_Out / p%DT )


      ! TStart - Time to begin tabular output (s):
   CALL ReadVar( UnIn, InputFile, p%TStart, "TStart", "Time to begin tabular output (s)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return


      !> OutFileFmt - Format for tabular (time-marching) output file (switch) {1: text file [<RootName>.out], 2: binary file [<RootName>.outb], 4: HDF5 [<RootName>.h5], add for combinations}
      !!
      !!  Combinations of output files are possible by adding the values corresponding to each file.  The possible combination of options are therefore
      !!
      !! | `OutFileFmt` | Description                                                          |
      !! |:------------:|:---------------------------------------------------------------------|
      !! | 1            | Text file only `<RootName>.out`                                      |
      !! | 2            | Binary file only `<RootName>.outb`                                   |
      !! | 3            | Text and binary files                                                |
      !! | 4            | uncompressed binary file `<RootName>.outbu`                          |
      !! | 5            | Text and uncompressed binary files                                   |
      !! | 6  => 4      | Binary (not written) and uncompressed binary files; same as 4        |
      !! | 7  => 5      | Text, Binary (not written), and uncompressed binary files; same as 5 |
      !!

      ! OutFileFmt - Format for tabular (time-marching) output file(s) (1: text file [<RootName>.out], 2: binary file [<RootName>.outb], 3: both) (-):
   CALL ReadVar( UnIn, InputFile, OutFileFmt, "OutFileFmt", "Format for tabular (time-marching) output file(s) {0: uncompressed binary and text file, 1: text file [<RootName>.out], 2: compressed binary file [<RootName>.outb], 3: both text and compressed binary, 4: uncompressed binary <RootName>.outb]; add for combinations) (-)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

     if (OutFileFmt == 0) OutFileFmt = 5

         ! convert integer to binary representation of which file formats to generate:
      p%WrTxtOutFile = mod(OutFileFmt,2) == 1

      OutFileFmt = OutFileFmt / 2 ! integer division
      p%WrBinOutFile = mod(OutFileFmt,2) == 1

      OutFileFmt = OutFileFmt / 2 ! integer division
      if (mod(OutFileFmt,2) == 1) then
         ! This is a feature for the regression testing system.  It writes binary output stored as uncompressed double floating point data instead of compressed int16 data.
         ! If the compressed binary version was requested, that will not be generated
         if (p%WrBinOutFile) then
            call SetErrStat(ErrID_Warn,'Binary compressed file will not be generated because the uncompressed version was also requested.', ErrStat, ErrMsg, RoutineName)
         else
            p%WrBinOutFile = .true.
         end if
         p%WrBinMod = FileFmtID_NoCompressWithoutTime    ! A format specifier for the binary output file format (3=don't include time channel and do not pack data)
      else
         p%WrBinMod = FileFmtID_ChanLen_In               ! A format specifier for the binary output file format (4=don't include time channel; do include channel width; do pack data)
      end if

      OutFileFmt = OutFileFmt / 2 ! integer division

      if (OutFileFmt /= 0) then
         call SetErrStat( ErrID_Fatal, "OutFileFmt must be 0, 1, 2, 3, 4, or 5.",ErrStat,ErrMsg,RoutineName)
         call cleanup()
         return
      end if

      ! TabDelim - Use tab delimiters in text tabular output file? (flag):
   CALL ReadVar( UnIn, InputFile, TabDelim, "TabDelim", "Use tab delimiters in text tabular output file? (flag)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

      IF ( TabDelim ) THEN
         p%Delim = TAB
      ELSE
         p%Delim = ' '
      END IF

      ! OutFmt - Format used for text tabular output (except time).  Resulting field should be 10 characters. (-):
   CALL ReadVar( UnIn, InputFile, p%OutFmt, "OutFmt", "Format used for text tabular output (except time).  Resulting field should be 10 characters. (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return


   !---------------------- LINEARIZATION -----------------------------------------------
   CALL ReadCom( UnIn, InputFile, 'Section Header: Linearization', ErrStat2, ErrMsg2, UnEc )
   if (Failed()) return

      ! Linearize - Linearization analysis (flag)
   CALL ReadVar( UnIn, InputFile, p%Linearize, "Linearize", "Linearization analysis (flag)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! CalcSteady - Calculate a steady-state periodic operating point before linearization? [unused if Linearize=False] (flag)
   CALL ReadVar( UnIn, InputFile, p%CalcSteady, "CalcSteady", "Calculate a steady-state periodic operating point before linearization? (flag)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! TrimCase - Controller parameter to be trimmed {1:yaw; 2:torque; 3:pitch} [used only if CalcSteady=True] (-)
   CALL ReadVar( UnIn, InputFile, p%TrimCase, "TrimCase", "Controller parameter to be trimmed {1:yaw; 2:torque; 3:pitch} (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! TrimTol - Tolerance for the rotational speed convergence [used only if CalcSteady=True] (-)
   CALL ReadVar( UnIn, InputFile, p%TrimTol, "TrimTol", "Tolerance for the rotational speed convergence (-)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! TrimGain - Proportional gain for the rotational speed error (>0) [used only if CalcSteady=True] (rad/(rad/s) for yaw or pitch; Nm/(rad/s) for torque)
   CALL ReadVar( UnIn, InputFile, p%TrimGain, "TrimGain", "Proportional gain for the rotational speed error (>0) (rad/(rad/s) for yaw or pitch; Nm/(rad/s) for torque)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! Twr_Kdmp - Damping factor for the tower [used only if CalcSteady=True] (N/(m/s))
   CALL ReadVar( UnIn, InputFile, p%Twr_Kdmp, "Twr_Kdmp", "Damping factor for the tower (N/(m/s))", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! Bld_Kdmp - Damping factor for the blades [used only if CalcSteady=True] (N/(m/s))
   CALL ReadVar( UnIn, InputFile, p%Bld_Kdmp, "Bld_Kdmp", "Damping factor for the blades (N/(m/s))", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! NLinTimes - Number of times to linearize (or number of equally spaced azimuth steps in periodic linearized model) (-) [>=1]
   CALL ReadVar( UnIn, InputFile, p%NLinTimes, "NLinTimes", "Number of times to linearize (-) [>=1]", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

   if (.not. p%Linearize) then
      p%CalcSteady = .false.
      p%NLinTimes = 0
   end if

         ! LinTimes - Times to linearize (s) [1 to NLinTimes]
   if (.not. p%CalcSteady .and. p%NLinTimes >= 1 ) then
      call AllocAry( m_FAST%Lin%LinTimes, p%NLinTimes, 'LinTimes', ErrStat2, ErrMsg2 )
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

      CALL ReadAry( UnIn, InputFile, m_FAST%Lin%LinTimes, p%NLinTimes, "LinTimes", "Times to linearize (s) [1 to NLinTimes]", ErrStat2, ErrMsg2, UnEc)
   else
      CALL ReadCom( UnIn, InputFile, 'Times to linearize (s) [1 to NLinTimes] ', ErrStat2, ErrMsg2, UnEc )
   end if
   CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
   if ( ErrStat >= AbortErrLev ) then
      call cleanup()
      RETURN
   end if

      ! LinInputs - Include inputs in linearization (switch) {0=none; 1=standard; 2=all module inputs (debug)}
   CALL ReadVar( UnIn, InputFile, p%LinInputs, "LinInputs", "Include inputs in linearization (switch) {0=none; 1=standard; 2=all module inputs (debug)}", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! LinOutputs - Include outputs in linearization (switch) (0=none; 1=from OutList(s); 2=all module outputs (debug))
   CALL ReadVar( UnIn, InputFile, p%LinOutputs, "LinOutputs", "Include outputs in linearization (switch) (0=none; 1=from OutList(s); 2=all module outputs (debug))", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! LinOutJac - Include full Jacabians in linearization output (for debug) (flag)
   CALL ReadVar( UnIn, InputFile, p%LinOutJac, "LinOutJac", "Include full Jacabians in linearization output (for debug) (flag)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      ! LinOutMod - Write module-level linearization output files in addition to output for full system? (flag)
   CALL ReadVar( UnIn, InputFile, p%LinOutMod, "LinOutMod", "Write module-level linearization output files in addition to output for full system? (flag)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

   !---------------------- VISUALIZATION -----------------------------------------------
   CALL ReadCom( UnIn, InputFile, 'Section Header: Visualization', ErrStat2, ErrMsg2, UnEc )
   if (Failed()) return

      ! WrVTK - VTK Visualization data output: (switch) {0=none; 1=initialization data only; 2=animation; 3=mode shapes}:
   CALL ReadVar( UnIn, InputFile, p%WrVTK, "WrVTK", "Write VTK visualization files (0=none; 1=initialization data only; 2=animation; 3=mode shapes)", ErrStat2, ErrMsg2, UnEc)
   if (Failed()) return

      IF ( p%WrVTK < 0 .OR. p%WrVTK > 3 ) THEN
         p%WrVTK = VTK_Unknown
      END IF

      ! VTK_Type - Type of  VTK visualization data: (switch) {1=surfaces; 2=basic meshes (lines/points); 3=all meshes (debug)}:
   CALL ReadVar( UnIn, InputFile, p%VTK_Type, "VTK_Type", "Type of  VTK visualization data: (1=surfaces; 2=basic meshes (lines/points); 3=all meshes)", ErrStat2, ErrMsg2, UnEc)
      if (Failed()) return

          ! immediately convert to values used inside the code:
         IF ( p%VTK_Type == 0 ) THEN
            p%VTK_Type = VTK_None
         ELSEIF ( p%VTK_Type == 1 ) THEN
            p%VTK_Type = VTK_Surf
         ELSEIF ( p%VTK_Type == 2 ) THEN
            p%VTK_Type = VTK_Basic
         ELSEIF ( p%VTK_Type == 3 ) THEN
            p%VTK_Type = VTK_All
         ELSEIF ( p%VTK_Type == 4 ) THEN
            p%VTK_Type = VTK_Old
         ELSE
            p%VTK_Type = VTK_Unknown
         END IF

         !! equivalent:
         !IF ( p%VTK_Type < 0 .OR. p%VTK_Type > 4 ) THEN
         !   p%VTK_Type = VTK_Unknown
         !END IF

      ! VTK_fields - Write mesh fields to VTK data files? (flag) {true/false}:
   CALL ReadVar( UnIn, InputFile, p%VTK_fields, "VTK_fields", "Write mesh fields to VTK data files? (flag)", ErrStat2, ErrMsg2, UnEc)
            if (Failed()) return

      ! VTK_fps - Frame rate for VTK output (frames per second) {will use closest integer multiple of DT}
   CALL ReadVar( UnIn, InputFile, p%VTK_fps, "VTK_fps", "Frame rate for VTK output(fps)", ErrStat2, ErrMsg2, UnEc)
            if (Failed()) return


      ! convert frames-per-second to seconds per sample:
      if ( EqualRealNos(p%VTK_fps, 0.0_DbKi) ) then
         TmpTime = p%TMax + p%DT
      else
         TmpTime = 1.0_DbKi / p%VTK_fps
      end if

      ! now save the number of time steps between VTK file output:
      IF (p%WrVTK == VTK_ModeShapes) THEN
         p%n_VTKTime = 1
      ELSE IF (TmpTime > p%TMax) THEN
         p%n_VTKTime = NINT( p%TMax  / p%DT )   ! write at init and last step only
      ELSE
         p%n_VTKTime = NINT( TmpTime / p%DT )
         ! I'll warn if p%n_VTKTime*p%DT is not TmpTime
         IF (p%WrVTK == VTK_Animate) THEN
            TmpRate = p%n_VTKTime*p%DT
            if (.not. EqualRealNos(TmpRate, TmpTime)) then
               call SetErrStat(ErrID_Info, '1/VTK_fps is not an integer multiple of DT. FAST will output VTK information at '//&
                              trim(num2lstr(1.0_DbKi/TmpRate))//' fps, the closest rate possible.',ErrStat,ErrMsg,RoutineName)
            end if
         END IF

      END IF

   call cleanup()
   RETURN

CONTAINS
   subroutine cleanup()
      CLOSE( UnIn )
      IF ( UnEc > 0 ) CLOSE ( UnEc )
   end subroutine cleanup
 
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
      if (Failed) call cleanup()
   end function
END SUBROUTINE FAST_ReadPrimaryFile
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine reads in the primary FAST input file for steady-state calculations, does some validation, and places the values it reads in the
!!   parameter structure (p). It prints to an echo file if requested.
SUBROUTINE FAST_ReadSteadyStateFile( InputFile, p, m_FAST, ErrStat, ErrMsg )

   IMPLICIT                        NONE

      ! Passed variables
   TYPE(FAST_ParameterType), INTENT(INOUT) :: p                               !< The parameter data for the FAST (glue-code) simulation
   TYPE(FAST_MiscVarType),   INTENT(INOUT) :: m_FAST                          !< Miscellaneous variables
   CHARACTER(*),             INTENT(IN)    :: InputFile                       !< Name of the file containing the primary input data
   INTEGER(IntKi),           INTENT(OUT)   :: ErrStat                         !< Error status
   CHARACTER(*),             INTENT(OUT)   :: ErrMsg                          !< Error message

      ! Local variables:
   INTEGER(IntKi)                :: I                                         ! loop counter
   INTEGER(IntKi)                :: UnIn                                      ! Unit number for reading file
   INTEGER(IntKi)                :: UnEc                                      ! I/O unit for echo file. If > 0, file is open for writing.

   REAL(ReKi)                    :: TmpAry(3)                                 ! temporary array to read in columns of case table

   INTEGER(IntKi)                :: ErrStat2                                  ! Temporary Error status
   LOGICAL                       :: Echo                                      ! Determines if an echo file should be written
   CHARACTER(ErrMsgLen)          :: ErrMsg2                                   ! Temporary Error message
   CHARACTER(1024)               :: PriPath                                   ! Path name of the primary file
   CHARACTER(1024)               :: FstFile                                   ! Name of the primary ENFAST model file

   CHARACTER(*),   PARAMETER     :: RoutineName = 'FAST_ReadSteadyStateFile'


      ! Initialize some variables:
   UnEc = -1
   Echo = .FALSE.                        ! Don't echo until we've read the "Echo" flag
   CALL GetPath( InputFile, PriPath )    ! Input files will be relative to the path where the primary input file is located.


      ! Get an available unit number for the file.

   CALL GetNewUnit( UnIn, ErrStat, ErrMsg )
   IF ( ErrStat >= AbortErrLev ) RETURN


      ! Open the Primary input file.

   CALL OpenFInpFile ( UnIn, InputFile, ErrStat2, ErrMsg2 )
      CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if


   ! Read the lines up/including to the "Echo" simulation control variable
   ! If echo is FALSE, don't write these lines to the echo file.
   ! If Echo is TRUE, rewind and write on the second try.

   I = 1 !set the number of times we've read the file
   DO
   !-------------------------- HEADER ---------------------------------------------

      CALL ReadCom( UnIn, InputFile, 'File header: Version (line 1)', ErrStat2, ErrMsg2, UnEc )
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

      CALL ReadStr( UnIn, InputFile, p%FTitle, 'FTitle', 'File Header: File Description (line 2)', ErrStat2, ErrMsg2, UnEc )
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

   !---------------------- ENFAST MODEL FILE --------------------------------------
      CALL ReadCom( UnIn, InputFile, 'Section Header: ENFAST Model', ErrStat2, ErrMsg2, UnEc )
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

      CALL ReadVar( UnIn, InputFile, FstFile, "FstFile", "Name of the primary ENFAST model file (-)", ErrStat2, ErrMsg2, UnEc)
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

   !---------------------- STEADY-STATE SIMULATION CONTROL --------------------------------------
      CALL ReadCom( UnIn, InputFile, 'Section Header: Simulation Control', ErrStat2, ErrMsg2, UnEc )
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if


         ! Echo - Echo input data to <RootName>.ech (flag):
      CALL ReadVar( UnIn, InputFile, Echo, "Echo", "Echo input data to <RootName>.ech (flag)", ErrStat2, ErrMsg2, UnEc)
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if


      IF (.NOT. Echo .OR. I > 1) EXIT !exit this loop

         ! Otherwise, open the echo file, then rewind the input file and echo everything we've read

      I = I + 1         ! make sure we do this only once (increment counter that says how many times we've read this file)

      CALL OpenEcho ( UnEc, TRIM(p%OutFileRoot)//'.ech', ErrStat2, ErrMsg2, FAST_Ver )
         CALL SetErrStat( ErrStat2, ErrMsg2,ErrStat,ErrMsg,RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

      IF ( UnEc > 0 )  WRITE (UnEc,'(/,A,/)')  'Data from '//TRIM(FAST_Ver%Name)//' primary steady-state input file "'//TRIM( InputFile )//'":'

      REWIND( UnIn, IOSTAT=ErrStat2 )
         IF (ErrStat2 /= 0_IntKi ) THEN
            CALL SetErrStat( ErrID_Fatal, 'Error rewinding file "'//TRIM(InputFile)//'".',ErrStat,ErrMsg,RoutineName)
            call cleanup()
            RETURN
         END IF

   END DO

   CALL WrScr( TRIM(FAST_Ver%Name)//' input file heading:' )
   CALL WrScr( '    '//TRIM( p%FTitle ) )
   CALL WrScr('')

   ! -------------------------------------------------------------
   ! READ FROM THE PRIMARY OPENFAST (TIME-DOMAIN) INPUT FILE
   ! do this before reading the rest of the variables in this
   ! steady-state input file so that we don't accidentally
   ! overwrite them.
   ! -------------------------------------------------------------
   IF ( PathIsRelative( FstFile ) ) FstFile = TRIM(PriPath)//TRIM(FstFile)
   CALL FAST_ReadPrimaryFile( FstFile, p, m_FAST, .true., ErrStat2, ErrMsg2 )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if

   !--------------------------------------------
   ! Overwrite values for parameters that we do not
   ! want to read from the input file:
   !--------------------------------------------
   p%DT   = 1.0_DbKi ! we'll make this unity to represent case numbers instead of time in the case of AeroMap generation
   p%TMax = p%DT ! overwrite this later when we have the number of cases to run
   p%InterpOrder = 1 ! set this to 1 so we have two copies of inputs in the solver
   p%NumCrctn = 0
   p%DT_UJac = 9999.0_ReKi ! any non-zero number will do ! maybe we will want to use this????
   p%n_SttsTime = 1
   p%n_ChkptTime = HUGE(p%n_ChkptTime)

   p%CompInflow = Module_NONE
   p%CompServo = Module_NONE
   p%CompHydro = Module_NONE
   p%CompSeaSt = Module_NONE
   p%CompSub = Module_NONE
   p%CompMooring = Module_NONE
   p%CompIce = Module_NONE
   select case (p%InputFormat)
   case (InputFormat_Standard)
      ! the module switches are set here and below
   case (InputFormat_FreeForm)
      call SetErrStat(ErrID_Fatal, 'Aero maps are not supported by the free-form input format; use the Standard format.', ErrStat, ErrMsg, RoutineName)
      call cleanup()
      return
   case default
      call SetErrStat(ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName)
      call cleanup()
      return
   end select
   if ( p%CompAero /= Module_AD) then
      p%CompAero = Module_AD
      call WrScr('Warning: AeroDyn must be used for generating AeroMaps. Check that variable "AeroFile" is set properly in the OpenFAST input file.')
   end if
   if (p%CompElast == Module_BD) then
      CALL SetErrStat( ErrID_Warn, "AeroMaps with BeamDyn have not been verified.", ErrStat, ErrMsg, RoutineName)
   end if

   p%DT_Out = p%DT
   p%n_DT_Out = 1 ! output every step (i.e., every case)
   p%TStart = 0.0_DbKi

   p%Linearize = .false. ! we use p%CompAeroMaps to do a subset of the linearization routines
   p%CalcSteady = .false.
   p%TrimCase = TrimCase_none
   p%NLinTimes = 1
   p%LinInputs = LIN_ALL
   p%LinOutputs = LIN_ALL

   p%LinOutMod = .TRUE.    ! if debugging, this will allow us to output linearization files (see parameter "output_debugging" in FAST_SS_Solver.f90); otherwise this doesn't do anything
   p%LinOutJac = .TRUE.    ! if debugging, this will allow us to output linearization files (see parameter "output_debugging" in FAST_SS_Solver.f90); otherwise this doesn't do anything
   p%WrVTK = VTK_None
   p%VTK_Type = VTK_None
   p%n_VTKTime = 1
   m_FAST%Lin%FoundSteady = .false.
   p%LinInterpOrder = p%InterpOrder ! 1 ! always use linear (or constant) interpolation on rotor
   !--------------------------------------------


      ! Toler - Convergence tolerance for nonlinear solve residual equation [>0] (-)
   CALL ReadVar( UnIn, InputFile, p%tolerSquared, "Toler", "Convergence tolerance for nonlinear solve residual equation (-)", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if
      p%tolerSquared = p%tolerSquared ** 2


      ! MaxIter - Maximum number of iteration steps for nonlinear solve [>0] (-)
   CALL ReadVar( UnIn, InputFile, p%KMax, "MaxIter", "Maximum number of iteration steps for nonlinear solve (-)", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if


      ! N_UJac - Number of iteration steps to recalculate Jacobian (-) [1=every iteration step, 2=every other step]
   CALL ReadVar( UnIn, InputFile, p%N_UJac, "N_SSJac", "Number of iteration steps to recalculate steady-state Jacobian (-)", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if


      ! UJacSclFact - Scaling factor used in Jacobians (-)
   CALL ReadVar( UnIn, InputFile, p%UJacSclFact, "SSJacSclFact", "Scaling factor used in steady-state Jacobians (-)", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if


   !---------------------- CASES -----------------------------------------------
   CALL ReadCom( UnIn, InputFile, 'Section Header: Steady-State Cases', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if

      ! WindSpeedOrTSR - Choice of swept parameter (switch) { 1:wind speed; 2: TSR }:
   CALL ReadVar( UnIn, InputFile, p%WindSpeedOrTSR, "WindSpeedOrTSR", "Choice of swept parameter (switch) { 1:wind speed; 2: TSR }", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if

      ! NumSSCases - Number of steady-state cases (-) [>=1]
   CALL ReadVar( UnIn, InputFile, p%NumSSCases, "NumSSCases", "Number of steady-state cases (-) [>=1]", ErrStat2, ErrMsg2, UnEc)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if

   if (p%NumSSCases < 1) then
      CALL SetErrStat( ErrID_Fatal, "Number of cases must be at least 1.", ErrStat, ErrMsg, RoutineName)
      call cleanup()
      RETURN
   end if

      ! TSR - List of TSRs (-) [>0]
   call AllocAry( p%RotSpeed, p%NumSSCases, 'RotSpeed', ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call AllocAry( p%WS_TSR,   p%NumSSCases, 'WS_TSR',   ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   call AllocAry( p%Pitch,    p%NumSSCases, 'Pitch',    ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if

      ! Case table header:
   CALL ReadCom( UnIn, InputFile, 'Section Header: Steady-State Case Column Names', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   CALL ReadCom( UnIn, InputFile, 'Section Header: Steady-State Case Column Units', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( ErrStat >= AbortErrLev ) then
         call cleanup()
         RETURN
      end if


      ! Case table:
   do i=1,p%NumSSCases
      CALL ReadAry( UnIn, InputFile, TmpAry, size(TmpAry), "TmpAry", "List of cases (-) [>0]", ErrStat2, ErrMsg2, UnEc)
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if ( ErrStat >= AbortErrLev ) then
            call cleanup()
            RETURN
         end if

      p%RotSpeed(i) = TmpAry(1) * RPM2RPS
      p%WS_TSR(  i) = TmpAry(2)
      p%Pitch(   i) = TmpAry(3) * D2R
   end do

   !---------------------- END OF FILE -----------------------------------------
   p%TMax = p%NumSSCases
   p%RotSpeedInit = p%RotSpeed(1)

   call cleanup()
   RETURN

CONTAINS
   !...............................................................................................................................
   subroutine cleanup()
      CLOSE( UnIn )
      IF ( UnEc > 0 ) CLOSE ( UnEc )
   end subroutine cleanup
   !...............................................................................................................................
END SUBROUTINE FAST_ReadSteadyStateFile
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine sets up the information needed for plotting VTK surfaces.
SUBROUTINE SetVTKParameters(p_FAST, InitOutData_ED, InitOutData_SED, InitOutData_AD, InitOutData_SeaSt, InitOutData_HD, ED, SED, RD, BD, AD, HD, ErrStat, ErrMsg)

   TYPE(FAST_ParameterType),     INTENT(INOUT) :: p_FAST           !< The parameters of the glue code
   TYPE(ED_InitOutputType), OPTIONAL, INTENT(IN) :: InitOutData_ED  !< The initialization output from structural dynamics module
   TYPE(SED_InitOutputType),     INTENT(IN   ) :: InitOutData_SED  !< The initialization output from structural dynamics module
   TYPE(AD_InitOutputType),      INTENT(INOUT) :: InitOutData_AD   !< The initialization output from AeroDyn
   TYPE(SeaSt_InitOutputType),   INTENT(INOUT) :: InitOutData_SeaSt   !< The initialization output from SeaState
   TYPE(HydroDyn_InitOutputType),INTENT(INOUT) :: InitOutData_HD(:)   !< The initialization output from HydroDyn (one for each instance)
   TYPE(ElastoDyn_Data), TARGET, INTENT(IN   ) :: ED               !< ElastoDyn data
   TYPE(SED_Data),        TARGET, INTENT(IN   ) :: SED              !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),   TARGET, INTENT(IN   ) :: RD              !< RigidDyn data
   TYPE(BeamDyn_Data),           INTENT(IN   ) :: BD               !< BeamDyn data
   TYPE(AeroDyn_Data),           INTENT(IN   ) :: AD               !< AeroDyn data
   TYPE(HydroDyn_Data),          INTENT(IN   ) :: HD               !< HydroDyn data
   INTEGER(IntKi),               INTENT(  OUT) :: ErrStat          !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT) :: ErrMsg           !< Error message if ErrStat /= ErrID_None

   REAL(SiKi)                              :: RefPoint(3), RefLengths(2)
   REAL(SiKi)                              :: x, y
   REAL(SiKi)                              :: TwrDiam_top, TwrDiam_base, TwrRatio, TwrLength
   REAL(SiKi)                              :: BladeLength, HubRad
   REAL(ReKi)                              :: VTKRotDir
   INTEGER(IntKi)                          :: topNode, baseNode
   INTEGER(IntKi)                          :: NumBl, k, Indx, nRad, iBD
   LOGICAL                                 :: UseADtwr
   TYPE(MeshType), POINTER                 :: TowerMotionMesh
   CHARACTER(1024)                         :: vtkroot
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'SetVTKParameters'
   INTEGER(IntKi)                          :: rootNode, cylNode, tipNode


   ErrStat = ErrID_None
   ErrMsg  = ""

   ! get the name of the output directory for vtk files (in a subdirectory called "vtk" of the output directory), and
   ! create the VTK directory if it does not exist

   call GetPath ( p_FAST%OutFileRoot, p_FAST%VTK_OutFileRoot, vtkroot ) ! the returned p_FAST%VTK_OutFileRoot includes a file separator character at the end
   p_FAST%VTK_OutFileRoot = trim(p_FAST%VTK_OutFileRoot) // 'vtk'

   call MKDIR( trim(p_FAST%VTK_OutFileRoot) )

   p_FAST%VTK_OutFileRoot = trim( p_FAST%VTK_OutFileRoot ) // PathSep // trim(vtkroot)


   ! calculate the number of digits in 'y_FAST%NOutSteps' (Maximum number of output steps to be written)
   ! this will be used to pad the write-out step in the VTK filename with zeros in calls to MeshWrVTK()
   if (p_FAST%WrVTK == VTK_ModeShapes) then
      if (p_FAST%NLinTimes < 1) p_FAST%NLinTimes = 1 !in case we reached here with an error
      p_FAST%VTK_tWidth = CEILING( log10( real( p_FAST%NLinTimes) ) ) + 1
   else
      p_FAST%VTK_tWidth = CEILING( log10( real(p_FAST%n_TMax_m1+1, ReKi) / p_FAST%n_VTKTime ) ) + 1
   end if

   ! determine number of blades
   select case (p_FAST%CompElast)
   case (Module_SED)
      NumBl = InitOutData_SED%NumBl
   case (Module_ED, Module_BD)
      NumBl = InitOutData_ED%NumBl
   case default   ! RigidDyn, or a free-form model without ElastoDyn: no rotor
      NumBl = 0
   end select

   ! initialize the vtk data
   p_FAST%VTK_Surface%NumSectors = 25

   ! Get radius for ground (blade length + hub radius):
   ! Defaults: no hub, 10 m ground radius (no rotor, or unknown CompElast)
   HubRad = 0.0_SiKi
   BladeLength = 10.0_SiKi
   select case (p_FAST%CompElast)
   case (Module_BD)
      ! Blade 1 of rotor 1: the BeamDyn instance on its blade root if there is one, else the ElastoDyn blade. A BeamDyn
      ! instance that is not a blade (free-form input format) does not set the size of the ground.
      k = FAST_BDOfBlade(p_FAST, 1, 1)
      if (k > 0) then
         BladeLength = TwoNorm(BD%y(k)%BldMotion%Position(:,1) - BD%y(k)%BldMotion%Position(:,BD%y(k)%BldMotion%Nnodes))
      else
         BladeLength = InitOutData_ED%BladeLength
      end if
      HubRad = InitOutData_ED%HubRad
   case (Module_SED)
      BladeLength = InitOutData_SED%BladeLength
      HubRad = InitOutData_SED%HubRad
   case (Module_RD)
      ! No rotor: widen the ground disc to cover the initial body positions
      if (RD%y%BodyMotion%Committed) then
         do k = 1, RD%y%BodyMotion%NNodes
            BladeLength = max(BladeLength, real(TwoNorm(RD%y%BodyMotion%Position(1:2,k) + RD%y%BodyMotion%TranslationDisp(1:2,k) - p_FAST%TurbinePos(1:2)), SiKi))
         end do
      end if
   case (Module_ED)
      BladeLength = InitOutData_ED%BladeLength
      HubRad = InitOutData_ED%HubRad
   end select
   p_FAST%VTK_Surface%HubRad    = HubRad
   p_FAST%VTK_Surface%GroundRad = BladeLength + HubRad

   ! write the ground or seabed reference polygon:
   RefPoint = p_FAST%TurbinePos
   if (p_FAST%CompSeaSt == MODULE_SeaSt) then
      RefLengths = p_FAST%VTK_Surface%GroundRad*VTK_GroundFactor/2.0_SiKi
      if (p_FAST%MHK /= MHK_None) RefLengths = RefLengths*4.0_SiKi

      ! note that p_FAST%TurbinePos(3) must be 0 for offshore turbines
      RefPoint(3) = p_FAST%TurbinePos(3) - p_FAST%WtrDpth
      call WrVTK_Ground ( RefPoint, RefLengths, trim(p_FAST%VTK_OutFileRoot) // '.SeabedSurface', ErrStat2, ErrMsg2 )

      RefPoint(3) = p_FAST%TurbinePos(3) - p_FAST%MSL2SWL
      call WrVTK_Ground ( RefPoint, RefLengths, trim(p_FAST%VTK_OutFileRoot) // '.StillWaterSurface', ErrStat2, ErrMsg2 )
   else
      RefLengths = p_FAST%VTK_Surface%GroundRad !array = scalar
      call WrVTK_Ground ( RefPoint, RefLengths, trim(p_FAST%VTK_OutFileRoot) // '.GroundSurface', ErrStat2, ErrMsg2 )
   end if


   !........................................................................................................
   ! We don't use the rest of this routine for stick-figure output
   if (p_FAST%VTK_Type /= VTK_Surf) return

   ! Turbine surfaces (nacelle, tower, blades); a model without ElastoDyn or Simplified-ElastoDyn has none
   if (p_FAST%CompElast == Module_ED .or. p_FAST%CompElast == Module_BD .or. p_FAST%CompElast == Module_SED) then
   !........................................................................................................

      ! we're going to create a box using these dimensions
   if (p_FAST%CompElast == Module_SED) then
      y  =          SED%y%HubPtMotion%Position(3,  1) - SED%y%NacelleMotion%Position(3,  1)
      x  = TwoNorm( SED%y%HubPtMotion%Position(1:2,1) - SED%y%NacelleMotion%Position(1:2,1) ) - p_FAST%VTK_Surface%HubRad
   else
      ! TODO: Support multiple nacelles for multiple rotors
      y  =          ED%y(1)%HubPtMotion%Position(3,  1) - ED%y(1)%NacelleMotion%Position(3,  1)
      x  = TwoNorm( ED%y(1)%HubPtMotion%Position(1:2,1) - ED%y(1)%NacelleMotion%Position(1:2,1) ) - p_FAST%VTK_Surface%HubRad
   endif


   p_FAST%VTK_Surface%NacelleBox(:,1) = (/ -x,  y, 0.0_SiKi /)
   p_FAST%VTK_Surface%NacelleBox(:,2) = (/  x,  y, 0.0_SiKi /)
   p_FAST%VTK_Surface%NacelleBox(:,3) = (/  x, -y, 0.0_SiKi /)
   p_FAST%VTK_Surface%NacelleBox(:,4) = (/ -x, -y, 0.0_SiKi /)
   p_FAST%VTK_Surface%NacelleBox(:,5) = (/ -x, -y, 2*y      /)
   p_FAST%VTK_Surface%NacelleBox(:,6) = (/  x, -y, 2*y      /)
   p_FAST%VTK_Surface%NacelleBox(:,7) = (/  x,  y, 2*y      /)
   p_FAST%VTK_Surface%NacelleBox(:,8) = (/ -x,  y, 2*y      /)

   !.......................
   ! Create the tower surface data
   !.......................
   ! TODO: Support multiple towers
   if (p_FAST%CompElast == Module_SED) then
      TowerMotionMesh => SED%y%TowerLn2Mesh
   else
      TowerMotionMesh => ED%y(1)%TowerLn2Mesh
   end if

   CALL AllocAry(p_FAST%VTK_Surface%TowerRad,TowerMotionMesh%NNodes,'VTK_Surface%TowerRad',ErrStat2,ErrMsg2)
      CALL SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
      IF (ErrStat >= AbortErrLev) RETURN


   IF ( p_FAST%CompAero == Module_AD .and. allocated(InitOutData_AD%rotors) .and. allocated(AD%y%rotors) ) THEN  ! These meshes may have tower diameter data associated with nodes
      UseADtwr = allocated(InitOutData_AD%rotors(1)%TwrDiam)
   ELSE
      UseADtwr = .false.
   END IF

   if (UseADtwr) then
      
         ! This assumes a vertical tower (i.e., we deal only with z component of position)
      Indx = 1
      do k=1,TowerMotionMesh%NNodes
         p_FAST%VTK_Surface%TowerRad(k) = InterpStp( TowerMotionMesh%Position(3,k), InitOutData_AD%rotors(1)%TwrElev, InitOutData_AD%rotors(1)%TwrDiam, Indx, size(InitOutData_AD%rotors(1)%TwrElev) ) / 2.0_ReKi
      end do
   
   else
      !.......................
      ! default tapered tower, based on 5MW baseline turbine:
      !.......................
   
      topNode   = maxloc(TowerMotionMesh%position(3,:),DIM=1)
      baseNode  = minloc(TowerMotionMesh%position(3,:),DIM=1)
      TwrLength = TwoNorm( TowerMotionMesh%position(:,topNode) - TowerMotionMesh%position(:,baseNode) ) ! this is the assumed length of the tower
      TwrRatio  = TwrLength / 87.6_SiKi  ! use ratio of the tower length to the length of the 5MW tower
      TwrDiam_top  = 3.87*TwrRatio
      TwrDiam_base = 6.0*TwrRatio
   
      TwrRatio = 0.5 * (TwrDiam_top - TwrDiam_base) / TwrLength
         
      do k=1,TowerMotionMesh%NNodes
         TwrLength = TwoNorm( TowerMotionMesh%position(:,k) - TowerMotionMesh%position(:,baseNode) ) 
         p_FAST%VTK_Surface%TowerRad(k) = 0.5*TwrDiam_Base + TwrRatio*TwrLength
      end do

   end if
      
   
   !.......................
   ! blade surfaces
   !.......................
   allocate(p_FAST%VTK_Surface%BladeShape(NumBl),stat=ErrStat2)
   if (errStat2/=0) then
      call setErrStat(ErrID_Fatal,'Error allocating VTK_Surface%BladeShape.',ErrStat,ErrMsg,RoutineName)
      return
   end if

      ! MirrorRotor: the generic blade shapes below are synthesised here rather than taken
      ! from AeroDyn, so they need the rotation direction to be drawn the right way round.
      ! Only rotor 1 is visualised by this routine, as the TODOs below record.
   VTKRotDir = 1.0_ReKi
   if (allocated(p_FAST%MirrorRotor)) then
      if (p_FAST%MirrorRotor(1)) VTKRotDir = -1.0_ReKi
   end if

   IF ( p_FAST%CompAero == Module_AD ) THEN  ! These meshes may have airfoil data associated with nodes...

      IF (ALLOCATED(InitOutData_AD%rotors(1)%BladeShape)) THEN
         do k=1,NumBl
            call move_alloc( InitOutData_AD%rotors(1)%BladeShape(k)%AirfoilCoords, p_FAST%VTK_Surface%BladeShape(k)%AirfoilCoords )
         end do
      ELSE
      ! AD used without airfoil coordinates specified
      call WrScr('Using generic blade surfaces for AeroDyn (S809 airfoil, assumed chord, twist, AC). ')

         rootNode = 1

         DO K=1,NumBl
            tipNode  = AD%Input(1)%rotors(1)%BladeMotion(K)%NNodes
            cylNode  = min(3,AD%Input(1)%rotors(1)%BladeMotion(K)%Nnodes)

            call SetVTKDefaultBladeParams(AD%Input(1)%rotors(1)%BladeMotion(K), p_FAST%VTK_Surface%BladeShape(K), tipNode, rootNode, cylNode, 1, VTKRotDir, ErrStat2, ErrMsg2)
               CALL SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
               IF (ErrStat >= AbortErrLev) RETURN
         END DO
      END IF

   ELSE IF ( FAST_BDOfBlade(p_FAST, 1, 1) > 0 ) THEN
      ! The blades of the first rotor are BeamDyn instances. A BeamDyn instance that is not a blade of a rotor (a mast, a
      ! clamped beam) has no blade surface, and the model-wide switch CompElast does not tell the two apart.
      call WrScr('Using generic blade surfaces for BeamDyn (rectangular airfoil, constant chord). ') ! TODO make this an option
      rootNode = 1
      DO K=1,NumBl
         iBD = FAST_BDOfBlade(p_FAST, 1, K)
         if (iBD == 0) cycle
         tipNode  = BD%y(iBD)%BldMotion%NNodes
         cylNode  = min(3,BD%y(iBD)%BldMotion%NNodes)

         call SetVTKDefaultBladeParams(BD%y(iBD)%BldMotion, p_FAST%VTK_Surface%BladeShape(K), tipNode, rootNode, cylNode, 4, VTKRotDir, ErrStat2, ErrMsg2)
            CALL SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
            IF (ErrStat >= AbortErrLev) RETURN
      END DO
   ELSE IF (p_FAST%CompElast == Module_SED) THEN
      ! SED has no blade line2 mesh; skip generic blade surface generation
      call WrScr('Skipping generic blade surfaces for Simplified ElastoDyn (no blade mesh available).')
   ELSE
      call WrScr('Using generic blade surfaces for ElastoDyn (rectangular airfoil, constant chord). ') ! TODO make this an option
      DO K=1,NumBl
         ! TODO: Support multiple rotors
         rootNode = ED%y(1)%BladeLn2Mesh(K)%NNodes
         tipNode  = ED%y(1)%BladeLn2Mesh(K)%NNodes-1
         cylNode  = min(2,ED%y(1)%BladeLn2Mesh(K)%NNodes)

         call SetVTKDefaultBladeParams(ED%y(1)%BladeLn2Mesh(K), p_FAST%VTK_Surface%BladeShape(K), tipNode, rootNode, cylNode, 4, VTKRotDir, ErrStat2, ErrMsg2)
            CALL SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
            IF (ErrStat >= AbortErrLev) RETURN
      END DO
   END IF

   end if ! turbine surfaces

   !.......................
   ! wave elevation
   !.......................

   !bjj: interpolate here instead of each time step?
   if ( allocated(InitOutData_SeaSt%WaveElevVisGrid) ) then
      call move_alloc( InitOutData_SeaSt%WaveElevVisX,   p_FAST%VTK_Surface%WaveElevVisX )
      call move_alloc( InitOutData_SeaSt%WaveElevVisY,   p_FAST%VTK_Surface%WaveElevVisY )
      call move_alloc( InitOutData_SeaSt%WaveElevVisGrid,p_FAST%VTK_Surface%WaveElevVisGrid )

         ! put the following lines in loops to avoid stack-size issues:
      do k=1,size(p_FAST%VTK_Surface%WaveElevVisX)
         p_FAST%VTK_Surface%WaveElevVisX(k) = p_FAST%VTK_Surface%WaveElevVisX(k) + p_FAST%TurbinePos(1)
      end do
      do k=1,size(p_FAST%VTK_Surface%WaveElevVisY)
         p_FAST%VTK_Surface%WaveElevVisY(k) = p_FAST%VTK_Surface%WaveElevVisY(k) + p_FAST%TurbinePos(2)
      end do

   end if

   !.......................
   ! morison surfaces
   !.......................

   ! One column of node radii for each HydroDyn instance
   nRad = 0
   do k = 1, size(InitOutData_HD)
      if (.not. HD%y(k)%Morison%VisMesh%Committed) cycle
      if (allocated(InitOutData_HD(k)%Morison%MorisonVisRad)) nRad = max(nRad, size(InitOutData_HD(k)%Morison%MorisonVisRad))
   end do
   if (nRad > 0) then
      allocate(p_FAST%VTK_Surface%MorisonVisRad(nRad, size(InitOutData_HD)), stat=ErrStat2)
      if (ErrStat2 /= 0) then
         call SetErrStat(ErrID_Fatal, 'Error allocating the radii of the Morison nodes', ErrStat, ErrMsg, RoutineName)
         return
      end if
      p_FAST%VTK_Surface%MorisonVisRad = 0.0_SiKi
      do k = 1, size(InitOutData_HD)
         if (.not. HD%y(k)%Morison%VisMesh%Committed) cycle
         if (.not. allocated(InitOutData_HD(k)%Morison%MorisonVisRad)) cycle
         p_FAST%VTK_Surface%MorisonVisRad(1:size(InitOutData_HD(k)%Morison%MorisonVisRad), k) = InitOutData_HD(k)%Morison%MorisonVisRad
      end do
   end if

END SUBROUTINE SetVTKParameters
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine comes up with some default airfoils for blade surfaces for a given blade mesh, M.
SUBROUTINE SetVTKDefaultBladeParams(M, BladeShape, tipNode, rootNode, cylNode, iShape, RotDir, ErrStat, ErrMsg)

   TYPE(MeshType),               INTENT(IN   ) :: M                !< The Mesh the defaults should be calculated for
   TYPE(FAST_VTK_BLSurfaceType), INTENT(INOUT) :: BladeShape       !< BladeShape to set to default values
   INTEGER(IntKi),               INTENT(IN   ) :: rootNode         !< Index of root node (innermost node) for this mesh
   INTEGER(IntKi),               INTENT(IN   ) :: tipNode          !< Index of tip node (outermost node) for this mesh
   INTEGER(IntKi),               INTENT(IN   ) :: cylNode          !< Index of last node to have a cylinder shape
   INTEGER(IntKi),               INTENT(IN   ) :: iShape           !< 1: S809, 2: circle, 3: square, 4: rectangle
   REAL(ReKi),                   INTENT(IN   ) :: RotDir           !< MirrorRotor: +1 normal, -1 mirrored
   INTEGER(IntKi),               INTENT(  OUT) :: ErrStat          !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT) :: ErrMsg           !< Error message if ErrStat /= ErrID_None


   REAL(SiKi)                                  :: bladeLength, chord, pitchAxis
   REAL(SiKi)                                  :: bladeLengthFract, bladeLengthFract2, ratio, posLength ! temporary quantities
   REAL(SiKi)                                  :: cylinderLength, x, y, angle
   ! MirrorRotor: MeshWrVTK_Ln2Surface places these vertices as matmul(xyz, Orientation),
   ! so component 1 rides row 1 of the node's direction cosine matrix and component 2
   ! rides row 2.  Under R' = S R S row 1 becomes S*row1 while row 2 becomes -S*row2, so
   ! the chordwise term carries the sign and the thickness term does not.  Without it a
   ! mirrored rotor is drawn with its sections back to front about the pitch axis.
   ! Visualisation only; these coordinates never reach the loads.
   REAL(SiKi)                                  :: chordSign
   INTEGER(IntKi)                              :: i, j
   INTEGER(IntKi)                              :: ErrStat2
   CHARACTER(ErrMsgLen)                        :: ErrMsg2
   CHARACTER(*), PARAMETER                     :: RoutineName = 'SetVTKDefaultBladeParams'
   integer :: N  ! Number of points for airfoil
   real, allocatable, dimension(:) :: xc, yc ! Coordinate of airfoil

   ErrStat = ErrID_None
   ErrMsg  = ''
   chordSign = real(RotDir, SiKi)

   select case (iShape)
   case (1)
      N=66
      call AllocAry(xc, N, 'xc', Errstat2, ErrMsg2)
      call AllocAry(yc, N, 'yc', Errstat2, ErrMsg2)
      call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName); if (ErrStat >= AbortErrLev) return
      xc=(/ 1.0,0.996203,0.98519,0.967844,0.945073,0.917488,0.885293,0.848455,0.80747,0.763042,0.715952,0.667064,0.617331,0.56783,0.519832,0.474243,0.428461,0.382612,0.33726,0.29297,0.250247,0.209576,0.171409,0.136174,0.104263,0.076035,0.051823,0.03191,0.01659,0.006026,0.000658,0.000204,0.0,0.000213,0.001045,0.001208,0.002398,0.009313,0.02323,0.04232,0.065877,0.093426,0.124111,0.157653,0.193738,0.231914,0.271438,0.311968,0.35337,0.395329,0.438273,0.48192,0.527928,0.576211,0.626092,0.676744,0.727211,0.776432,0.823285,0.86663,0.905365,0.938474,0.965086,0.984478,0.996141,1.0 /)
      yc=(/ 0.0,0.000487,0.002373,0.00596,0.011024,0.017033,0.023458,0.03028,0.037766,0.045974,0.054872,0.064353,0.074214,0.084095,0.093268,0.099392,0.10176,0.10184,0.10007,0.096703,0.091908,0.085851,0.078687,0.07058,0.061697,0.052224,0.042352,0.032299,0.02229,0.012615,0.003723,0.001942,-0.00002,-0.001794,-0.003477,-0.003724,-0.005266,-0.011499,-0.020399,-0.030269,-0.040821,-0.051923,-0.063082,-0.07373,-0.083567,-0.092442,-0.099905,-0.105281,-0.108181,-0.108011,-0.104552,-0.097347,-0.086571,-0.073979,-0.060644,-0.047441,-0.0351,-0.024204,-0.015163,-0.008204,-0.003363,-0.000487,0.000743,0.000775,0.00029,0.0 /)
   case (2)
      ! Circle
      N=21
      call AllocAry(xc, N, 'xc', Errstat2, ErrMsg2)
      call AllocAry(yc, N, 'yc', Errstat2, ErrMsg2)
      call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName); if (ErrStat >= AbortErrLev) return
      do i=1,N
         angle = (i-1)*TwoPi/(N-1)
         xc(i) = (cos(angle)+1)/2        ! between 0 and 1, 0.5 substracted later
         yc(i) = (sin(angle)+1)/2-0.5    ! between -0.5 and 0.5
      enddo
   case (3)
      ! Square
      N=5
      call AllocAry(xc, N, 'xc', Errstat2, ErrMsg2)
      call AllocAry(yc, N, 'yc', Errstat2, ErrMsg2)
      call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName); if (ErrStat >= AbortErrLev) return
      xc = (/1.0  , 0.0  , 0.0 , 1.0 , 1.0/)  ! between 0 and 1, 0.5 substracted later
      yc = (/-0.5 , -0.5 , 0.5 , 0.5 , -0.5/) ! between -0.5 and 0.5
   case (4)
      ! Rectangle
      N=5
      call AllocAry(xc, N, 'xc', Errstat2, ErrMsg2)
      call AllocAry(yc, N, 'yc', Errstat2, ErrMsg2)
      call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName); if (ErrStat >= AbortErrLev) return
      xc = (/1.0   , 0.0   , 0.0  , 1.0  , 1.0/) ! between 0 and 1, 0.5 substracted later
      yc = (/-0.25 , -0.25 , 0.25 , 0.25 , 0.0/) ! between 0.25 and 0.25
   case default
      call SetErrStat(ErrID_Fatal, 'Unknown iShape specfied for VTK default shapes',ErrStat,ErrMsg,RoutineName)
      return
   end select

   ! default airfoil shape coordinates; uses S809 values from http://wind.nrel.gov/airfoils/Shapes/S809_Shape.html:
   call AllocAry(BladeShape%AirfoilCoords, 2, N, M%NNodes, 'BladeShape%AirfoilCoords', ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
      IF (ErrStat >= AbortErrLev) RETURN

   ! Chord length and pitch axis location are given by scaling law
   bladeLength       = TwoNorm( M%position(:,tipNode) - M%Position(:,rootNode) )
   cylinderLength    = TwoNorm( M%Position(:,cylNode) - M%Position(:,rootNode) )
   bladeLengthFract  = 0.22*bladeLength
   bladeLengthFract2 = bladeLength-bladeLengthFract != 0.78*bladeLength


   ! Circle, square or rectangle, constant chord
   if (iShape>1) then
      chord = bladeLength*0.04 ! chord set to 4% of blade length
      DO i=1,M%Nnodes
         posLength = TwoNorm( M%Position(:,i) - M%Position(:,rootNode) )
         DO j=1,N
            ! normalized x,y coordinates for airfoil
            x = yc(j)
            y = xc(j) - 0.5
               ! x,y coordinates for cylinder
            BladeShape%AirfoilCoords(1,j,i) =             chord*x
            BladeShape%AirfoilCoords(2,j,i) = chordSign * chord*y
         END DO
      enddo
      return ! We exit this routine
   endif

   ! Assumed chord/twist/AC distribution for a blade
   DO i=1,M%Nnodes
      posLength = TwoNorm( M%Position(:,i) - M%Position(:,rootNode) )

      IF (posLength .LE. bladeLengthFract) THEN
         ratio     = posLength/bladeLengthFract
         chord     =  (0.06 + 0.02*ratio)*bladeLength
         pitchAxis =   0.25 + 0.125*ratio
      ELSE
         chord     = (0.08 - 0.06*(posLength-bladeLengthFract)/bladeLengthFract2)*bladeLength
         pitchAxis = 0.375
      END IF

      IF (posLength .LE. cylinderLength) THEN
         ! create a cylinder for this node

         chord = chord/2.0_SiKi

         DO j=1,N
            ! normalized x,y coordinates for airfoil
            x = yc(j)
            y = xc(j) - 0.5

            angle = ATAN2( y, x)

               ! x,y coordinates for cylinder
            BladeShape%AirfoilCoords(1,j,i) =             chord*COS(angle) ! x (note that "chord" is really representing chord/2 here)
            BladeShape%AirfoilCoords(2,j,i) = chordSign * chord*SIN(angle) ! y (note that "chord" is really representing chord/2 here)
         END DO

      ELSE
         ! create an airfoil for this node

         DO j=1,N
            ! normalized x,y coordinates for airfoil, assuming an upwind turbine
            x = yc(j)
            y = xc(j) - pitchAxis

               ! x,y coordinates for airfoil
            BladeShape%AirfoilCoords(1,j,i) =             chord*x
            BladeShape%AirfoilCoords(2,j,i) = chordSign * chord*y
         END DO

      END IF

   END DO ! nodes on mesh

END SUBROUTINE SetVTKDefaultBladeParams
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes the ground or seabed reference surface information in VTK format.
!! see VTK file information format for XML, here: http://www.vtk.org/wp-content/uploads/2015/04/file-formats.pdf
SUBROUTINE WrVTK_Ground ( RefPoint, HalfLengths, FileRootName, ErrStat, ErrMsg )

   REAL(SiKi),      INTENT(IN)           :: RefPoint(3)     !< reference point (plane will be created around it)
   REAL(SiKi),      INTENT(IN)           :: HalfLengths(2)  !< half of the X-Y lengths of plane surrounding RefPoint
   CHARACTER(*),    INTENT(IN)           :: FileRootName    !< Name of the file to write the output in (excluding extension)

   INTEGER(IntKi),  INTENT(OUT)          :: ErrStat         !< Indicates whether an error occurred (see NWTC_Library)
   CHARACTER(*),    INTENT(OUT)          :: ErrMsg          !< Error message associated with the ErrStat


   ! local variables
   INTEGER(IntKi)                        :: Un            ! fortran unit number
   INTEGER(IntKi)                        :: ix            ! loop counters
   CHARACTER(1024)                       :: FileName
   INTEGER(IntKi), parameter             :: NumberOfPoints = 4
   INTEGER(IntKi), parameter             :: NumberOfLines = 0
   INTEGER(IntKi), parameter             :: NumberOfPolys = 1

   INTEGER(IntKi)                        :: ErrStat2
   CHARACTER(ErrMsgLen)                  :: ErrMsg2
   CHARACTER(*),PARAMETER                :: RoutineName = 'WrVTK_Ground'

   ErrStat = ErrID_None
   ErrMsg  = ""

   !.................................................................
   ! write the data that potentially changes each time step:
   !.................................................................

   ! PolyData (.vtp) - Serial vtkPolyData (unstructured) file
   FileName = TRIM(FileRootName)//'.vtp'

   call WrVTK_header( FileName, NumberOfPoints, NumberOfLines, NumberOfPolys, Un, ErrStat2, ErrMsg2 )
      call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
      if (ErrStat >= AbortErrLev) return

! points (nodes, augmented with NumSegments):
      WRITE(Un,'(A)')         '      <Points>'
      WRITE(Un,'(A)')         '        <DataArray type="Float32" NumberOfComponents="3" format="ascii">'

      WRITE(Un,VTK_AryFmt) RefPoint(1) + HalfLengths(1) , RefPoint(2) + HalfLengths(2), RefPoint(3)
      WRITE(Un,VTK_AryFmt) RefPoint(1) + HalfLengths(1) , RefPoint(2) - HalfLengths(2), RefPoint(3)
      WRITE(Un,VTK_AryFmt) RefPoint(1) - HalfLengths(1) , RefPoint(2) - HalfLengths(2), RefPoint(3)
      WRITE(Un,VTK_AryFmt) RefPoint(1) - HalfLengths(1) , RefPoint(2) + HalfLengths(2), RefPoint(3)

      WRITE(Un,'(A)')         '        </DataArray>'
      WRITE(Un,'(A)')         '      </Points>'


      WRITE(Un,'(A)')         '      <Polys>'
      WRITE(Un,'(A)')         '        <DataArray type="Int32" Name="connectivity" format="ascii">'
      WRITE(Un,'('//trim(num2lstr(NumberOfPoints))//'(i7))') (ix, ix=0,NumberOfPoints-1)
      WRITE(Un,'(A)')         '        </DataArray>'

      WRITE(Un,'(A)')         '        <DataArray type="Int32" Name="offsets" format="ascii">'
      WRITE(Un,'(i7)') NumberOfPoints
      WRITE(Un,'(A)')         '        </DataArray>'
      WRITE(Un,'(A)')         '      </Polys>'

      call WrVTK_footer( Un )

END SUBROUTINE WrVTK_Ground
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine sets up the information needed to initialize ExtLoads
SUBROUTINE ExtLd_SetInitInput(InitInData_ExtLd, InitOutData_ED, y_ED, InitOutData_BD, y_BD, InitOutData_AD, p_FAST, ExternInitData, ErrStat, ErrMsg)
   ! Passed variables:
   TYPE(ExtLd_InitInputType), INTENT(INOUT)  :: InitInData_ExtLd  !< The initialization input to ExtLoads
   TYPE(ED_InitOutputType),   INTENT(IN)     :: InitOutData_ED    !< The initialization output from structural dynamics module
   TYPE(ED_OutputType),       INTENT(IN)     :: y_ED              !< The outputs of the structural dynamics module (meshes with position/RefOrientation set)
   TYPE(BD_InitOutputType),   INTENT(IN)     :: InitOutData_BD(:) !< The initialization output from structural dynamics module
   TYPE(BD_OutputType),       INTENT(IN)     :: y_BD(:)           !< The outputs of the structural dynamics module (meshes with position/RefOrientation set)
   TYPE(AD_InitOutputType),   INTENT(IN)     :: InitOutData_AD    !< The initialization output from AeroDyn
   TYPE(FAST_ParameterType),  INTENT(IN)     :: p_FAST            !< The parameters of the glue code
   TYPE(FAST_ExternInitType), INTENT(IN)     :: ExternInitData    !< Initialization input data from an external source

   INTEGER(IntKi)                            :: ErrStat           !< Error status of the operation
   CHARACTER(*)                              :: ErrMsg            !< Error message if ErrStat /= ErrID_None

      ! Local variables
   INTEGER                    :: i,j,k,jLower,tmp
   integer                    :: nNodesBladeProps, nNodesTowerProps
   real(ReKi)                 :: rInterp
   INTEGER                    :: nTotBldNds
   INTEGER                    :: nMaxBldNds
   REAL(ReKi)                 :: tmp_eta

   REAL(ReKi), ALLOCATABLE    :: AD_etaNodes(:)  ! Non-dimensional co-ordinates eta at which the blade and tower chord are defined

   ErrStat = ErrID_None
   ErrMsg  = ""

   InitInData_ExtLd%NumBlades  = InitOutData_ED%NumBl
   IF (.NOT. ALLOCATED( InitInData_ExtLd%NumBldNodes) ) THEN
      ALLOCATE( InitInData_ExtLd%NumBldNodes(InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%NumBldNodes.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   ! Blade node positions and orientations
   nTotBldNds = 0
   nMaxBldNds = 0
   IF (p_FAST%CompElast == Module_ED ) THEN
      nMaxBldNds = SIZE(y_ED%BladeLn2Mesh(1)%position(1,:))
      nTotBldNds = nMaxBldNds * InitInData_ExtLd%NumBlades
      InitInData_ExtLd%NumBldNodes(:) = nMaxBldNds
   ELSE IF (p_FAST%CompElast == Module_BD ) THEN
      do k=1,InitInData_ExtLd%NumBlades
         tmp = SIZE(y_BD(k)%BldMotion%position(1,:))
         nMaxBldNds = max(nMaxBldNds, tmp)
         nTotBldNds = nTotBldNds + tmp
         InitInData_ExtLd%NumBldNodes(k) = tmp
      end do
   END IF

   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldRootPos) ) THEN
      ALLOCATE( InitInData_ExtLd%BldRootPos( 3, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldRootPos.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldRootOrient) ) THEN
      ALLOCATE( InitInData_ExtLd%BldRootOrient( 3, 3, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldRootOrient.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldPos) ) THEN
      ALLOCATE( InitInData_ExtLd%BldPos( 3, nMaxBldNds, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldPos.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldOrient) ) THEN
      ALLOCATE( InitInData_ExtLd%BldOrient( 3, 3, nMaxBldNds, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldOrient.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   IF (p_FAST%CompElast == Module_ED ) THEN
      DO k=1,InitInData_ExtLd%NumBlades
         InitInData_ExtLd%BldRootPos(:,k) = y_ED%BladeRootMotion(k)%position(:,1)
         InitInData_ExtLd%BldRootOrient(:,:,k) = y_ED%BladeRootMotion(k)%RefOrientation(:,:,1)
         !Deal with the weird node ordering in ElastoDyn where the blade root is the last node
         InitInData_ExtLd%BldPos(:,1,k) = y_ED%BladeLn2Mesh(k)%position(:,nMaxBldNds)
         InitInData_ExtLd%BldOrient(:,:,1,k) = y_ED%BladeLn2Mesh(k)%RefOrientation(:,:,nMaxBldNds)
         !Now fill in the rest of the nodes
         InitInData_ExtLd%BldPos(:,2:nMaxBldNds,k) = y_ED%BladeLn2Mesh(k)%position(:,1:nMaxBldNds-1)
         InitInData_ExtLd%BldOrient(:,:,2:nMaxBldNds,k) = y_ED%BladeLn2Mesh(k)%RefOrientation(:,:,1:nMaxBldNds-1)
      END DO
   ELSE IF (p_FAST%CompElast == Module_BD ) THEN
      DO k=1,InitInData_ExtLd%NumBlades
         InitInData_ExtLd%BldRootPos(:,k) = y_ED%BladeRootMotion(k)%position(:,1)
         InitInData_ExtLd%BldRootOrient(:,:,k) = y_ED%BladeRootMotion(k)%RefOrientation(:,:,1)
         InitInData_ExtLd%BldPos(:,:,k) = y_BD(k)%BldMotion%position(:,:)
         InitInData_ExtLd%BldOrient(:,:,:,k) = y_BD(k)%BldMotion%RefOrientation(:,:,:)
      END DO
   END IF

   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldRloc) ) THEN
      ALLOCATE( InitInData_ExtLd%BldRloc( nMaxBldNds, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldRloc.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   do k=1,InitInData_ExtLd%NumBlades
      InitInData_ExtLd%BldRloc(1,k) = 0.0
      do j = 2, InitInData_ExtLd%NumBldNodes(k)
         InitInData_ExtLd%BldRloc(j,k) = InitInData_ExtLd%BldRloc(j-1,k) + TwoNorm(InitInData_ExtLd%BldPos(:,j,k) - InitInData_ExtLd%BldPos(:,j-1,k))
      end do
   end do

   ! Tower mesh
   InitInData_ExtLd%TwrAero = .true.
   if (InitInData_ExtLd%TwrAero) then
      InitInData_ExtLd%NumTwrNds = y_ED%TowerLn2Mesh%NNodes
      IF ( InitInData_ExtLd%NumTwrNds > 0 ) THEN

         IF (.NOT. ALLOCATED( InitInData_ExtLd%TwrPos ) ) THEN
            ALLOCATE( InitInData_ExtLd%TwrPos( 3, InitInData_ExtLd%NumTwrNds ), STAT = ErrStat )
            IF ( ErrStat /= 0 ) THEN
               ErrStat = ErrID_Fatal
               ErrMsg = ' Error allocating space for InitInData_AD%TwrNodeLocs.'
               RETURN
            ELSE
               ErrStat = ErrID_None
            END IF
         END IF
         IF (.NOT. ALLOCATED( InitInData_ExtLd%TwrOrient ) ) THEN
            ALLOCATE( InitInData_ExtLd%TwrOrient( 3, 3, InitInData_ExtLd%NumTwrNds ), STAT = ErrStat )
            IF ( ErrStat /= 0 ) THEN
               ErrStat = ErrID_Fatal
               ErrMsg = ' Error allocating space for InitInData_AD%TwrOrient.'
               RETURN
            ELSE
               ErrStat = ErrID_None
            END IF
         END IF

         ! For some reason, ElastoDyn keeps the last point as the blade/tower root
         InitInData_ExtLd%TwrPos(:,1) = y_ED%TowerLn2Mesh%Position(:,InitInData_ExtLd%NumTwrNds)
         InitInData_ExtLd%TwrOrient(:,:,1) = y_ED%TowerLn2Mesh%RefOrientation(:,:,InitInData_ExtLd%NumTwrNds)
         ! Now fill in rest of the nodes
         InitInData_ExtLd%TwrPos(:,2:InitInData_ExtLd%NumTwrNds) = y_ED%TowerLn2Mesh%Position(:,1:InitInData_ExtLd%NumTwrNds-1)
         InitInData_ExtLd%TwrOrient(:,:,2:InitInData_ExtLd%NumTwrNds) = y_ED%TowerLn2Mesh%RefOrientation(:,:,1:InitInData_ExtLd%NumTwrNds-1)

         IF (.NOT. ALLOCATED( InitInData_ExtLd%TwrDia ) ) THEN
            ALLOCATE( InitInData_ExtLd%TwrDia( InitInData_ExtLd%NumTwrNds ), STAT = ErrStat )
            IF ( ErrStat /= 0 ) THEN
               ErrStat = ErrID_Fatal
               ErrMsg = ' Error allocating space for InitInData_AD%TwrDia.'
               RETURN
            ELSE
               ErrStat = ErrID_None
            END IF
         END IF

         IF (.NOT. ALLOCATED( InitInData_ExtLd%TwrHloc ) ) THEN
            ALLOCATE( InitInData_ExtLd%TwrHloc( InitInData_ExtLd%NumTwrNds ), STAT = ErrStat )
            IF ( ErrStat /= 0 ) THEN
               ErrStat = ErrID_Fatal
               ErrMsg = ' Error allocating space for InitInData_AD%TwrHloc.'
               RETURN
            ELSE
               ErrStat = ErrID_None
            END IF
         END IF

         InitInData_ExtLd%TwrHloc(1) = 0.0
         do j = 2, InitInData_ExtLd%NumTwrNds
            InitInData_ExtLd%TwrHloc(j) = InitInData_ExtLd%TwrHloc(j-1) + TwoNorm(InitInData_ExtLd%TwrPos(:,j) - InitInData_ExtLd%TwrPos(:,j-1))
         end do
      END IF

   else

      InitInData_ExtLd%NumTwrNds = 0

   end if

   InitInData_ExtLd%HubPos         = y_ED%HubPtMotion%Position(:,1)
   InitInData_ExtLd%HubOrient      = y_ED%HubPtMotion%RefOrientation(:,:,1)

   InitInData_ExtLd%NacellePos     = y_ED%NacelleMotion%Position(:,1)
   InitInData_ExtLd%NacelleOrient  = y_ED%NacelleMotion%RefOrientation(:,:,1)

   InitInData_ExtLd%az_blend_mean  = ExternInitData%az_blend_mean
   InitInData_ExtLd%az_blend_delta = ExternInitData%az_blend_delta

   !Interpolate chord from AeroDyn to nodes of the ExtLoads module
   IF (.NOT. ALLOCATED( InitInData_ExtLd%BldChord) ) THEN
      ALLOCATE( InitInData_ExtLd%BldChord(nMaxBldNds, InitInData_ExtLd%NumBlades), STAT = ErrStat )
      IF ( ErrStat /= 0 ) THEN
         ErrStat = ErrID_Fatal
         ErrMsg = ' Error allocating space for InitInData_ExtLd%BldRootPos.'
         RETURN
      ELSE
         ErrStat = ErrID_None !reset to ErrID_None, just in case ErrID_None /= 0
      END IF
   END IF

   ! The blades first
   do k = 1, InitInData_ExtLd%NumBlades
     ! Calculate the chord at the force nodes based on interpolation
     nNodesBladeProps = SIZE(InitOutData_AD%rotors(1)%BladeProps(k)%BlChord)
     allocate(AD_etaNodes(nNodesBladeProps))
     AD_etaNodes = InitOutData_AD%rotors(1)%BladeProps(k)%BlSpn(:)/InitOutData_AD%rotors(1)%BladeProps(k)%BlSpn(nNodesBladeProps)
     do i=1,InitInData_ExtLd%NumBldNodes(k)
        jLower=1
        tmp_eta = InitInData_ExtLd%BldRloc(i,k)/InitInData_ExtLd%BldRloc(InitInData_ExtLd%NumBldNodes(k),k)
        do while ( ( (AD_etaNodes(jLower) - tmp_eta)*(AD_etaNodes(jLower+1) - tmp_eta) .gt. 0 ) .and. (jLower .lt. nNodesBladeProps) )!Determine the closest two nodes at which the blade properties are specified
           jLower = jLower + 1
        end do
        if (jLower .lt. nNodesBladeProps) then
           rInterp =  (tmp_eta - AD_etaNodes(jLower))/(AD_etaNodes(jLower+1)-AD_etaNodes(jLower)) ! The location of this force node in (0,1) co-ordinates between the jLower and jLower+1 nodes
           InitInData_ExtLd%BldChord(i,k) = InitOutData_AD%rotors(1)%BladeProps(k)%BlChord(jLower) + rInterp * (InitOutData_AD%rotors(1)%BladeProps(k)%BlChord(jLower+1) - InitOutData_AD%rotors(1)%BladeProps(k)%BlChord(jLower))
        else
           InitInData_ExtLd%BldChord(i,k) = InitOutData_AD%rotors(1)%BladeProps(k)%BlChord(nNodesBladeProps) !Work around for when the last node of the actuator mesh is slightly outside of the Aerodyn blade properties. Surprisingly this is not an issue with the tower.
        end if
     end do
     deallocate(AD_etaNodes)
  end do

  ! The tower now
  if ( InitInData_ExtLd%NumTwrNds > 0 ) then
     nNodesTowerProps = SIZE(InitOutData_AD%rotors(1)%TwrElev)
     allocate(AD_etaNodes(nNodesTowerProps))
     ! Calculate the chord at the force nodes based on interpolation
     AD_etaNodes = InitOutData_AD%rotors(1)%TwrElev(:)/InitOutData_AD%rotors(1)%TwrElev(nNodesTowerProps) ! Non-dimensionalize the tower elevation array
     do i=1,InitInData_ExtLd%NumTwrNds
        tmp_eta = InitInData_ExtLd%TwrHloc(i)/InitInData_ExtLd%TwrHloc(InitInData_ExtLd%NumTwrNds)
        do jLower = 1, nNodesTowerProps - 1
           if ((AD_etaNodes(jLower) - tmp_eta)*(AD_etaNodes(jLower+1) - tmp_eta) <= 0) exit
        end do
        if (jLower .lt. nNodesTowerProps) then
           rInterp =   (tmp_eta - AD_etaNodes(jLower))/(AD_etaNodes(jLower+1)-AD_etaNodes(jLower)) ! The location of this force node in (0,1) co-ordinates between the jLower and jLower+1 nodes
           InitInData_ExtLd%TwrDia(i) = InitOutData_AD%rotors(1)%TwrDiam(jLower) + rInterp * (InitOutData_AD%rotors(1)%TwrDiam(jLower+1) - InitOutData_AD%rotors(1)%TwrDiam(jLower))
        else
           InitInData_ExtLd%TwrDia(i) = InitOutData_AD%rotors(1)%TwrDiam(nNodesTowerProps) !Work around for when the last node of the actuator mesh is slightly outside of the Aerodyn tower properties.
        end if
     end do
     deallocate(AD_etaNodes)
  end if

   ! Total number of nodes velocity is needed at
   InitInData_ExtLd%nNodesVel = InitOutData_AD%nNodesVel


   RETURN

END SUBROUTINE ExtLd_SetInitInput

!----------------------------------------------------------------------------------------------------------------------------------
!> This writes data to the FAST summary file.
SUBROUTINE FAST_WrSum( p_FAST, y_FAST, m_Glue, ErrStat, ErrMsg )

   TYPE(FAST_ParameterType), INTENT(IN)    :: p_FAST                             !< Glue-code simulation parameters
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST                             !< Glue-code simulation outputs (changes value of UnSum)
   TYPE(Glue_MiscVarType),   INTENT(IN)    :: m_Glue                             !< Glue-code misc vars
   INTEGER(IntKi),           INTENT(OUT)   :: ErrStat                            !< Error status (level)
   CHARACTER(*),             INTENT(OUT)   :: ErrMsg                             !< Message describing error reported in ErrStat

      ! local variables
   REAL(ReKi)                              :: TmpRate                            ! temporary rate for vtk output
   INTEGER(IntKi)                          :: I                                  ! temporary counter
   INTEGER(IntKi)                          :: J                                  ! temporary counter
   INTEGER(IntKi)                          :: Module_Number                      ! loop counter through the modules
   CHARACTER(200)                          :: Fmt                                ! temporary format string
   CHARACTER(200)                          :: DescStr                            ! temporary string to write text
   CHARACTER(*), PARAMETER                 :: NotUsedTxt = " [not called]"       ! text written if a module is not called
   CHARACTER(ChanLen)                      :: ChanTxt(2)                         ! temp strings to help with formatting with unknown ChanLen size

      ! Get a unit number and open the file:

   !$OMP critical(fileopen_critical)
   CALL GetNewUnit( y_FAST%UnSum, ErrStat, ErrMsg )
   if ( ErrStat < AbortErrLev ) then
      CALL OpenFOutFile ( y_FAST%UnSum, TRIM(p_FAST%OutFileRoot)//'.sum', ErrStat, ErrMsg )
   endif
   !$OMP end critical(fileopen_critical)
   IF ( ErrStat >= AbortErrLev ) RETURN

         ! Add some file information:

   !.......................... Module Versions .....................................................
   !bjj: modules in this list are ordered by the order they are specified in the FAST input file

   WRITE (y_FAST%UnSum,'(/A)') 'FAST Summary File'
   WRITE (y_FAST%UnSum,'(/A)')  TRIM( y_FAST%FileDescLines(1) )

   WRITE (y_FAST%UnSum,'(2X,A)'   )  'run with'
   Fmt = '(4x,A)'
   WRITE (y_FAST%UnSum,Fmt)  TRIM( GetNVD(        NWTC_Ver ) )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_ED ) )
   IF ((p_FAST%CompElast /= Module_ED) .or. (p_FAST%CompElast /= Module_BD)) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   do i = 1, size(m_Glue%ModData)
      WRITE (y_FAST%UnSum,Fmt)  TRIM( GetNVD( y_FAST%Module_Ver( m_Glue%ModData(i)%ID ) ) )
   END DO

   DescStr = GetNVD( y_FAST%Module_Ver( Module_SED ) )
   IF ( p_FAST%CompElast /= Module_SED ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_IfW ) )
   IF ( p_FAST%CompInflow /= Module_IfW ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   ! I'm not going to write the openfoam module info to the summary file
   !DescStr = GetNVD( y_FAST%Module_Ver( Module_OpFM ) )
   !IF ( p_FAST%CompInflow /= Module_OpFM ) DescStr = TRIM(DescStr)//NotUsedTxt
   !WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_AD ) )
   IF ( p_FAST%CompAero /= Module_AD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_ADsk ) )
   IF ( p_FAST%CompAero /= Module_ADsk ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_SrvD ) )
   IF ( p_FAST%CompServo /= Module_SrvD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_HD ) )
   IF ( p_FAST%CompHydro /= Module_HD  ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_SD ) )
   IF ( p_FAST%CompSub /= Module_SD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_ExtPtfm ) )
   IF ( p_FAST%CompSub /= Module_ExtPtfm ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_MAP ) )
   IF ( p_FAST%CompMooring /= Module_MAP ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_FEAM ) )
   IF ( p_FAST%CompMooring /= Module_FEAM ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_MD ) )
   IF ( p_FAST%CompMooring /= Module_MD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_Orca ) )
   IF ( p_FAST%CompMooring /= Module_Orca ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_IceF ) )
   IF ( p_FAST%CompIce /= Module_IceF ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_IceD ) )
   IF ( p_FAST%CompIce /= Module_IceD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   DescStr = GetNVD( y_FAST%Module_Ver( Module_SlD ) )
   IF ( p_FAST%CompSoil /= Module_SlD ) DescStr = TRIM(DescStr)//NotUsedTxt
   WRITE (y_FAST%UnSum,Fmt)  TRIM( DescStr )

   
   !.......................... Information from FAST input File ......................................
! OTHER information we could print here:
! current working directory
! output file root name
! output file time step
! output file format (text/binary)
! coupling method

   WRITE (y_FAST%UnSum,'(A)' )   'Description from the FAST input file: '
   WRITE (y_FAST%UnSum,'(2X,A)')  TRIM(p_FAST%FTitle)

   !.......................... Requested Features ...................................................

   SELECT CASE ( p_FAST%InterpOrder )
   CASE (0)
      DescStr = ' (nearest neighbor)'
   CASE (1)
      DescStr = ' (linear)'
   CASE (2)
      DescStr = ' (quadratic)'
   CASE DEFAULT
      DescStr = ' ( )'
   END SELECT

   WRITE(y_FAST%UnSum,'(/A,I1,A)'  ) 'Interpolation order for input/output time histories: ', p_FAST%InterpOrder, TRIM(DescStr)
   WRITE(y_FAST%UnSum,'( A,I2)'    ) 'Number of correction iterations: ', p_FAST%NumCrctn

   !.......................... Data Mapping between Modules .................................................

   write (y_FAST%UnSum, '(/A)') "Module mapping data for transfer and linearization:"

   do i = 1, size(m_Glue%Mappings)
      associate (SrcMod => m_Glue%ModData(m_Glue%Mappings(i)%iModSrc), &
                 DstMod => m_Glue%ModData(m_Glue%Mappings(i)%iModDst))
         if (m_Glue%Mappings(i)%MapType == Map_Custom) then
            write (y_FAST%UnSum, *) 'Custom: '//&
                                    trim(SrcMod%Abbr)//'('//trim(Num2LStr(SrcMod%Ins))//") -> "// &
                                    trim(DstMod%Abbr)//'('//trim(Num2LStr(DstMod%Ins))//')'
         else
            write (y_FAST%UnSum, *) trim(m_Glue%Mappings(i)%Desc)
         end if
      end associate
   end do

   !.......................... Time step information: ...................................................

   WRITE (y_FAST%UnSum,'(//,2X,A)') " Requested Time Steps  "
   WRITE (y_FAST%UnSum,   '(2X,A)') "-------------------------------------------------"
   Fmt = '(2X,A17,2X,A15,2X,A13)'
   WRITE (y_FAST%UnSum, Fmt ) "Component        ", "Time Step (s)  ", "Subcycles (-)"
   WRITE (y_FAST%UnSum, Fmt ) "-----------------", "---------------", "-------------"
   Fmt = '(2X,A17,2X,'//TRIM(p_FAST%OutFmt)//',:,T37,2X,I8,:,A)'
   WRITE (y_FAST%UnSum, Fmt ) "FAST (glue code) ", p_FAST%DT

   do i = 1, size(m_Glue%ModData)
      if (m_Glue%ModData(i)%Ins > 1) cycle
      WRITE (y_FAST%UnSum, Fmt)  y_FAST%Module_Ver(m_Glue%ModData(i)%ID)%Name, m_Glue%ModData(i)%DT, m_Glue%ModData(i)%SubSteps
   END DO
   IF ( p_FAST%n_DT_Out  == 1_IntKi ) THEN
      WRITE (y_FAST%UnSum, Fmt ) "FAST output files", p_FAST%DT_out, 1_IntKi   ! we'll write "1" instead of "1^-1"
   ELSE
      WRITE (y_FAST%UnSum, Fmt ) "FAST output files", p_FAST%DT_out, p_FAST%n_DT_Out,"^-1"
   END IF

   IF (p_FAST%WrVTK == VTK_Animate) THEN

      TmpRate = p_FAST%DT*p_FAST%n_VTKTime

      IF ( p_FAST%n_VTKTime == 1_IntKi ) THEN
         WRITE (y_FAST%UnSum, Fmt ) "VTK output files ", p_FAST%DT, 1_IntKi   ! we'll write "1" instead of "1^-1"
      ELSE
         WRITE (y_FAST%UnSum, Fmt ) "VTK output files ", TmpRate, p_FAST%n_VTKTime,"^-1"
      END IF
   ELSE
      TmpRate = p_FAST%VTK_fps
   END IF

      ! bjj: fix this; possibly add names of which files will be generated?
   IF (p_FAST%WrVTK == VTK_Animate .or. p_FAST%WrVTK == VTK_ModeShapes) THEN
      Fmt = '(2X,A17,2X,'//TRIM(p_FAST%OutFmt)//',:,T37,:,A)'

      WRITE (y_FAST%UnSum,'(//,2X,A)') " Requested Visualization Output"
      WRITE (y_FAST%UnSum,   '(2X,A)') "-------------------------------------------------"
      WRITE (y_FAST%UnSum,     Fmt   ) "Frame rate", 1.0_DbKi/TmpRate, " fps"
   END IF


   !.......................... Requested Output Channels ............................................

   WRITE (y_FAST%UnSum,'(//,2X,A)') " Requested Channels in FAST Output File(s)  "
   WRITE (y_FAST%UnSum,   '(2X,A)') "--------------------------------------------"
   Fmt = '(2X,A6,2(2X,A'//TRIM(num2lstr(ChanLen))//'),2X,A)'
   ChanTxt(1) = 'Name'
   ChanTxt(2) = 'Units'
   WRITE (y_FAST%UnSum, Fmt ) "Number", ChanTxt, "Generated by"
   ChanTxt = '--------------------' !this ought to be sufficiently long
   WRITE (y_FAST%UnSum, Fmt ) "------", ChanTxt, "------------"

   Fmt = '(4X,I4,2(2X,A'//TRIM(num2lstr(ChanLen))//'),2X,A)'
   I = 0
   DO Module_Number = 1,NumModules
      DO J = 1,y_FAST%numOuts( Module_Number )
         I = I + 1
         WRITE (y_FAST%UnSum, Fmt ) I, y_FAST%ChannelNames(I), y_FAST%ChannelUnits(I), TRIM(y_FAST%Module_Ver( Module_Number )%Name)
      END DO
   END DO


   !.......................... End of Summary File ............................................

   ! bjj: note that I'm not closing the summary file here, though at the present time we don't write to this file again.
   ! In the future, we may want to write additional information to this file during the simulation.
   ! bjj 4/21/2015: closing the file now because of restart. If it needs to be open later, we can change it again.

   CLOSE( y_FAST%UnSum )
   y_FAST%UnSum = -1

END SUBROUTINE FAST_WrSum
!----------------------------------------------------------------------------------------------------------------------------------

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! TIME-STEP SOLVER ROUTINES (includes initialization after first call to calcOutput at t=0)
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!> Routine that calls FAST_Solution0 for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Solution0_T(Turbine, ErrStat, ErrMsg)
   USE FAST_Solver, only: FAST_SolverStep0

   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), parameter                 :: RoutineName = 'FAST_Solution0'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi), PARAMETER               :: n_t_global = -1     ! loop counter
   INTEGER(IntKi), PARAMETER               :: n_t_global_next = 0 ! loop counter
   REAL(DbKi)                              :: t_initial           ! next simulation time (t_global_next)

   ErrStat = ErrID_None
   ErrMsg  = ""
   
   ! NOTE: m_FAST%t_global is t_initial in this routine (used as t_global_next)
   t_initial = Turbine%m_FAST%t_global
   Turbine%y_FAST%WriteThisStep = NeedWriteOutput(n_t_global_next, t_initial, Turbine%p_FAST)

   if (Turbine%p_FAST%WrSttsTime) then
      call SimStatus_FirstTime(Turbine%m_FAST%TiLstPrn, Turbine%m_FAST%PrevClockTime, &
                               Turbine%m_FAST%SimStrtTime, Turbine%m_FAST%UsrTime2, Turbine%m_FAST%t_global, &
                               Turbine%p_FAST%TMax, Turbine%p_FAST%TDesc)
   end if

   !----------------------------------------------------------------------------
   ! Solve input-output relations; this section of code corresponds to Eq. (35) in Gasmi et al. (2013)
   !----------------------------------------------------------------------------

   ! Get initial ServoDyn and IfW/Lidar inputs from Simulink
   IF (Turbine%p_FAST%CompServo == Module_SrvD) then
      CALL SrvD_SetExternalInputs(Turbine%p_FAST, Turbine%m_FAST, Turbine%SrvD%Input(INPUT_CURR,FAST_FirstSrvDRotor(Turbine%p_FAST)))
   end if

   ! Perform initial solve
   CALL FAST_SolverStep0(Turbine%p_Glue%TC, Turbine%m_Glue%TC, Turbine%m_Glue%ModData, &
                     Turbine%m_Glue%Mappings, Turbine, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return

   !----------------------------------------------------------------------------
   ! Write output to file
   !----------------------------------------------------------------------------

   ! Write module output to file
   CALL WriteOutputToFile(n_t_global_next, t_initial, Turbine%p_FAST, &
                          Turbine%y_FAST, Turbine%ED, Turbine%SED, Turbine%RD, Turbine%BD, &
                          Turbine%AD, Turbine%ADsk, Turbine%IfW, Turbine%ExtInfw, &
                          Turbine%SeaSt, Turbine%HD, Turbine%SD, &
                          Turbine%ExtPtfm, Turbine%SrvD, Turbine%MAP, &
                          Turbine%FEAM, Turbine%MD, Turbine%Orca, &
                          Turbine%IceF, Turbine%IceD, Turbine%SlD, &
                          ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

      ! turn off VTK output when
   if (Turbine%p_FAST%WrVTK == VTK_InitOnly) then
      call WriteVTK(t_initial, Turbine%p_FAST, Turbine%y_FAST,  &
                    Turbine%ED, Turbine%SED, Turbine%RD, Turbine%BD, Turbine%AD, &
                    Turbine%IfW, Turbine%ExtInfw, Turbine%SeaSt, Turbine%HD, &
                    Turbine%SD, Turbine%ExtPtfm, Turbine%SrvD, Turbine%MAP, &
                    Turbine%FEAM, Turbine%MD, Turbine%Orca, Turbine%IceF, Turbine%IceD, Turbine%SlD)
   end if

   !----------------------------------------------------------------------------
   ! Populate inputs at for ExtrapInterp and copy current state to predicted state
   !----------------------------------------------------------------------------

   ! Initialize input and state arrays for all modules
   call FAST_InitInputStateArrays(Turbine%m_Glue%ModData, t_initial, &
                                  Turbine%p_FAST%DT, Turbine, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return

   ! Copy solver current state to previous state
   call Glue_CopyTC_State(Turbine%m_Glue%TC%StatePred, Turbine%m_Glue%TC%StateCurr, &
                          MESH_NEWCOPY, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return

END SUBROUTINE FAST_Solution0_T
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_InitIOarrays_SubStep for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_InitIOarrays_SubStep_T(t_initial, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< start time of the simulation
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_InitIOarrays_SubStep_T'
   INTEGER(IntKi)                          :: i, j

   ErrStat = ErrID_None
   ErrMsg  = ""

   ! Loop through modules
   do i = 1, size(Turbine%m_Glue%ModData)

      ! Copy from current input to input save locations
      do j = 1, Turbine%p_FAST%InterpOrder + 1
         call FAST_CopyInput(Turbine%m_Glue%ModData(i), Turbine, INPUT_CURR, -j, MESH_NEWCOPY, ErrStat2, ErrMsg2)
         call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat > AbortErrLev) return
      end do

      ! Copy from current state to saved current state
      call FAST_CopyStates(Turbine%m_Glue%ModData(i), Turbine, STATE_CURR, STATE_SAVED_CURR, MESH_NEWCOPY, ErrStat2, ErrMsg2)
      call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat > AbortErrLev) return

      ! Copy from predicted state to saved predicted state
      call FAST_CopyStates(Turbine%m_Glue%ModData(i), Turbine, STATE_PRED, STATE_SAVED_PRED, MESH_NEWCOPY, ErrStat2, ErrMsg2)
      call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat > AbortErrLev) return

   end do

END SUBROUTINE FAST_InitIOarrays_SubStep_T

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_Reset_SubStep for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Reset_SubStep_T(t_initial, n_t_global, n_timesteps, Turbine, ErrStat, ErrMsg )

   USE BladedInterface, ONLY: CallBladedDLL  ! Hack for Bladed-style DLL

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   INTEGER(IntKi),           INTENT(IN   ) :: n_timesteps         !< number of time steps to go back
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_Reset_SubStep_T'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi)                          :: old_avrSwap1        ! previous value of avrSwap(1) !hack for Bladed DLL checkpoint/restore
   REAL(DbKi)                              :: t_global            ! the time to which states, inputs and outputs are reset
   REAL(DbKi), allocatable                 :: InputTimes(:)
   INTEGER(IntKi)                          :: i, j
   
   ErrStat = ErrID_None
   ErrMsg  = ""

   ! Calculate input times
   t_global = t_initial + n_t_global * Turbine%p_FAST%DT
   InputTimes = [(t_global - (j - 1) * Turbine%p_FAST%DT, j = 1, Turbine%p_FAST%InterpOrder + 1)]

   ! Update the global time
   Turbine%m_FAST%t_global = t_global

   ! Loop through modules
   do i = 1, size(Turbine%m_Glue%ModData)
      associate (ModData => Turbine%m_Glue%ModData(i))

         ! Copy from current input to input save locations
         do j = 1, Turbine%p_FAST%InterpOrder + 1
            call FAST_CopyInput(ModData, Turbine, -j, j, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
            call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if (ErrStat > AbortErrLev) return
         end do

         ! Copy from current state to saved current state
         call FAST_CopyStates(ModData, Turbine, STATE_SAVED_CURR, STATE_CURR, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
         call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat > AbortErrLev) return

         ! Copy from predicted state to saved predicted state
         call FAST_CopyStates(ModData, Turbine, STATE_SAVED_PRED, STATE_PRED, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
         call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat > AbortErrLev) return

         ! Select based on module ID
         select case (ModData%ID)
         case (Module_AD)
            Turbine%AD%InputTimes = InputTimes
         case (Module_BD)
            Turbine%BD%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_ED)
            Turbine%ED%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_RD)
            Turbine%RD%InputTimes = InputTimes
         case (Module_ExtPtfm)
            Turbine%ExtPtfm%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_FEAM)
         case (Module_HD)
            Turbine%HD%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_IceD)
            Turbine%IceD%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_IceF)
            Turbine%IceF%InputTimes = InputTimes
         case (Module_IfW)
            Turbine%IfW%InputTimes = InputTimes
         case (Module_MAP)
            Turbine%MAP%InputTimes = InputTimes
         case (Module_MD)
            Turbine%MD%InputTimes = InputTimes
!        case (Module_ExtInfw)
!           Turbine%ExtInfw%InputTimes = InputTimes
         case (Module_Orca)
            Turbine%Orca%InputTimes = InputTimes
         case (Module_SD)
            Turbine%SD%InputTimes(:, ModData%Ins) = InputTimes
         case (Module_SeaSt)
            Turbine%SeaSt%InputTimes = InputTimes
         case (Module_SrvD)
            Turbine%SrvD%InputTimes(:,ModData%Ins) = InputTimes
            
            ! A hack to restore Bladed-style DLL data
            if (Turbine%SrvD%p(ModData%Ins)%UseBladedInterface) then
               if (Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP( 1) > 0   ) then ! this isn't allocated if UseBladedInterface is FALSE
                  ! store value to be overwritten
                  old_avrSwap1 = Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP( 1)
                  Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP( 1) = -10
                  CALL CallBladedDLL(Turbine%SrvD%Input(INPUT_CURR,ModData%Ins), Turbine%SrvD%p(ModData%Ins),  Turbine%SrvD%m(ModData%Ins)%dll_data, ErrStat2, ErrMsg2)
                  CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
                  ! put values back:
                  Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP( 1) = old_avrSwap1
               end if
            end if

         case default
            call SetErrStat(ErrID_Fatal, "Unknown module "//ModData%Abbr, ErrStat, ErrMsg, RoutineName)
            return
         end select

      end associate
   end do

END SUBROUTINE FAST_Reset_SubStep_T

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_Store_SubStep for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Store_SubStep_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg)

   USE BladedInterface, ONLY: CallBladedDLL  ! Hack for Bladed-style DLL

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   
   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_Store_SubStep_T'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi)                          :: i, j                ! generic loop counters
   REAL(DbKi)                              :: t_global            ! the time to which states, inputs and outputs are reset
   INTEGER(IntKi)                          :: old_avrSwap1        ! previous value of avrSwap(1) !hack for Bladed DLL checkpoint/restore

   ErrStat = ErrID_None
   ErrMsg  = ""

   t_global = t_initial + n_t_global * Turbine%p_FAST%DT

   ! Loop through modules
   do i = 1, size(Turbine%m_Glue%ModData)
      associate (ModData => Turbine%m_Glue%ModData(i))

         ! Copy from current input to input save locations
         do j = 1, Turbine%p_FAST%InterpOrder + 1
            call FAST_CopyInput(ModData, Turbine, j, -j, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
            call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if (ErrStat > AbortErrLev) return
         end do

         ! Copy from current state to saved current state
         call FAST_CopyStates(ModData, Turbine, STATE_CURR, STATE_SAVED_CURR, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
         call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat > AbortErrLev) return

         ! Copy from predicted state to saved predicted state
         call FAST_CopyStates(ModData, Turbine, STATE_PRED, STATE_SAVED_PRED, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
         call SetErrStat(Errstat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat > AbortErrLev) return
          
         ! A hack to store Bladed-style DLL data
         if (ModData%ID == Module_SrvD) then
            if (Turbine%SrvD%p(ModData%Ins)%UseBladedInterface) then
               if (Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP(ModData%Ins) > 0) then ! this isn't allocated if UseBladedInterface is FALSE
                  ! store value to be overwritten
                  old_avrSwap1 = Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP(ModData%Ins)
                  Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP(ModData%Ins) = -11
                  CALL CallBladedDLL(Turbine%SrvD%Input(INPUT_CURR,ModData%Ins), Turbine%SrvD%p(ModData%Ins),  Turbine%SrvD%m(ModData%Ins)%dll_data, ErrStat2, ErrMsg2)
                  CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
                  ! put values back:
                  Turbine%SrvD%m(ModData%Ins)%dll_data%avrSWAP(ModData%Ins) = old_avrSwap1
               end if
            end if
         end if

      end associate
   end do

END SUBROUTINE FAST_Store_SubStep_T

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_Solution for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Solution_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_Solution'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi)                          :: n_t_global_next     ! n_t_global + 1
   REAL(R8Ki)                              :: t_global_next

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Calculate next global time
   n_t_global_next = n_t_global + 1
   t_global_next = t_initial + n_t_global_next*Turbine%p_FAST%DT

   !----------------------------------------------------------------------------
   ! Step 1.a: set some variables and Extrapolate Inputs
   !----------------------------------------------------------------------------

   call FAST_Prework_T(t_initial, n_t_global, Turbine, ErrStat2, ErrMsg2)
   CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   !----------------------------------------------------------------------------
   ! Step 1.b: Advance states (yield state and constraint values at t_global_next)
   ! Step 1.c: Input-Output Solve
   ! Step 2: Correct (continue in loop)
   !----------------------------------------------------------------------------

   call FAST_UpdateStates_T(t_initial, n_t_global, Turbine, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   !----------------------------------------------------------------------------
   ! Step 3: Save all final variables (advance to next time) and reset global time
   !----------------------------------------------------------------------------

   call FAST_AdvanceToNextTimeStep_T(t_initial, n_t_global, Turbine, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   !----------------------------------------------------------------------------
   ! Write output data to file
   !----------------------------------------------------------------------------

   call WriteOutputToFile(n_t_global_next, t_global_next, Turbine%p_FAST, Turbine%y_FAST, Turbine%ED, Turbine%SED, Turbine%RD, Turbine%BD, &
                          Turbine%AD, Turbine%ADsk, Turbine%IfW, Turbine%ExtInfw, Turbine%SeaSt, Turbine%HD, Turbine%SD, &
                          Turbine%ExtPtfm, Turbine%SrvD, Turbine%MAP, Turbine%FEAM, Turbine%MD, Turbine%Orca, &
                          Turbine%IceF, Turbine%IceD, Turbine%SlD, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   !----------------------------------------------------------------------------
   ! Display simulation status every SttsTime-seconds (i.e., n_SttsTime steps):
   !----------------------------------------------------------------------------

   if (Turbine%p_FAST%WrSttsTime) then
      if (MOD(n_t_global_next, Turbine%p_FAST%n_SttsTime) == 0) then
         call SimStatus(Turbine%m_FAST%TiLstPrn, Turbine%m_FAST%PrevClockTime, &
                        Turbine%m_FAST%t_global, Turbine%p_FAST%TMax, Turbine%p_FAST%TDesc)
      end if
   end if

END SUBROUTINE FAST_Solution_T

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_Prework for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Prework_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_Prework'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   INTEGER(IntKi)                          :: n_t_global_next     ! n_t_global + 1
   REAL(DbKi)                              :: t_global_next       ! next simulation time (m_FAST%t_global + p_FAST%dt)
   INTEGER(IntKi)                          :: i

   ErrStat = ErrID_None
   ErrMsg  = ""

   n_t_global_next = n_t_global + 1
   t_global_next = t_initial + n_t_global_next * Turbine%p_FAST%DT

   ! Set flag for writing output at time t_global_next
   Turbine%y_FAST%WriteThisStep = NeedWriteOutput(n_t_global_next, t_global_next, Turbine%p_FAST)

   ! the ServoDyn inputs from Simulink are for t, not t+dt, so we're going to overwrite the inputs from
   ! the previous step before we extrapolate these inputs:
   if (Turbine%p_FAST%CompServo == Module_SrvD) then
      do i = 1, Turbine%p_FAST%NRotors
         if (.not. Turbine%p_FAST%RotSrvD(i)) cycle   ! this rotor has no ServoDyn instance
         call SrvD_SetExternalInputs(Turbine%p_FAST, Turbine%m_FAST, Turbine%SrvD%Input(INPUT_CURR,i))
      end do
   end if

   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   !! ## Step 1.a: Extrapolate Inputs
   !!
   !! gives predicted values at t+dt
   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

   do i = 1, size(Turbine%m_Glue%ModData)
      call FAST_ExtrapInterp(Turbine%m_Glue%ModData(i), t_global_next, Turbine, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   end do

contains


END SUBROUTINE FAST_Prework_T
!----------------------------------------------------------------------------------------------------------------------------------
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_UpdateStates for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_UpdateStates_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_UpdateStates'
   INTEGER(IntKi)                          :: n_t_global_next     ! n_t_global + 1
   REAL(DbKi)                              :: t_global_next       ! next simulation time (m_FAST%t_global + p_FAST%dt)

   ErrStat = ErrID_None
   ErrMsg  = ""

   ! Calculate time
   n_t_global_next = n_t_global + 1
   t_global_next = t_initial + n_t_global_next*Turbine%p_FAST%DT

   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   !! Solver Step
   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

   ! Advance simulation one step and calculate outputs
   CALL FAST_SolverStep(n_t_global, t_initial, Turbine%p_Glue%TC, Turbine%m_Glue%TC, &
                        Turbine%m_Glue%ModData, Turbine%m_Glue%Mappings, Turbine, ErrStat2, ErrMsg2)
   CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return

END SUBROUTINE FAST_UpdateStates_T


!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_AdvanceToNextTimeStep for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_AdvanceToNextTimeStep_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_AdvanceToNextTimeStep'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   REAL(DbKi)                              :: t_global_next       ! next simulation time (m_FAST%t_global + p_FAST%dt)
   INTEGER(IntKi)                          :: i

   ErrStat = ErrID_None
   ErrMsg  = ""

   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   !! ## Step 3: Save all final variables (advance to next time)
   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

   ! Copy solver predicted state to current state
   call Glue_CopyTC_State(Turbine%m_Glue%TC%StatePred, Turbine%m_Glue%TC%StateCurr, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return

   ! Copy the final predicted states from step t_global_next to actual states for that step
   do i = 1, size(Turbine%m_Glue%ModData)
      call FAST_CopyStates(Turbine%m_Glue%ModData(i), Turbine, STATE_PRED, STATE_CURR, MESH_UPDATECOPY, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return
   end do

   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
   !! We've advanced everything to the next time step:
   !++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

   !! update the global time
   t_global_next = n_t_global+1
   Turbine%m_FAST%t_global = t_initial + t_global_next * Turbine%p_FAST%DT

END SUBROUTINE FAST_AdvanceToNextTimeStep_T

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_WriteOutput for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_WriteOutput_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_WriteOutput'
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   REAL(DbKi)                              :: t_global            ! this simulation time (m_FAST%t_global + p_FAST%dt)

   ErrStat = ErrID_None
   ErrMsg  = ""

   ! Calculate current time
   t_global = t_initial + n_t_global*Turbine%p_FAST%DT

   !----------------------------------------------------------------------------
   !! Write output (subroutine checks y_FAST%WriteThisStep internally)
   !----------------------------------------------------------------------------

   call WriteOutputToFile(n_t_global, t_global, Turbine%p_FAST, Turbine%y_FAST, &
                          Turbine%ED, Turbine%SED, Turbine%RD, Turbine%BD, Turbine%AD, Turbine%ADsk, Turbine%IfW, Turbine%ExtInfw, &
                          Turbine%SeaSt, Turbine%HD, Turbine%SD, Turbine%ExtPtfm, &
                          Turbine%SrvD, Turbine%MAP, Turbine%FEAM, Turbine%MD, Turbine%Orca, &
                          Turbine%IceF, Turbine%IceD, Turbine%SlD, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

   !----------------------------------------------------------------------------
   !! Display simulation status every SttsTime-seconds (i.e., n_SttsTime steps):
   !----------------------------------------------------------------------------

   if (Turbine%p_FAST%WrSttsTime) then
      if (MOD(n_t_global, Turbine%p_FAST%n_SttsTime ) == 0) then
            call SimStatus(Turbine%m_FAST%TiLstPrn, Turbine%m_FAST%PrevClockTime, &
                           Turbine%m_FAST%t_global, Turbine%p_FAST%TMax, Turbine%p_FAST%TDesc)
      end if
   end if

END SUBROUTINE FAST_WriteOutput_T

!----------------------------------------------------------------------------------------------------------------------------------
! ROUTINES TO OUTPUT WRITE DATA TO FILE AT EACH REQUSTED TIME STEP
!----------------------------------------------------------------------------------------------------------------------------------
FUNCTION NeedWriteOutput(n_t_global, t_global, p_FAST)
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< Current global time step
   REAL(DbKi),               INTENT(IN   ) :: t_global            !< Current global time
   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code

   LOGICAL                                 :: NeedWriteOutput     !< Function result; if true, WriteOutput values are needed on this time step

   IF ( t_global >= p_FAST%TStart )  THEN ! note that if TStart isn't an multiple of DT_out, we will not necessarially start output to the file at TStart
      NeedWriteOutput = MOD( n_t_global, p_FAST%n_DT_Out ) == 0
   ELSE
      NeedWriteOutput = .FALSE.
   END IF

END FUNCTION NeedWriteOutput
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine determines if it's time to write to the output files--based on a previous call to fast_subs::needwriteoutput--, and
!! calls the routine to write to the files with the output data. It should be called after all the output solves for a given time
!! have been completed, and assumes y_FAST\%WriteThisStep has been set.
SUBROUTINE WriteOutputToFile(n_t_global, t_global, p_FAST, y_FAST, ED, SED, RD, BD, AD, ADsk, IfW, ExtInfw, SeaSt, HD, SD, ExtPtfm, &
                             SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD, ErrStat, ErrMsg)
!...............................................................................................................................
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< Current global time step
   REAL(DbKi),               INTENT(IN   ) :: t_global            !< Current global time
   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST              !< Output variables for the glue code

   TYPE(ElastoDyn_Data),     INTENT(IN   ) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(IN   ) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(IN   ) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(IN   ) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(IN   ) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(IN   ) :: AD                  !< AeroDyn data
   TYPE(AeroDisk_Data),      INTENT(IN   ) :: ADsk                !< AeroDisk data
   TYPE(InflowWind_Data),    INTENT(IN   ) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(IN   ) :: ExtInfw             !< ExternalInflow data
   TYPE(SeaState_Data),      INTENT(IN   ) :: SeaSt               !< SeaState data
   TYPE(HydroDyn_Data),      INTENT(IN   ) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(IN   ) :: SD                  !< SubDyn data
   TYPE(ExtPtfm_Data),       INTENT(IN   ) :: ExtPtfm             !< ExtPtfm_MCKF data
   TYPE(MAP_Data),           INTENT(IN   ) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(IN   ) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(IN   ) :: MD                  !< MoorDyn data
   TYPE(OrcaFlex_Data),      INTENT(IN   ) :: Orca                !< OrcaFlex interface data
   TYPE(IceFloe_Data),       INTENT(IN   ) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(IN   ) :: IceD                !< All the IceDyn data used in time-step loop
   TYPE(SoilDyn_Data),       INTENT(IN   ) :: SlD                 !< SoilDyn data

   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None


   CHARACTER(*), PARAMETER                 :: RoutineName = 'WriteOutputToFile'

   ErrStat = ErrID_None
   ErrMsg  = ""

      ! Write time-series channel data

  !y_FAST%WriteThisStep = NeedWriteOutput(n_t_global, t_global, p_FAST)
   IF ( y_FAST%WriteThisStep )  THEN

         ! Generate glue-code output file
         CALL WrOutputLine(t_global, p_FAST, y_FAST, IfW%y%WriteOutput, ExtInfw%y%WriteOutput, &
                           ED%y, SED%y%WriteOutput, RD%y%WriteOutput, AD%y, ADsk%y%WriteOutput, SrvD%y, SeaSt%y%WriteOutput, &
                           HD%y, SD%y, ExtPtfm%y, MAPp%y%WriteOutput, &
                           FEAM%y%WriteOutput, MD%y%WriteOutput, Orca%y%WriteOutput, IceF%y%WriteOutput, &
                           IceD%y, SlD%y, BD%y, ErrStat, ErrMsg )
   ENDIF

      ! Write visualization data (and also note that we're ignoring any errors that occur doing so)
   IF ( p_FAST%WrVTK == VTK_Animate ) THEN
      IF ( MOD( n_t_global, p_FAST%n_VTKTime ) == 0 ) THEN
         call WriteVTK(t_global, p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, SeaSt, HD, SD, ExtPtfm, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
      END IF
   END IF


END SUBROUTINE WriteOutputToFile
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes the module output to the primary output file(s).
SUBROUTINE WrOutputLine( t, p_FAST, y_FAST, IfWOutput, ExtInfwOutput, y_ED, SEDOutput, RDOutput, y_AD, ADskOutput, y_SrvD, SeaStOutput, y_HD, y_SD, y_ExtPtfm,&
                        MAPOutput, FEAMOutput, MDOutput, OrcaOutput, IceFOutput, y_IceD, y_SlD, y_BD, ErrStat, ErrMsg)

   IMPLICIT                        NONE

      ! Passed variables
   REAL(DbKi), INTENT(IN)                  :: t                                  !< Current simulation time, in seconds
   TYPE(FAST_ParameterType), INTENT(IN)    :: p_FAST                             !< Glue-code simulation parameters
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST                             !< Glue-code simulation outputs


   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: IfWOutput(:)                       !< InflowWind WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: ExtInfwOutput(:)                   !< ExternalInflow WriteOutput values
   TYPE(ED_OutputType), ALLOCATABLE, INTENT(IN) :: y_ED(:)                       !< ElastoDyn output data (not allocated in a model without ElastoDyn)
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: SEDOutput(:)                       !< Simplified-ElastoDyn WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: RDOutput(:)                        !< RigidDyn WriteOutput values
   TYPE(AD_OutputType),      INTENT(IN)    :: y_AD                               !< AeroDyn outputs (WriteOutput values are subset of allocated Rotors)
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: ADskOutput(:)                      !< AeroDisk WriteOutput values
   TYPE(SrvD_OutputType),    INTENT(IN)    :: y_SrvD(:)                          !< ServoDyn output data
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: SeaStOutput(:)                     !< SeaState WriteOutput values
   TYPE(HydroDyn_OutputType), INTENT(IN)   :: y_HD(:)                            !< HydroDyn output data
   TYPE(SD_OutputType),      INTENT(IN)    :: y_SD(:)                            !< SubDyn output data
   TYPE(ExtPtfm_OutputType), INTENT(IN)    :: y_ExtPtfm(:)                       !< ExtPtfm_MCKF output data
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: MAPOutput(:)                       !< MAP WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: FEAMOutput(:)                      !< FEAMooring WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: MDOutput(:)                        !< MoorDyn WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: OrcaOutput(:)                      !< OrcaFlex interface WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: IceFOutput(:)                      !< IceFloe WriteOutput values
   TYPE(IceD_OutputType),    INTENT(IN)    :: y_IceD(:)                          !< IceDyn outputs (WriteOutput values are subset)
   TYPE(SlD_OutputType),     INTENT(IN)    :: y_SlD(:)                           !< SoilDyn output data
   TYPE(BD_OutputType),      INTENT(IN)    :: y_BD(:)                            !< BeamDyn outputs (WriteOutput values are subset)

   INTEGER(IntKi),           INTENT(OUT)   :: ErrStat                            !< Error status
   CHARACTER(*),             INTENT(OUT)   :: ErrMsg                             !< Error message

      ! Local variables.

   CHARACTER(200)                   :: Frmt                                      ! A string to hold a format specifier
   CHARACTER(p_FAST%TChanLen)       :: TmpStr                                    ! temporary string to print the time output as text

   REAL(ReKi)                       :: OutputAry(SIZE(y_FAST%ChannelNames)-1)

   ErrStat = ErrID_None
   ErrMsg  = ''

   CALL FillOutputAry(p_FAST, y_FAST, IfWOutput, ExtInfwOutput, y_ED, SEDOutput, RDOutput, y_AD, ADskOutput, y_SrvD, SeaStOutput, y_HD, y_SD, y_ExtPtfm, &
                      MAPOutput, FEAMOutput, MDOutput, OrcaOutput, IceFOutput, y_IceD, y_SlD, y_BD, OutputAry)

   IF (p_FAST%WrTxtOutFile) THEN

         ! Write one line of tabular output:
   !   Frmt = '(F8.3,'//TRIM(Num2LStr(p%NumOuts))//'(:,A,'//TRIM( p%OutFmt )//'))'
      Frmt = '"'//p_FAST%Delim//'"'//p_FAST%OutFmt      ! format for array elements from individual modules

            ! time
      WRITE( TmpStr, '('//trim(p_FAST%OutFmt_t)//')' ) t
      CALL WrFileNR( y_FAST%UnOu, TmpStr )

         ! write the individual module output (convert to SiKi if necessary, so that we don't need to print so many digits in the exponent)
      CALL WrNumAryFileNR ( y_FAST%UnOu, REAL(OutputAry,SiKi), Frmt, ErrStat, ErrMsg )
         !IF ( ErrStat >= AbortErrLev ) RETURN

         ! write a new line (advance to the next line)
      WRITE (y_FAST%UnOu,'()')

   END IF


   IF (p_FAST%WrBinOutFile) THEN

         ! Write data to array for binary output file

      IF ( y_FAST%n_Out == y_FAST%NOutSteps ) THEN
         ErrStat = ErrID_Warn
         ErrMsg = 'Not all data could be written to the binary output file.'
         !CALL ProgWarn( 'Not all data could be written to the binary output file.' )
         !this really would only happen if we have an error somewhere else, right?
         !otherwise, we could allocate a new, larger array and move existing data
      ELSE
         y_FAST%n_Out = y_FAST%n_Out + 1

            ! store time data
         IF ( y_FAST%n_Out == 1_IntKi .OR. p_FAST%WrBinMod == FileFmtID_WithTime ) THEN
            y_FAST%TimeData(y_FAST%n_Out) = t   ! Time associated with these outputs
         END IF

            ! store individual module data
         y_FAST%AllOutData(:, y_FAST%n_Out) = OutputAry

      END IF

   END IF

   RETURN
END SUBROUTINE WrOutputLine
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FillOutputAry for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level. (Called from Simulink interface.)
SUBROUTINE FillOutputAry_T(T, Outputs)

   TYPE(FAST_TurbineType),   INTENT(IN   ) :: T                          !< all data for one instance of a turbine
   REAL(ReKi),               INTENT(  OUT) :: Outputs(:)                       !< single array of output

   CALL FillOutputAry(T%p_FAST, T%y_FAST, &
                      T%IfW%y%WriteOutput, &
                      T%ExtInfw%y%WriteOutput, &
                      T%ED%y, &
                      T%SED%y%WriteOutput, &
                      T%RD%y%WriteOutput, &
                      T%AD%y, &
                      T%ADsk%y%WriteOutput, &
                      T%SrvD%y, &
                      T%SeaSt%y%WriteOutput, &
                      T%HD%y, &
                      T%SD%y, &
                      T%ExtPtfm%y, &
                      T%MAP%y%WriteOutput, &
                      T%FEAM%y%WriteOutput, &
                      T%MD%y%WriteOutput, &
                      T%Orca%y%WriteOutput, &
                      T%IceF%y%WriteOutput, &
                      T%IceD%y, &
                      T%SlD%y, &
                      T%BD%y, &
                      Outputs)

END SUBROUTINE FillOutputAry_T                        
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine concatenates all of the WriteOutput values from the module Output into one array to be written to the FAST
!! output file.
SUBROUTINE FillOutputAry(p_FAST, y_FAST, IfWOutput, ExtInfwOutput, y_ED, SEDOutput, RDOutput, y_AD, ADskOutput, y_SrvD, SeaStOutput, y_HD, y_SD, y_ExtPtfm, &
                        MAPOutput, FEAMOutput, MDOutput, OrcaOutput, IceFOutput, y_IceD, y_SlD, y_BD, OutputAry)

   TYPE(FAST_ParameterType), INTENT(IN)    :: p_FAST                             !< Glue-code simulation parameters
   TYPE(FAST_OutputFileType),INTENT(IN)    :: y_FAST                             !< Glue-code simulation outputs

   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: IfWOutput(:)                       !< InflowWind WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: ExtInfwOutput(:)                   !< ExternalInflow WriteOutput values
   TYPE(ED_OutputType), ALLOCATABLE, INTENT(IN) :: y_ED(:)                       !< ElastoDyn WriteOutput values (not allocated in a model without ElastoDyn)
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: SEDOutput(:)                       !< Simplified-ElastoDyn WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: RDOutput(:)                        !< RigidDyn WriteOutput values
   TYPE(AD_OutputType),      INTENT(IN)    :: y_AD                               !< AeroDyn outputs (WriteOutput values are subset of allocated Rotors)
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: ADskOutput(:)                      !< AeroDisk WriteOutput values
   TYPE(SrvD_OutputType),    INTENT(IN)    :: y_SrvD(:)                          !< ServoDyn output data
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: SeaStOutput(:)                     !< SeaState WriteOutput values
   TYPE(HydroDyn_OutputType), INTENT(IN)   :: y_HD(:)                            !< HydroDyn output data
   TYPE(SD_OutputType),      INTENT(IN)    :: y_SD(:)                            !< SubDyn output data
   TYPE(ExtPtfm_OutputType), INTENT(IN)    :: y_ExtPtfm(:)                       !< ExtPtfm_MCKF output data
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: MAPOutput(:)                       !< MAP WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: FEAMOutput(:)                      !< FEAMooring WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: MDOutput(:)                        !< MoorDyn WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: OrcaOutput(:)                      !< OrcaFlex interface WriteOutput values
   REAL(ReKi), ALLOCATABLE,  INTENT(IN)    :: IceFOutput(:)                      !< IceFloe WriteOutput values
   TYPE(IceD_OutputType),    INTENT(IN)    :: y_IceD(:)                          !< IceDyn outputs (WriteOutput values are subset)
   TYPE(SlD_OutputType),     INTENT(IN)    :: y_SlD(:)                           !< SoilDyn output data
   TYPE(BD_OutputType),      INTENT(IN)    :: y_BD(:)                            !< BeamDyn outputs (WriteOutput values are subset)

   REAL(ReKi),               INTENT(OUT)   :: OutputAry(:)                       !< single array of output

   INTEGER(IntKi)                          :: i                                  ! loop counter
   INTEGER(IntKi)                          :: IndexLast                           ! The index of the last row value to be written to AllOutData for this time step (column).
   INTEGER(IntKi)                          :: IndexNext                           ! The index of the next row value to be written to AllOutData for this time step (column).


            ! store individual module data into one array for output

      IndexLast = 0
      IndexNext = 1

      if (y_FAST%numOuts(Module_Glue) > 1) then ! if we output more than just the time channel....
         IndexLast = y_FAST%numOuts(Module_Glue) - 1
         OutputAry(IndexNext:IndexLast) = y_FAST%DriverWriteOutput(1:y_FAST%numOuts(Module_Glue)-1)
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_IfW) > 0) then
         IndexLast = IndexNext + size(IfWOutput) - 1
         OutputAry(IndexNext:IndexLast) = IfWOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_ExtInfw) > 0) then
         IndexLast = IndexNext + size(ExtInfwOutput) - 1
         OutputAry(IndexNext:IndexLast) = ExtInfwOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_ED) > 0 .and. allocated(y_ED)) then
         do i = 1, min(p_FAST%NRotors, size(y_ED))
            if (.not. allocated(y_ED(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_ED(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_ED(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_SED) > 0) then
         IndexLast = IndexNext + size(SEDOutput) - 1
         OutputAry(IndexNext:IndexLast) = SEDOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_RD) > 0) then
         IndexLast = IndexNext + size(RDOutput) - 1
         OutputAry(IndexNext:IndexLast) = RDOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_BD) > 0) then
         do i = 1, p_FAST%NumBD
            if (.not. allocated(y_BD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_BD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_BD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_AD) > 0) then
         do i = 1, size(y_AD%Rotors)
            if (.not. allocated(y_AD%Rotors(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_AD%Rotors(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_AD%Rotors(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_ADsk) > 0) then
         IndexLast = IndexNext + size(ADskOutput) - 1
         OutputAry(IndexNext:IndexLast) = ADskOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_SrvD) > 0) then
         do i = 1, p_FAST%NRotors
            if (.not. allocated(y_SrvD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_SrvD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_SrvD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_SeaSt) > 0) then
         IndexLast = IndexNext + size(SeaStOutput) - 1
         OutputAry(IndexNext:IndexLast) = SeaStOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_HD) > 0) then
         do i = 1, size(y_HD)
            if (.not. allocated(y_HD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_HD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_HD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_SD) > 0) then
         do i = 1, size(y_SD)
            if (.not. allocated(y_SD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_SD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_SD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if
         
      if (y_FAST%numOuts(Module_ExtPtfm) > 0) then
         do i = 1, size(y_ExtPtfm)
            if (.not. allocated(y_ExtPtfm(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_ExtPtfm(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_ExtPtfm(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_MAP) > 0) then
         IndexLast = IndexNext + size(MAPOutput) - 1
         OutputAry(IndexNext:IndexLast) = MAPOutput
         IndexNext = IndexLast + 1
      end if
      
      if (y_FAST%numOuts(Module_MD) > 0) then
         IndexLast = IndexNext + size(MDOutput) - 1
         OutputAry(IndexNext:IndexLast) = MDOutput
         IndexNext = IndexLast + 1
      end if
      
      if (y_FAST%numOuts(Module_FEAM) > 0) then
         IndexLast = IndexNext + size(FEAMOutput) - 1
         OutputAry(IndexNext:IndexLast) = FEAMOutput
         IndexNext = IndexLast + 1
      end if
      
      if (y_FAST%numOuts(Module_Orca) > 0) then
         IndexLast = IndexNext + size(OrcaOutput) - 1
         OutputAry(IndexNext:IndexLast) = OrcaOutput
         IndexNext = IndexLast + 1
      end if

      if (y_FAST%numOuts(Module_IceF) > 0) then
         IndexLast = IndexNext + size(IceFOutput) - 1
         OutputAry(IndexNext:IndexLast) = IceFOutput
         IndexNext = IndexLast + 1
      end if
      
      if (y_FAST%numOuts(Module_IceD) > 0) then
         do i = 1, p_FAST%numIceLegs
            if (.not. allocated(y_IceD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_IceD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_IceD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

      if (y_FAST%numOuts(Module_SlD) > 0) then
         do i = 1, size(y_SlD)
            if (.not. allocated(y_SlD(i)%WriteOutput)) cycle
            IndexLast = IndexNext + size(y_SlD(i)%WriteOutput) - 1
            OutputAry(IndexNext:IndexLast) = y_SlD(i)%WriteOutput
            IndexNext = IndexLast + 1
         end do
      end if

END SUBROUTINE FillOutputAry
!----------------------------------------------------------------------------------------------------------------------------------
SUBROUTINE WriteVTK(t_global, p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, SeaSt, HD, SD, ExtPtfm, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
   REAL(DbKi),               INTENT(IN   ) :: t_global            !< Current global time
   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST              !< Output variables for the glue code (only because we're updating VTK_LastWaveIndx)

   TYPE(ElastoDyn_Data),     INTENT(IN   ) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(IN   ) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(IN   ) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(IN   ) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(IN   ) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(IN   ) :: AD                  !< AeroDyn data
   TYPE(InflowWind_Data),    INTENT(IN   ) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(IN   ) :: ExtInfw             !< ExternalInflow data
   TYPE(SeaState_Data),      INTENT(IN   ) :: SeaSt               !< SeaState data
   TYPE(HydroDyn_Data),      INTENT(IN   ) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(IN   ) :: SD                  !< SubDyn data
   TYPE(ExtPtfm_Data),       INTENT(IN   ) :: ExtPtfm             !< ExtPtfm_MCKF data
   TYPE(MAP_Data),           INTENT(IN   ) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(IN   ) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(IN   ) :: MD                  !< MoorDyn data
   TYPE(OrcaFlex_Data),      INTENT(IN   ) :: Orca                !< OrcaFlex interface data
   TYPE(IceFloe_Data),       INTENT(IN   ) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(IN   ) :: IceD                !< All the IceDyn data used in time-step loop
   TYPE(SoilDyn_Data),       INTENT(IN   ) :: SlD                 !< SoilDyn data


   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMSg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'WriteVTK'


      IF ( p_FAST%VTK_Type == VTK_Surf ) THEN
         CALL WrVTK_Surfaces(t_global, p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, SeaSt, HD, SD, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
      ELSE IF ( p_FAST%VTK_Type == VTK_Basic ) THEN
         CALL WrVTK_BasicMeshes(p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, HD, SD, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
      ELSE IF ( p_FAST%VTK_Type == VTK_All ) THEN
         CALL WrVTK_AllMeshes(p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, HD, SD, ExtPtfm, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
      ELSE IF (p_FAST%VTK_Type==VTK_Old) THEN
         if (p_FAST%CompElast /= Module_SED) then     !FIXME: SED is not included in these routines!!!!
         CALL WriteInputMeshesToFile( ED%Input(1,:), AD%Input(1), SD%Input(1, 1), HD%Input(1, 1), MAPp%Input(1), BD%Input(1,:), TRIM(p_FAST%OutFileRoot)//'.InputMeshes.bin', ErrStat2, ErrMsg2)
         CALL WriteMotionMeshesToFile(t_global, ED%y, SD%Input(1, 1), SD%y(1), HD%Input(1, 1), MAPp%Input(1), BD%y, BD%Input(1,:), y_FAST%UnGra, ErrStat2, ErrMsg2, TRIM(p_FAST%OutFileRoot)//'.gra')
         endif
      END IF

     y_FAST%VTK_count = y_FAST%VTK_count + 1

END SUBROUTINE WriteVTK
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes all the committed meshes to VTK-formatted files. It doesn't bother with returning an error code.
SUBROUTINE WrVTK_AllMeshes(p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, HD, SD, ExtPtfm, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
   use FVW_IO, only: WrVTK_FVW

   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(IN   ) :: y_FAST              !< Output variables for the glue code

   TYPE(ElastoDyn_Data),     INTENT(IN   ) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(IN   ) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(IN   ) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(IN   ) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(IN   ) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(IN   ) :: AD                  !< AeroDyn data
   TYPE(InflowWind_Data),    INTENT(IN   ) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(IN   ) :: ExtInfw             !< ExternalInflow data
   TYPE(HydroDyn_Data),      INTENT(IN   ) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(IN   ) :: SD                  !< SubDyn data
   TYPE(ExtPtfm_Data),       INTENT(IN   ) :: ExtPtfm             !< ExtPtfm data
   TYPE(MAP_Data),           INTENT(IN   ) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(IN   ) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(IN   ) :: MD                  !< MoorDyn data
   TYPE(OrcaFlex_Data),      INTENT(IN   ) :: Orca                !< OrcaFlex interface data
   TYPE(IceFloe_Data),       INTENT(IN   ) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(IN   ) :: IceD                !< All the IceDyn data used in time-step loop
   TYPE(SoilDyn_Data),       INTENT(IN   ) :: SlD                 !< SoilDyn data

   INTEGER(IntKi)                          :: k, j, iRot, iBld

   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMSg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'WrVTK_AllMeshes'
   CHARACTER(10)                           :: Suffix, HDTag
   LOGICAL                                 :: WrEDMeshes          ! true if the tower, hub, nacelle, tail-fin and platform meshes of ElastoDyn are written

   ! I'm first going to just put all of the meshes that get mapped together, then decide if we're going to print/plot them all

   !  ElastoDyn
   ! Standard input format: these meshes are written only when the blades are in ElastoDyn, as before. Free-form input
   ! format: they are written for every ElastoDyn instance, whatever models its blades and whatever else is in the model
   ! (the model-wide CompElast names BeamDyn as soon as the model has a BeamDyn instance, a mast included).
   WrEDMeshes = .false.
   select case (p_FAST%InputFormat)
   case (InputFormat_Standard)
      WrEDMeshes = p_FAST%CompElast == Module_ED
   case (InputFormat_FreeForm)
      WrEDMeshes = .true.
   end select
   if (WrEDMeshes .and. allocated(ED%Input) .and. allocated(ED%y)) then   ! not allocated if this is written after an error in the input files
      
      ! %BladePtLoads used only when not BD (see below)
      do iRot = 1, p_FAST%NRotors

         Suffix = '_R'//Num2LStr(iRot)

         ! ElastoDyn Outputs (motion)
         call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%TowerLn2Mesh, trim(p_FAST%VTK_OutFileRoot)//'.ED_TowerLn2Mesh_motion'//Suffix, &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         do K = 1, size(ED%y(iRot)%BladeRootMotion)
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%BladeRootMotion(k), trim(p_FAST%VTK_OutFileRoot)//'.ED_BladeRootMotion'//Suffix, &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         end do

         !  ElastoDyn inputs (loads)
         call MeshWrVTK(p_FAST%TurbinePos, ED%Input(INPUT_CURR,iRot)%TowerPtLoads, trim(p_FAST%VTK_OutFileRoot)//'.ED_TowerPtLoads'//Suffix, &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%TowerLn2Mesh)
         call MeshWrVTK(p_FAST%TurbinePos, ED%Input(INPUT_CURR,iRot)%HubPtLoad, trim(p_FAST%VTK_OutFileRoot)//'.ED_Hub'//Suffix, &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%HubPtMotion)
         call MeshWrVTK(p_FAST%TurbinePos, ED%Input(INPUT_CURR,iRot)%NacelleLoads, trim(p_FAST%VTK_OutFileRoot)//'.ED_Nacelle'//Suffix ,&
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%NacelleMotion)
         call MeshWrVTK(p_FAST%TurbinePos, ED%Input(INPUT_CURR,iRot)%TFinCMLoads, trim(p_FAST%VTK_OutFileRoot)//'.ED_TailFin'//Suffix ,&
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%TFinCMMotion)
         call MeshWrVTK(p_FAST%TurbinePos, ED%Input(INPUT_CURR,iRot)%PlatformPtMesh, trim(p_FAST%VTK_OutFileRoot)//'.ED_PlatformPtMesh'//Suffix, &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%PlatformPtMesh)
      end do
   end if

   ! RigidDyn
   ! (in the free-form input format RigidDyn can be used next to ElastoDyn)
   if ((p_FAST%CompElast == Module_RD .or. FlexTopo_Count(p_FAST, Module_RD) > 0) .and. allocated(RD%Input)) then
      call MeshWrVTK(p_FAST%TurbinePos, RD%Input(INPUT_CURR)%BodyLoads, trim(p_FAST%VTK_OutFileRoot)//'.RD_Body', &
                     y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, RD%y%BodyMotion)
      do k = 1, size(RD%y%PortMotion)
         if (.not. RD%y%PortMotion(k)%Committed) cycle
         call MeshWrVTK(p_FAST%TurbinePos, RD%Input(INPUT_CURR)%PortLoads(k), trim(p_FAST%VTK_OutFileRoot)//'.RD_Port'//trim(Num2LStr(k)), &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, RD%y%PortMotion(k))
      end do
   end if

   ! BeamDyn: the meshes of each instance. A blade of a rotor has the rotor and blade number in its file names; any
   ! other instance (a mast or a sail, possible in the free-form input format) has 'X' and the instance number
   IF (allocated(BD%Input) .and. allocated(BD%y)) THEN

      ! BeamDyn inputs
      do k = 1, p_FAST%NumBD                                         ! BeamDyn instance number

         if (p_FAST%BDRotMap(k) > 0) then
            Suffix = '_R'//trim(Num2LStr(p_FAST%BDRotMap(k)))//"B"//Num2LStr(p_FAST%BDBldMap(k))    ! Mesh suffix with rotor and blade number
         else
            Suffix = '_X'//Num2LStr(k)                               ! Mesh suffix with instance number
         end if

         !call MeshWrVTK(p_FAST%TurbinePos, BD%Input(1,k)%RootMotion, trim(p_FAST%VTK_OutFileRoot)//'.BD_RootMotion'//trim(Num2LStr(k)), &
         !               y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         !call MeshWrVTK(p_FAST%TurbinePos, BD%Input(INPUT_CURR,k)%HubMotion, trim(p_FAST%VTK_OutFileRoot)//'.BD_HubMotion'//Suffix, &
         !               y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         if (p_FAST%BD_OutputSibling) then
            call MeshWrVTK(p_FAST%TurbinePos, BD%Input(1,k)%DistrLoad, trim(p_FAST%VTK_OutFileRoot)//'.BD_Blade'//Suffix, &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, BD%y(k)%BldMotion)
         else
            call MeshWrVTK(p_FAST%TurbinePos, BD%y(k)%BldMotion, trim(p_FAST%VTK_OutFileRoot)//'.BD_BldMotion'//Suffix, &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         end if
         ! if (allocated(MeshMapData%y_BD_BldMotion_4Loads)) then
         !    do K=1,NumBl
         !       call MeshWrVTK(p_FAST%TurbinePos, BD%Input(1,k)%DistrLoad, trim(p_FAST%VTK_OutFileRoot)//'.BD_DistrLoad'//trim(Num2LStr(k)), &
         !                      y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, MeshMapData%y_BD_BldMotion_4Loads(k) )
         !       ! skipping PointLoad
         !    end do
         ! else

         ! BeamDyn outputs
         call MeshWrVTK(p_FAST%TurbinePos, BD%y(k)%ReactionForce, &
                        trim(p_FAST%VTK_OutFileRoot)//'.BD_ReactionForce_RootMotion'//Suffix, &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, BD%Input(1,k)%RootMotion)
      end do
   END IF

   ! ElastoDyn blades: only a rotor whose blades are in ElastoDyn (not BeamDyn instances) has these meshes
   if (allocated(ED%Input) .and. allocated(ED%y)) then
      do iRot = 1, p_FAST%NRotors
         if (.not. allocated(ED%y(iRot)%BladeLn2Mesh)) cycle
         do iBld = 1, p_FAST%RotNumBld(iRot)

            Suffix = '_R'//trim(Num2LStr(iRot))//"B"//Num2LStr(iBld)    ! Mesh suffix with rotor and blade number

            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%BladeLn2Mesh(iBld), &
                           trim(p_FAST%VTK_OutFileRoot)//'.ED_BladeLn2Mesh_motion'//Suffix, &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)

            call MeshWrVTK(p_FAST%TurbinePos, ED%Input(1,iRot)%BladePtLoads(iBld), &
                           trim(p_FAST%VTK_OutFileRoot)//'.ED_BladePtLoads'//Suffix, &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ED%y(iRot)%BladeLn2Mesh(iBld))
         end do
      end do
   end if

   ! Simplified-ElastoDyn
   if (p_FAST%CompElast == Module_SED .and. allocated(SED%Input)) then
      call MeshWrVTK(p_FAST%TurbinePos, SED%y%PlatformPtMesh, trim(p_FAST%VTK_OutFileRoot)//'.SED_PlatformPtMesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      call MeshWrVTK(p_FAST%TurbinePos, SED%y%TowerLn2Mesh,   trim(p_FAST%VTK_OutFileRoot)//'.SED_TowerLn2Mesh',   y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      call MeshWrVTK(p_FAST%TurbinePos, SED%y%NacelleMotion,  trim(p_FAST%VTK_OutFileRoot)//'.SED_NacelleMotion',  y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      call MeshWrVTK(p_FAST%TurbinePos, SED%y%HubPtMotion,    trim(p_FAST%VTK_OutFileRoot)//'.SED_HubPtMotion',    y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      do iBld = 1, size(SED%y%BladeRootMotion)
         call MeshWrVTK(p_FAST%TurbinePos, SED%y%BladeRootMotion(iBld), &
                        trim(p_FAST%VTK_OutFileRoot)//'.SED_BladeRootMotion_B'//trim(Num2LStr(iBld)), &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      enddo
  END IF

   !  ServoDyn
   if (allocated(SrvD%Input)) then
      do iRot = 1, p_FAST%NRotors
         ! With several rotors, the rotor number is in the file name
         Suffix = ''
         if (p_FAST%NRotors > 1) Suffix = '_R'//Num2LStr(iRot)
         if (allocated(SrvD%Input(INPUT_CURR,iRot)%NStCMotionMesh)) then
            do j = 1, size(SrvD%Input(INPUT_CURR,iRot)%NStCMotionMesh)
               if ( SrvD%Input(INPUT_CURR,iRot)%NStCMotionMesh(j)%Committed ) then
                  call MeshWrVTK(p_FAST%TurbinePos, SrvD%y(iRot)%NStCLoadMesh(j), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.SrvD_NStC'//trim(num2lstr(j))//trim(Suffix), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SrvD%Input(INPUT_CURR,iRot)%NStCMotionMesh(j) )
               end if
            end do
         end if
         if (allocated(SrvD%Input(INPUT_CURR,iRot)%TStCMotionMesh)) then
            do j = 1, size(SrvD%Input(INPUT_CURR,iRot)%TStCMotionMesh)
               if ( SrvD%Input(INPUT_CURR,iRot)%TStCMotionMesh(j)%Committed ) then
                  call MeshWrVTK(p_FAST%TurbinePos, SrvD%y(iRot)%TStCLoadMesh(j), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.SrvD_TStC'//trim(num2lstr(j))//trim(Suffix), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                                 SrvD%Input(INPUT_CURR,iRot)%TStCMotionMesh(j) )
               end if
            end do
         end if
         if (allocated(SrvD%Input(INPUT_CURR,iRot)%BStCMotionMesh)) then
            do j = 1, size(SrvD%Input(INPUT_CURR,iRot)%BStCMotionMesh,2)
               DO iBld = 1, size(SrvD%Input(INPUT_CURR,iRot)%BStCMotionMesh,1)
                  call MeshWrVTK(p_FAST%TurbinePos, SrvD%y(iRot)%BStCLoadMesh(iBld,j), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.SrvD_BStC'//trim(num2lstr(j))//'B'//trim(num2lstr(iBld))//trim(Suffix), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                                 SrvD%Input(INPUT_CURR,iRot)%BStCMotionMesh(iBld,j) )
               end do
            end do
         end if
         if (allocated(SrvD%Input(INPUT_CURR,iRot)%SStCMotionMesh)) then
            do j = 1, size(SrvD%Input(INPUT_CURR,iRot)%SStCMotionMesh)
               if ( SrvD%Input(INPUT_CURR,iRot)%SStCMotionMesh(j)%Committed ) then
                  call MeshWrVTK(p_FAST%TurbinePos, SrvD%y(iRot)%SStCLoadMesh(j), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.SrvD_SStC'//trim(num2lstr(j))//trim(Suffix), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                                 SrvD%Input(INPUT_CURR,iRot)%SStCMotionMesh(j) )
               end if
            end do
         end if
      end do
   end if


   !  AeroDyn
   IF ( p_FAST%CompAero == Module_AD .and. allocated(AD%Input)) then

      if (allocated(AD%Input(INPUT_CURR)%rotors) .and. allocated(AD%y%rotors)) then

         ! Loop through the rotors of AeroDyn (in the free-form input format their number can differ from p_FAST%NRotors)
         do iRot = 1, size(AD%y%rotors)

            ! With several rotors, the rotor number is in the name of the tower file
            Suffix = ''
            if (size(AD%y%rotors) > 1) Suffix = '_R'//Num2LStr(iRot)
            call MeshWrVTK(p_FAST%TurbinePos, AD%y%rotors(iRot)%TowerLoad, &
                           trim(p_FAST%VTK_OutFileRoot)//'.AD_Tower'//trim(Suffix), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                           AD%Input(INPUT_CURR)%rotors(iRot)%TowerMotion )

            if (allocated(AD%Input(INPUT_CURR)%rotors(iRot)%BladeRootMotion)) then
               do iBld = 1, size(AD%Input(INPUT_CURR)%rotors(iRot)%BladeRootMotion)
                  call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%BladeRootMotion(iBld), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.AD_BladeRootMotion_R'//trim(Num2LStr(iRot))//"B"//Num2LStr(iBld), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)

                  ! call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion(K), trim(p_FAST%VTK_OutFileRoot)//'.AD_BladeMotion'//trim(num2lstr(k)), &
                  !                y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
               end do
            end if

            call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%HubMotion, &
                           trim(p_FAST%VTK_OutFileRoot)//'.AD_HubMotion_R'//Num2LStr(iRot), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)

            ! call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%TowerMotion, trim(p_FAST%VTK_OutFileRoot)//'.AD_TowerMotion', &
            !                y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )

            IF (allocated(AD%y%rotors(iRot)%BladeLoad)) then
               do iBld = 1, size(AD%y%rotors(iRot)%BladeLoad)
                  call MeshWrVTK(p_FAST%TurbinePos, AD%y%rotors(iRot)%BladeLoad(iBld), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.AD_Blade_R'//trim(Num2LStr(iRot))//"B"//Num2LStr(iBld), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                                 AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion(iBld))
               end do
            end if
         end do

         ! General support structure (GS): a single shared structure across all rotors, so
         ! write at most one copy (no rotor suffix) to avoid duplicates in multirotor cases.
         ! Prefer the rotor with a committed GSLoad (GSAero on => drag vectors), else fall
         ! back to a committed GSMotion (influence-only, points).
         j = 0
         do iRot = 1, size(AD%y%rotors)
            if (AD%y%rotors(iRot)%GSLoad%Committed) then
               j = iRot
               exit
            end if
         end do
         if (j>0) then
            call MeshWrVTK(p_FAST%TurbinePos, AD%y%rotors(j)%GSLoad, &
                           trim(p_FAST%VTK_OutFileRoot)//'.AD_GS', &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, &
                           AD%Input(INPUT_CURR)%rotors(j)%GSMotion )
         else
            do iRot = 1, size(AD%y%rotors)
               if (AD%Input(INPUT_CURR)%rotors(iRot)%GSMotion%Committed) then
                  call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%GSMotion, &
                                 trim(p_FAST%VTK_OutFileRoot)//'.AD_GS', &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
                  exit
               end if
            end do
         end if
      end if

      ! FVW submodule of AD15
      if (allocated(AD%m%FVW_u)) then
         if (allocated(AD%m%FVW_u(INPUT_CURR)%WingsMesh)) then
            ! The wings are numbered over the blades of all rotors; each wing is written with the blade it stands for
            do iRot = 1, size(AD%Input(1)%rotors)
               do iBld = 1, size(AD%Input(1)%rotors(iRot)%BladeMotion)
                  k = AD%p%FVW%Bld2Wings(iRot, iBld)
                  call MeshWrVTK(p_FAST%TurbinePos, AD%m%FVW_u(INPUT_CURR)%WingsMesh(k), &
                                 trim(p_FAST%VTK_OutFileRoot)//'.FVW_WingsMesh'//trim(num2lstr(k)), &
                                 y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, AD%Input(1)%rotors(iRot)%BladeMotion(iBld))
               end do
            end do
            ! Free wake
            call WrVTK_FVW(AD%p%FVW, AD%x(STATE_CURR)%FVW, AD%z(STATE_CURR)%FVW, AD%m%FVW, &
                           trim(p_FAST%VTK_OutFileRoot)//'.FVW', &
                           y_FAST%VTK_count, p_FAST%VTK_tWidth, bladeFrame=.FALSE.)  ! bladeFrame==.FALSE. to output in global coords
         end if
      end if
   end if

   ! AeroDisk
   ! FIXME: add visualization for AeroDisk
      
   ! HydroDyn
   IF ( p_FAST%CompHydro == Module_HD .and. allocated(HD%Input)) THEN
      DO k = 1, size(HD%y)     ! with several instances the instance number follows "HD" in the file names
         HDTag = 'HD'
         if (size(HD%y) > 1) HDTag = 'HD'//trim(num2lstr(k))
         call MeshWrVTK(p_FAST%TurbinePos, HD%Input(1, k)%PRPMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_PRP', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         call MeshWrVTK(p_FAST%TurbinePos, HD%y(k)%WamitMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_WAMIT', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%Input(1, k)%WAMITMesh )
         call MeshWrVTK(p_FAST%TurbinePos, HD%y(k)%Morison%Mesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_MorisonPt', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%Input(1, k)%Morison%Mesh )
         if (HD%y(k)%Morison%VisMesh%Committed) then
            call MeshWrVTK(p_FAST%TurbinePos, HD%y(k)%Morison%VisMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_Morison', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%Input(1, k)%Morison%Mesh )
         endif
      END DO
   END IF

   ! SubDyn
   IF ( (p_FAST%CompSub == Module_SD .or. FlexTopo_Count(p_FAST, Module_SD) > 0) .and. allocated(SD%Input)) THEN
      DO k = 1, size(SD%y)     ! with several instances the instance number follows "SD" in the file names
         Suffix = 'SD'
         if (size(SD%y) > 1) Suffix = 'SD'//trim(num2lstr(k))
         !call MeshWrVTK(p_FAST%TurbinePos, SD%Input(1)%TPMesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_TPMesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         call MeshWrVTK(p_FAST%TurbinePos, SD%Input(1, k)%LMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(Suffix)//'_LMesh_y2Mesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SD%y(k)%y2Mesh )
         call MeshWrVTK(p_FAST%TurbinePos, SD%Input(1, k)%LMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(Suffix)//'_LMesh_y3Mesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SD%y(k)%y3Mesh )
         DO j = 1,size(SD%y(k)%y1Mesh)
            call MeshWrVTK(p_FAST%TurbinePos, SD%y(k)%y1Mesh(j), trim(p_FAST%VTK_OutFileRoot)//'.'//trim(Suffix)//'_y1Mesh_TPMesh'//trim(num2lstr(j)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SD%Input(1, k)%TPMesh(j) )
         END DO
         !call MeshWrVTK(p_FAST%TurbinePos, SD%y%y3Mesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_y3Mesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      END DO
   END IF

   ! ExtPtfm
   IF ( (p_FAST%CompSub == Module_ExtPtfm .or. FlexTopo_Count(p_FAST, Module_ExtPtfm) > 0) .and. allocated(ExtPtfm%Input)) THEN
      DO k = 1, size(ExtPtfm%y)     ! with several instances the instance number follows "ExtPtfm" in the file names
         Suffix = 'ExtPtfm'
         if (size(ExtPtfm%y) > 1) Suffix = 'ExtPtfm'//trim(num2lstr(k))
         call MeshWrVTK(p_FAST%TurbinePos, ExtPtfm%y(k)%PtfmMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(Suffix), y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, ExtPtfm%Input(1, k)%PtfmMesh )
      END DO
   END IF

   ! MAP
   IF ( p_FAST%CompMooring == Module_MAP ) THEN
      if (allocated(MAPp%Input)) then
         call MeshWrVTK(p_FAST%TurbinePos, MAPp%y%PtFairleadLoad, trim(p_FAST%VTK_OutFileRoot)//'.MAP_PtFairlead', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, MAPp%Input(1)%PtFairDisplacement )
         !call MeshWrVTK(p_FAST%TurbinePos, MAPp%Input(1)%PtFairDisplacement, trim(p_FAST%VTK_OutFileRoot)//'.MAP_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      end if

   ! MoorDyn
   ELSEIF ( p_FAST%CompMooring == Module_MD ) THEN
      if (allocated(MD%Input) .and. allocated(MD%y%CoupledLoads)) then
         ! One mesh for each port; with several ports, the port number is in the file name
         do k = 1, size(MD%y%CoupledLoads)
            if (.not. MD%y%CoupledLoads(k)%Committed) cycle
            Suffix = ''
            if (size(MD%y%CoupledLoads) > 1) Suffix = '_Port'//Num2LStr(k)
            call MeshWrVTK(p_FAST%TurbinePos, MD%y%CoupledLoads(k), trim(p_FAST%VTK_OutFileRoot)//'.MD_PtFairlead'//trim(Suffix), y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, MD%Input(1)%CoupledKinematics(k) )
         end do
         !call MeshWrVTK(p_FAST%TurbinePos, MD%Input(1)%CoupledKinematics, trim(p_FAST%VTK_OutFileRoot)//'.MD_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      end if
      if (allocated(MD%y%VisLinesMesh)) then
         do j=1,size(MD%y%VisLinesMesh)
            if (MD%y%VisLinesMesh(j)%Committed) then
               call MeshWrVTK(p_FAST%TurbinePos, MD%y%VisLinesMesh(j), trim(p_FAST%VTK_OutFileRoot)//'.MD_Line'//trim(Num2LStr(j)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth )
            endif
         enddo
      endif
      if (allocated(MD%y%VisRodsMesh)) then
         do j=1,size(MD%y%VisRodsMesh)
            if (MD%y%VisRodsMesh(j)%Committed) then
               call MeshWrVTK(p_FAST%TurbinePos, MD%y%VisRodsMesh(j), trim(p_FAST%VTK_OutFileRoot)//'.MD_Rod'//trim(Num2LStr(j)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth )
            endif
         enddo
      endif

   ! FEAMooring
   ELSEIF ( p_FAST%CompMooring == Module_FEAM ) THEN
      if (allocated(FEAM%Input)) then
         call MeshWrVTK(p_FAST%TurbinePos, FEAM%y%PtFairleadLoad, trim(p_FAST%VTK_OutFileRoot)//'.FEAM_PtFairlead', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, FEAM%Input(1)%PtFairleadDisplacement )
         !call MeshWrVTK(p_FAST%TurbinePos, FEAM%Input(1)%PtFairleadDisplacement, trim(p_FAST%VTK_OutFileRoot)//'.FEAM_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      end if

   ! Orca
   ELSEIF ( p_FAST%CompMooring == Module_Orca ) THEN
      if (allocated(Orca%Input)) then
         call MeshWrVTK(p_FAST%TurbinePos, Orca%y%PtfmMesh, trim(p_FAST%VTK_OutFileRoot)//'.Orca_PtfmMesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Orca%Input(1)%PtfmMesh )
         !call MeshWrVTK(p_FAST%TurbinePos, Orca%Input(1)%PtfmMesh, trim(p_FAST%VTK_OutFileRoot)//'.Orca_PtfmMesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      end if
   END IF

   ! IceFloe
   IF ( p_FAST%CompIce == Module_IceF ) THEN
      if (allocated(IceF%Input)) then
         call MeshWrVTK(p_FAST%TurbinePos, IceF%y%iceMesh, trim(p_FAST%VTK_OutFileRoot)//'.IceF_iceMesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, IceF%Input(1)%iceMesh )
         !call MeshWrVTK(p_FAST%TurbinePos, IceF%Input(1)%iceMesh, trim(p_FAST%VTK_OutFileRoot)//'.IceF_iceMesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      end if

   ! IceDyn
   ELSEIF ( p_FAST%CompIce == Module_IceD ) THEN
      if (allocated(IceD%Input) .and. allocated(IceD%y)) then

         DO k = 1,p_FAST%numIceLegs
            call MeshWrVTK(p_FAST%TurbinePos, IceD%y(k)%PointMesh, trim(p_FAST%VTK_OutFileRoot)//'.IceD_PointMesh'//trim(num2lstr(k)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, IceD%Input(1,k)%PointMesh )
            !call MeshWrVTK(p_FAST%TurbinePos, IceD%Input(1,k)%PointMesh, trim(p_FAST%VTK_OutFileRoot)//'.IceD_PointMesh_motion'//trim(num2lstr(k)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
         END DO
      end if

   END IF

   ! SoilDyn
   IF ( p_FAST%CompSoil == Module_SlD .and. allocated(SlD%Input)) THEN
      DO k = 1, size(SlD%y)     ! with several instances the instance number follows "SlD" in the file names
         if (.not. SlD%y(k)%SoilMesh%Committed) cycle
         Suffix = 'SlD'
         if (size(SlD%y) > 1) Suffix = 'SlD'//trim(num2lstr(k))
         call MeshWrVTK(p_FAST%TurbinePos, SlD%y(k)%SoilMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(Suffix)//'_y_SoilMesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SlD%Input(1, k)%SoilMesh )
         ! call MeshWrVTK(p_FAST%TurbinePos, SlD%Input(1)%SoilMesh, trim(p_FAST%VTK_OutFileRoot)//'.SlD_u_SoilMesh', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, SlD%y%SoilMesh )
      END DO
   END IF

END SUBROUTINE WrVTK_AllMeshes
!----------------------------------------------------------------------------------------------------------------------------------
!> True if AeroDyn has a rotor on a rotor of the model (an ElastoDyn instance), so that its blades are shown by AeroDyn meshes.
!! Standard input format: AeroDyn has a rotor for each rotor. Free-form input format: an AeroDyn rotor is connected to the hub.
LOGICAL FUNCTION FAST_RotorHasAD(p_FAST, iRot) RESULT(HasAD)
   TYPE(FAST_ParameterType), INTENT(IN) :: p_FAST   !< Parameters for the glue code
   INTEGER(IntKi),           INTENT(IN) :: iRot     !< Rotor number
   INTEGER(IntKi)                       :: i, iSrc, iDst
   HasAD = .false.
   if (p_FAST%CompAero /= Module_AD) return
   select case (p_FAST%InputFormat)
   case (InputFormat_Standard)
      HasAD = .true.
   case (InputFormat_FreeForm)
      ! a connection from the Hub port of this ElastoDyn instance to the Hub port of an AeroDyn rotor
      if (.not. allocated(p_FAST%FlexConn)) return
      do i = 1, size(p_FAST%FlexConn)
         iSrc = p_FAST%FlexConn(i)%SrcInst
         iDst = p_FAST%FlexConn(i)%DstInst
         if (p_FAST%FlexInst(iSrc)%ModID /= Module_ED .or. p_FAST%FlexInst(iSrc)%Ins /= iRot) cycle
         if (p_FAST%FlexInst(iDst)%ModID /= Module_AD) cycle
         if (TRIM(p_FAST%FlexConn(i)%SrcPort) /= 'HUB' .or. TRIM(p_FAST%FlexConn(i)%DstPort) /= 'HUB') cycle
         if (TRIM(p_FAST%FlexConn(i)%Kind) == 'LOAD') cycle
         HasAD = .true.
         return
      end do
   end select
END FUNCTION FAST_RotorHasAD
!----------------------------------------------------------------------------------------------------------------------------------
!> BeamDyn instance that models blade iBld of rotor iRot (an ElastoDyn instance); zero if that blade is not a BeamDyn instance.
!! A BeamDyn instance that is not a blade of a rotor (free-form input format: a mast, a clamped beam) belongs to no rotor.
INTEGER(IntKi) FUNCTION FAST_BDOfBlade(p_FAST, iRot, iBld) RESULT(iBD)
   TYPE(FAST_ParameterType), INTENT(IN) :: p_FAST   !< Parameters for the glue code
   INTEGER(IntKi),           INTENT(IN) :: iRot     !< Rotor number
   INTEGER(IntKi),           INTENT(IN) :: iBld     !< Blade number in the rotor
   INTEGER(IntKi)                       :: k
   iBD = 0
   if (.not. allocated(p_FAST%BDRotMap) .or. .not. allocated(p_FAST%BDBldMap)) return
   do k = 1, min(size(p_FAST%BDRotMap), size(p_FAST%BDBldMap))
      if (p_FAST%BDRotMap(k) == iRot .and. p_FAST%BDBldMap(k) == iBld) then
         iBD = k
         return
      end if
   end do
END FUNCTION FAST_BDOfBlade
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes a minimal subset of meshes (enough to visualize the turbine) to VTK-formatted files. It doesn't bother with
!! returning an error code.
SUBROUTINE WrVTK_BasicMeshes(p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, HD, SD, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)

   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(IN   ) :: y_FAST              !< Output variables for the glue code

   TYPE(ElastoDyn_Data),     INTENT(IN   ) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(IN   ) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(IN   ) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(IN   ) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(IN   ) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(IN   ) :: AD                  !< AeroDyn data
   TYPE(InflowWind_Data),    INTENT(IN   ) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(IN   ) :: ExtInfw             !< ExternalInflow data
   TYPE(HydroDyn_Data),      INTENT(IN   ) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(IN   ) :: SD                  !< SubDyn data
   TYPE(MAP_Data),           INTENT(IN   ) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(IN   ) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(IN   ) :: MD                  !< MoorDyn data
   TYPE(OrcaFlex_Data),      INTENT(IN   ) :: Orca                !< OrcaFlex interface data
   TYPE(IceFloe_Data),       INTENT(IN   ) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(IN   ) :: IceD                !< All the IceDyn data used in time-step loop
   TYPE(SoilDyn_Data),       INTENT(IN   ) :: SlD                 !< SoilDyn data

   INTEGER(IntKi)                          :: i, j, k, iRot, iBld
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMSg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'WrVTK_BasicMeshes'
   CHARACTER(10)                           :: HDTag, Suffix
   LOGICAL                                 :: ADBlades            ! the blades are shown by the meshes of AeroDyn


   ! Blades. The blades of a rotor that AeroDyn models are shown by the meshes of AeroDyn; those of any other rotor by the
   ! meshes of BeamDyn or ElastoDyn
   ADBlades = p_FAST%CompAero == Module_AD .and. ALLOCATED(AD%Input)

   ! AeroDyn: each of its rotors, with its own number of blades
   IF ( ADBlades ) THEN  ! These meshes may have airfoil data associated with nodes...
      if (allocated(AD%Input(1)%rotors) .and. allocated(AD%y%rotors)) then
         do iRot = 1, size(AD%y%rotors)
            if (.not. allocated(AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion)) cycle
            do iBld = 1, size(AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion)
               call MeshWrVTK(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion(iBld), &
                              trim(p_FAST%VTK_OutFileRoot)//'.AD_Blade_R'//trim(num2lstr(iRot))//'B'//trim(num2lstr(iBld)), &
                              y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Sib=AD%y%rotors(iRot)%BladeLoad(iBld) )
            end do
         end do
      end if
   END IF

   ! BeamDyn: each instance. A blade of a rotor is written without AeroDyn only, with its rotor and blade number in the
   ! file name. Any other instance (a mast or a sail, possible in the free-form input format) is always written, with
   ! 'X' and its instance number in the file name
   IF ( ALLOCATED(BD%y) ) THEN
      do k = 1, p_FAST%NumBD
         if (p_FAST%BDRotMap(k) > 0) then
            if (ADBlades .and. FAST_RotorHasAD(p_FAST, p_FAST%BDRotMap(k))) cycle
            Suffix = '_R'//trim(num2lstr(p_FAST%BDRotMap(k)))//"B"//trim(num2lstr(p_FAST%BDBldMap(k)))
         else
            Suffix = '_X'//trim(num2lstr(k))
         end if
         call MeshWrVTK(p_FAST%TurbinePos, BD%y(k)%BldMotion, &
                        trim(p_FAST%VTK_OutFileRoot)//'.BD_BldMotion'//trim(Suffix), &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      end do
   END IF

   ! ElastoDyn, for a rotor without AeroDyn: only a rotor whose blades are in ElastoDyn (not BeamDyn instances) has these meshes
   IF ( ALLOCATED(ED%y) ) THEN
      do iRot = 1, p_FAST%NRotors
         if (ADBlades .and. FAST_RotorHasAD(p_FAST, iRot)) cycle
         if (.not. allocated(ED%y(iRot)%BladeLn2Mesh)) cycle
         do iBld = 1, p_FAST%RotNumBld(iRot)
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%BladeLn2Mesh(iBld), &
                           trim(p_FAST%VTK_OutFileRoot)//'.ED_BladeLn2Mesh_motion_R'//trim(num2lstr(iRot))//'B'//trim(num2lstr(iBld)), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         end do
      end do
   END IF

   if (p_FAST%CompElast == Module_SED) then
      if (allocated(SED%Input)) then
         ! Nacelle
         call MeshWrVTK(p_FAST%TurbinePos, SED%y%NacelleMotion, trim(p_FAST%VTK_OutFileRoot)//'.SED_NacelleMotion',  &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         ! Hub
         call MeshWrVTK(p_FAST%TurbinePos, SED%y%HubPtMotion,   trim(p_FAST%VTK_OutFileRoot)//'.SED_HubPtMotion',    &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         ! Tower motions
         call MeshWrVTK(p_FAST%TurbinePos, SED%y%TowerLn2Mesh,  trim(p_FAST%VTK_OutFileRoot)//'.SED_TowerLn2Mesh',   &
                        y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
      end if
   else
      if (allocated(ED%Input)) then
         do iRot = 1, p_FAST%NRotors
            ! Nacelle
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%NacelleMotion, trim(p_FAST%VTK_OutFileRoot)//'.ED_Nacelle_R'//Num2LStr(iRot), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Sib=ED%Input(INPUT_CURR,iRot)%NacelleLoads)
            ! TailFin
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%TFinCMMotion, trim(p_FAST%VTK_OutFileRoot)//'.ED_TailFin_R'//Num2LStr(iRot), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Sib=ED%Input(INPUT_CURR,iRot)%TFinCMLoads)
            ! Hub
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%HubPtMotion, trim(p_FAST%VTK_OutFileRoot)//'.ED_Hub_R'//Num2LStr(iRot), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Sib=ED%Input(INPUT_CURR,iRot)%HubPtLoad)
            ! Tower motions
            call MeshWrVTK(p_FAST%TurbinePos, ED%y(iRot)%TowerLn2Mesh, trim(p_FAST%VTK_OutFileRoot)//'.ED_TowerLn2Mesh_motion_R'//Num2LStr(iRot), &
                           y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth)
         end do
      end if
   endif

   ! RigidDyn bodies (RefPos points)
   if ((p_FAST%CompElast == Module_RD .or. FlexTopo_Count(p_FAST, Module_RD) > 0) .and. allocated(RD%Input)) then
      call MeshWrVTK(p_FAST%TurbinePos, RD%y%BodyMotion, trim(p_FAST%VTK_OutFileRoot)//'.RD_Body', &
                     y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, Sib=RD%Input(INPUT_CURR)%BodyLoads)
   end if
   ! ! Substructure
   ! call MeshWrVTK(p_FAST%TurbinePos, ED%y%PlatformPtMesh, trim(p_FAST%VTK_OutFileRoot)//'.ED_PlatformPtMesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   ! IF ( p_FAST%CompSub == Module_SD ) THEN
   !    call MeshWrVTK(p_FAST%TurbinePos, SD%Input(INPUT_CURR)%TPMesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_TPMesh_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   !    call MeshWrVTK(p_FAST%TurbinePos, SD%y%y2Mesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_y2Mesh_motion', y_FAST%VTK_count, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   !    call MeshWrVTK(p_FAST%TurbinePos, SD%y%y3Mesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_y3Mesh_motion', y_FAST%VTK_count, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   ! END IF

   IF ( p_FAST%CompHydro == Module_HD .and. ALLOCATED(HD%Input)) THEN
      DO k = 1, size(HD%y)     ! with several instances the instance number follows "HD" in the file names
         HDTag = 'HD'
         if (size(HD%y) > 1) HDTag = 'HD'//trim(num2lstr(k))
         call MeshWrVTK(p_FAST%TurbinePos, HD%Input(INPUT_CURR, k)%WAMITMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_WAMIT', y_FAST%VTK_count, &
                        p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%y(k)%WAMITMesh )
         call MeshWrVTK(p_FAST%TurbinePos, HD%Input(INPUT_CURR, k)%Morison%Mesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_MorisonPt', y_FAST%VTK_count, &
                        p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%y(k)%Morison%Mesh )
         if (HD%y(k)%Morison%VisMesh%Committed) then
            call MeshWrVTK(p_FAST%TurbinePos, HD%y(k)%Morison%VisMesh, trim(p_FAST%VTK_OutFileRoot)//'.'//trim(HDTag)//'_Morison', y_FAST%VTK_count, &
                        p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, HD%Input(INPUT_CURR, k)%Morison%Mesh )
         endif
      END DO
   END IF


   ! Mooring Lines?
   ! IF ( p_FAST%CompMooring == Module_MAP ) THEN
   !    call MeshWrVTK(p_FAST%TurbinePos, MAPp%Input(INPUT_CURR)%PtFairDisplacement, trim(p_FAST%VTK_OutFileRoot)//'.MAP_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   if ( p_FAST%CompMooring == Module_MD ) then
      !call MeshWrVTK(p_FAST%TurbinePos, MD%Input(INPUT_CURR)%CoupledKinematics, trim(p_FAST%VTK_OutFileRoot)//'.MD_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
      if (allocated(MD%y%VisLinesMesh)) then
         do j=1,size(MD%y%VisLinesMesh)
            if (MD%y%VisLinesMesh(j)%Committed) then
               call MeshWrVTK(p_FAST%TurbinePos, MD%y%VisLinesMesh(j), trim(p_FAST%VTK_OutFileRoot)//'.MD_Line'//trim(Num2LStr(j)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth )
            endif
         enddo
      endif
      if (allocated(MD%y%VisRodsMesh)) then
         do j=1,size(MD%y%VisRodsMesh)
            if (MD%y%VisRodsMesh(j)%Committed) then
               call MeshWrVTK(p_FAST%TurbinePos, MD%y%VisRodsMesh(j), trim(p_FAST%VTK_OutFileRoot)//'.MD_Rod'//trim(Num2LStr(j)), y_FAST%VTK_count, p_FAST%VTK_fields, ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth )
            endif
         enddo
      endif
   endif
   ! ELSEIF ( p_FAST%CompMooring == Module_FEAM ) THEN
   !    call MeshWrVTK(p_FAST%TurbinePos, FEAM%Input(1)%PtFairleadDisplacement, trim(p_FAST%VTK_OutFileRoot)//'FEAM_PtFair_motion', y_FAST%VTK_count, p_FAST%VTK_fields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth )
   ! END IF

! SoilDyn
!   IF ( p_FAST%CompSub == Module_SlD ) THEN
!     call MeshWrVTK(p_FAST%TurbinePos, SlD%Input(1)%SoilMesh, trim(p_FAST%OutFileRoot)//'.SlD_uSoilMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
!      call MeshWrVTK(p_FAST%TurbinePos, SlD%y%SoilMesh, trim(p_FAST%OutFileRoot)//'.SlD_ySoilMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
!   END IF


END SUBROUTINE WrVTK_BasicMeshes 
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes a minimal subset of meshes with surfaces to VTK-formatted files. It doesn't bother with
!! returning an error code.
SUBROUTINE WrVTK_Surfaces(t_global, p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, SeaSt, HD, SD, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
   use FVW_IO, only: WrVTK_FVW

   REAL(DbKi),               INTENT(IN   ) :: t_global            !< Current global time
   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST              !< Output variables for the glue code (only because we're updating VTK_LastWaveIndx)

   TYPE(ElastoDyn_Data),     INTENT(IN   ) :: ED                  !< ElastoDyn data
   TYPE(SED_Data),           INTENT(IN   ) :: SED                 !< Simplified-ElastoDyn data
   TYPE(RigidDyn_Data),      INTENT(IN   ) :: RD                 !< RigidDyn data
   TYPE(BeamDyn_Data),       INTENT(IN   ) :: BD                  !< BeamDyn data
   TYPE(ServoDyn_Data),      INTENT(IN   ) :: SrvD                !< ServoDyn data
   TYPE(AeroDyn_Data),       INTENT(IN   ) :: AD                  !< AeroDyn data
   TYPE(InflowWind_Data),    INTENT(IN   ) :: IfW                 !< InflowWind data
   TYPE(ExternalInflow_Data),INTENT(IN   ) :: ExtInfw             !< ExternalInflow data
   TYPE(SeaState_Data),      INTENT(IN   ) :: SeaSt               !< SeaState data
   TYPE(HydroDyn_Data),      INTENT(IN   ) :: HD                  !< HydroDyn data
   TYPE(SubDyn_Data),        INTENT(IN   ) :: SD                  !< SubDyn data
   TYPE(MAP_Data),           INTENT(IN   ) :: MAPp                !< MAP data
   TYPE(FEAMooring_Data),    INTENT(IN   ) :: FEAM                !< FEAMooring data
   TYPE(MoorDyn_Data),       INTENT(IN   ) :: MD                  !< MoorDyn data
   TYPE(OrcaFlex_Data),      INTENT(IN   ) :: Orca                !< OrcaFlex interface data
   TYPE(IceFloe_Data),       INTENT(IN   ) :: IceF                !< IceFloe data
   TYPE(IceDyn_Data),        INTENT(IN   ) :: IceD                !< All the IceDyn data used in time-step loop
   TYPE(SoilDyn_Data),       INTENT(IN   ) :: SlD                 !< SoilDyn data


   logical, parameter                      :: OutputFields = .FALSE. ! due to confusion about what fields mean on a surface, we are going to just output the basic meshes if people ask for fields
   INTEGER(IntKi)                          :: iRot, iBld, iBD, L
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMSg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'WrVTK_Surfaces'
   CHARACTER(10)                           :: HDTag

   ! Ground (written at initialization)

   ! Wave elevation
   if (allocated(p_FAST%VTK_Surface%WaveElevVisGrid)) call WrVTK_WaveElevVisGrid(t_global, p_FAST, y_FAST, SeaSt)

   if (allocated(ED%Input)) then
      do iRot = 1, p_FAST%NRotors
         ! Nacelle
         call MeshWrVTK_PointSurface (p_FAST%TurbinePos, ED%y(iRot)%NacelleMotion, trim(p_FAST%VTK_OutFileRoot)//'.NacelleSurface'//Num2LStr(iRot), &
                                    y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , verts = p_FAST%VTK_Surface%NacelleBox, Sib=ED%Input(INPUT_CURR,iRot)%NacelleLoads )
         
         ! TailFin TODO TailFin
         !call MeshWrVTK_PointSurface (p_FAST%TurbinePos, ED%y(iRot)%TFinCMMotion, trim(p_FAST%VTK_OutFileRoot)//'.TailFinSurface'//Num2LStr(iRot), &
         !                             y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , verts = p_FAST%VTK_Surface%TFinBox, Sib=ED%Input(INPUT_CURR,iRot)%TFinCMLoads )

         ! Hub
         call MeshWrVTK_PointSurface(p_FAST%TurbinePos, ED%y(iRot)%HubPtMotion, trim(p_FAST%VTK_OutFileRoot)//'.HubSurface'//Num2LStr(iRot), &
                                     y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , &
                                     NumSegments=p_FAST%VTK_Surface%NumSectors, radius=p_FAST%VTK_Surface%HubRad, Sib=ED%Input(INPUT_CURR,iRot)%HubPtLoad )

         ! Tower motions
         call MeshWrVTK_Ln2Surface(p_FAST%TurbinePos, ED%y(iRot)%TowerLn2Mesh, trim(p_FAST%VTK_OutFileRoot)//'.TowerSurface'//Num2LStr(iRot), &
                                   y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, p_FAST%VTK_Surface%NumSectors, p_FAST%VTK_Surface%TowerRad )
      end do
   end if

   ! Blades
   IF (p_FAST%CompAero == Module_AD .and. allocated(AD%Input)) THEN  ! These meshes may have airfoil data associated with nodes...
      if (allocated(AD%Input(INPUT_CURR)%rotors) .and. allocated(AD%y%rotors)) then
         do iRot = 1, p_Fast%NRotors
            do iBld = 1, p_FAST%RotNumBld(iRot)
               call MeshWrVTK_Ln2Surface(p_FAST%TurbinePos, AD%Input(INPUT_CURR)%rotors(iRot)%BladeMotion(iBld), trim(p_FAST%VTK_OutFileRoot)//'.Blade_R'//trim(num2lstr(iRot))//'B'//trim(num2lstr(iBld))//'Surface', &
                                         y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , verts=p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords, &
                                         Sib=AD%y%rotors(iRot)%BladeLoad(iBld))
            end do
         end do
      end if
   ELSE IF ( (p_FAST%CompElast == Module_BD .or. p_FAST%CompElast == Module_ED) .and. allocated(ED%y) ) THEN
      ! Each blade is written from the module that models it: the BeamDyn instance on that blade root, or ElastoDyn. The
      ! model-wide switch CompElast does not say which, since BeamDyn instances need not be blades (a mast, a clamped beam)
      ! and the rotors of a model can differ. The blade shapes are prepared from the first rotor only, so a blade whose
      ! mesh does not have the node count of its shape is left out.
      do iRot = 1, p_FAST%NRotors
         do iBld = 1, p_FAST%RotNumBld(iRot)
            if (iBld > size(p_FAST%VTK_Surface%BladeShape)) cycle
            if (.not. allocated(p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords)) cycle
            iBD = FAST_BDOfBlade(p_FAST, iRot, iBld)
            if (iBD > 0) then
               if (.not. allocated(BD%y)) cycle
               if (size(p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords, 3) /= BD%y(iBD)%BldMotion%NNodes) cycle
               call MeshWrVTK_Ln2Surface (p_FAST%TurbinePos, BD%y(iBD)%BldMotion, trim(p_FAST%VTK_OutFileRoot)//'.Blade_R'//trim(num2lstr(iRot))//'B'//trim(num2lstr(iBld))//'Surface', &
                                          y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , verts=p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords )
            else
               if (.not. allocated(ED%y(iRot)%BladeLn2Mesh)) cycle
               if (iBld > size(ED%y(iRot)%BladeLn2Mesh)) cycle
               if (size(p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords, 3) /= ED%y(iRot)%BladeLn2Mesh(iBld)%NNodes) cycle
               call MeshWrVTK_Ln2Surface (p_FAST%TurbinePos, ED%y(iRot)%BladeLn2Mesh(iBld), trim(p_FAST%VTK_OutFileRoot)//'.ED'//trim(Num2LStr(iRot))//'Blade'//trim(num2lstr(iBld))//'Surface', &
                                          y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth , verts=p_FAST%VTK_Surface%BladeShape(iBld)%AirfoilCoords )
            end if
         end do
      end do
   ! ELSE IF ( p_FAST%CompElast == Module_SED ) THEN   ! No surface info from SED
   END IF

   ! Free wake
   if (allocated(AD%m%FVW_u)) then
      if (allocated(AD%m%FVW_u(1)%WingsMesh)) then
         call WrVTK_FVW(AD%p%FVW, AD%x(1)%FVW, AD%z(1)%FVW, AD%m%FVW, trim(p_FAST%VTK_OutFileRoot)//'.FVW', y_FAST%VTK_count, p_FAST%VTK_tWidth, bladeFrame=.FALSE.)  ! bladeFrame==.FALSE. to output in global coords
      end if
   end if

   ! Platform
   ! call MeshWrVTK_PointSurface (p_FAST%TurbinePos, ED%y%PlatformPtMesh, trim(p_FAST%VTK_OutFileRoot)//'.PlatformSurface', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, Radius = p_FAST%VTK_Surface%GroundRad )


   ! Substructure
   !   call MeshWrVTK(p_FAST%TurbinePos, ED%y%PlatformPtMesh, trim(p_FAST%VTK_OutFileRoot)//'.ED_PlatformPtMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
   !   IF ( p_FAST%CompSub == Module_SD ) THEN
   !     call MeshWrVTK(p_FAST%TurbinePos, SD%Input(1)%TPMesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_TPMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
   !      call MeshWrVTK(p_FAST%TurbinePos, SD%y%y2Mesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_y2Mesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
   !      call MeshWrVTK(p_FAST%TurbinePos, SD%y%y3Mesh, trim(p_FAST%VTK_OutFileRoot)//'.SD_y3Mesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
   !   END IF

! SoilDyn
!   IF ( p_FAST%CompSub == Module_SlD ) THEN
!     call MeshWrVTK(p_FAST%TurbinePos, SlD%Input(1)%SoilMesh, trim(p_FAST%OutFileRoot)//'.SlD_uSoilMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
!      call MeshWrVTK(p_FAST%TurbinePos, SlD%y%SoilMesh, trim(p_FAST%OutFileRoot)//'.SlD_ySoilMesh_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
!   END IF

   ! HydroDyn
   if (allocated(HD%y) .and. allocated(p_FAST%VTK_Surface%MorisonVisRad)) then
      DO L = 1, size(HD%y)     ! with several instances the instance number follows "MorisonSurface" in the file names
         IF ( .not. HD%y(L)%Morison%VisMesh%Committed ) cycle
         HDTag = ''
         if (size(HD%y) > 1) HDTag = num2lstr(L)
         call MeshWrVTK_Ln2Surface(p_FAST%TurbinePos, HD%y(L)%Morison%VisMesh, trim(p_FAST%VTK_OutFileRoot)//'.MorisonSurface'//trim(HDTag), &
                                   y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2, p_FAST%VTK_tWidth, p_FAST%VTK_Surface%NumSectors, &
                                   p_FAST%VTK_Surface%MorisonVisRad(1:HD%y(L)%Morison%VisMesh%Nnodes, L))
      END DO
   end if


   ! Mooring Lines?
   !   IF ( p_FAST%CompMooring == Module_MAP ) THEN
   !      call MeshWrVTK(p_FAST%TurbinePos, MAPp%Input(1)%PtFairDisplacement, trim(p_FAST%VTK_OutFileRoot)//'.MAP_PtFair_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
   if ( p_FAST%CompMooring == Module_MD ) THEN
      !call MeshWrVTK(p_FAST%TurbinePos, MD%Input(1)%CoupledKinematics, trim(p_FAST%VTK_OutFileRoot)//'.MD_PtFair_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2 )
      if (allocated(MD%y%VisLinesMesh)) then
         do L = 1,size(MD%y%VisLinesMesh)
            if (MD%y%VisLinesMesh(L)%Committed) then  ! No orientation data, so surface representation not possible
               call MeshWrVTK(p_FAST%TurbinePos, MD%y%VisLinesMesh(L), trim(p_FAST%VTK_OutFileRoot)//'.MD_Line'//trim(Num2LStr(L)), y_FAST%VTK_count, p_FAST%VTK_fields, &
                     ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth )
            endif
         enddo
      endif
      if (allocated(MD%y%VisRodsMesh)) then
         do L = 1, size(MD%y%VisRodsMesh)
            if (MD%y%VisRodsMesh(L)%Committed) then  ! No orientation data, so surface representation not possible
               call MeshWrVTK_Ln2Surface(p_FAST%TurbinePos, MD%y%VisRodsMesh(L), trim(p_FAST%VTK_OutFileRoot)//'.MD_Rod'//trim(Num2LStr(L))//'Surface', y_FAST%VTK_count, p_FAST%VTK_fields, &
                     ErrSTat2, ErrMsg2, p_FAST%VTK_tWidth, NumSegments=p_FAST%VTK_Surface%NumSectors, Radius=MD%p%VisRodsDiam(L)%Diam )
            endif
         enddo
      endif
   endif
   ! ELSEIF ( p_FAST%CompMooring == Module_FEAM ) THEN
   !    call MeshWrVTK(p_FAST%TurbinePos, FEAM%Input(1)%PtFairleadDisplacement, trim(p_FAST%VTK_OutFileRoot)//'FEAM_PtFair_motion', y_FAST%VTK_count, OutputFields, ErrStat2, ErrMsg2   )
   ! END IF

   if (p_FAST%VTK_fields) then
      call WrVTK_BasicMeshes(p_FAST, y_FAST, ED, SED, RD, BD, AD, IfW, ExtInfw, HD, SD, SrvD, MAPp, FEAM, MD, Orca, IceF, IceD, SlD)
   end if

END SUBROUTINE WrVTK_Surfaces
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine writes the wave elevation data for a given time step
SUBROUTINE WrVTK_WaveElevVisGrid(t_global, p_FAST, y_FAST, SeaSt)

   REAL(DbKi),               INTENT(IN   ) :: t_global            !< Current global time
   TYPE(FAST_ParameterType), INTENT(IN   ) :: p_FAST              !< Parameters for the glue code
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST              !< Output variables for the glue code

   TYPE(SeaState_Data),      INTENT(IN   ) :: SeaSt               !< SeaState data

   ! local variables
   INTEGER(IntKi)                        :: Un                    ! fortran unit number
   INTEGER(IntKi)                        :: n, iy, ix             ! loop counters
   REAL(SiKi)                            :: t
   CHARACTER(1024)                       :: FileName
   INTEGER(IntKi)                        :: NumberOfPoints
   INTEGER(IntKi), parameter             :: NumberOfLines = 0
   INTEGER(IntKi)                        :: NumberOfPolys
   CHARACTER(1024)                       :: Tstr
   INTEGER(IntKi)                        :: ErrStat2
   CHARACTER(ErrMsgLen)                  :: ErrMsg2
   CHARACTER(*),PARAMETER                :: RoutineName = 'WrVTK_WaveElevVisGrid'


   NumberOfPoints = p_FAST%VTK_surface%NWaveElevPts(1) * p_FAST%VTK_surface%NWaveElevPts(2)
      ! I'm going to make triangles for now. we should probably just make this a structured file at some point
   NumberOfPolys  = ( p_FAST%VTK_surface%NWaveElevPts(1) - 1 ) * &
                    ( p_FAST%VTK_surface%NWaveElevPts(2) - 1 ) * 2

   !.................................................................
   ! write the data that potentially changes each time step:
   !.................................................................
   ! construct the string for the zero-padded VTK write-out step
   write(Tstr, '(i' // trim(Num2LStr(p_FAST%VTK_tWidth)) //'.'// trim(Num2LStr(p_FAST%VTK_tWidth)) // ')') y_FAST%VTK_count

   ! PolyData (.vtp) - Serial vtkPolyData (unstructured) file
   FileName = TRIM(p_FAST%VTK_OutFileRoot)//'.WaveSurface.'//TRIM(Tstr)//'.vtp'

   call WrVTK_header( FileName, NumberOfPoints, NumberOfLines, NumberOfPolys, Un, ErrStat2, ErrMsg2 )
      if (ErrStat2 >= AbortErrLev) return

! points (nodes, augmented with NumSegments):
   WRITE(Un,'(A)')         '      <Points>'
   WRITE(Un,'(A)')         '        <DataArray type="Float32" NumberOfComponents="3" format="ascii">'

   ! I'm not going to interpolate in time; I'm just going to get the index of the closest wave time value
   t = REAL(t_global,SiKi)
   call GetWaveElevIndx( t, SeaSt%p%WaveField%WaveTime, y_FAST%VTK_LastWaveIndx )

   do ix=1,p_FAST%VTK_surface%NWaveElevPts(1)
      do iy=1,p_FAST%VTK_surface%NWaveElevPts(2)
         WRITE(Un,VTK_AryFmt) p_FAST%VTK_surface%WaveElevVisX(ix), p_FAST%VTK_surface%WaveElevVisY(iy), p_FAST%VTK_surface%WaveElevVisGrid(y_FAST%VTK_LastWaveIndx,ix,iy)
      end do
   end do

   WRITE(Un,'(A)')         '        </DataArray>'
   WRITE(Un,'(A)')         '      </Points>'


   WRITE(Un,'(A)')         '      <Polys>'
   WRITE(Un,'(A)')         '        <DataArray type="Int32" Name="connectivity" format="ascii">'

   do ix=1,p_FAST%VTK_surface%NWaveElevPts(1)-1
      do iy=1,p_FAST%VTK_surface%NWaveElevPts(2)-1
         n = p_FAST%VTK_surface%NWaveElevPts(2)*(ix-1)+iy - 1 ! points start at 0

         WRITE(Un,'(3(i7))') n,   n+1,                                    n+p_FAST%VTK_surface%NWaveElevPts(2)
         WRITE(Un,'(3(i7))') n+1, n+1+p_FAST%VTK_surface%NWaveElevPts(2), n+p_FAST%VTK_surface%NWaveElevPts(2)

      end do
   end do
   WRITE(Un,'(A)')         '        </DataArray>'

   WRITE(Un,'(A)')         '        <DataArray type="Int32" Name="offsets" format="ascii">'
   do n=1,NumberOfPolys
      WRITE(Un,'(i7)') 3*n
   end do
   WRITE(Un,'(A)')         '        </DataArray>'
   WRITE(Un,'(A)')         '      </Polys>'

   call WrVTK_footer( Un )

END SUBROUTINE WrVTK_WaveElevVisGrid
!----------------------------------------------------------------------------------------------------------------------------------
!> This function returns the index, Ind, of the XAry closest to XValIn, where XAry is assumed to be periodic. It starts
!! searching at the value of Ind from a previous step.
SUBROUTINE GetWaveElevIndx( XValIn, XAry, Ind )

      ! Argument declarations.

   INTEGER, INTENT(INOUT)       :: Ind                ! Initial and final index into the arrays.

   REAL(SiKi), INTENT(IN)       :: XAry    (:)        !< Array of X values to be interpolated.
   REAL(SiKi), INTENT(IN)       :: XValIn             !< X value to be found


   INTEGER                      :: AryLen             ! Length of the arrays.
   REAL(SiKi)                   :: XVal               !< X to be found (wrapped/periodic)


   AryLen = size(XAry)

      ! Wrap XValIn into the range XAry(1) to XAry(AryLen)
   XVal = MOD(XValIn, XAry(AryLen))



        ! Let's check the limits first.

   IF ( XVal <= XAry(1) )  THEN
      Ind = 1
      RETURN
   ELSE IF ( XVal >= XAry(AryLen) )  THEN
      Ind = AryLen
      RETURN
   ELSE
      ! Set the Ind to the first index if we are at the beginning of XAry
      IF ( XVal <= XAry(2) )  THEN
         Ind = 1
      END IF
   END IF


     ! Let's interpolate!

   Ind = MAX( MIN( Ind, AryLen-1 ), 1 )

   DO

      IF ( XVal < XAry(Ind) )  THEN

         Ind = Ind - 1

      ELSE IF ( XVal >= XAry(Ind+1) )  THEN

         Ind = Ind + 1

      ELSE

         ! XAry(Ind) <= XVal < XAry(Ind+1)
         ! this would make it the "closest" node, but I'm not going to worry about that for visualization purposes
         !if ( XVal > (XAry(Ind+1) + XAry(Ind))/2.0_SiKi ) Ind = Ind + 1

         RETURN

      END IF

   END DO

   RETURN
END SUBROUTINE GetWaveElevIndx
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes Input Mesh information to a binary file (for debugging). It both opens and closes the file.
SUBROUTINE WriteInputMeshesToFile(u_ED, u_AD, u_SD, u_HD, u_MAP, u_BD, FileName, ErrStat, ErrMsg)
   TYPE(ED_InputType),        INTENT(IN)  :: u_ED(:)        !< ElastoDyn inputs
   TYPE(AD_InputType),        INTENT(IN)  :: u_AD           !< AeroDyn inputs
   TYPE(SD_InputType),        INTENT(IN)  :: u_SD           !< SubDyn inputs
   TYPE(HydroDyn_InputType),  INTENT(IN)  :: u_HD           !< HydroDyn inputs
   TYPE(MAP_InputType),       INTENT(IN)  :: u_MAP          !< MAP inputs
   TYPE(BD_InputType),        INTENT(IN)  :: u_BD(:)        !< BeamDyn inputs
   CHARACTER(*),              INTENT(IN)  :: FileName       !< Name of file to write this information to
   INTEGER(IntKi),            INTENT(OUT) :: ErrStat        !< Error status of the operation
   CHARACTER(*),              INTENT(OUT) :: ErrMsg         !< Error message if ErrStat /= ErrID_None

   INTEGER(IntKi)           :: unOut
   INTEGER(IntKi)           :: J_local, K_local
   INTEGER(B4Ki), PARAMETER :: File_ID = 3
   INTEGER(B4Ki)            :: NumBl

      ! Open the binary output file:
   unOut=-1
   !$OMP critical(fileopen_critical)
   CALL GetNewUnit( unOut, ErrStat, ErrMsg )
   CALL OpenBOutFile ( unOut, TRIM(FileName), ErrStat, ErrMsg )
   !$OMP end critical(fileopen_critical)
      IF (ErrStat /= ErrID_None) RETURN

   ! note that I'm not doing anything with the errors here, so it won't tell
   ! you there was a problem writing the data unless it was the last call.

      ! Add a file identification number (in case we ever have to change this):
   WRITE( unOut, IOSTAT=ErrStat )   File_ID

   do J_local = 1,size(u_ED)
      ! Add how many blade meshes there are:
      NumBl =  SIZE(u_ED(J_local)%BladePtLoads,1)   ! Note that NumBl is B4Ki
      WRITE( unOut, IOSTAT=ErrStat )   NumBl

      ! Add all of the input meshes:
      DO K_local = 1,NumBl
         CALL MeshWrBin( unOut, u_ED(J_local)%BladePtLoads(K_local), ErrStat, ErrMsg )
      END DO
      CALL MeshWrBin( unOut, u_ED(J_local)%TowerPtLoads,            ErrStat, ErrMsg )
      CALL MeshWrBin( unOut, u_ED(J_local)%PlatformPtMesh,          ErrStat, ErrMsg )
   end do
   do J_local = 1,size(u_SD%TPMesh)
      CALL MeshWrBin( unOut, u_SD%TPMesh(J_local),         ErrStat, ErrMsg )
   end do
   CALL MeshWrBin( unOut, u_SD%LMesh,                   ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_HD%Morison%Mesh,            ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_HD%WAMITMesh,               ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_MAP%PtFairDisplacement,     ErrStat, ErrMsg )
      ! Add how many BD blade meshes there are:
!FIXME: if u_BD is not allocated, size could return garbage here!!!!
   NumBl =  SIZE(u_BD,1)   ! Note that NumBl is B4Ki
   WRITE( unOut, IOSTAT=ErrStat )   NumBl

   DO K_local = 1,NumBl
      CALL MeshWrBin( unOut, u_BD(K_local)%RootMotion, ErrStat, ErrMsg )
      CALL MeshWrBin( unOut, u_BD(K_local)%DistrLoad, ErrStat, ErrMsg )
   END DO

      ! Add how many AD blade meshes there are:
   NumBl =  SIZE(u_AD%rotors(1)%BladeMotion,1)   ! Note that NumBl is B4Ki
   WRITE( unOut, IOSTAT=ErrStat )   NumBl

   DO K_local = 1,NumBl
      CALL MeshWrBin( unOut, u_AD%rotors(1)%BladeMotion(k_local), ErrStat, ErrMsg )
   END DO

      ! Close the file
   CLOSE(unOut)

END SUBROUTINE WriteInputMeshesToFile
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine writes motion mesh data to a binary file (for rudimentary visualization and debugging). If unOut < 0, a new file
!! will be opened for writing (FileName). It is up to the caller of this routine to close the file.
SUBROUTINE WriteMotionMeshesToFile(time, y_ED, u_SD, y_SD, u_HD, u_MAP, y_BD, u_BD, UnOut, ErrStat, ErrMsg, FileName)
   REAL(DbKi),                 INTENT(IN)    :: time           !< current simulation time
   TYPE(ED_OutputType),        INTENT(IN)    :: y_ED(:)        !< ElastoDyn outputs
   TYPE(SD_InputType),         INTENT(IN)    :: u_SD           !< SubDyn inputs
   TYPE(SD_OutputType),        INTENT(IN)    :: y_SD           !< SubDyn outputs
   TYPE(HydroDyn_InputType),   INTENT(IN)    :: u_HD           !< HydroDyn inputs
   TYPE(MAP_InputType),        INTENT(IN)    :: u_MAP          !< MAP inputs
   TYPE(BD_OutputType),        INTENT(IN)    :: y_BD(:)        !< BeamDyn outputs
   TYPE(BD_InputType),         INTENT(IN)    :: u_BD(:)        !< BeamDyn inputs
   INTEGER(IntKi) ,            INTENT(INOUT) :: unOut          !< Unit number to write where this info should be written. If unOut < 0, a new file will be opened and the opened unit number will be returned.
   CHARACTER(*),               INTENT(IN)    :: FileName       !< If unOut < 0, FileName will be opened for writing this mesh information.

   INTEGER(IntKi), INTENT(OUT)               :: ErrStat        !< Error status of the operation
   CHARACTER(*)  , INTENT(OUT)               :: ErrMsg         !< Error message if ErrStat /= ErrID_None


   REAL(R8Ki)               :: t

   INTEGER(IntKi)           :: J_local, K_local
   INTEGER(B4Ki), PARAMETER :: File_ID = 101
   INTEGER(B4Ki)            :: NumBl

   t = time  ! convert to 8-bytes if necessary (DbKi might not be R8Ki)

   ! note that I'm not doing anything with the errors here, so it won't tell
   ! you there was a problem writing the data unless it was the last call.


      ! Open the binary output file and write a header:
   if (unOut<0) then
      !$OMP critical(fileopen_critical)
      CALL GetNewUnit( unOut, ErrStat, ErrMsg )

      CALL OpenBOutFile ( unOut, TRIM(FileName), ErrStat, ErrMsg )
      !$OMP end critical(fileopen_critical)
         IF (ErrStat /= ErrID_None) RETURN

         ! Add a file identification number (in case we ever have to change this):
      WRITE( unOut, IOSTAT=ErrStat )   File_ID

         ! Add how many blade meshes there are:
      do J_local = 1,size(y_ED)
         NumBl =  SIZE(y_ED(J_local)%BladeLn2Mesh,1)   ! Note that NumBl is B4Ki
         WRITE( unOut, IOSTAT=ErrStat )   NumBl
      end do
!FIXME: if y_BD is not allocated, size could return garbage here!!!!
      NumBl =  SIZE(y_BD,1)   ! Note that NumBl is B4Ki
      WRITE( unOut, IOSTAT=ErrStat )   NumBl
   end if

   WRITE( unOut, IOSTAT=ErrStat ) t

      ! Add all of the meshes with motions:
   do J_local = 1,size(y_ED)
      DO K_local = 1,SIZE(y_ED(J_local)%BladeLn2Mesh,1)
         CALL MeshWrBin( unOut, y_ED(J_local)%BladeLn2Mesh(K_local), ErrStat, ErrMsg )
      END DO
      CALL MeshWrBin( unOut, y_ED(J_local)%TowerLn2Mesh,            ErrStat, ErrMsg )
      CALL MeshWrBin( unOut, y_ED(J_local)%PlatformPtMesh,          ErrStat, ErrMsg )
   end do
   do J_local = 1,size(u_SD%TPMesh)
      CALL MeshWrBin( unOut, u_SD%TPMesh(J_local),         ErrStat, ErrMsg )
   end do
   CALL MeshWrBin( unOut, y_SD%y2Mesh,                  ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, y_SD%y3Mesh,                  ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_HD%Morison%Mesh,            ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_HD%WAMITMesh,               ErrStat, ErrMsg )
   CALL MeshWrBin( unOut, u_MAP%PtFairDisplacement,     ErrStat, ErrMsg )
   DO K_local = 1,SIZE(y_BD,1)
      CALL MeshWrBin( unOut, u_BD(K_local)%RootMotion, ErrStat, ErrMsg )
      CALL MeshWrBin( unOut, y_BD(K_local)%BldMotion,  ErrStat, ErrMsg )
   END DO

   !
   !   ! Close the file
   !CLOSE(unOut)
   !
END SUBROUTINE WriteMotionMeshesToFile
!----------------------------------------------------------------------------------------------------------------------------------


!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! Linerization routines
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!> Routine that calls FAST_Linearize_T for an array of Turbine data structures if the linearization flag is set for each individual turbine.
SUBROUTINE FAST_Linearize_Tary(t_initial, n_t_global, Turbine, ErrStat, ErrMsg)

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial simulation time (almost always 0)
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< integer time step
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine(:)          !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

      ! local variables
   INTEGER(IntKi)                          :: i_turb, NumTurbines
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_Linearize_Tary'


   NumTurbines = SIZE(Turbine)
   ErrStat = ErrID_None
   ErrMsg  = ""

   DO i_turb = 1,NumTurbines

      CALL FAST_Linearize_T(t_initial, n_t_global, Turbine(i_turb), ErrStat2, ErrMsg2 )
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         IF (ErrStat >= AbortErrLev) RETURN

   END DO


END SUBROUTINE FAST_Linearize_Tary
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that performs lineaization at an operating point for a turbine. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
SUBROUTINE FAST_Linearize_T(t_initial, n_t_global, Turbine, ErrStat, ErrMsg)

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial simulation time (almost always 0)
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< integer time step
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_Linearize_T'
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   REAL(DbKi)                              :: t_global            ! current simulation time
   REAL(DbKi)                              :: next_lin_time       ! next simulation time where linearization analysis should be performed
   INTEGER(IntKi)                          :: iLinTime            ! loop counter
   INTEGER(IntKi)                          :: i                   ! loop counter


   ErrStat = ErrID_None
   ErrMsg  = ""

   ! Skip function if not performing linearization
   if (.not. Turbine%p_FAST%Linearize) return

   ! Calculate current time
   t_global = t_initial + n_t_global*Turbine%p_FAST%dt

   ! If linearization times specified directly (not using CalcSteady)
   if (.not. Turbine%p_FAST%CalcSteady) then

      if (Turbine%m_Glue%Lin%TimeIndex <= Turbine%p_FAST%NLinTimes) then  !bjj: maybe this logic should go in FAST_Linearize_OP???

         ! Get next linearization time
         next_lin_time = Turbine%m_FAST%Lin%LinTimes(Turbine%m_Glue%Lin%TimeIndex)

         ! If current time is greater than or very close to next linearization time
         if ((t_global > next_lin_time) .or. EqualRealNos(t_global,next_lin_time)) then

            ! Perform linearization
            call ModGlue_Linearize_OP(Turbine%p_Glue, Turbine%m_Glue, Turbine%y_Glue, &
                                      Turbine%p_FAST, Turbine%m_FAST, Turbine%y_FAST, t_global, Turbine, ErrStat2, ErrMsg2)
               call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
               if (ErrStat >= AbortErrLev) return

            ! If VTK flag is for modeshapes and all of the times have been linearizaed
            if ((Turbine%p_FAST%WrVTK == VTK_ModeShapes) .and. &
                (Turbine%m_Glue%Lin%TimeIndex > Turbine%p_FAST%NLinTimes)) then
               ! we are creating a checkpoint file for each turbine, so setting NumTurbines=1 in the file
               CALL FAST_CreateCheckpoint_T(t_initial, Turbine%p_FAST%n_TMax_m1+1, 1, Turbine, TRIM(Turbine%p_FAST%OutFileRoot)//'.ModeShapeVTK', ErrStat2, ErrMsg2 )
               CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            end if

         end if

      end if

   else ! CalcSteady

      t_global = t_initial + n_t_global * Turbine%p_FAST%DT

      ! Perform steady state calculation
      call ModGlue_CalcSteady(n_t_global, t_global, Turbine%p_Glue, Turbine%m_Glue, Turbine%y_Glue, &
                              Turbine%p_FAST, Turbine%m_FAST, Turbine, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

      ! Save this for use elsewhere in the code
      Turbine%m_FAST%Lin%FoundSteady = Turbine%m_Glue%CS%FoundSteady

      ! If steady state was found
      if (Turbine%m_Glue%CS%FoundSteady) then

         ! If linearization was forced, only linearize at first time
         if (Turbine%m_Glue%CS%ForceLin) then
            Turbine%p_FAST%NLinTimes = 1
         endif

         ! Loop through linearization times
         do iLinTime = 1, Turbine%p_FAST%NLinTimes

            ! Set global time to saved linearization time
            t_global = Turbine%y_Glue%Lin%Times(iLinTime)

            ! Restore operating point so linearization can be performed
            call ModGlue_RestoreOperatingPoint(Turbine%p_Glue, Turbine%m_Glue, iLinTime, Turbine, ErrStat2, ErrMsg2)
               CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
               IF (ErrStat >= AbortErrLev) RETURN

            ! Calculate outputs using restored operating points
            do i = 1, size(Turbine%m_Glue%ModData)
               call FAST_CalcOutput(Turbine%m_Glue%ModData(i), Turbine%m_Glue%Mappings, &
                                    t_global, INPUT_CURR, STATE_CURR, Turbine, ErrStat2, ErrMsg2)
               call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
               if (ErrStat >= AbortErrLev) return
            end do
            ! call CalcOutputs_And_SolveForInputs(Turbine%p_Glue%TC, Turbine%m_Glue%TC, &
            !                                     Turbine%m_Glue%ModData, Turbine%m_Glue%Mappings, &
            !                                     t_global, INPUT_CURR, STATE_CURR, Turbine, ErrStat2, ErrMsg2)
            !    call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            !    if (ErrStat >= AbortErrLev) return

            ! Linearize at operating points
            call ModGlue_Linearize_OP(Turbine%p_Glue, Turbine%m_Glue, Turbine%y_Glue, &
               Turbine%p_FAST, Turbine%m_FAST, Turbine%y_FAST, t_global, Turbine, ErrStat2, ErrMsg2)
               call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
               if (ErrStat >= AbortErrLev) return

         end do

         ! If mode shape VTKs were requested, write checkpoint file
         if (Turbine%p_FAST%WrVTK == VTK_ModeShapes) then
            ! we are creating a checkpoint file for each turbine, so setting NumTurbines=1 in the file
            CALL FAST_CreateCheckpoint_T(t_initial, Turbine%p_FAST%n_TMax_m1+1, 1, Turbine, TRIM(Turbine%p_FAST%OutFileRoot)//'.ModeShapeVTK', ErrStat2, ErrMsg2)
            CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         end if

         ! If linearization was forced, display message
         if (Turbine%m_Glue%CS%ForceLin) then
            ErrStat2 = ErrID_Warn
            ErrMsg2  = 'Linearization was forced at simulation end. The linearized model may not be sufficiently representative of the solution in steady state.'
            CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         endif

      end if

   end if

END SUBROUTINE FAST_Linearize_T
!----------------------------------------------------------------------------------------------------------------------------------

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! PROGRAM EXIT ROUTINES
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!> Routine that calls ExitThisProgram for one instance of a Turbine data structure. This is a separate subroutine so that the FAST
!! driver programs do not need to change or operate on the individual module level.
!! This routine should be called from glue code only (e.g., FAST_Prog.f90). It should not be called in any of these driver routines.
SUBROUTINE ExitThisProgram_T( Turbine, ErrLevel_in, StopTheProgram, ErrLocMsg, SkipRunTimeMsg )

   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< Data for one turbine instance
   INTEGER(IntKi),           INTENT(IN)    :: ErrLevel_in         !< Error level when Error == .TRUE. (required when Error is .TRUE.)
   LOGICAL,                  INTENT(IN)    :: StopTheProgram      !< flag indicating if the program should end (false if there are more turbines to end)
   CHARACTER(*), OPTIONAL,   INTENT(IN)    :: ErrLocMsg           !< an optional message describing the location of the error
   LOGICAL,      OPTIONAL,   INTENT(IN)    :: SkipRunTimeMsg      !< an optional message describing run-time stats

   CHARACTER(*), PARAMETER                 :: RoutineName = 'ExitThisProgram'
   INTEGER(IntKi)                          :: ErrStat
   CHARACTER(ErrMsgLen)                    :: ErrMsg
   INTEGER(IntKi)                          :: UnSum
   INTEGER(IntKi)                          :: ErrorLevel
   LOGICAL                                 :: PrintRunTimes
   CHARACTER(1224)                         :: SimMsg              ! optional message to print about where the error took place in the simulation
   INTEGER(IntKi)                          :: StrtTime(8)
   REAL(ReKi)                              :: UsrTime1
   INTEGER(IntKi)                          :: SimStrtTime(8)
   REAL(ReKi)                              :: UsrTime2
   REAL(DbKi)                              :: t_global
   CHARACTER(4)                            :: TDesc

   ! Store incomming error level
   ErrorLevel = ErrLevel_in

   ! Set flag to print runtimes depending on argument
   if (present(SkipRunTimeMsg)) then
      PrintRunTimes = .not. SkipRunTimeMsg
   else
      PrintRunTimes = .true.
   end if

   ! Print runtime if write status flag is set
   PrintRunTimes = PrintRunTimes .and. Turbine%p_FAST%WrSttsTime

   ! Save some data before destorying TurbineType
   unSum = Turbine%y_FAST%UnSum
   StrtTime = Turbine%m_FAST%StrtTime
   UsrTime1 = Turbine%m_FAST%UsrTime1
   SimStrtTime = Turbine%m_FAST%SimStrtTime
   UsrTime2 = Turbine%m_FAST%UsrTime2
   t_global = Turbine%m_FAST%t_global
   TDesc = Turbine%p_FAST%TDesc

   ! for debugging, let's output the meshes and all of their fields
   ! (only if every module instance was initialized: after an error during the initialization of the modules, the meshes
   ! of the instances that were not reached do not exist, and writing them would hide the error under a second failure)
   IF ((ErrorLevel >= AbortErrLev) .and. &
       (Turbine%p_FAST%WrVTK > VTK_None) .and. &
       (Turbine%m_FAST%ModulesInitialized) .and. &
       (.not. Turbine%m_FAST%Lin%FoundSteady)) THEN
      Turbine%p_FAST%VTK_OutFileRoot = trim(Turbine%p_FAST%VTK_OutFileRoot)//'.DebugError'
      Turbine%p_FAST%VTK_fields = .true.
      CALL WrVTK_AllMeshes(Turbine%p_FAST, Turbine%y_FAST, Turbine%ED, &
                           Turbine%SED, Turbine%RD, Turbine%BD, Turbine%AD, Turbine%IfW, Turbine%ExtInfw, &
                           Turbine%HD, Turbine%SD, Turbine%ExtPtfm, Turbine%SrvD, Turbine%MAP, &
                           Turbine%FEAM, Turbine%MD, Turbine%Orca, Turbine%IceF, Turbine%IceD, Turbine%SlD)
   end if

   ! If we are doing AeroMaps, there is leftover data in AD15 parameters
   if (Turbine%p_FAST%CompAeroMaps) then
      if (associated(Turbine%AD%p%FlowField))  deallocate(Turbine%AD%p%FlowField)
   endif

   ! End all modules
   if (allocated(Turbine%m_Glue%ModData)) then
      CALL FAST_ModEnd(Turbine%m_Glue%ModData, Turbine, ErrStat, ErrMsg)
      IF (ErrStat /= ErrID_None) THEN
         CALL WrScr(NewLine//RoutineName//':'//TRIM(ErrMsg)//NewLine)
         ErrorLevel = MAX(ErrorLevel,ErrStat)
      END IF
   end if

   ! Write output to file (do this after ending modules so that we have more memory to use if needed)
   call FAST_EndOutput(Turbine%p_FAST, Turbine%y_FAST, Turbine%m_FAST, ErrStat, ErrMsg)
   IF (ErrStat /= ErrID_None) THEN
      CALL WrScr(NewLine//RoutineName//':'//TRIM(ErrMsg)//NewLine)
      ErrorLevel = MAX(ErrorLevel,ErrStat)
   END IF
   
   ! Destroy all data associated with FAST variables:
   call FAST_DestroyTurbineType(Turbine, ErrStat, ErrMsg)
   IF (ErrStat /= ErrID_None) THEN
      CALL WrScr(NewLine//RoutineName//':'//TRIM(ErrMsg)//NewLine)
      ErrorLevel = MAX(ErrorLevel,ErrStat)
   END IF

   !----------------------------------------------------------------------------
   ! Set exit error code if there was an error
   !----------------------------------------------------------------------------

   IF (ErrorLevel >= AbortErrLev) THEN

      IF (PRESENT(ErrLocMsg)) THEN
         SimMsg = ErrLocMsg
      ELSE
         SimMsg = 'after the simulation completed'
      END IF

      IF (UnSum > 0) THEN
         CLOSE(UnSum)
         UnSum = -1
      END IF


      SimMsg = TRIM(FAST_Ver%Name)//' encountered an error '//TRIM(SimMsg)//'.'//NewLine//' Simulation error level: '//TRIM(GetErrStr(ErrorLevel))
#if (defined COMPILE_SIMULINK || defined COMPILE_LABVIEW)
   ! When built as a shared library/dll, don't end the program.
     CALL WrScr(trim(SimMsg))
#else
      if (StopTheProgram) then
         CALL ProgAbort(SimMsg, TrapErrors=.FALSE., TimeWait=3._ReKi)  ! wait 3 seconds (in case they double-clicked and got an error)
      else
         CALL WrScr(trim(SimMsg))
      end if
#endif
   END IF

   !----------------------------------------------------------------------------
   !  Write simulation times and stop
   !----------------------------------------------------------------------------

   ! Print runtime if write status time
   IF (PrintRunTimes) THEN
      CALL RunTimes(StrtTime, UsrTime1, SimStrtTime, UsrTime2, t_global, &
                    UnSum=UnSum, DescStrIn=TDesc)
   END IF

   ! Close summary file if opened
   IF (UnSum > 0) then
      CLOSE(UnSum)
      Turbine%y_FAST%UnSum = -1
   end if

   if (StopTheProgram) then
#if (defined COMPILE_SIMULINK || defined COMPILE_LABVIEW)
      ! for Simulink, this may not be a normal stop. It might call this after an error in the model.
      CALL WrScr(NewLine//' '//TRIM(FAST_Ver%Name)//' completed.'//NewLine)
#else
      CALL NormStop()
#endif
   end if

END SUBROUTINE ExitThisProgram_T
!----------------------------------------------------------------------------------------------------------------------------------
!> This subroutine is called at program termination. It writes any additional output files,
!! deallocates variables for FAST file I/O and closes files.
SUBROUTINE FAST_EndOutput( p_FAST, y_FAST, m_FAST, ErrStat, ErrMsg )

   TYPE(FAST_ParameterType), INTENT(INOUT) :: p_FAST                    !< FAST Parameters
   TYPE(FAST_OutputFileType),INTENT(INOUT) :: y_FAST                    !< FAST Output
   TYPE(FAST_MiscVarType),   INTENT(IN   ) :: m_FAST                    !< Miscellaneous variables (only for the final time)

   INTEGER(IntKi),           INTENT(OUT)   :: ErrStat                   !< Error status
   CHARACTER(*),             INTENT(OUT)   :: ErrMsg                    !< Message associated with errro status

      ! local variables
   CHARACTER(LEN(y_FAST%FileDescLines)*3)  :: FileDesc                  ! The description of the run, to be written in the binary output file


      ! Initialize some values

   ErrStat = ErrID_None
   ErrMsg  = ''

   !-------------------------------------------------------------------------------------------------
   ! Write the binary output file if requested
   !-------------------------------------------------------------------------------------------------

   IF (p_FAST%WrBinOutFile .AND. y_FAST%n_Out > 0) THEN

      FileDesc = TRIM(y_FAST%FileDescLines(1))//' '//TRIM(y_FAST%FileDescLines(2))//'; '//TRIM(y_FAST%FileDescLines(3))

      CALL WrBinFAST(TRIM(p_FAST%OutFileRoot)//'.outb', Int(p_FAST%WrBinMod, B2Ki), TRIM(FileDesc), &
            y_FAST%ChannelNames, y_FAST%ChannelUnits, y_FAST%TimeData, y_FAST%AllOutData(:,1:y_FAST%n_Out), ErrStat, ErrMsg)

      IF ( ErrStat /= ErrID_None ) CALL WrScr( TRIM(GetErrStr(ErrStat))//' when writing binary output file: '//TRIM(ErrMsg) )

   END IF


   !-------------------------------------------------------------------------------------------------
   ! Close the text tabular output file and summary file (if opened)
   !-------------------------------------------------------------------------------------------------
   IF (y_FAST%UnOu  > 0) THEN ! I/O unit number for the tabular output file
      CLOSE( y_FAST%UnOu )
      y_FAST%UnOu = -1
   END IF

   IF (y_FAST%UnSum > 0) THEN ! I/O unit number for the tabular output file
      CLOSE( y_FAST%UnSum )
      y_FAST%UnSum = -1
   END IF

   IF (y_FAST%UnGra > 0) THEN ! I/O unit number for the graphics output file
      CLOSE( y_FAST%UnGra )
      y_FAST%UnGra = -1
   END IF

   !-------------------------------------------------------------------------------------------------
   ! Deallocate arrays
   !-------------------------------------------------------------------------------------------------

      ! Output
   IF ( ALLOCATED(y_FAST%AllOutData                  ) ) DEALLOCATE(y_FAST%AllOutData                  )
   IF ( ALLOCATED(y_FAST%TimeData                    ) ) DEALLOCATE(y_FAST%TimeData                    )
   IF ( ALLOCATED(y_FAST%ChannelNames                ) ) DEALLOCATE(y_FAST%ChannelNames                )
   IF ( ALLOCATED(y_FAST%ChannelUnits                ) ) DEALLOCATE(y_FAST%ChannelUnits                )


END SUBROUTINE FAST_EndOutput

!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! CHECKPOINT/RESTART ROUTINES
!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!> Routine that calls FAST_CreateCheckpoint_T for an array of Turbine data structures.
SUBROUTINE FAST_CreateCheckpoint_Tary(t_initial, n_t_global, Turbine, CheckpointRoot, ErrStat, ErrMsg)

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine(:)          !< all data for all turbines
   CHARACTER(*),             INTENT(IN   ) :: CheckpointRoot      !< Rootname of checkpoint file
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

      ! local variables
   INTEGER(IntKi)                          :: NumTurbines         ! Number of turbines in this simulation
   INTEGER(IntKi)                          :: i_turb
   INTEGER                                 :: Unit
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_CreateCheckpoint_Tary'


   NumTurbines = SIZE(Turbine)
   ErrStat = ErrID_None
   ErrMsg  = ""

   ! TRIM(CheckpointRoot)//'.'//TRIM(Num2LStr(Turbine%TurbID))//

      !! This allows us to put all the turbine data in one file.
   Unit = -1
   DO i_turb = 1,NumTurbines
      CALL FAST_CreateCheckpoint_T(t_initial, n_t_global, NumTurbines, Turbine(i_turb), CheckpointRoot, ErrStat2, ErrMsg2, Unit )
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         if (ErrStat >= AbortErrLev ) then
            if (Unit > 0) close(Unit)
            RETURN
         end if

   END DO


END SUBROUTINE FAST_CreateCheckpoint_Tary
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that packs all of the data from one turbine instance into arrays and writes checkpoint files. If Unit is present and
!! greater than 0, it will append the data to an already open file. Otherwise, it opens a new file and writes header information
!! before writing the turbine data to the file.
SUBROUTINE FAST_CreateCheckpoint_T(t_initial, n_t_global, NumTurbines, Turbine, CheckpointRoot, ErrStat, ErrMsg, Unit )

   USE BladedInterface, ONLY: CallBladedDLL  ! Hack for Bladed-style DLL
   USE BladedInterface, ONLY: GH_DISCON_STATUS_CHECKPOINT

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(IN   ) :: n_t_global          !< loop counter
   INTEGER(IntKi),           INTENT(IN   ) :: NumTurbines         !< Number of turbines in this simulation
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine (INTENT(OUT) only because of hack for Bladed DLL)
   CHARACTER(*),             INTENT(IN   ) :: CheckpointRoot      !< Rootname of checkpoint file
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   INTEGER(IntKi), OPTIONAL, INTENT(INOUT) :: Unit                !< unit number for output file

      ! local variables:
   type(RegFile)                           :: RF

   INTEGER(IntKi)                          :: iRot                ! rotor index
   INTEGER(IntKi)                          :: unOut               ! unit number for output file
   INTEGER(IntKi)                          :: old_avrSwap1        ! previous value of avrSwap(1) !hack for Bladed DLL checkpoint/restore
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_CreateCheckpoint_T'

   CHARACTER(1024)                         :: FileName            ! Name of the (output) checkpoint file
   CHARACTER(1024)                         :: DLLFileName         ! Name of the (output) checkpoint file

      ! init error status
   ErrStat = ErrID_None
   ErrMsg  = ""
     
   FileName    = TRIM(CheckpointRoot)//'.chkp'
   DLLFileName = TRIM(CheckpointRoot)//'.dll.chkp'

   unOut=-1
   IF (PRESENT(Unit)) unOut = Unit

   IF ( unOut < 0 ) THEN

      !$OMP critical(fileopen_critical)
      CALL GetNewUnit( unOut, ErrStat2, ErrMsg2 )
      CALL OpenBOutFile ( unOut, FileName, ErrStat2, ErrMsg2)
      !$OMP end critical(fileopen_critical)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         if (ErrStat >= AbortErrLev ) then
            IF (.NOT. PRESENT(Unit)) THEN
               CLOSE(unOut)
               unOut = -1
            end if
            return
         end if

      ! Checkpoint file header:
      WRITE (unOut, IOSTAT=ErrStat2) AbortErrLev   ! Abort error level
      WRITE (unOut, IOSTAT=ErrStat2) NumTurbines   ! Number of turbines
      WRITE (unOut, IOSTAT=ErrStat2) t_initial     ! initial time
      WRITE (unOut, IOSTAT=ErrStat2) n_t_global    ! current time step

   END IF

   ! Initialize the registry file
   call InitRegFile(RF, unOut, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   ! Pack data into the registry file
   call FAST_PackTurbineType(RF, Turbine)

   ! Close registry file and get any errors that occurred while writing
   call CloseRegFile(RF, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   ! If last turbine or no unit, close output unit
   IF (Turbine%TurbID == NumTurbines .OR. .NOT. PRESENT(Unit)) THEN
      CLOSE(unOut)
      unOut = -1
   END IF

   IF (PRESENT(Unit)) Unit = unOut

      ! A hack to pack Bladed-style DLL data
   do iRot = 1, Turbine%p_FAST%NRotors
      if (.not. Turbine%SrvD%p(iRot)%UseBladedInterface) cycle
      if (Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1) <= 0) cycle

      ! With several rotors, each controller has its own checkpoint file
      if (Turbine%p_FAST%NRotors > 1) DLLFileName = TRIM(CheckpointRoot)//'.dll'//TRIM(Num2LStr(iRot))//'.chkp'

         ! store value to be overwritten
      old_avrSwap1 = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
      FileName     = Turbine%SrvD%m(iRot)%dll_data%DLL_InFile
         ! overwrite values:
      Turbine%SrvD%m(iRot)%dll_data%DLL_InFile = DLLFileName
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP(50) = REAL( LEN_TRIM(DLLFileName) ) +1 ! No. of characters in the "INFILE"  argument (-) (we add one for the C NULL CHARACTER)
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1) = GH_DISCON_STATUS_CHECKPOINT
      Turbine%SrvD%m(iRot)%dll_data%SimStatus = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
      CALL CallBladedDLL(Turbine%SrvD%Input(INPUT_CURR,iRot), Turbine%SrvD%p(iRot), Turbine%SrvD%m(iRot)%dll_data, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

         ! put values back:
      Turbine%SrvD%m(iRot)%dll_data%DLL_InFile = FileName
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP(50) = REAL( LEN_TRIM(FileName) ) +1 ! No. of characters in the "INFILE"  argument (-) (we add one for the C NULL CHARACTER)
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1) = old_avrSwap1
      Turbine%SrvD%m(iRot)%dll_data%SimStatus = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
   end do

END SUBROUTINE FAST_CreateCheckpoint_T
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_RestoreFromCheckpoint_T for an array of Turbine data structures.
SUBROUTINE FAST_RestoreFromCheckpoint_Tary(t_initial, n_t_global, Turbine, CheckpointRoot, ErrStat, ErrMsg, silent )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time (for comparing with time from checkpoint file)
   INTEGER(IntKi),           INTENT(  OUT) :: n_t_global          !< loop counter
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine(:)          !< all data for one instance of a turbine !intent(INOUT) instead of (IN) to attempt to avoid memory warnings in gnu compilers
   CHARACTER(*),             INTENT(IN   ) :: CheckpointRoot      !< Rootname of checkpoint file
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   logical,        optional, intent(in   ) :: silent              !< optional to not write "#Restarting here" info

      ! local variables
   REAL(DbKi)                              :: t_initial_out
   INTEGER(IntKi)                          :: NumTurbines_out
   INTEGER(IntKi)                          :: NumTurbines         ! Number of turbines in this simulation
   INTEGER(IntKi)                          :: i_turb
   INTEGER                                 :: Unit
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_RestoreFromCheckpoint_Tary'


   NumTurbines = SIZE(Turbine)
   ErrStat = ErrID_None
   ErrMsg  = ""

      ! Init NWTC_Library, display copyright and version information:
   CALL FAST_ProgStart( FAST_Ver )

      ! Restore data from checkpoint file
   Unit = -1
   DO i_turb = 1,NumTurbines
      if (present(silent)) then
         CALL FAST_RestoreFromCheckpoint_T(t_initial_out, n_t_global, NumTurbines_out, Turbine(i_turb), CheckpointRoot, ErrStat2, ErrMsg2, Unit, silent )
      else
         CALL FAST_RestoreFromCheckpoint_T(t_initial_out, n_t_global, NumTurbines_out, Turbine(i_turb), CheckpointRoot, ErrStat2, ErrMsg2, Unit )
      endif
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

         IF (t_initial_out /= t_initial) CALL SetErrStat(ErrID_Fatal, "invalid value of t_initial.", ErrStat, ErrMsg, RoutineName )
         IF (NumTurbines_out /= NumTurbines) CALL SetErrStat(ErrID_Fatal, "invalid value of NumTurbines.", ErrStat, ErrMsg, RoutineName )
         IF (ErrStat >= AbortErrLev) RETURN
   END DO

   CALL WrScr( ' Restarting simulation at '//TRIM(Num2LStr(n_t_global*Turbine(1)%p_FAST%DT))//' seconds.' )


END SUBROUTINE FAST_RestoreFromCheckpoint_Tary
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is the inverse of FAST_CreateCheckpoint_T. It reads data from a checkpoint file and populates data structures for
!! the turbine instance.
SUBROUTINE FAST_RestoreFromCheckpoint_T(t_initial, n_t_global, NumTurbines, Turbine, CheckpointRoot, ErrStat, ErrMsg, Unit, silent )
   USE BladedInterface, ONLY: CallBladedDLL  ! Hack for Bladed-style DLL
   USE BladedInterface, ONLY: GH_DISCON_STATUS_RESTARTING

   REAL(DbKi),               INTENT(INOUT) :: t_initial           !< initial time
   INTEGER(IntKi),           INTENT(INOUT) :: n_t_global          !< loop counter
   INTEGER(IntKi),           INTENT(INOUT) :: NumTurbines         !< Number of turbines in this simulation
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine             !< all data for one instance of a turbine (bjj: note that is intent INOUT instead of OUT only because of a gfortran compiler memory issue)
   CHARACTER(*),             INTENT(IN   ) :: CheckpointRoot      !< Rootname of checkpoint file
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None
   INTEGER(IntKi), OPTIONAL, INTENT(INOUT) :: Unit                !< unit number for output file
   logical,        optional, intent(in   ) :: silent              !< optional to not write "#Restarting here" info

      ! local variables:
   type(RegFile)                           :: RF

   INTEGER(IntKi)                          :: iRot                ! rotor index
   INTEGER(IntKi)                          :: unIn                ! unit number for input file
   INTEGER(IntKi)                          :: old_avrSwap1        ! previous value of avrSwap(1) !hack for Bladed DLL checkpoint/restore
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_RestoreFromCheckpoint_T'

   CHARACTER(1024)                         :: FileName            ! Name of the (input) checkpoint file
   CHARACTER(1024)                         :: DLLFileName         ! Name of the (input) checkpoint file


   ErrStat=ErrID_None
   ErrMsg=""

   FileName    = TRIM(CheckpointRoot)//'.chkp'
   DLLFileName = TRIM(CheckpointRoot)//'.dll.chkp'
   ! FileName = TRIM(CheckpointRoot)//'.cp'
   unIn=-1
   IF (PRESENT(Unit)) unIn = Unit

   IF ( unIn < 0 ) THEN

      !$OMP critical(fileopen_critical)
      CALL GetNewUnit( unIn, ErrStat2, ErrMsg2 )
      CALL OpenBInpFile ( unIn, FileName, ErrStat2, ErrMsg2)
      !$OMP end critical(fileopen_critical)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         IF (ErrStat >= AbortErrLev ) RETURN

      READ (unIn, IOSTAT=ErrStat2)   AbortErrLev   ! Abort error level
      READ (unIn, IOSTAT=ErrStat2)   NumTurbines   ! Number of turbines
      READ (unIn, IOSTAT=ErrStat2)   t_initial     ! initial time
      READ (unIn, IOSTAT=ErrStat2)   n_t_global    ! current time step

   END IF

      ! in case the Turbine data structure isn't empty on entry of this routine:
   call FAST_DestroyTurbineType( Turbine, ErrStat2, ErrMsg2 )
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      IF (ErrStat >= AbortErrLev) return

      ! Initialize registry file for reading
   call OpenRegFile(RF, unIn, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

      ! Unpack registry file into turbine data structure
   call FAST_UnpackTurbineType(RF, Turbine)
      call SetErrStat(RF%ErrStat, RF%ErrMsg, ErrStat, ErrMsg, RoutineName )
      if (ErrStat >= AbortErrLev) then
         ! The data of the modules are incomplete. The flag and the module list read from the file say otherwise, so
         ! clear both: the exit then neither writes the meshes nor ends modules whose data were not read.
         Turbine%m_FAST%ModulesInitialized = .false.
         if (allocated(Turbine%m_Glue%ModData)) deallocate(Turbine%m_Glue%ModData)
         return
      end if

      ! close file if necessary (do this after unpacking turbine data, so that TurbID is set)
   IF (Turbine%TurbID == NumTurbines .OR. .NOT. PRESENT(Unit)) THEN
      CLOSE(unIn)
      unIn = -1
   END IF

   IF (PRESENT(Unit)) Unit = unIn

      ! A sort-of hack to restore MAP DLL data (in particular Turbine%MAP%OtherSt%C_Obj%object)
      ! these must be the same variables that are used in MAP_Init because they get allocated in the DLL and
      ! destroyed in MAP_End (also, inside the DLL)
   IF (Turbine%p_FAST%CompMooring == Module_MAP) THEN
      CALL MAP_Restart( Turbine%MAP%Input(1), Turbine%MAP%p, Turbine%MAP%x(STATE_CURR), Turbine%MAP%xd(STATE_CURR), &
                        Turbine%MAP%z(STATE_CURR), Turbine%MAP%OtherSt, Turbine%MAP%y, ErrStat2, ErrMsg2 )
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
   END IF


      ! A hack to restore Bladed-style DLL data
   do iRot = 1, Turbine%p_FAST%NRotors
      if (.not. Turbine%SrvD%p(iRot)%UseBladedInterface) cycle
      if (Turbine%SrvD%m(iRot)%dll_data%avrSWAP(1) <= 0) cycle ! this isn't allocated if UseBladedInterface is FALSE

      ! With several rotors, each controller has its own checkpoint file
      if (Turbine%p_FAST%NRotors > 1) DLLFileName = TRIM(CheckpointRoot)//'.dll'//TRIM(Num2LStr(iRot))//'.chkp'

         ! store value to be overwritten
      old_avrSwap1 = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
      FileName     = Turbine%SrvD%m(iRot)%dll_data%DLL_InFile
         ! overwrite values before calling DLL:
      Turbine%SrvD%m(iRot)%dll_data%DLL_InFile = DLLFileName
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP(50) = REAL( LEN_TRIM(DLLFileName) ) +1 ! No. of characters in the "INFILE"  argument (-) (we add one for the C NULL CHARACTER)
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1) = GH_DISCON_STATUS_RESTARTING
      Turbine%SrvD%m(iRot)%dll_data%SimStatus = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
      CALL CallBladedDLL(Turbine%SrvD%Input(INPUT_CURR,iRot), Turbine%SrvD%p(iRot),  Turbine%SrvD%m(iRot)%dll_data, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         ! put values back:
      Turbine%SrvD%m(iRot)%dll_data%DLL_InFile = FileName
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP(50) = REAL( LEN_TRIM(FileName) ) +1 ! No. of characters in the "INFILE"  argument (-) (we add one for the C NULL CHARACTER)
      Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1) = old_avrSwap1
      Turbine%SrvD%m(iRot)%dll_data%SimStatus = Turbine%SrvD%m(iRot)%dll_data%avrSWAP( 1)
   end do

      ! deal with sibling meshes here:
   ! (ignoring for now; they are not going to be siblings on restart)
   
   ! deal with files that were open:
   IF (Turbine%p_FAST%WrTxtOutFile) THEN
      CALL OpenFunkFileAppend ( Turbine%y_FAST%UnOu, TRIM(Turbine%p_FAST%OutFileRoot)//'.out', ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      IF ( ErrStat2 >= AbortErrLev ) RETURN
      if (present(silent)) then
         if (.not. silent) then
            CALL WrFileNR ( Turbine%y_FAST%UnOu, '#Restarting here')
            WRITE(Turbine%y_FAST%UnOu, '()')
         endif
      endif
   END IF

   ! (ignoring for now; will have fort.x files if any were open [though I printed a warning about not outputting binary files earlier])

END SUBROUTINE FAST_RestoreFromCheckpoint_T
!----------------------------------------------------------------------------------------------------------------------------------

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine that calls FAST_RestoreForVTKModeShape_T for an array of Turbine data structures.
SUBROUTINE FAST_RestoreForVTKModeShape_Tary(t_initial, Turbine, InputFileName, ErrStat, ErrMsg  )

   REAL(DbKi),               INTENT(IN   ) :: t_initial           !< initial time (for comparing with time from checkpoint file)
   TYPE(FAST_TurbineType),   INTENT(INOUT) :: Turbine(:)          !< all data for one instance of a turbine !intent(INOUT) instead of (IN) to attempt to avoid memory warnings in gnu compilers
   CHARACTER(*),             INTENT(IN   ) :: InputFileName       !< Name of the input file
   INTEGER(IntKi),           INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),             INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

      ! local variables
   CHARACTER(*),             PARAMETER     :: RoutineName = 'FAST_RestoreForVTKModeShape_Tary'
   INTEGER(IntKi)                          :: ErrStat2            ! local error status
   CHARACTER(ErrMsgLen)                    :: ErrMsg2             ! local error message
   INTEGER(IntKi)                          :: i_turb
   INTEGER(IntKi)                          :: n_t_global          !< loop counter
   INTEGER(IntKi)                          :: NumTurbines         ! Number of turbines in this simulation
   INTEGER(IntKi)                          :: i_ext
   CHARACTER(1024)                         :: OutFileRoot
   TYPE(FAST_VTK_ModeShapeType)            :: VTK_Modes


   ErrStat = ErrID_None
   ErrMsg  = ""

   NumTurbines = SIZE(Turbine)
   if (NumTurbines /=1) then
      call SetErrStat(ErrID_Fatal, "Mode-shape visualization is not available for multiple turbines.", ErrStat, ErrMsg, RoutineName)
      return
   end if

   CALL ReadModeShapeFile( Turbine(1)%p_FAST, trim(InputFileName), VTK_Modes, ErrStat2, ErrMsg2, checkpointOnly=.true. )
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      if (ErrStat >= AbortErrLev) return
   
   ! Save checkpoint root path as read from mode shape file and remove extension
   OutFileRoot = VTK_modes%CheckpointRoot
   i_ext = index(OutFileRoot, '.ModeShapeVTK', back=.true.)
   if (i_ext > 1) OutFileRoot = OutFileRoot(:i_ext - 1)

   CALL FAST_RestoreFromCheckpoint_Tary( t_initial, n_t_global, Turbine, trim(VTK_modes%CheckpointRoot), ErrStat2, ErrMsg2, silent=.true. )
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      if (ErrStat >= AbortErrLev) return

   DO i_turb = 1,NumTurbines
      if (.not. allocated(Turbine(i_turb)%m_FAST%Lin%LinTimes)) then
         call SetErrStat(ErrID_Fatal, "Mode-shape visualization requires a checkpoint file from a simulation with linearization analysis, but NLinTimes is 0.", ErrStat, ErrMsg, RoutineName)
         return
      end if

      CALL FAST_RestoreForVTKModeShape_T(t_initial, trim(InputFileName), VTK_Modes, Turbine(i_turb), ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

      ! If extension was found, overwrite saved out file root
      if (i_ext > 1) Turbine(i_turb)%p_FAST%OutFileRoot = OutFileRoot
   END DO


END SUBROUTINE FAST_RestoreForVTKModeShape_Tary

!----------------------------------------------------------------------------------------------------------------------------------
!> This routine calculates the motions generated by mode shapes and outputs VTK data for it
SUBROUTINE FAST_RestoreForVTKModeShape_T(t_initial, InputFileName, VTK_Modes, T, ErrStat, ErrMsg )

   REAL(DbKi),                   INTENT(IN   ) :: t_initial           !< initial time
   CHARACTER(*),                 INTENT(IN   ) :: InputFileName       !< Name of the input file
   TYPE(FAST_TurbineType),       INTENT(INOUT) :: T                   !< Turbine type
   TYPE(FAST_VTK_ModeShapeType), INTENT(INOUT) :: VTK_Modes
   INTEGER(IntKi),               INTENT(  OUT) :: ErrStat             !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT) :: ErrMsg              !< Error message if ErrStat /= ErrID_None

   ! local variables
   REAL(DbKi)                              :: dt                  ! time
   REAL(DbKi)                              :: tprime              ! time
   INTEGER(IntKi)                          :: nt

   INTEGER(IntKi)                          :: iLinTime            ! generic loop counters
   INTEGER(IntKi)                          :: it                  ! generic loop counters
   INTEGER(IntKi)                          :: iMode               ! loop counter on modes
   INTEGER(IntKi)                          :: iModeMax            ! maximum mode number (based on what is present in the binary file)
   INTEGER(IntKi)                          :: ModeNo              ! mode number
   INTEGER(IntKi)                          :: NLinTimes

   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'FAST_RestoreForVTKModeShape_T'
   CHARACTER(1024)                         :: VTK_RootName
   CHARACTER(1024)                         :: VTK_RootDir
   CHARACTER(1024)                         :: sInfo !< String used for formatted screen output
   REAL(R8Ki), allocatable                 :: Perturb(:)

   ErrStat = ErrID_None
   ErrMsg  = ""

   CALL ReadModeShapeFile(T%p_FAST, trim(InputFileName), VTK_Modes, ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   call ReadModeShapeDataFile(VTK_Modes, T%p_FAST%NLinTimes, ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

   T%y_FAST%WriteThisStep = .true.
   T%y_FAST%UnSum = -1

   NLinTimes = min(VTK_modes%VTKNLinTimes, size(VTK_modes%x_eig_magnitude,2), T%p_FAST%NLinTimes)

   VTK_RootName = T%p_FAST%VTK_OutFileRoot

   ! Creating VTK folder in case user deleted it.
   ! We have to extract the vtk root dir again because T%p_FAST%VTK_OutFileRoot contains the full basename
   call GetPath(T%p_FAST%OutFileRoot, VTK_RootDir)
   VTK_RootDir = trim(VTK_RootDir) // 'vtk'
   call MKDIR(trim(VTK_RootDir))

   ! Get maximum number of modes based on size of data in file
   iModeMax = size(VTK_Modes%x_eig_magnitude, 3)

   ! Loop through modes
   do iMode = 1,VTK_modes%VTKLinModes

      ! Get mode number
      ModeNo = VTK_modes%VTKModes(iMode)

      ! If mode number exceeds maximum number of modes, print message and exit loop
      if (ModeNo > iModeMax) then
         call WrScr('   Skipping mode '//trim(num2lstr(ModeNo))//', maximum number of modes reached ('//trim(num2lstr(iModeMax))//'). Exiting.')
         exit;
      endif

      ! Calculate visualization steps?
      call GetTimeConstants(VTK_modes%DampedFreq_Hz(ModeNo), T%p_FAST%VTK_fps, VTK_modes%VTKLinTim, nt, dt, T%p_FAST%VTK_tWidth)

      write(sInfo, '(A,I4,A,F12.4,A,I4,A,I0)') 'Mode',ModeNo,', Freq=', VTK_modes%DampedFreq_Hz(ModeNo),'Hz, NLinTimes=',NLinTimes,', nt=',nt
      call WrScr(trim(sInfo))
      if (nt > 500) then
         call WrScr('   Skipping mode '//trim(num2lstr(ModeNo))//' due to low frequency.')
         cycle
      endif

      ! Switch to make one animation for all LinTimes together (1) or separate animations for each LinTimes (2)
      select case (VTK_modes%VTKLinTim)
      case (1)

         ! Set output file path
         T%p_FAST%VTK_OutFileRoot = trim(VTK_RootName)//'.Mode'//trim(num2lstr(ModeNo))

         ! Skip the reference meshe output by starting at 1
         T%y_FAST%VTK_count = 1

         ! Loop through linearization times
         do iLinTime = 1, NLinTimes

            ! Calculate time as difference from first linearization time
            tprime = T%m_FAST%Lin%LinTimes(iLinTime) - T%m_FAST%Lin%LinTimes(1)

            ! Calculate state perturbation
            Perturb = VTK_Modes%VTKLinScale * VTK_Modes%x_eig_magnitude(:, iLinTime, iMode) * &
                      cos(TwoPi_D * VTK_Modes%DampedFreq_Hz(iMode) * tprime + VTK_Modes%x_eig_phase(:, iLinTime, iMode) + VTK_Modes%VTKLinPhase)

            ! Perturb states and output VTK
            call CalcOutputModeShapeVTK(T%m_FAST%Lin%LinTimes(iLinTime), Perturb)

         end do ! iLinTime

      case (2)

         ! Loop through linearization times
         do iLinTime = 1, NLinTimes

            ! Set output file path
            T%p_FAST%VTK_OutFileRoot = trim(VTK_RootName)//'.Mode'//trim(num2lstr(ModeNo))//'.LinTime'//trim(num2lstr(iLinTime))

            ! Skip the reference meshe output by starting at 1
            T%y_FAST%VTK_count = 1

            ! Loop through times between linearization times
            do it = 0, nt-1

               ! Calculate time as step output step
               tprime = it*dt

               ! Calculate state perturbation
               Perturb = VTK_Modes%VTKLinScale * VTK_Modes%x_eig_magnitude(:, iLinTime, iMode) * &
                         cos(TwoPi_D * VTK_Modes%DampedFreq_Hz(iMode) * tprime + VTK_Modes%x_eig_phase(:, iLinTime, iMode) + VTK_Modes%VTKLinPhase)

               ! Perturb states and output VTK
               call CalcOutputModeShapeVTK(T%m_FAST%Lin%LinTimes(iLinTime)+tprime, Perturb)

            end do ! it
         end do ! iLinTime
      end select ! VTKLinTim=1 or 2
   end do ! iMode

contains 
   subroutine CalcOutputModeShapeVTK(TimeVTK, Perturb)
      use FAST_Solver, only : FAST_CalcOutputsAndSolveForInputs
      real(DbKi), intent(in)  :: TimeVTK
      real(DbKi), intent(in)  :: Perturb(:)
      integer(IntKi)          :: ConvIter
      real(DbKi)              :: ConvError
      logical                 :: IsConverged
      integer(IntKi)          :: i

      ! Restore operating point
      call ModGlue_RestoreOperatingPoint(T%p_Glue, T%m_Glue, iLinTime, T, ErrStat2, ErrMsg2)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

      ! Collect states from restored operating points
      do i = 1, size(T%m_Glue%ModGlue%ModData)
         associate (ModData => T%m_Glue%ModGlue%ModData(i))
            call FAST_GetOP(ModData, t_initial, INPUT_CURR, STATE_CURR, T, ErrStat2, ErrMsg2, &
                           x_op=ModData%Lin%x, x_glue=T%m_Glue%ModGlue%Lin%x)
            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if (ErrStat >= AbortErrLev) return
         end associate
      end do

      ! Add state perturbation to collected states
      call MV_AddDelta(T%m_Glue%ModGlue%Vars%x, Perturb, T%m_Glue%ModGlue%Lin%x)

      ! Replace states with perturbed states
      do i = 1, size(T%m_Glue%ModGlue%ModData)
         associate (ModData => T%m_Glue%ModGlue%ModData(i))
            call FAST_SetOP(ModData, INPUT_CURR, STATE_CURR, T, ErrStat2, ErrMsg2, &
                            x_op=ModData%Lin%x, x_glue=T%m_Glue%ModGlue%Lin%x)
            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if (ErrStat >= AbortErrLev) return
         end associate
      end do

      ! Calcualte outputs based on perturbed states
      call FAST_CalcOutputsAndSolveForInputs(T%p_Glue%TC, T%m_Glue%TC, T%m_Glue%ModData, T%m_Glue%Mappings, T%m_FAST%Lin%LinTimes(iLinTime), &
                                      INPUT_CURR, STATE_CURR, T, ConvIter, ConvError, IsConverged, &
                                      ErrStat2, ErrMsg2, UpdateJacobian=.true.)
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      if (ErrStat >= AbortErrLev) return

      ! Write VTK output
      call WriteVTK(TimeVTK, T%p_FAST, T%y_FAST, &
                    T%ED, T%SED, T%RD, T%BD, T%AD, T%IfW, T%ExtInfw, T%SeaSt, T%HD, T%SD, &
                    T%ExtPtfm, T%SrvD, T%MAP, T%FEAM, T%MD, T%Orca, T%IceF, T%IceD, T%SlD)

   end subroutine

END SUBROUTINE FAST_RestoreForVTKModeShape_T

!----------------------------------------------------------------------------------------------------------------------------------
SUBROUTINE GetTimeConstants(DampedFreq_Hz, VTK_fps, VTKLinTim, nt, dt, VTK_tWidth)
   REAL(R8Ki),     INTENT(IN   ) :: DampedFreq_Hz
   REAL(DbKi),     INTENT(IN   ) :: VTK_fps
   INTEGER(IntKi), INTENT(IN   ) :: VTKLinTim
   INTEGER(IntKi), INTENT(  OUT) :: nt  !< number of steps
   REAL(DbKi),     INTENT(  OUT) :: dt  !< time step
   INTEGER(IntKi), INTENT(  OUT) :: VTK_tWidth

   REAL(DbKi)                              :: cycle_time          ! time for one cycle of mode
   INTEGER(IntKi)                          :: NCycles
   INTEGER(IntKi), PARAMETER               :: MinFrames = 5

   if (DampedFreq_Hz <= 1e-4_DbKi) then
      nt = huge(nt)
      dt = epsilon(dt)
      VTK_tWidth = 1
      return
   end if

   if (VTKLinTim==1) then
      nt = 1
      NCycles = 0
      do while (nt<MinFrames)
         NCycles = NCycles + 1
         cycle_time = NCycles * 1.0_DbKi / DampedFreq_Hz

         nt = NINT( max(1.0_DbKi, VTK_fps) * cycle_time )
      end do
   else
      ! All simulation will use VTK_fps
      cycle_time =  1.0_DbKi / DampedFreq_Hz
      nt = NINT(VTK_fps)
   endif

   dt = cycle_time / nt

   VTK_tWidth = CEILING( log10( real(nt) ) ) + 1

END SUBROUTINE GetTimeConstants
!----------------------------------------------------------------------------------------------------------------------------------
SUBROUTINE ReadModeShapeDataFile(VTK_Modes, NLinTimesReq, ErrStat, ErrMsg)
   TYPE(FAST_VTK_ModeShapeType), INTENT(INOUT) :: VTK_Modes       !< Parameters for the glue code
   INTEGER(IntKi),               INTENT(IN   ) :: NLinTimesReq    !< Num linearization times required in file
   INTEGER(IntKi),               INTENT(  OUT) :: ErrStat         !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT) :: ErrMsg          !< Error message if ErrStat /= ErrID_None

   ! local variables
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'ReadModeShapeDataFile'

   INTEGER(4)                              :: FileType
   INTEGER(4)                              :: nModes
   INTEGER(4)                              :: iModeMax !< Max index of modes that the user requests
   INTEGER(4)                              :: nStates
   INTEGER(4)                              :: NLinTimes
   INTEGER(IntKi)                          :: iMode
   INTEGER(IntKi)                          :: UnIn

   ErrStat = ErrID_None
   ErrMsg  = ""

      !  Open data file.
   !$OMP critical(fileopen_critical)
   CALL GetNewUnit( UnIn, ErrStat2, ErrMsg2 )

   CALL OpenBInpFile ( UnIn, trim(VTK_modes%DataFileName), ErrStat2, ErrMsg2 )
   !$OMP end critical(fileopen_critical)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      IF (ErrStat >= AbortErrLev) RETURN

      ! Process the requested data records of this file.

   CALL WrScr(NewLine//' =======================================================')
   CALL WrScr(' Reading binary mode file "'//trim(VTK_modes%DataFileName)//'".')


      ! Read some of the header information.

   READ (UnIn, IOSTAT=ErrStat2)  FileType    ! placeholder for future file format changes
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading FileType from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   READ (UnIn, IOSTAT=ErrStat2)  nModes    ! number of modes in the file
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading nModes from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   READ (UnIn, IOSTAT=ErrStat2)  nStates    ! number of states in the file
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading nStates from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   READ (UnIn, IOSTAT=ErrStat2)  NLinTimes    ! number of linearization times / azimuths in the file
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading NLinTimes from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF
   CALL WrScr(' Number of modes: '//TRIM(num2lstr(nModes))//', states: '//TRIM(num2lstr(nStates))//', linTimes: '//TRIM(num2lstr(NLinTimes))//'.')

   ALLOCATE( VTK_Modes%NaturalFreq_Hz(nModes), &
             VTK_Modes%DampingRatio(  nModes), &
             VTK_Modes%DampedFreq_Hz( nModes),   STAT=ErrStat2 )
      IF ( ErrStat2 /= 0 )  THEN
         CALL SetErrStat ( ErrID_Fatal, 'Error allocating arrays to read from file.', ErrStat, ErrMsg, RoutineName )
         RETURN
      ENDIF


   READ(UnIn, IOSTAT=ErrStat2) VTK_Modes%NaturalFreq_Hz ! read entire array
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading NaturalFreq_Hz array from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   READ(UnIn, IOSTAT=ErrStat2) VTK_Modes%DampingRatio ! read entire array
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading DampingRatio array from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   READ(UnIn, IOSTAT=ErrStat2) VTK_Modes%DampedFreq_Hz ! read entire array
   IF ( ErrStat2 /= 0 )  THEN
      CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading DampedFreq_Hz array from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
      RETURN
   ENDIF

   if (NLinTimes /= NLinTimesReq) CALL SetErrStat(ErrID_Severe,'Number of times linearization was performed is not the same as the number of linearization times in the linearization analysis file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName)

   ! Maximum mode index requested by user
   iModeMax = maxval(VTK_modes%VTKModes(:))
   if (nModes < iModeMax) then
      call WrScr(' Warning: the maximum index in VTKModes ('//trim(num2lstr(iModeMax))//') exceeds the number of modes ('//trim(num2lstr(nModes))//') from binary file.');
   endif
   ! Let's read only the number of modes we need to use
   nModes = min( nModes, iModeMax)

   ALLOCATE( VTK_Modes%x_eig_magnitude(nStates, NLinTimes, nModes), &
             VTK_Modes%x_eig_phase(    nStates, NLinTimes, nModes), STAT=ErrStat2 )
      IF ( ErrStat2 /= 0 )  THEN
         CALL SetErrStat ( ErrID_Fatal, 'Error allocating arrays to read from file.', ErrStat, ErrMsg, RoutineName )
         RETURN
      ENDIF

    do iMode = 1,nModes

      READ(UnIn, IOSTAT=ErrStat2) VTK_Modes%x_eig_magnitude(:,:,iMode) ! read data for one mode
      IF ( ErrStat2 /= 0 )  THEN
         CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading x_eig_magnitude from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
         RETURN
      ENDIF

      READ(UnIn, IOSTAT=ErrStat2) VTK_Modes%x_eig_phase(:,:,iMode) ! read data for one mode
      IF ( ErrStat2 /= 0 )  THEN
         CALL SetErrStat ( ErrID_Fatal, 'Fatal error reading x_eig_phase from file "'//trim(VTK_modes%DataFileName )//'".', ErrStat, ErrMsg, RoutineName )
         RETURN
      ENDIF

    end do

END SUBROUTINE ReadModeShapeDataFile
!----------------------------------------------------------------------------------------------------------------------------------
SUBROUTINE ReadModeShapeFile(p_FAST, InputFile, VTK_Modes, ErrStat, ErrMsg, checkpointOnly)
   TYPE(FAST_ParameterType),     INTENT(INOUT) :: p_FAST          !< Parameters for the glue code
   CHARACTER(*),                 INTENT(IN   ) :: InputFile       !< Name of the text input file to read
   TYPE(FAST_VTK_ModeShapeType), INTENT(INOUT) :: VTK_Modes       !< Parameters for the glue code
   INTEGER(IntKi),               INTENT(  OUT) :: ErrStat         !< Error status of the operation
   CHARACTER(*),                 INTENT(  OUT) :: ErrMsg          !< Error message if ErrStat /= ErrID_None
   LOGICAL,      OPTIONAL,       INTENT(IN   ) :: checkpointOnly  !< Whether to return after reading checkpoint file name

   ! local variables
   INTEGER(IntKi)                          :: ErrStat2
   CHARACTER(ErrMsgLen)                    :: ErrMsg2
   CHARACTER(*), PARAMETER                 :: RoutineName = 'ReadModeShapeFile'

   CHARACTER(1024)                         :: PriPath            ! Path name of the primary file
   INTEGER(IntKi)                          :: i
   INTEGER(IntKi)                          :: UnIn
   INTEGER(IntKi)                          :: UnEc
   LOGICAL                                 :: VTKLinTimes1

   ErrStat = ErrID_None
   ErrMsg  = ""
   UnEc = -1

   CALL GetPath( InputFile, PriPath )    ! Input files will be relative to the path where the primary input file is located.

      !  Open data file.
   !$OMP critical(fileopen_critical)
   CALL GetNewUnit( UnIn, ErrStat2, ErrMsg2 )

   CALL OpenFInpFile ( UnIn, InputFile, ErrStat2, ErrMsg2 )
   !$OMP end critical(fileopen_critical)
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      IF (ErrStat >= AbortErrLev) RETURN


   CALL ReadCom( UnIn, InputFile, 'File header: (line 1)', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   CALL ReadCom( UnIn, InputFile, 'File header: (line 2)', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   !----------- FILE NAMES ----------------------------------------------------
   CALL ReadCom( UnIn, InputFile, 'Section Header: File Names', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   CALL ReadVar( UnIn, InputFile, VTK_modes%CheckpointRoot, 'CheckpointRoot', 'Name of the checkpoint file written by FAST when linearization data was produced', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   IF ( PathIsRelative( VTK_modes%CheckpointRoot ) ) VTK_modes%CheckpointRoot = TRIM(PriPath)//TRIM(VTK_modes%CheckpointRoot)

   if (present(checkpointOnly)) then
      if (checkpointOnly) then
         call cleanup()
         return
      end if
   end if


   CALL ReadVar( UnIn, InputFile, VTK_modes%DataFileName, 'DataFileName', 'Name of the file with eigenvectors written by Matlab', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      IF ( ErrStat >= AbortErrLev ) THEN
         CALL Cleanup()
         RETURN
      END IF
   IF ( PathIsRelative( VTK_modes%DataFileName ) ) VTK_modes%DataFileName = TRIM(PriPath)//TRIM(VTK_modes%DataFileName)

   !----------- VISUALIZATION OPTIONS ------------------------------------------

   CALL ReadCom( UnIn, InputFile, 'Section Header: Visualization Options', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   CALL ReadVar( UnIn, InputFile, VTK_modes%VTKLinModes, 'VTKLinModes', 'Number of modes to visualize', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )


   if (VTK_modes%VTKLinModes <= 0) CALL SetErrStat( ErrID_Fatal, "VTKLinModes must be a positive number.", ErrStat, ErrMsg, RoutineName )

   if (ErrStat >= AbortErrLev) then
      CALL Cleanup()
      RETURN
   end if


   call AllocAry( VTK_modes%VTKModes, VTK_modes%VTKLinModes, 'VTKModes', ErrStat2, ErrMsg2)
      call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      if ( ErrStat >= AbortErrLev ) then
         call Cleanup()
         return
      end if

   VTK_modes%VTKModes = -1

   CALL ReadAry( UnIn, InputFile, VTK_modes%VTKModes, VTK_modes%VTKLinModes, 'VTKModes', 'List of modes to visualize', ErrStat2, ErrMsg2, UnEc )
   ! note that we don't check the ErrStat here; if the user entered fewer than VTK_modes%VTKLinModes values, we will use the
   ! last entry to fill in remaining values.
   !Check 1st value, we need at least one good value from user or throw error
   IF (VTK_modes%VTKModes(1) < 0 ) THEN
      call SetErrStat( ErrID_Fatal, "VTKModes must contain positive numbers.", ErrStat, ErrMsg, RoutineName )
         CALL CleanUp()
         RETURN
   ELSE
      DO i = 2, VTK_modes%VTKLinModes
         IF ( VTK_modes%VTKModes(i) < 0 ) THEN
            VTK_modes%VTKModes(i)=VTK_modes%VTKModes(i-1) + 1
         ENDIF
      ENDDO
   ENDIF


   CALL ReadVar( UnIn, InputFile, VTK_modes%VTKLinScale, 'VTKLinScale', 'Mode shape visualization scaling factor', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   CALL ReadVar( UnIn, InputFile, VTK_modes%VTKLinTim, 'VTKLinTim', 'Switch to make one animation for all LinTimes together (1) or separate animations for each LinTimes(2)', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

   CALL ReadVar( UnIn, InputFile, VTKLinTimes1, 'VTKLinTimes1', 'If VTKLinTim=2, visualize modes at LinTimes(1) only?', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )


   CALL ReadVar( UnIn, InputFile, VTK_modes%VTKLinPhase, 'VTKLinPhase', 'Phase when making one animation for all LinTimes together (used only when VTKLinTim=1)', ErrStat2, ErrMsg2, UnEc )
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

! overwrite these based on inputs:

      if (VTK_modes%VTKLinTim == 2) then
         !VTK_modes%VTKLinPhase = 0      ! "Phase when making one animation for all LinTimes together (used only when VTKLinTim=1)" -

         if (VTKLinTimes1) then
            VTK_modes%VTKNLinTimes = 1
         else
            VTK_modes%VTKNLinTimes = p_FAST%NLinTimes
         end if
      else
         VTK_modes%VTKNLinTimes = p_FAST%NLinTimes
      end if

contains
   SUBROUTINE Cleanup()
      IF (UnIn > 0) CLOSE(UnIn)
   END SUBROUTINE Cleanup

END SUBROUTINE ReadModeShapeFile

!----------------------------------------------------------------------------------------------------------------------------------
!> This routine sets the inputs required for ServoDyn from an external source (Simulink)
SUBROUTINE SrvD_SetExternalInputs(p_FAST, m_FAST, u_SrvD)

   TYPE(FAST_ParameterType),  INTENT(IN)     :: p_FAST       !< Glue-code simulation parameters
   TYPE(FAST_MiscVarType),    INTENT(IN)     :: m_FAST       !< Glue-code misc variables (including inputs from external sources like Simulink)
   TYPE(SrvD_InputType),      INTENT(INOUT)  :: u_SrvD       !< ServoDyn Inputs at t

   INTEGER(IntKi)                            :: i            ! loop counter
   
   ! we are going to use extrapolated values because these external values from Simulink are at n instead of n+1
   u_SrvD%ExternalGenTrq       =  m_FAST%ExternInput%GenTrq     
   u_SrvD%ExternalElecPwr      =  m_FAST%ExternInput%ElecPwr    
   u_SrvD%ExternalYawPosCom    =  m_FAST%ExternInput%YawPosCom  
   u_SrvD%ExternalYawRateCom   =  m_FAST%ExternInput%YawRateCom 
   u_SrvD%ExternalHSSBrFrac    =  m_FAST%ExternInput%HSSBrFrac 

   if (ALLOCATED(u_SrvD%ExternalBlPitchCom)) then !there should be no reason this isn't allocated, but ExternalInflow is acting strange...
      do i=1,SIZE(u_SrvD%ExternalBlPitchCom)
         u_SrvD%ExternalBlPitchCom(i)   = m_FAST%ExternInput%BlPitchCom(i)
      end do
   end if

   if (ALLOCATED(u_SrvD%ExternalBlAirfoilCom)) then ! Added Blade Flap use with Simulink
      do i=1,SIZE(u_SrvD%ExternalBlAirfoilCom)
         u_SrvD%ExternalBlAirfoilCom(i)   = m_FAST%ExternInput%BlAirfoilCom(i)
      end do
   end if

   ! Cable controls
   if (ALLOCATED(u_SrvD%ExternalCableDeltaL)) then ! This is only allocated if cable control signals are requested
      do i=1,min(SIZE(u_SrvD%ExternalCableDeltaL),SIZE(m_FAST%ExternInput%CableDeltaL))
         u_SrvD%ExternalCableDeltaL(i) = m_FAST%ExternInput%CableDeltaL(i)
      end do
   end if

   if (ALLOCATED(u_SrvD%ExternalCableDeltaLdot)) then ! This is only allocated if cable control signals are requested
      do i=1,min(SIZE(u_SrvD%ExternalCableDeltaLdot),SIZE(m_FAST%ExternInput%CableDeltaLdot))
         u_SrvD%ExternalCableDeltaLdot(i) = m_FAST%ExternInput%CableDeltaLdot(i)
      end do
   end if

   ! StC controls
   ! This is a placeholder for where StC controls would be passed if they are enabled from Simulink

END SUBROUTINE SrvD_SetExternalInputs
!----------------------------------------------------------------------------------------------------------------------------------
!> Number of the first rotor that has a ServoDyn instance (0: none). In the Standard format every rotor has one when ServoDyn
!! is used; in the free-form format a controller can be on some of the rotors only.
INTEGER(IntKi) FUNCTION FAST_FirstSrvDRotor(p_FAST) RESULT(iRot)
   TYPE(FAST_ParameterType),  INTENT(IN)     :: p_FAST       !< Glue-code simulation parameters
   INTEGER(IntKi)                            :: i
   iRot = 0
   if (.not. allocated(p_FAST%RotSrvD)) return
   do i = 1, size(p_FAST%RotSrvD)
      if (p_FAST%RotSrvD(i)) then
         iRot = i
         return
      end if
   end do
END FUNCTION FAST_FirstSrvDRotor

!----------------------------------------------------------------------------------------------------------------------------------
END MODULE FAST_Subs
!----------------------------------------------------------------------------------------------------------------------------------
