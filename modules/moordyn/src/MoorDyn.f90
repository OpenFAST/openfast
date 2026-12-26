!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2020-2021 Alliance for Sustainable Energy, LLC
! Copyright (C) 2015-2019 Matthew Hall
!
!    This file is part of MoorDyn.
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
MODULE MoorDyn

   USE MoorDyn_Types
   USE MoorDyn_IO
   USE NWTC_Library
   USE MoorDyn_Line
   USE MoorDyn_Point
   USE MoorDyn_Rod
   USE MoorDyn_Body
   USE MoorDyn_Misc
   USE MoorDyn_SlipSupport
   

   IMPLICIT NONE

   PRIVATE

   TYPE(ProgDesc), PARAMETER            :: MD_ProgDesc = ProgDesc( 'MoorDyn', 'v2.3.8', '2025-02-27' )

   INTEGER(IntKi), PARAMETER            :: wordy = 0   ! verbosity level. >1 = more console output

   PUBLIC :: MD_Init
   PUBLIC :: MD_UpdateStates
   PUBLIC :: MD_InitStatesFromInput
   PUBLIC :: MD_CalcOutput
   PUBLIC :: MD_CalcContStateDeriv
   PUBLIC :: MD_End
   PUBLIC :: MD_JacobianPContState 
   PUBLIC :: MD_JacobianPInput 
   PUBLIC :: MD_JacobianPDiscState 
   PUBLIC :: MD_JacobianPConstrState 

CONTAINS

   !=========================================   MD_Init   ===================================
   SUBROUTINE MD_Init(InitInp, u, p, x, xd, z, other, y, m, DTcoupling, InitOut, ErrStat, ErrMsg)

      IMPLICIT NONE

      TYPE(MD_InitInputType),       INTENT(IN   )  :: InitInp     ! INTENT(INOUT) : Input data for initialization routine
      TYPE(MD_InputType),           INTENT(  OUT)  :: u           ! INTENT( OUT) : An initial guess for the input; input mesh must be defined
      TYPE(MD_ParameterType),       INTENT(  OUT)  :: p           ! INTENT( OUT) : Parameters
      TYPE(MD_ContinuousStateType), INTENT(  OUT)  :: x           ! INTENT( OUT) : Initial continuous states
      TYPE(MD_DiscreteStateType),   INTENT(  OUT)  :: xd          ! INTENT( OUT) : Initial discrete states
      TYPE(MD_ConstraintStateType), INTENT(  OUT)  :: z           ! INTENT( OUT) : Initial guess of the constraint states
      TYPE(MD_OtherStateType),      INTENT(  OUT)  :: other       ! INTENT( OUT) : Initial other states
      TYPE(MD_OutputType),          INTENT(  OUT)  :: y           ! INTENT( OUT) : Initial system outputs (outputs are not calculated; only the output mesh is initialized)
      TYPE(MD_MiscVarType),         INTENT(  OUT)  :: m           ! INTENT( OUT) : Initial misc/optimization variables
      REAL(DbKi),                   INTENT(INOUT)  :: DTcoupling  ! Coupling interval in seconds: the rate that Output is the actual coupling interval
      TYPE(MD_InitOutputType),      INTENT(  OUT)  :: InitOut     ! Output for initialization routine
      INTEGER(IntKi),               INTENT(  OUT)  :: ErrStat     ! Error status of the operation
      CHARACTER(*),                 INTENT(  OUT)  :: ErrMsg      ! Error message if ErrStat /= ErrID_None

      ! local variables
      TYPE(MD_InputFileType)                       :: InputFileDat   ! Data read from input file for setup, but not stored after Init
      type(FileInfoType)                           :: FileInfo_In    !< The derived type for holding the full input file for parsing -- we may pass this in the future
  !    CHARACTER(1024)                              :: priPath        ! The path to the primary MoorDyn input file
      REAL(DbKi)                                   :: t              ! instantaneous time, to be used during IC generation
      INTEGER(IntKi)                               :: l              ! index
      INTEGER(IntKi)                               :: il             ! index
      INTEGER(IntKi)                               :: iil            ! index
      INTEGER(IntKi)                               :: Success        ! flag for checking whether line is attached to failure point
      REAL(DbKi)                                   :: hSeg           ! segment length used to size slip support kernels
      LOGICAL                                      :: FailAllLines   ! flag for a failure that lists all lines of a free point
      INTEGER(IntKi)                               :: I              ! Current line number of input file 
      INTEGER(IntKi)                               :: J              ! index
      INTEGER(IntKi)                               :: K              ! index
      INTEGER(IntKi)                               :: Itemp          ! index
      INTEGER(IntKi)                               :: Itemp2           ! index
      INTEGER(IntKi)                               :: iTurb          ! index for turbine in FAST.Farm applications
      INTEGER(IntKi)                               :: Converged      ! flag indicating whether the dynamic relaxation has converged
      INTEGER(IntKi)                               :: N              ! convenience integer for readability: number of segments in the line
      INTEGER(IntKi)                               :: nComp          ! number of force components per point of an external force time series (3, or 6 for bodies)
!      REAL(ReKi)                                   :: rPos(3)        ! array for setting fairlead reference positions in mesh
      REAL(ReKi)                                   :: OrMat(3,3)     ! rotation matrix for setting fairlead positions correctly if there is initial platform rotation
      REAL(ReKi)                                   :: OrMat2(3,3)
      REAL(R8Ki)                                   :: OrMatRef(3,3)
      LOGICAL                                      :: UseInitMotion  ! initial poses of coupled objects come from InitInp%CplInitMotion instead of PtfmInit
      TYPE(MeshType)                               :: InitMotion     ! coupled-object reference points, displaced by mapping InitInp%CplInitMotion onto them
      TYPE(MeshMapType)                            :: InitMotionMap  ! mapping from InitInp%CplInitMotion to InitMotion
      REAL(DbKi), ALLOCATABLE                      :: FairTensIC(:,:)! array of size nCpldCons, 3 to store three latest fairlead tensions of each line
!      CHARACTER(20)                                :: TempString     ! temporary string for incidental use
      INTEGER(IntKi)                               :: ErrStat2       ! Error status of the operation
      CHARACTER(ErrMsgLen)                         :: ErrMsg2        ! Error message if ErrStat2 /= ErrID_None
      
      REAL(DbKi)                                      :: dtM         ! actual mooring dynamics time step
      INTEGER(IntKi)                                  :: NdtM        ! number of time steps to integrate through with RK2
!      INTEGER(IntKi)                                  :: ntWave      ! number of time steps of wave data
      LOGICAL                                       :: compVIV     ! flag to check if simulating VIV
      LOGICAL                                       :: compVisco   ! flag to check if simulating viscoelastic line
      LOGICAL                                       :: compExtLdTs ! flag to check if an external load is given as a time series
      LOGICAL                                       :: compAttach  ! flag to check if any attachment events are specified

      TYPE(MD_InputType)    :: u_array(1)    ! a size-one array for u to make call to TimeStep happy
      REAL(DbKi)            :: t_array(1)    ! a size-one array saying time is 0 to make call to TimeStep happy  
      TYPE(MD_InputType)                                  :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step



      CHARACTER(MaxWrScrLen)                       :: Message
      
      ! Local variables for reading file input (Previously in MDIO_ReadInput)
      INTEGER(IntKi)               :: UnEc                 ! The local unit number for this module's echo file
!      INTEGER(IntKi)               :: UnOut    ! for outputing wave kinematics data
!      CHARACTER(200)               :: Frmt     ! a string to hold a format statement

!      CHARACTER(1024)              :: EchoFile             ! Name of MoorDyn echo file
      CHARACTER(1024)              :: Line                 ! String to temporarially hold value of read line
      CHARACTER(20)                :: LineOutString        ! String to temporarially hold characters specifying line output options
      CHARACTER(20)                :: OptString            ! String to temporarially hold name of option variable
      CHARACTER(40)                :: OptValue             ! String to temporarially hold value of options variable input
      CHARACTER(40)                :: tSchemeString = 'RK2'! String to temporarially hold value of tScheme variable input (initial string sets RK2 as default if not provided by user)
      CHARACTER(40)                :: DepthValue           ! Temporarily stores the optional WtrDpth setting for MD, which could be a number or a filename
      CHARACTER(40)                :: WaterKinValue        ! Temporarily stores the optional WaterKin setting for MD, which is typically a filename
      INTEGER(IntKi)               :: nOpts                ! number of options lines in input file
      INTEGER(IntKi)               :: nPortsInFile         ! highest port number among the "Port<N>" attachments in the input file
      INTEGER(IntKi)               :: iPort                ! port (coupling mesh) that a coupled object is on
      REAL(ReKi)                   :: PtfmInit6(6)         ! initial platform pose of one turbine or port
      CHARACTER(1024)              :: TempString1          !
      CHARACTER(1024)              :: TempString2          !
      CHARACTER(1024)              :: TempString3          !
      CHARACTER(1024)              :: TempString4          !
      CHARACTER(1024)              :: TempString5          !
      CHARACTER(1024)              :: TempString6          !
      CHARACTER(1024)              :: TempStrings(6)       ! Array of 6 strings used when parsing comma-separated items
!      CHARACTER(1024)              :: FileName             !
      LOGICAL                      :: hasSyrope = .FALSE.  ! flag for if a line type has a Syrope model specified
      LOGICAL                      :: hasSyropeICs = .FALSE. ! flag for whether any line type uses Syrope model


      REAL(DbKi)                   :: depth                ! local water depth interpolated from bathymetry grid [m]
      Real(DbKi)                   :: nvec(3)              ! local seabed surface normal vector (positive out)
      
      
      CHARACTER(25)                 :: let1                ! strings used for splitting and parsing identifiers
      CHARACTER(25)                 :: num1
      CHARACTER(25)                 :: let2
      CHARACTER(25)                 :: num2
      CHARACTER(25)                 :: let3
      
      REAL(DbKi)                    :: tempArray(6)
      REAL(ReKi)                    :: rRef(6)             ! used to pass positions to mesh (real type precision)
      REAL(DbKi)                    :: rRefDub(3)
      
      INTEGER(IntKi)               :: TempIDnums(100)      ! array to hold IdNums of controlled lines for each CtrlChan
      
      ! for reading output channels
      CHARACTER(ChanLen),ALLOCATABLE :: OutList(:)          ! array of output channel request (moved here from InitInput)
      INTEGER                       :: MaxAryLen = 1000    ! Maximum length of the array being read
      INTEGER                       :: NumWords            ! Number of words contained on a line
      INTEGER                       :: Nx
      INTEGER                       :: QuoteCh                                     ! Character position.
      CHARACTER(*), PARAMETER       :: RoutineName = 'MD_Init'

      ! for Syrope working curves
      CHARACTER(1024)              :: owcPath              !
      CHARACTER(1024)              :: wcFormula            !
      REAL(DbKi)                   :: wcK1                 !
      REAL(DbKi)                   :: wcK2                 !

      ! for Syrope line initial conditions
      REAL(DbKi)                   :: Tmax0
      REAL(DbKi)                   :: Tmean0

      
      ! Initialize Err stat
      ErrStat = ErrID_None
      ErrMsg  = ""
      m%zeros6 = 0.0_DbKi

      ! Initialize the linearization error checking flags
      compVIV     = .FALSE.
      compVisco   = .FALSE.
      compExtLdTs = .FALSE.
      compAttach  = .FALSE.

      ! Initialize the NWTC Subroutine Library
      CALL NWTC_Init( )

      ! Display the module information
      CALL DispNVD( MD_ProgDesc )
      InitOut%Ver = MD_ProgDesc

      CALL WrScr('   This is MoorDyn v2, with significant input file changes from v1.')
      CALL DispCopyrightLicense( MD_ProgDesc%Name)


      !---------------------------------------------------------------------------------------------
      !                   Get all the inputs taken care of
      !---------------------------------------------------------------------------------------------

      p%RootName = TRIM(InitInp%RootName)//'.MD'  ! all files written from this module will have this root name

      ! set default values for the simulation settings
      ! these defaults are based on the glue code
      p%dtM0                 = DTcoupling      ! default to the coupling interval (but will likely need to be smaller)
      p%Tmax                 = InitInp%Tmax
      p%g                    = InitInp%g
      p%rhoW                 = InitInp%rhoW
      ! TODO:   add MSL2SWL from OpenFAST <<<<
      ! set the following to some defaults
      p%kBot                 = 3.0E6
      p%cBot                 = 3.0E5
      InputFileDat%dtIC      = 2.0_DbKi
      InputFileDat%TMaxIC    = 60.0_DbKi
      InputFileDat%CdScaleIC = 4.0_ReKi
      InputFileDat%threshIC  = 0.01_ReKi
      p%WaveKin              = 0_IntKi
      p%Current              = 0_IntKi
      p%dtOut                = 0.0_DbKi
      p%mu_kT                = 0.0_DbKi
      p%mu_kA                = 0.0_DbKi
      p%mc                   = 1.0_DbKi
      p%cv                   = 200.0_DbKi
      p%VisMeshes            = InitInp%VisMeshes   ! Visualization meshes requested by glue code
      DepthValue = ""  ! Start off as empty string, to only be filled if MD setting is specified (otherwise InitInp%WtrDepth is used)
                       ! DepthValue and InitInp%WtrDepth are processed later by setupBathymetry.
      WaterKinValue = ""

      ! Read in the SeaState wave field pointer for wave kinematics (regardless if kinematics are enabled in MD or not)
      p%WaveField => InitInp%WaveField 
      
      m%PtfmInit = InitInp%PtfmInit(:,1)   ! is this copying necssary in case this is an individual instance in FAST.Farm?

      ! Check if this MoorDyn instance is being run from FAST.Farm (indicated by FarmSize > 0)
      !
      ! NOTE: p%nTurbines is the number of coupling meshes (u%CoupledKinematics, y%CoupledLoads) and is reused for two
      ! applications. With FAST.Farm (p%FarmMode) it is the number of turbines. Otherwise it is the number of ports,
      ! i.e., the highest N among the Port<N> attachments of the input file (1 if there are none). The same holds for
      ! everything indexed by it (iTurb loops, p%nCpldBodies, p%nCpldRods, p%nCpldPoints, m%Cpld*Is). The variable may
      ! be renamed later to something that fits both applications. Use p%FarmMode, not p%nTurbines > 1, to test for
      ! FAST.Farm.
      p%FarmMode = InitInp%FarmSize > 0
      if (p%FarmMode) then
         CALL WrScr('   >>> MoorDyn is running in array mode <<< ')
         ! could make sure the size of this is right: SIZE(InitInp%FarmCoupledKinematics)  
         p%nTurbines = InitInp%FarmSize
      else ! FarmSize==0 indicates normal, FAST module mode
         p%nTurbines = 1  ! one coupling mesh, unless the input file attaches objects to numbered ports (set after the first pass through the file)
      END IF
      nPortsInFile = 0

      
      !---------------------------------------------------------------------------------------------
      !            read input file and create cross-referenced mooring system objects
      !---------------------------------------------------------------------------------------------
      


      CALL WrScr( '  Parsing MoorDyn input file: '//trim(InitInp%FileName) )


      ! -----------------------------------------------------------------
      ! Read the primary MoorDyn input file, or copy from passed input
      if (InitInp%UsePrimaryInputFile) then
         ! Read the entire input file, minus any comment lines, into the FileInfo_In
         ! data structure in memory for further processing.
         call ProcessComFile( InitInp%FileName, FileInfo_In, ErrStat2, ErrMsg2 )
         CALL GetPath( InitInp%FileName, p%PriPath )    ! Input files will be relative to the path where the primary input file is located.
      else
         call NWTC_Library_CopyFileInfoType( InitInp%PassedPrimaryInputData, FileInfo_In, MESH_NEWCOPY, ErrStat2, ErrMsg2 )
         p%PriPath = ""
      endif
      if (Failed()) return;

      ! For diagnostic purposes, the following can be used to display the contents
      ! of the FileInfo_In data structure.
      !call Print_FileInfo_Struct( CU, FileInfo_In ) ! CU is the screen -- different number on different systems.

      !  Parse the FileInfo_In structure of data from the inputfile into the InitInp%InputFile structure
      !   CALL ParsePrimaryFileInfo_BuildModel( PriPath, InitInp, FileInfo_In, InputFileDat, p, m, UnEc, ErrStat2, ErrMsg2 )
      !   if (Failed()) return;




      !NOTE: This could be split into a separate routine for easier to read code
      !-------------------------------------------------------------------------------------------------
      ! Parsing of input file from the FileInfo_In data structure
      !     -  FileInfo_Type is essentially a string array with some metadata.
      !-------------------------------------------------------------------------------------------------

      UnEc = -1
      nOpts = 0         ! Setting here rather than implied save


      ! ----------------- go through file contents a first time, counting each entry -----------------------

      i  = 0  ! set line number counter to before first line
      Line = NextLine(i);     ! Get the line and increment counter.  See description of routine. 
      
      do while ( i <= FileInfo_In%NumLines )

         if (INDEX(Line, "ECHO") > 0) then
            ! check for Echo flag and if so, throw message suggesting write log
            ErrStat2 = ErrID_Info
            ErrMsg2 = 'MoorDyn does not support ECHO. Instead, enable the log file by setting WriteLog > 0.'
            CALL CheckError( ErrStat2, ErrMsg2 )
         end if

         if (INDEX(Line, "---") > 0) then ! look for a header line

            if ( ( INDEX(Line, "LINE DICTIONARY") > 0) .or. ( INDEX(Line, "LINE TYPES") > 0) ) then ! if line dictionary header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nLineTypes = p%nLineTypes + 1
                  Line = NextLine(i)
               END DO

            else if ( (INDEX(Line, "ROD DICTIONARY") > 0) .or. ( INDEX(Line, "ROD TYPES") > 0) ) then ! if rod dictionary header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nRodTypes = p%nRodTypes + 1
                  Line = NextLine(i)
               END DO

            else if ((INDEX(Line, "BODIES") > 0 ) .or. (INDEX(Line, "BODY LIST") > 0 ) .or. (INDEX(Line, "BODY PROPERTIES") > 0 )) then

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nBodies = p%nBodies + 1
                  call CountPort(Line, 2)   ! attachment in column 2
                  Line = NextLine(i)
               END DO

            else if ((INDEX(Line, "RODS") > 0 ) .or. (INDEX(Line, "ROD LIST") > 0) .or. (INDEX(Line, "ROD PROPERTIES") > 0)) then ! if rod properties header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nRods = p%nRods + 1
                  call CountPort(Line, 3)   ! attachment in column 3
                  Line = NextLine(i)
               END DO

            else if ((INDEX(Line, "POINTS") > 0 ) .or. (INDEX(Line, "CONNECTION PROPERTIES") > 0) .or. (INDEX(Line, "NODE PROPERTIES") > 0) .or. (INDEX(Line, "POINT PROPERTIES") > 0) .or. (INDEX(Line, "POINT LIST") > 0) ) then ! if node properties header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nPoints = p%nPoints + 1
                  call CountPort(Line, 2)   ! attachment in column 2
                  Line = NextLine(i)
               END DO

            else if ((INDEX(Line, "LINES") > 0 ) .or. (INDEX(Line, "LINE PROPERTIES") > 0) .or. (INDEX(Line, "LINE LIST") > 0) ) then ! if line properties header

               ! skip following two lines (label line and unit line)
               i=i+2
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nLines = p%nLines + 1
                  Line = NextLine(i)
               END DO
            
            else if ((INDEX(Line, "SYROPE IC") > 0) ) then ! if Syrope Line initial conditions

               IF (wordy > 1) print *, "   Reading Syrope line initial conditions: ";
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nSyropeLineICs = p%nSyropeLineICs + 1
                  Line = NextLine(i)
               END DO

            else if (INDEX(Line, "EXTERNAL LOADS") > 0) then ! if external load and damping header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nExtLds = p%nExtLds + 1
                  Line = NextLine(i)
               END DO

            else if (INDEX(Line, "ATTACHMENT EVENTS") > 0) then ! if attachment events header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nAttachs = p%nAttachs + 1
                  Line = NextLine(i)
               END DO

            else if (INDEX(Line, "CONTROL") > 0) then ! if control conditions header

               IF (wordy > 1) print *, "   Reading control channels: ";
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nCtrlChans = p%nCtrlChans + 1
                  Line = NextLine(i)
               END DO
               
            else if (INDEX(Line, "FAILURE") > 0) then ! if failure conditions header

               IF (wordy > 1) print *, "   Reading failure conditions: ";
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! find how many elements of this type there are
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nFails = p%nFails + 1
                  Line = NextLine(i)
               END DO
               
            else if (INDEX(Line, "SLIP SUPPORT") > 0) then ! if slip support header

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  p%nSlips = p%nSlips + 1
                  Line = NextLine(i)
               END DO
               
               
            else if (INDEX(Line, "OPTIONS") > 0) then ! if options header

               IF (wordy > 0) print *, "Reading Options"
               
               ! don't skip any lines (no column headers for the options section)               
               ! process each line in this section
               Line = NextLine(i)
               DO while (INDEX(Line, "---") == 0) ! while we DON'T find another header line
                  
                  ! parse out entries:  value, option keyword
                  READ(Line,*,IOSTAT=ErrStat2) OptValue, OptString  ! look at first two entries, ignore remaining words in line, which should be comments
                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read options.', ErrStat, ErrMsg, RoutineName ) ! would be nice to specify which line had the error
                     CALL CleanUp()
                     RETURN
                  END IF
                              
                  CALL Conv2UC(OptString)

                  ! check all possible options types and see if OptString is one of them, in which case set the variable.
                  if ( OptString == 'WRITELOG') THEN
                     read (OptValue,*) p%writeLog
                     if (p%writeLog > 0) then   ! if not zero, open a log file for output
                        CALL GetNewUnit( p%UnLog )
                        CALL OpenFOutFile ( p%UnLog, TRIM(p%RootName)//'.log', ErrStat2, ErrMsg2 )
                        IF ( ErrStat2 > AbortErrLev ) THEN
                           ErrMsg2 = ' Failed to open MoorDyn log file: '//TRIM(ErrMsg2)
                           CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
                        END IF
                        write(p%UnLog,'(A)', IOSTAT=ErrStat2) "MoorDyn v2 log file with output level "//TRIM(Num2LStr(p%writeLog))
                        write(p%UnLog,'(A)', IOSTAT=ErrStat2) "Note: options above the writeLog line in the input file will not be recorded."
                        write(p%UnLog,'(A)', IOSTAT=ErrStat2) " Input File Summary:"
                     end if
                  else if ( OptString == 'DTM') THEN
                     read (OptValue,*) p%dtM0 
                  else if ( OptString == 'TSCHEME') THEN
                     read (OptValue,*) tSchemeString
                  else if ( OptString == 'G') then
                     read (OptValue,*) p%g
                  else if (( OptString == 'RHOW') .or. ( OptString == 'RHO')) then
                     read (OptValue,*) p%rhoW
                  else if (( OptString == 'WTRDPTH') .or. ( OptString == 'DEPTH') .or. ( OptString == 'WATERDEPTH')) then
                     read (OptValue,*) DepthValue    ! water depth input read in as a string to be processed by setupBathymetry
                  else if (( OptString == 'KBOT') .or. ( OptString == 'KB'))  then
                     read (OptValue,*) p%kBot
                  else if (( OptString == 'CBOT') .or. ( OptString == 'CB'))  then
                     read (OptValue,*) p%cBot
                  else if ( OptString == 'DTIC')  then
                     read (OptValue,*) InputFileDat%dtIC
                  else if ( OptString == 'TMAXIC')  then
                     read (OptValue,*) InputFileDat%TMaxIC
                  else if ( OptString == 'CDSCALEIC')  then
                     read (OptValue,*) InputFileDat%CdScaleIC
                  else if ( OptString == 'THRESHIC')  then
                     read (OptValue,*) InputFileDat%threshIC
                  else if ( OptString == 'WATERKIN')  then
                     read (OptValue,*) WaterKinValue
                  else if ( OptString == 'DTOUT')  then
                     read (OptValue,*) p%dtOut
                  else if ( OptString == 'MU_KT')  then
                     read (OptValue,*) p%mu_kT
                  else if ( OptString == 'MU_KA')  then
                     read (OptValue,*) p%mu_kA
                  else if ( OptString == 'MC')  then
                     read (OptValue,*) p%mc
                  else if (( OptString == 'CV') .or. (OptString == 'FRICDAMP'))  then
                     read (OptValue,*) p%cv
                  else if ( OptString == 'INERTIALF')  then
                     read (OptValue,*) p%inertialF
                  else if ( OptString == 'INERTIALF_RAMPT') then
                     read (OptValue,*) p%inertialF_rampT
                  else if ( OptString == 'WAVEKIN_RAMPT') then 
                     read (OptValue,*) p%waveKin_rampT
                  else if ( OptString == 'OUTSWITCH') then
                     read (OptValue,*) p%OutSwitch
                  else if ( OptString == 'DISABLEOUTTIME') then
                     read (OptValue,*) p%disableOutTime
                  else
                     ErrStat2 = ErrID_Warn
                     ErrMsg2 = 'Unable to interpret input '//trim(OptString)//' in OPTIONS section.'
                     CALL CheckError( ErrStat2, ErrMsg2 )
                  end if

                  nOpts = nOpts + 1
                  Line = NextLine(i)

               END DO

               ! extract dtCoupling from input and warn if dtOut is invalid
               p%dtCoupling = DTcoupling  ! store coupling time step for use in updatestates
               IF (p%dtOut > 0.0_DbKi .and. p%dtOut < DTcoupling) THEN
                  ErrStat2 = ErrID_Info
                  ErrMsg2 = 'MoorDyn dtOut is less than the coupling time step. Output will be written at the coupling time step.'
                  CALL CheckError( ErrStat2, ErrMsg2 )
               END IF
               
               if (p%writeLog > 1) then
                  write(p%UnLog, '(A)'        ) "  - Options List:"
                  write(p%UnLog, '(A17,f12.4)') "   dtm      : ", p%dtM0 
                  write(p%UnLog, '(A17,A)'    ) "   tScheme  : ", tSchemeString
                  write(p%UnLog, '(A17,f12.4)') "   g        : ", p%g
                  write(p%UnLog, '(A17,f12.4)') "   rhoW     : ", p%rhoW
                  write(p%UnLog, '(A17,A)'    ) "   Depth    : ", DepthValue    ! water depth input read in as a string to be processed by setupBathymetry
                  write(p%UnLog, '(A17,f12.4)') "   kBot     : ", p%kBot
                  write(p%UnLog, '(A17,f12.4)') "   cBot     : ", p%cBot
                  write(p%UnLog, '(A17,f12.4)') "   dtIC     : ", InputFileDat%dtIC
                  write(p%UnLog, '(A17,f12.4)') "   TMaxIC   : ", InputFileDat%TMaxIC
                  write(p%UnLog, '(A17,f12.4)') "   CdScaleIC: ", InputFileDat%CdScaleIC
                  write(p%UnLog, '(A17,f12.4)') "   threshIC : ", InputFileDat%threshIC
                  write(p%UnLog, '(A17,A)'    ) "   WaterKin : ", WaterKinValue
                  write(p%UnLog, '(A17,f12.4)') "   dtOut    : ", p%dtOut
                  write(p%UnLog, '(A17,f12.4)') "   mu_kT    : ", p%mu_kT
                  write(p%UnLog, '(A17,f12.4)') "   mu_kA    : ", p%mu_kA
                  write(p%UnLog, '(A17,f12.4)') "   mc       : ", p%mc
                  write(p%UnLog, '(A17,f12.4)') "   cv       : ", p%cv
               end if

            else if (INDEX(Line, "OUTPUT") > 0) then ! if output header

               ! we don't need to count this section...

               Line = NextLine(i)


            else  ! otherwise ignore this line that isn't a recognized header line and read the next line
               Line = NextLine(i)
            end if

         else ! otherwise ignore this line, which doesn't have the "---" or header line and read the next line
            Line = NextLine(i)
         end if
     
      end do

      p%nPointsExtra = p%nPoints + p%nFails      ! size of the point arrays: each line failure gets a point for the detached line ends

      ! Number of coupling meshes. In FAST.Farm array mode there is one per turbine. Otherwise there is one per port:
      ! objects with the attachment "Port<N>" are coupled through mesh N ("Coupled" and "Vessel" objects through mesh 1),
      ! so the input file sets the number of ports and a glue code can connect each port to a different module.
      ! Ports are numbered from 1 without gaps and each has at least one coupled object, so the highest port number cannot
      ! exceed the number of objects that can be coupled. This is checked here, before the arrays for each port are
      ! allocated, so that a mistyped port number is reported as such.
      if (.not. p%FarmMode .and. nPortsInFile > p%nBodies + p%nRods + p%nPoints) then
         ErrMsg2 = ' The input file uses Port'//trim(Num2LStr(nPortsInFile))//', but it has only '// &
                   trim(Num2LStr(p%nBodies + p%nRods + p%nPoints))//' bodies, rods and points in total. Ports must be numbered from 1 without gaps.'
         CALL CheckError(ErrID_Fatal, ErrMsg2)
         RETURN
      end if
      if (.not. p%FarmMode) p%nTurbines = max(1, nPortsInFile)

      ! allocate some parameter arrays that are for each turbine or port (size 1 if regular OpenFAST use without numbered ports)
      allocate( p%nCpldBodies(     p%nTurbines)) 
      allocate( p%nCpldRods  (     p%nTurbines)) 
      allocate( p%nCpldPoints  (     p%nTurbines)) 
      allocate( p%TurbineRefPos(3, p%nTurbines))
      
      ! initialize the arrays (to zero, except for passed in farm turbine reference positions)
      p%nCpldBodies = 0
      p%nCpldRods   = 0
      p%nCpldPoints   = 0
      
      if (p%FarmMode) then
         p%TurbineRefPos = InitInp%TurbineRefPos  ! copy over turbine reference positions for later use
      else    
         p%TurbineRefPos = 0.0_DbKi               ! for now assuming this is zero for FAST use
      end if

      IF (wordy > 0) print *, "  Identified ", p%nLineTypes  , "LineTypes in input file."
      IF (wordy > 0) print *, "  Identified ", p%nRodTypes   , "RodTypes in input file."
      IF (wordy > 0) print *, "  Identified ", p%nBodies     , "Bodies in input file."
      IF (wordy > 0) print *, "  Identified ", p%nRods       , "Rods in input file."
      IF (wordy > 0) print *, "  Identified ", p%nPoints   , "Points in input file."
      IF (wordy > 0) print *, "  Identified ", p%nLines      , "Lines in input file."
      IF (wordy > 0) print *, "  Identified ", nOpts         , "Options in input file."


      ! set up seabed bathymetry
      CALL setupBathymetry(p, DepthValue, InitInp%WtrDepth, m%BathymetryGrid, m%BathGrid_Xs, m%BathGrid_Ys, ErrStat2, ErrMsg2)
      CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
      CALL getDepthFromBathymetry(m%BathymetryGrid, m%BathGrid_Xs, m%BathGrid_Ys, 0.0_DbKi, 0.0_DbKi, p%WtrDpth, nvec)  ! set depth at 0,0 as nominal for waves etc
      
      
      ! set up wave and current kinematics 
      CALL setupWaterKin(WaterKinValue, p, InitInp%Tmax, ErrStat2, ErrMsg2); if(Failed()) return

      ! set up time integration method
      CALL Conv2UC(tSchemeString)
      IF (tSchemeString == 'RK2') THEN
         p%tScheme = 0
      ELSEIF (tSchemeString == 'RK4') THEN 
         p%tScheme = 1
      ELSE 
         CALL SetErrStat( ErrID_Fatal, 'Unrecognized tScheme option: '//tSchemeString//' Only RK2 and RK4 supported in MD-F', ErrStat, ErrMsg, RoutineName )
         CALL CleanUp()
         RETURN
      ENDIF


      ! ----------------------------- misc checks to be sorted -----------------------------


    ! make sure nLineTypes isn't zero
    IF ( p%nLineTypes < 1 ) THEN
       CALL SetErrStat( ErrID_Fatal, 'nLineTypes parameter must be greater than zero.', ErrStat, ErrMsg, RoutineName )
       CALL CleanUp()
       RETURN
    END IF
    
    ! make sure NLines is at least one
    IF ( p%NLines < 1 ) THEN
       CALL SetErrStat( ErrID_Fatal, 'NLines parameter must be at least 1.', ErrStat, ErrMsg, RoutineName )
       CALL CleanUp()
       RETURN
    END IF


    
    

      ! ----------------------------- allocate necessary arrays ----------------------------


      ! Allocate object arrays

      ALLOCATE(m%LineTypeList(p%nLineTypes), STAT = ErrStat2 ); if(AllocateFailed("LineTypeList")) return
      ALLOCATE(m%RodTypeList( p%nRodTypes ), STAT = ErrStat2 ); if(AllocateFailed("LineTypeList")) return
               
      ALLOCATE(m%BodyList(    p%nBodies   ), STAT = ErrStat2 ); if(AllocateFailed("BodyList"    )) return
      ALLOCATE(m%RodList(     p%nRods     ), STAT = ErrStat2 ); if(AllocateFailed("RodList"     )) return
      ALLOCATE(m%PointList( p%nPointsExtra), STAT = ErrStat2 ); if(AllocateFailed("PointList"   )) return
      ALLOCATE(m%LineList(    p%nLines    ), STAT = ErrStat2 ); if(AllocateFailed("LineList"    )) return
      ALLOCATE(m%ExtLdList(    p%nExtLds  ), STAT = ErrStat2 ); if(AllocateFailed("ExtLdList"   )) return
      ALLOCATE(m%FailList(    p%nFails    ), STAT = ErrStat2 ); if(AllocateFailed("FailList"    )) return
      ALLOCATE(m%SlipList(    p%nSlips    ), STAT = ErrStat2 ); if(AllocateFailed("SlipList"    )) return
    
      
      ! Allocate associated index arrays (note: some are allocated larger than will be used, for simplicity)
      ALLOCATE(m%BodyStateIs1(p%nBodies ), m%BodyStateIsN(p%nBodies ), STAT=ErrStat2); if(AllocateFailed("BodyStateIs1/N")) return
      ALLOCATE(m%RodStateIs1(p%nRods    ), m%RodStateIsN(p%nRods    ), STAT=ErrStat2); if(AllocateFailed("RodStateIs1/N" )) return
      ALLOCATE(m%PointStateIs1(p%nPointsExtra), m%PointStateIsN(p%nPointsExtra), STAT=ErrStat2); if(AllocateFailed("PointStateIs1/N" )) return
      ALLOCATE(m%LineStateIs1(p%nLines)  , m%LineStateIsN(p%nLines)  , STAT=ErrStat2); if(AllocateFailed("LineStateIs1/N")) return

      ALLOCATE(m%FreeBodyIs(   p%nBodies ),  STAT=ErrStat2); if(AllocateFailed("FreeBodyIs")) return
      ALLOCATE(m%FreeRodIs(    p%nRods   ),  STAT=ErrStat2); if(AllocateFailed("FreeRodIs")) return
      ALLOCATE(m%FreePointIs(p%nPointsExtra),  STAT=ErrStat2); if(AllocateFailed("FreePointIs")) return

      ALLOCATE(m%CpldBodyIs(p%nBodies , p%nTurbines), STAT=ErrStat2); if(AllocateFailed("CpldBodyIs")) return
      ALLOCATE(m%CpldRodIs( p%nRods   , p%nTurbines), STAT=ErrStat2); if(AllocateFailed("CpldRodIs")) return
      ALLOCATE(m%CpldPointIs(p%nPointsExtra, p%nTurbines), STAT=ErrStat2); if(AllocateFailed("CpldPointIs")) return


      ! ---------------------- now go through again and process file contents --------------------

      call Body_Setup( m%GroundBody, m%zeros6, p, ErrStat2, ErrMsg2)
      CALL CheckError( ErrStat2, ErrMsg2 )
      IF (ErrStat >= AbortErrLev) RETURN

      ! note: no longer worrying about "Echo" option
      
      Nx = 0  ! set state counter to zero
      i  = 0  ! set line number counter to before first line 
      Line = NextLine(i)
      
      do while ( i <= FileInfo_In%NumLines )
      
         if (INDEX(Line, "---") > 0) then ! look for a header line
             
            CALL Conv2UC(Line)  ! allow lowercase section header names as well

            !-------------------------------------------------------------------------------------------
            if ( ( INDEX(Line, "LINE DICTIONARY") > 0) .or. ( INDEX(Line, "LINE TYPES") > 0) ) then ! if line dictionary header
               
               IF (wordy > 0) print *, "Reading line types"
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each line
               DO l = 1,p%nLineTypes
                   
                   !read into a line
                   Line = NextLine(i)
                   
                   ! check for correct number of columns in current line
                   IF ( CountWords( Line ) < 10 ) THEN
                       CALL SetErrStat( ErrID_Fatal, ' Unable to parse Line type '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be at least 10 columns.', ErrStat, ErrMsg, RoutineName )
                       CALL CleanUp()
                       RETURN
                   END IF
                   
                   ! parse out entries: Name  Diam MassDenInAir EA cIntDamp EI    Cd  Ca  CdAx  CaAx  Cl  dF  cF
                   if (CountWords( Line ) == 10) then
                   READ(Line,*,IOSTAT=ErrStat2) m%LineTypeList(l)%name, m%LineTypeList(l)%d,  &
                      m%LineTypeList(l)%w, tempString1, tempString2, tempString3, &
                      m%LineTypeList(l)%Cdn, m%LineTypeList(l)%Can, m%LineTypeList(l)%Cdt, m%LineTypeList(l)%Cat
                   elseif (CountWords( Line ) == 11) then               
                     READ(Line,*,IOSTAT=ErrStat2) m%LineTypeList(l)%name, m%LineTypeList(l)%d,  &
                     m%LineTypeList(l)%w, tempString1, tempString2, tempString3, &
                     m%LineTypeList(l)%Cdn, m%LineTypeList(l)%Can, m%LineTypeList(l)%Cdt, m%LineTypeList(l)%Cat, m%LineTypeList(l)%Cl
                     m%LineTypeList(l)%dF = 0.08 ! set to default Thorsen synchronization range if not provided
                     m%LineTypeList(l)%cF = 0.18 ! set to default Thorsen synchronization centering if not provided
                   elseif (CountWords( Line ) == 13) then
                     READ(Line,*,IOSTAT=ErrStat2) m%LineTypeList(l)%name, m%LineTypeList(l)%d,  &
                     m%LineTypeList(l)%w, tempString1, tempString2, tempString3, &
                     m%LineTypeList(l)%Cdn, m%LineTypeList(l)%Can, m%LineTypeList(l)%Cdt, m%LineTypeList(l)%Cat, &
                     m%LineTypeList(l)%Cl, m%LineTypeList(l)%dF, m%LineTypeList(l)%cF
                   else 
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Line type '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must have 10, 11, or 13 columns.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                   endif

                   
                    IF ( ErrStat2 /= ErrID_None ) THEN
                      CALL SetErrStat( ErrID_Fatal, 'Failed to process line type inputs of entry '//trim(Num2LStr(l))//'. Check formatting and correct number of columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                   END IF
                   
                   !TODO: add check if %name is maximum length, which might indicate the full name was too long <<<
                   
                   ! process stiffness coefficients
                   CALL SplitByBars(tempString1, N, tempStrings)

                   ! check if the first entry follows the pattern "SYROPE:<filepath>" for a Syrope model
                   ! if so, enable the Syrope model for this line type
                   tempString5 = adjustl(tempStrings(1))
                   ! check length of tempString5 to out-of-bounds error
                   hasSyrope = (len(tempString5) > 7) .and. (tempString5(1:7) == 'SYROPE:')

                   if (hasSyrope) then
                      if (N /= 3) then
                         CALL SetErrStat( ErrID_Fatal, 'A line type EA entry for a SYROPE model must have exactly 3 (bar-separated) values.', ErrStat, ErrMsg, RoutineName )
                         CALL CleanUp()
                         RETURN
                      end if

                      m%LineTypeList(l)%ElasticMod = 4
                      read(tempStrings(2), *) m%LineTypeList(l)%alphaMBL
                      read(tempStrings(3), *) m%LineTypeList(l)%vbeta

                      tempString6 = adjustl(tempString5(8:)) ! get the filepath of the SYROPE curves
                      IF ( PathIsRelative( tempString6 ) ) THEN
                         tempString6 = TRIM(p%PriPath)//TRIM(tempString6)
                      END IF
                      
                      CALL MD_ReadSyropeWorkingCurves(tempString6, owcPath, wcFormula, wcK1, wcK2, ErrStat2, ErrMsg2)
                      IF (ErrStat2 >= AbortErrLev) THEN
                         ErrMsg2 = 'Failed to read SYROPE working curves for line type '//trim(Num2LStr(l))//'.'//NewLine//TRIM(ErrMsg2)
                      END IF
                      CALL CheckError( ErrStat2, ErrMsg2 )
                      IF (ErrStat >= AbortErrLev) RETURN
                      ErrStat2 = ErrID_None
                      ErrMsg2 = ''

                      if (wordy > 0) print *, "  Read Syrope working curve for Line type ", trim(Num2LStr(l))

                      if (trim(wcFormula) == 'LINEAR') then
                          m%LineTypeList(l)%syropeWCForm = 1
                      else if (trim(wcFormula) == 'QUADRATIC') then
                          m%LineTypeList(l)%syropeWCForm = 2
                      else if (trim(wcFormula) == 'EXP') then
                          m%LineTypeList(l)%syropeWCForm = 3
                      end if
                      m%LineTypeList(l)%syropeWCK1 = wcK1
                      m%LineTypeList(l)%syropeWCK2 = wcK2

                      ! get the original working curve from the loopup table owcPath
                      CALL getCoefficientOrCurve(owcPath, m%LineTypeList(l)%EA,  &
                                                           m%LineTypeList(l)%nEApoints, &
                                                           m%LineTypeList(l)%stiffXs,   &
                                                           m%LineTypeList(l)%stiffYs,  ErrStat2, ErrMsg2, p%PriPath)
                      CALL CheckError( ErrStat2, ErrMsg2 )
                      IF (ErrStat >= AbortErrLev) RETURN

                      hasSyrope = .false. ! reset hasSyrope flag for later use when processing

                   else ! process other visco-elastic or normal cases

                     if (N > 3) then
                        CALL SetErrStat( ErrID_Fatal, 'A line type EA entry can have at most 3 (bar-separated) values.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     else if (N==3) then                               ! visco-elastic case, load dependent dynamic stiffness!
                        m%LineTypeList(l)%ElasticMod = 3
                        read(tempStrings(2), *) m%LineTypeList(l)%alphaMBL
                        read(tempStrings(3), *) m%LineTypeList(l)%vbeta
                     else if (N==2) then                               ! visco-elastic case, constant dynamic stiffness!
                        m%LineTypeList(l)%ElasticMod = 2
                        read(tempStrings(2), *) m%LineTypeList(l)%EA_D 
                     else
                        m%LineTypeList(l)%ElasticMod = 1                ! normal case
                     end if
                     ! get the regular/static coefficient or relation in all cases (can be from a lookup table)
                     CALL getCoefficientOrCurve(tempStrings(1), m%LineTypeList(l)%EA,     &
                                                            m%LineTypeList(l)%nEApoints, &
                                                            m%LineTypeList(l)%stiffXs,   &
                                                            m%LineTypeList(l)%stiffYs,  ErrStat2, ErrMsg2, p%PriPath)
                     CALL CheckError( ErrStat2, ErrMsg2 )
                     IF (ErrStat >= AbortErrLev) RETURN
                   end if

                   
                   ! process damping coefficients 
                   CALL SplitByBars(tempString2, N, tempStrings)
                   if (N > m%LineTypeList(l)%ElasticMod) then
                      CALL SetErrStat( ErrID_Fatal, 'A line type BA entry cannot have more (bar-separated) values than its EA entry.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                   else if (N==2) then                               ! visco-elastic case when two BA values provided
                      read(tempStrings(2), *) m%LineTypeList(l)%BA_D 
                   else if (m%LineTypeList(l)%ElasticMod > 1) then  ! case where there is no dynamic damping for viscoelastic model (will it work)?
                      CALL WrScr("Warning, viscoelastic model being used with zero damping on the dynamic stiffness.")
                      if (p%writeLog > 0) then
                        write(p%UnLog,'(A)') "Warning, viscoelastic model being used with zero damping on the dynamic stiffness."
                     end if
                   end if
                   ! get the regular/static coefficient or relation in all cases (can be from a lookup table?)
                   CALL getCoefficientOrCurve(tempStrings(1), m%LineTypeList(l)%BA,     &
                                                           m%LineTypeList(l)%nBApoints,  &
                                                           m%LineTypeList(l)%dampXs,    &
                                                           m%LineTypeList(l)%dampYs,   ErrStat2, ErrMsg2, p%PriPath)
                   CALL CheckError( ErrStat2, ErrMsg2 )
                   IF (ErrStat >= AbortErrLev) RETURN

                   ! process bending stiffness coefficients (which might use lookup tables)
                   CALL getCoefficientOrCurve(tempString3, m%LineTypeList(l)%EI,        &
                                                           m%LineTypeList(l)%nEIpoints, &
                                                           m%LineTypeList(l)%bstiffXs,  &
                                                           m%LineTypeList(l)%bstiffYs, ErrStat2, ErrMsg2, p%PriPath)
                   CALL CheckError( ErrStat2, ErrMsg2 )
                   IF (ErrStat >= AbortErrLev) RETURN
                   ErrStat2 = ErrID_None   ! clear all warnings (check at end will throw fatal if not none)
                   ErrMsg2 = ''

                   ! specify IdNum of line type for error checking
                   m%LineTypeList(l)%IdNum = l  
                   
                  ! write lineType information to log file
                   if (p%writeLog > 1) then
                     write(p%UnLog, '(A)'        ) "  - LineType"//trim(num2lstr(l))//":"
                     write(p%UnLog, '(A12,A)'    ) " name: ", trim(m%LineTypeList(l)%name)
                     write(p%UnLog, '(A12,f12.4)') " d   : ", m%LineTypeList(l)%d  
                     write(p%UnLog, '(A12,f12.4)') " w   : ", m%LineTypeList(l)%w  
                     write(p%UnLog, '(A12,A)'    ) " EA  : ", tempString1
                     write(p%UnLog, '(A12,A)'    ) " EA_D: ", tempString2
                     write(p%UnLog, '(A12,A)'    ) " EI  : ", tempString3
                     write(p%UnLog, '(A12,f12.4)') " Cdn : ", m%LineTypeList(l)%Cdn
                     write(p%UnLog, '(A12,f12.4)') " Can : ", m%LineTypeList(l)%Can
                     write(p%UnLog, '(A12,f12.4)') " Cdt : ", m%LineTypeList(l)%Cdt
                     write(p%UnLog, '(A12,f12.4)') " Cat : ", m%LineTypeList(l)%Cat
                     write(p%UnLog, '(A12,f12.4)') " Cl  : ", m%LineTypeList(l)%Cl
                     write(p%UnLog, '(A12,f12.4)') " dF  : ", m%LineTypeList(l)%dF 
                     write(p%UnLog, '(A12,f12.4)') " cF  : ", m%LineTypeList(l)%cF 
                   end if

                  IF ( ErrStat2 /= ErrID_None ) THEN
                     CALL SetErrStat( ErrID_Fatal, ErrMsg2, ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

               END DO


            !-------------------------------------------------------------------------------------------
            else if ( (INDEX(Line, "ROD DICTIONARY") > 0) .or. ( INDEX(Line, "ROD TYPES") > 0) ) then ! if rod dictionary header
               
               IF (wordy > 0) print *, "Reading rod types"
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
                ! process each line
                DO l = 1,p%nRodTypes
                   
                   !read into a line
                   Line = NextLine(i)

                   ! check for correct number of columns in current line (bjj: I'm not going to throw an error if there are extra columns in this line, e.g. comments)
                   IF ( CountWords( Line ) < 7 ) THEN
                       CALL SetErrStat( ErrID_Fatal, ' Unable to parse Rod Type '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 7 columns.', ErrStat, ErrMsg, RoutineName )
                       CALL CleanUp()
                       RETURN
                   END IF
                   
                   ! parse out entries: Name  Diam MassDen Cd  Ca  CdEnd  CaEnd
                   IF (ErrStat2 == 0) THEN
                      READ(Line,*,IOSTAT=ErrStat2) m%RodTypeList(l)%name, m%RodTypeList(l)%d, m%RodTypeList(l)%w, &
                         m%RodTypeList(l)%Cdn, m%RodTypeList(l)%Can, m%RodTypeList(l)%CdEnd, m%RodTypeList(l)%CaEnd

                      m%RodTypeList(l)%Cdt = 0.0_DbKi ! not used
                      m%RodTypeList(l)%Cat = 0.0_DbKi ! not used

                   END IF

                   ! specify IdNum of rod type for error checking
                   m%RodTypeList(l)%IdNum = l  
                   
                  ! write rodType information to log file
                  if (p%writeLog > 1) then
                      write(p%UnLog, '(A)'        ) "  - RodType"//trim(num2lstr(l))//":"
                      write(p%UnLog, '(A14,A)'    ) " name: ", trim(m%RodTypeList(l)%name)
                      write(p%UnLog, '(A14,f12.4)') " d   : ", m%RodTypeList(l)%d  
                      write(p%UnLog, '(A14,f12.4)') " w   : ", m%RodTypeList(l)%w  
                      write(p%UnLog, '(A14,f12.4)') " Cdn : ", m%RodTypeList(l)%Cdn
                      write(p%UnLog, '(A14,f12.4)') " Can : ", m%RodTypeList(l)%Can
                      write(p%UnLog, '(A14,f12.4)') " CdEnd : ", m%RodTypeList(l)%CdEnd
                      write(p%UnLog, '(A14,f12.4)') " CaEnd : ", m%RodTypeList(l)%CaEnd
                  end if

                   IF ( ErrStat2 /= ErrID_None ) THEN
                      CALL SetErrStat( ErrID_Fatal, 'Failed to process rod type properties for rod '//trim(Num2LStr(l))//'. Check formatting and correct number of columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                   END IF

                END DO


            !-------------------------------------------------------------------------------------------
            else if ((INDEX(Line, "BODIES") > 0 ) .or. (INDEX(Line, "BODY LIST") > 0 ) .or. (INDEX(Line, "BODY PROPERTIES") > 0 )) then

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each body
               DO l = 1,p%nBodies
                  
                  !read into a line
                  Line = NextLine(i)
                   
                  ! check for correct number of columns in current line
                  IF ( CountWords( Line ) /= 14 ) THEN
                      CALL SetErrStat( ErrID_Fatal, ' Unable to parse Body '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 14 columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                  END IF

                  ! parse out entries: ID   Attachment  X0  Y0  Z0  r0  p0  y0    M  CG*  I*    V  CdA*  Ca*
                  IF (ErrStat2 == 0) THEN
                     READ(Line,*,IOSTAT=ErrStat2) m%BodyList(l)%IdNum, tempString1, &
                        tempArray(1), tempArray(2), tempArray(3), tempArray(4), tempArray(5), tempArray(6), &
                        m%BodyList(l)%bodyM, tempString2, tempString3, m%BodyList(l)%bodyV, tempString4, tempString5
                  END IF
                  
                  ! process CG
                  CALL SplitByBars(tempString2, N, tempStrings)
                  if (N == 1) then                                   ! if only one entry, it is the z coordinate
                     m%BodyList(l)%rCG(1) = 0.0_DbKi
                     m%BodyList(l)%rCG(2) = 0.0_DbKi
                     READ(tempString2, *) m%BodyList(l)%rCG(3)
                  else if (N==3) then                                ! all three coordinates provided
                     READ(tempStrings(1), *) m%BodyList(l)%rCG(1)
                     READ(tempStrings(2), *) m%BodyList(l)%rCG(2)
                     READ(tempStrings(3), *) m%BodyList(l)%rCG(3)
                  else
                     CALL SetErrStat( ErrID_Fatal, 'Body '//trim(Num2LStr(l))//' CG entry (col 10) must have 1 or 3 numbers.' , ErrStat, ErrMsg, RoutineName )
                  end if
                  ! process moments of inertia
                  CALL SplitByBars(tempString3, N, tempStrings)
                  if (N == 1) then                                   ! if only one entry, use it for all directions
                     READ(tempString3, *) m%BodyList(l)%BodyI(1)
                     m%BodyList(l)%BodyI(2) = m%BodyList(l)%BodyI(1)
                     m%BodyList(l)%BodyI(3) = m%BodyList(l)%BodyI(1)
                  else if (N==3) then                                ! all three directions provided separately
                     READ(tempStrings(1), *) m%BodyList(l)%BodyI(1)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyI(2)
                     READ(tempStrings(3), *) m%BodyList(l)%BodyI(3)
                  else
                     CALL SetErrStat( ErrID_Fatal, 'Body '//trim(Num2LStr(l))//' inertia entry (col 11) must have 1 or 3 numbers.' , ErrStat, ErrMsg, RoutineName )
                  end if
                  ! process drag ceofficient by area product
                  CALL SplitByBars(tempString4, N, tempStrings)
                  if (N == 1) then                                   ! if only one entry, use it for all directions
                     READ(tempString4, *) m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(2) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(3) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(4) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(5) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(6) = m%BodyList(l)%BodyCdA(1)
                  else if (N ==2) then 
                     READ(tempStrings(1), *) m%BodyList(l)%BodyCdA(1)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyCdA(4)
                     m%BodyList(l)%BodyCdA(2) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(3) = m%BodyList(l)%BodyCdA(1)
                     m%BodyList(l)%BodyCdA(5) = m%BodyList(l)%BodyCdA(4)
                     m%BodyList(l)%BodyCdA(6) = m%BodyList(l)%BodyCdA(4)
                  else if (N==3) then                                ! all three coordinates provided
                     READ(tempStrings(1), *) m%BodyList(l)%BodyCdA(1)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyCdA(2)
                     READ(tempStrings(3), *) m%BodyList(l)%BodyCdA(3)
                     READ(tempStrings(1), *) m%BodyList(l)%BodyCdA(4)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyCdA(5)
                     READ(tempStrings(3), *) m%BodyList(l)%BodyCdA(6)
                  else if (N==6) then
                     READ(tempStrings(1), *) m%BodyList(l)%BodyCdA(1)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyCdA(2)
                     READ(tempStrings(3), *) m%BodyList(l)%BodyCdA(3)
                     READ(tempStrings(4), *) m%BodyList(l)%BodyCdA(4)
                     READ(tempStrings(5), *) m%BodyList(l)%BodyCdA(5)
                     READ(tempStrings(6), *) m%BodyList(l)%BodyCdA(6)
                  else
                     CALL SetErrStat( ErrID_Fatal, 'Body '//trim(Num2LStr(l))//' CdA entry (col 13) must have 1, 2, 3, or 6 numbers.' , ErrStat, ErrMsg, RoutineName )
                  end if
                  ! process added mass coefficient
                  CALL SplitByBars(tempString5, N, tempStrings)
                  if (N == 1) then                                   ! if only one entry, use it for all directions
                     READ(tempString5, *) m%BodyList(l)%BodyCa(1)
                     m%BodyList(l)%BodyCa(2) = m%BodyList(l)%BodyCa(1)
                     m%BodyList(l)%BodyCa(3) = m%BodyList(l)%BodyCa(1)
                  else if (N==3) then                                ! all three coordinates provided
                     READ(tempStrings(1), *) m%BodyList(l)%BodyCa(1)
                     READ(tempStrings(2), *) m%BodyList(l)%BodyCa(2)
                     READ(tempStrings(3), *) m%BodyList(l)%BodyCa(3)
                  else
                     CALL SetErrStat( ErrID_Fatal, 'Body '//trim(Num2LStr(l))//' Ca entry (col 14) must have 1 or 3 numbers.' , ErrStat, ErrMsg, RoutineName )
                  end if

                  ! catch any fatal errors raised while processing the bar-separated columns above
                  IF ( ErrStat >= AbortErrLev ) THEN
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ( ErrStat2 /= 0 ) THEN
                     CALL WrScr('   Unable to parse Body '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file.')  ! Specific screen output because errors likely
                     CALL WrScr('   Ensure row has all 13 columns needed in MDv2 input file (13th Dec 2021).')  
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read bodies.' , ErrStat, ErrMsg, RoutineName )
                     if (p%writeLog > 0) then
                        write(p%UnLog,'(A)') '   Unable to parse Body '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file.'
                        write(p%UnLog,'(A)') '   Ensure row has all 13 columns needed in MDv2 input file (13th Dec 2021).'
                     end if
                     CALL CleanUp()
                     RETURN
                  END IF
                  

                  !----------- process body type -----------------

                  call DecomposeString(tempString1, let1, num1, let2, num2, let3)   ! note: this call is overkill (it's just a string) but leaving it here for potential future expansions
                  ! a numbered port: "Port<N>" is a coupled object on coupling mesh N ("Port<N>Pinned": pinned coupled)
                  call GetPort('Body', l, iPort); if (ErrStat >= AbortErrLev) then; CALL CleanUp(); return; end if
                  
                  if ((let1 == "ANCHOR") .or. (let1 == "FIXED") .or. (let1 == "FIX")) then   ! if a fixed body (this would just be used if someone wanted to temporarly fix a body that things were attached to)
                  
                     m%BodyList(l)%typeNum = 1
                     m%BodyList(l)%r6 = tempArray     ! set initial body position and orientation
                     
                  else if ((let1 == "COUPLED") .or. (let1 == "VESSEL") .or. (let1 == "CPLD") .or. (let1 == "VES")) then    ! if a coupled body
                     
                     m%BodyList(l)%typeNum = -1
                     p%nCpldBodies(iPort)=p%nCpldBodies(iPort)+1  ! add this body to coupled list                          
                     m%CpldBodyIs(p%nCpldBodies(iPort),iPort) = l

                     ! body initial position due to coupling will be adjusted later

                  else if ((let1 == "VESSELPINNED") .or. (let1 == "VESPIN") .or. (let1 == "COUPLEDPINNED") .or. (let1 == "CPLDPIN")) then  ! if a pinned coupled body, add to list and add 
                     m%BodyList(l)%typeNum = 2
                     
                     p%nCpldBodies(iPort)=p%nCpldBodies(iPort)+1  ! add
                     p%nFreeBodies   =p%nFreeBodies+1     ! add this pinned body to the free list because it is half free
                     
                     m%BodyStateIs1(p%nFreeBodies) = Nx+1
                     m%BodyStateIsN(p%nFreeBodies) = Nx+6
                     Nx = Nx + 6                                               ! add 6 state variables for each pinned body
                     
                     m%CpldBodyIs(p%nCpldBodies(iPort),iPort) = l
                     m%FreeBodyIs(p%nFreeBodies) = l
                   
                     
                  else if ((let1 == "TURBINE") .or. (let1 == "T")) then  ! turbine-coupled in FAST.Farm case
                  
                     if (len_trim(num1) > 0) then                     
                        READ(num1, *) J   ! convert to int, representing turbine index
                        
                        if ((J <= p%nTurbines) .and. (J > 0)) then
                           
                           m%BodyList(l)%typeNum = -1          ! set as coupled type 
                           p%nCpldBodies(J)=p%nCpldBodies(J)+1  ! increment counter for the appropriate turbine                           
                           m%CpldBodyIs(p%nCpldBodies(J),J) = l      
                           CALL WrScr(' added Body '//TRIM(int2lstr(l))//' for turbine '//trim(int2lstr(J)))
                           if (p%writeLog > 0) then
                              write(p%UnLog,'(A)') ' Added Body '//TRIM(int2lstr(l))//' for turbine '//trim(int2lstr(J))
                           end if
                           
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Turbine ID out of bounds for Body "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()  
                           return
                        end if   
                     else
                        CALL SetErrStat( ErrID_Fatal,  "No number provided for Body "//trim(Num2LStr(l))//" Turbine attachment.", ErrStat, ErrMsg, RoutineName )   
                        CALL CleanUp()
                        return
                     end if
                     
                  else if (let1 == "FREE") then    ! if a free body
                     m%BodyList(l)%typeNum = 0
                     
                     p%nFreeBodies=p%nFreeBodies+1
                     
                     m%BodyStateIs1(p%nFreeBodies) = Nx+1
                     m%BodyStateIsN(p%nFreeBodies) = Nx+12
                     Nx = Nx + 12                           ! add 12 state variables for free Body
                     
                     m%FreeBodyIs(p%nFreeBodies) = l
                     
                     m%BodyList(l)%r6 = tempArray     ! set initial body position and orientation
                     
                  else 
                     CALL SetErrStat( ErrID_Fatal,  "Unidentified Body type string for Body "//trim(Num2LStr(l))//": "//trim(tempString1), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     return
                  end if
                  

                  ! check for sequential IdNums
                  IF ( m%BodyList(l)%IdNum .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Body numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  
                  ! set up body
                  CALL Body_Setup( m%BodyList(l), tempArray, p, ErrStat2, ErrMsg2)
                     CALL CheckError( ErrStat2, ErrMsg2 )
                     IF (ErrStat >= AbortErrLev) RETURN

                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read data for body '//trim(Num2LStr(l)), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! write body information to log file
                  if (p%writeLog > 1) then
                     write(p%UnLog, '(A)'        ) "  - Body"//trim(num2lstr(l))//":"
                     write(p%UnLog, '(A14,I2)'   ) " id    : ", m%BodyList(l)%IdNum
                     write(p%UnLog, '(A14,A)'    ) " attach: ", trim(tempString1)
                     write(p%UnLog, '(A14,f12.4)') " v     : ", m%BodyList(l)%bodyV 
                     write(p%UnLog, '(A14,f12.4)') " m     : ", m%BodyList(l)%bodyM
                     write(p%UnLog, '(A14,A)'    ) " I     : ", trim(num2lstr(m%BodyList(l)%BodyI(1)))//", "//trim(num2lstr(m%BodyList(l)%BodyI(2)))//", "//trim(num2lstr(m%BodyList(l)%BodyI(3)))
                     write(p%UnLog, '(A14,A)'    ) " rCG   : ", trim(num2lstr(m%BodyList(l)%rCG(1)))//", "//trim(num2lstr(m%BodyList(l)%rCG(2)))//", "//trim(num2lstr(m%BodyList(l)%rCG(3)))
                     write(p%UnLog, '(A14,A)'    ) " CdA   : ", trim(num2lstr(m%BodyList(l)%BodyCdA(1)))//", "//trim(num2lstr(m%BodyList(l)%BodyCdA(2)))//", "//trim(num2lstr(m%BodyList(l)%BodyCdA(3)))//", "//trim(num2lstr(m%BodyList(l)%BodyCdA(4)))//", "//trim(num2lstr(m%BodyList(l)%BodyCdA(5)))//", "//trim(num2lstr(m%BodyList(l)%BodyCdA(6)))
                     write(p%UnLog, '(A14,A)'    ) " Ca    : ", trim(num2lstr(m%BodyList(l)%BodyCa(1)))//", "//trim(num2lstr(m%BodyList(l)%BodyCa(2)))//", "//trim(num2lstr(m%BodyList(l)%BodyCa(3)))//", "//trim(num2lstr(m%BodyList(l)%BodyCa(4)))//", "//trim(num2lstr(m%BodyList(l)%BodyCa(5)))//", "//trim(num2lstr(m%BodyList(l)%BodyCa(6)))
                 end if
                  
                  IF (wordy > 1) print *, "Set up body ", l, " of type ",  m%BodyList(l)%typeNum

               END DO
               
               
            !-------------------------------------------------------------------------------------------
            else if ((INDEX(Line, "RODS") > 0 ) .or. (INDEX(Line, "ROD LIST") > 0) .or. (INDEX(Line, "ROD PROPERTIES") > 0)) then ! if rod properties header

               IF (wordy > 0) print *, "Reading Rods"
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each rod
               DO l = 1,p%nRods
                  
                  !read into a line
                  Line = NextLine(i)

                  ! check for correct number of columns in current line
                  IF ( CountWords( Line ) /= 11 ) THEN
                      CALL SetErrStat( ErrID_Fatal, ' Unable to parse Rod '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 11 columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                  END IF
                  
                  ! parse out entries: RodID  RodType  Attachment  Xa   Ya   Za   Xb   Yb   Zb  NumSegs  Flags/Outputs
                  IF (ErrStat2 == 0) THEN
                     READ(Line,*,IOSTAT=ErrStat2) m%RodList(l)%IdNum, tempString1, tempString2, &
                         tempArray(1), tempArray(2), tempArray(3), tempArray(4), tempArray(5), tempArray(6), &
                         m%RodList(l)%N, LineOutString
                  END IF

                  ! check p%numRodTypes is greater than 0, if not users are missing Rod Types section of input file
                  IF (p%nRodTypes == 0) THEN
                     CALL SetErrStat( ErrID_Fatal, 'No rod types defined in input file. Please define rod types before defining rods.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! find Rod properties index
                  DO J = 1,p%nRodTypes
                     IF (trim(tempString1) == trim(m%RodTypeList(J)%name)) THEN
                       m%RodList(l)%PropsIdNum = J
                       EXIT
                     END IF
                     IF (J == p%nRodTypes) THEN   ! call an error if there is no match
                         CALL SetErrStat( ErrID_Fatal, 'Unable to find matching rod type name for Rod '//trim(Num2LStr(l))//": "//trim(tempString1), ErrStat, ErrMsg, RoutineName )
                         CALL CleanUp()
                         RETURN
                     END IF
                  END DO


                  !----------- process rod type -----------------

                  call DecomposeString(tempString2, let1, num1, let2, num2, let3)
                  ! a numbered port: "Port<N>" is a coupled object on coupling mesh N ("Port<N>Pinned": pinned coupled)
                  call GetPort('Rod', l, iPort); if (ErrStat >= AbortErrLev) then; CALL CleanUp(); return; end if
                  
                  if ((let1 == "ANCHOR") .or. (let1 == "FIXED") .or. (let1 == "FIX")) then
                     
                     m%RodList(l)%typeNum = 2
                     CALL Body_AddRod(m%GroundBody, l, tempArray, ErrStat2, ErrMsg2)   ! add rod l to Ground body
                     if (Failed()) return

                  else if ((let1 == "PINNED") .or. (let1 == "PIN")) then
                     m%RodList(l)%typeNum = 1
                     CALL Body_AddRod(m%GroundBody, l, tempArray, ErrStat2, ErrMsg2)   ! add rod l to Ground body
                     if (Failed()) return
                     
                     p%nFreeRods=p%nFreeRods+1  ! add this pinned rod to the free list because it is half free
                     
                     m%RodStateIs1(p%nFreeRods) = Nx+1
                     m%RodStateIsN(p%nFreeRods) = Nx+6
                     Nx = Nx + 6                                               ! add 6 state variables for each pinned rod
                     
                     m%FreeRodIs(p%nFreeRods) = l
                     
                  else if (let1 == "BODY") then ! attached to a body (either rididly or pinned)
                  
                     if (len_trim(num1) > 0) then
                     
                        READ(num1,*) J   ! convert to int, representing parent body index
                        
                        if ((J <= p%nBodies) .and. (J > 0)) then 
                        
                           CALL Body_AddRod(m%BodyList(J), l, tempArray, ErrStat2, ErrMsg2)   ! add rod l to the body
                           if (Failed()) return
                           
                           if ( (let2 == "PINNED") .or. (let2 == "PIN") ) then
                              m%RodList(l)%typeNum = 1
                              
                              p%nFreeRods=p%nFreeRods+1  ! add this pinned rod to the free list because it is half free
                              
                              m%RodStateIs1(p%nFreeRods) = Nx+1
                              m%RodStateIsN(p%nFreeRods) = Nx+6
                              Nx = Nx + 6                                               ! add 6 state variables for each pinned rod
                              
                              m%FreeRodIs(p%nFreeRods) = l
                     
                           else if (let2 == " ") then ! rod is not requested to be pinned, so add this rod as a fixed one
                              m%RodList(l)%typeNum = 2
                     
                           else
                               CALL SetErrStat( ErrID_Fatal,  "Unidentified Type/BodyID for Rod "//trim(Num2LStr(l))//": "//trim(tempString2), ErrStat, ErrMsg, RoutineName )
                               CALL CleanUp()
                               return
                           end if
                        
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Body ID out of bounds for Rod "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()
                           return
                        end if
                     
                  else
                     CALL SetErrStat( ErrID_Fatal,  "No number provided for Rod "//trim(Num2LStr(l))//" Body attachment.", ErrStat, ErrMsg, RoutineName )   
                     CALL CleanUp()   
                     return
                  end if
                  
                  else if ((let1 == "VESSEL") .or. (let1 == "VES") .or. (let1 == "COUPLED") .or. (let1 == "CPLD")) then    ! if a rigidly coupled rod, add to list and add 
                     m%RodList(l)%typeNum = -2            

                     p%nCpldRods(iPort)=p%nCpldRods(iPort)+1     ! add this rod to coupled list
                     
                     m%CpldRodIs(p%nCpldRods(iPort),iPort) = l
                 
                  else if ((let1 == "VESSELPINNED") .or. (let1 == "VESPIN") .or. (let1 == "COUPLEDPINNED") .or. (let1 == "CPLDPIN")) then  ! if a pinned coupled rod, add to list and add 
                     m%RodList(l)%typeNum = -1
                     
                     p%nCpldRods(iPort)=p%nCpldRods(iPort)+1  ! add
                     p%nFreeRods   =p%nFreeRods+1     ! add this pinned rod to the free list because it is half free
                     
                     m%RodStateIs1(p%nFreeRods) = Nx+1
                     m%RodStateIsN(p%nFreeRods) = Nx+6
                     Nx = Nx + 6                                               ! add 6 state variables for each pinned rod
                     
                     m%CpldRodIs(p%nCpldRods(iPort),iPort) = l
                     m%FreeRodIs(p%nFreeRods) = l
                   
                  else if ((let1 == "TURBINE") .or. (let1 == "T")) then  ! turbine-coupled in FAST.Farm case
                  
                     if (len_trim(num1) > 0) then                     
                        READ(num1, *) J   ! convert to int, representing turbine index
                        
                        if ((J <= p%nTurbines) .and. (J > 0)) then
                           m%RodList(l)%typeNum = -2          ! set as coupled type 
                           p%nCpldRods(J)=p%nCpldRods(J)+1     ! increment counter for the appropriate turbine
                           m%CpldRodIs(p%nCpldRods(J),J) = l   
                           CALL WrScr(' added Rod '//TRIM(int2lstr(l))//' for turbine '//trim(int2lstr(J)))
                           if (p%writeLog > 0) then
                              write(p%UnLog,'(A)') ' Added Rod '//TRIM(int2lstr(l))//' for turbine '//trim(int2lstr(J))
                           end if
                           
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Turbine ID out of bounds for Rod "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp() 
                           return
                        end if   
                     else
                        CALL SetErrStat( ErrID_Fatal,  "No number provided for Rod "//trim(Num2LStr(l))//" Turbine attachment.", ErrStat, ErrMsg, RoutineName )   
                        CALL CleanUp()   
                        return
                     end if
                   
                  else if ((let1 == "ROD") .or. (let1 == "R") .or. (let1 == "FREE")) then
                     m%RodList(l)%typeNum = 0
                     
                     p%nFreeRods=p%nFreeRods+1 
                     
                     m%RodStateIs1(p%nFreeRods) = Nx+1
                     m%RodStateIsN(p%nFreeRods) = Nx+12
                     Nx = Nx + 12                                              ! add 12 state variables for free Rod
                     
                     m%FreeRodIs(p%nFreeRods) = l
                     
                  else 
                  
                     CALL SetErrStat( ErrID_Fatal,  "Unidentified Type/BodyID for Rod "//trim(Num2LStr(l))//": "//trim(tempString2), ErrStat, ErrMsg, RoutineName )   
                     CALL CleanUp() 
                     return
                  end if
                  
                
                  ! process output flag characters (LineOutString) and set line output flag array (OutFlagList)
                  m%RodList(l)%OutFlagList = 0  ! first set array all to zero
                  ! per node, 3 component
                  IF ( scan( LineOutString, 'p') > 0 )  m%RodList(l)%OutFlagList(2 ) = 1   ! node position (p)
                  IF ( scan( LineOutString, 'v') > 0 )  m%RodList(l)%OutFlagList(3 ) = 1   ! node velocity (v)
                  IF ( scan( LineOutString, 'U') > 0 )  m%RodList(l)%OutFlagList(4 ) = 1   ! water velocity (U)
                  IF ( scan( LineOutString, 'B') > 0 )  m%RodList(l)%OutFlagList(5 ) = 1   ! node buoyancy force (Bo)
                  IF ( scan( LineOutString, 'D') > 0 )  m%RodList(l)%OutFlagList(6 ) = 1   ! drag force (D)
                  IF ( scan( LineOutString, 'I') > 0 )  m%RodList(l)%OutFlagList(7 ) = 1   ! inertia force (I)
                  IF ( scan( LineOutString, 'P') > 0 )  m%RodList(l)%OutFlagList(8 ) = 1   ! dynamic pressure force (Pd)
                  IF ( scan( LineOutString, 'b') > 0 )  m%RodList(l)%OutFlagList(9 ) = 1   ! seabed contact forces (B)
                  ! per node, 1 component
                  IF ( scan( LineOutString, 'W') > 0 )  m%RodList(l)%OutFlagList(10) = 1   ! node weight/buoyancy (positive up)
                  ! Extended flags outputs
                  IF ( scan( LineOutString, 'A') > 0 )  m%RodList(l)%OutFlagList(16) = 1   ! Transverse fluid inertia force (Ap)
                  IF ( scan( LineOutString, 'a') > 0 )  m%RodList(l)%OutFlagList(17) = 1   ! Axial fluid inertia force (Aq)
                  IF ( scan( LineOutString, 'X') > 0 )  m%RodList(l)%OutFlagList(18) = 1   ! Transverse drag forces (Dp)
                  IF ( scan( LineOutString, 'Y') > 0 )  m%RodList(l)%OutFlagList(19) = 1   ! Tangential drag forces (Dq)

                  IF (SUM(m%RodList(l)%OutFlagList) > 0)   m%RodList(l)%OutFlagList(1) = 1  ! this first entry signals whether to create any output file at all
                  ! the above letter-index combinations define which OutFlagList entry corresponds to which output type

                  if (p%writeLog > 1) then
                     write(p%UnLog, '(A)'        ) "  - Rod"//trim(num2lstr(m%RodList(l)%IdNum))//":"
                     write(p%UnLog, '(A15,I2)'   ) "   ID     : ", m%RodList(l)%IdNum
                     write(p%UnLog, '(A15,A)'    ) "   Type   : ", trim(m%RodTypeList(m%RodList(l)%PropsIdNum)%name)
                     write(p%UnLog, '(A15,A)'    ) "   Attach : ", trim(tempString2)
                     write(p%UnLog, '(A15,I2)'   ) "   NumSegs: ", m%RodList(l)%N
                  end if

                  ! check for sequential IdNums
                  IF ( m%RodList(l)%IdNum .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Rod numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  ! set up rod
                  CALL Rod_Setup( m%RodList(l), m%RodTypeList(m%RodList(l)%PropsIdNum), tempArray, p, ErrStat2, ErrMsg2)
                     CALL CheckError( ErrStat2, ErrMsg2 )
                     IF (ErrStat >= AbortErrLev) RETURN
                     
                  ! note: Rod was already added to its respective parent body if type > 0
                  
                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read rod data for Rod '//trim(Num2LStr(l)), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

               END DO   ! l = 1,p%nRods


            !-------------------------------------------------------------------------------------------
            else if ((INDEX(Line, "POINTS") > 0 ) .or. (INDEX(Line, "CONNECTION PROPERTIES") > 0) .or. (INDEX(Line, "NODE PROPERTIES") > 0) .or. (INDEX(Line, "POINT PROPERTIES") > 0) .or. (INDEX(Line, "POINT LIST") > 0) ) then ! if node properties header
               
               IF (wordy > 0) print *, "Reading Points"
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each point
               DO l = 1,p%nPoints
                  
                  !read into a line
                  Line = NextLine(i)

                  ! check for correct number of columns in current line
                  IF ( CountWords( Line ) /= 9 ) THEN
                      CALL SetErrStat( ErrID_Fatal, ' Unable to parse Point '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 9 columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                  END IF
                  
                  ! parse out entries: PointID Attachment  X  Y  Z  M  V  CdA Ca 
                  IF (ErrStat2 == 0) THEN
                     READ(Line,*,IOSTAT=ErrStat2) m%PointList(l)%IdNum, tempString1, tempArray(1), &
                        tempArray(2), tempString4, m%PointList(l)%pointM, &
                        m%PointList(l)%pointV, m%PointList(l)%pointCdA, m%PointList(l)%pointCa
                                          
                     CALL Conv2UC(tempString4) ! convert to uppercase so that matching is not case-sensitive
                     
                     if ((INDEX(tempString4, "SEABED") > 0 ) .or. (INDEX(tempString4, "GROUND") > 0 ) .or. (INDEX(tempString4, "FLOOR") > 0 )) then  ! if keyword used
                        CALL WrScr('Point '//trim(Num2LStr(l))//' depth set to be on the seabed; finding z location based on depth/bathymetry')      ! interpret the anchor depth value as a 'seabed' input
                        if (p%writeLog > 0) then
                           write(p%UnLog,'(A)') 'Point '//trim(Num2LStr(l))//' depth set to be on the seabed; finding z location based on depth/bathymetry'
                        end if
                        CALL getDepthFromBathymetry(m%BathymetryGrid, m%BathGrid_Xs, m%BathGrid_Ys, tempArray(1), tempArray(2), depth, nvec)         ! meaning the anchor should be at the depth of the local bathymetry
                        tempArray(3) = -depth
                     else                                                       ! if the anchor depth input isn't one of the supported keywords, 
                        READ(tempString4, *, IOSTAT=ErrStat2) tempArray(3)      ! assume it's a scalar depth value
                        !TODO: add error check for if the above read fails
                     end if
                        
                     ! not used
                     m%PointList(l)%pointFX = 0.0_DbKi 
                     m%PointList(l)%pointFY = 0.0_DbKi
                     m%PointList(l)%pointFZ = 0.0_DbKi
                        
                  END IF
                  

                  IF ( ErrStat2 /= 0 ) THEN
                     CALL WrScr('   Unable to parse Point '//trim(Num2LStr(l))//' row in input file.')  ! Specific screen output because errors likely
                     CALL WrScr('   Ensure row has all 9 columns, including CdA and Ca.')           ! to be caused by non-updated input file formats.
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read points.' , ErrStat, ErrMsg, RoutineName ) ! would be nice to specify which line <<<<<<<<<
                     if (p%writeLog > 0) then
                        write(p%UnLog,'(A)') '   Unable to parse Point '//trim(Num2LStr(l))//' row in input file.'
                        write(p%UnLog,'(A)') '   Ensure row has all 9 columns, including CdA and Ca.'
                     end if
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  m%PointList(l)%r = tempArray(1:3)   ! set initial, or reference, node position (for coupled or child objects, this will be the local reference location about the parent)

                  !----------- process point type -----------------

                  call DecomposeString(tempString1, let1, num1, let2, num2, let3)
                  ! a numbered port: "Port<N>" is a coupled object on coupling mesh N ("Port<N>Pinned": pinned coupled)
                  call GetPort('Point', l, iPort); if (ErrStat >= AbortErrLev) then; CALL CleanUp(); return; end if
                  
                     if ((let1 == "ANCHOR") .or. (let1 == "FIXED") .or. (let1 == "FIX")) then
                         m%PointList(l)%typeNum = 1
                     
                     !m%PointList(l)%r = tempArray(1:3)   ! set initial node position
                     
                     CALL Body_AddPoint(m%GroundBody, l, tempArray(1:3), ErrStat2, ErrMsg2)   ! add point l to Ground body                     
                     if (Failed()) return

                     else if (let1 == "BODY") then ! attached to a body
                     if (len_trim(num1) > 0) then                     
                        READ(num1, *) J   ! convert to int, representing parent body index
                        
                        if ((J <= p%nBodies) .and. (J > 0)) then
                           m%PointList(l)%typeNum = 1    

                           CALL Body_AddPoint(m%BodyList(J), l, tempArray(1:3), ErrStat2, ErrMsg2)   ! add point l to Ground body
                           if (Failed()) return
                           
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Body ID out of bounds for Point "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()
                           return
                        end if                     
                     else
                        CALL SetErrStat( ErrID_Fatal,  "No number provided for Point "//trim(Num2LStr(l))//" Body attachment.", ErrStat, ErrMsg, RoutineName )   
                        CALL CleanUp() 
                        return
                     end if
                  
                  else if ((let1 == "VESSEL") .or. (let1 == "VES") .or. (let1 == "COUPLED") .or. (let1 == "CPLD")) then    ! if a fairlead, add to list and add 
                     m%PointList(l)%typeNum = -1
                     p%nCpldPoints(iPort)=p%nCpldPoints(iPort)+1                       
                     m%CpldPointIs(p%nCpldPoints(iPort),iPort) = l
                 
                  else if ((let1 == "POINT") .or. (let1 == "P") .or. (let1 == "FREE")) then
                     m%PointList(l)%typeNum = 0
                     
                     p%nFreePoints=p%nFreePoints+1             ! add this pinned rod to the free list because it is half free
                     
                     m%PointStateIs1(p%nFreePoints) = Nx+1
                     m%PointStateIsN(p%nFreePoints) = Nx+6
                     Nx = Nx + 6                           ! add 12 state variables for free Point
                     
                     m%FreePointIs(p%nFreePoints) = l
                     
                     !m%PointList(l)%r = tempArray(1:3)   ! set initial node position
                     
                  else if ((let1 == "TURBINE") .or. (let1 == "T")) then  ! turbine-coupled in FAST.Farm case
                  
                     if (len_trim(num1) > 0) then                     
                        READ(num1, *) J   ! convert to int, representing turbine index
                        
                        if ((J <= p%nTurbines) .and. (J > 0)) then
                           
                           m%PointList(l)%TypeNum = -1            ! set as coupled type   
                           p%nCpldPoints(J) = p%nCpldPoints(J) + 1      ! increment counter for the appropriate turbine                   
                           m%CpldPointIs(p%nCpldPoints(J),J) = l
                           CALL WrScr(' added point '//TRIM(int2lstr(l))//' as fairlead for turbine '//trim(int2lstr(J)))
                           if (p%writeLog > 0) then
                              write(p%UnLog,'(A)') ' added point '//TRIM(int2lstr(l))//' as fairlead for turbine '//trim(int2lstr(J))
                           end if
                           
                           
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Turbine ID out of bounds for Point "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()
                           return
                        end if   
                     else
                        CALL SetErrStat( ErrID_Fatal,  "No number provided for Point "//trim(Num2LStr(l))//" Turbine attachment.", ErrStat, ErrMsg, RoutineName )   
                        CALL CleanUp()  
                            return
                     end if
                  
                  else 
                     CALL SetErrStat( ErrID_Fatal,  "Unidentified Type/BodyID for Point "//trim(Num2LStr(l))//": "//trim(tempString1), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     return
                  end if
                  
                  ! set initial velocity to zero
                  m%PointList(l)%rd(1) = 0.0_DbKi
                  m%PointList(l)%rd(2) = 0.0_DbKi
                  m%PointList(l)%rd(3) = 0.0_DbKi
                           
                  !also set number of attached lines to zero initially
                  m%PointList(l)%nAttached = 0

                  ! write body information to log file
                  if (p%writeLog > 1) then
                     write(p%UnLog, '(A)'        ) "  - Point"//trim(num2lstr(l))//":"
                     write(p%UnLog, '(A12,I2)'   ) " id  : ", m%PointList(l)%IdNum
                     write(p%UnLog, '(A12,I2)'   ) " type: ", m%PointList(l)%typeNum
                     write(p%UnLog, '(A12,f12.4)') " v   : ", m%PointList(l)%pointV 
                     write(p%UnLog, '(A12,f12.4)') " m   : ", m%PointList(l)%pointM
                     write(p%UnLog, '(A12,f12.4)') " CdA : ", m%PointList(l)%pointCdA
                     write(p%UnLog, '(A12,f12.4)') " Ca  : ", m%PointList(l)%pointCa
                 end if

                  ! check for sequential IdNums
                  IF ( m%PointList(l)%IdNum .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Point numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  

                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read data for Point '//trim(Num2LStr(l)), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  IF (wordy > 0) print *, "Set up Point ", l, " of type ",  m%PointList(l)%typeNum

               END DO   ! l = 1,p%nRods

            !-------------------------------------------------------------------------------------------
            else if ((INDEX(Line, "LINES") > 0 ) .or. (INDEX(Line, "LINE PROPERTIES") > 0) .or. (INDEX(Line, "LINE LIST") > 0) ) then ! if line properties header

               IF (wordy > 0) print *, "Reading Lines"
               
               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each line
               DO l = 1,p%nLines
                  
                  !read into a line
                  Line = NextLine(i)

                  ! check for correct number of columns in current line (bjj: I'm not going to throw an error if there are extra columns in this line, e.g. comments)
                  IF ( CountWords( Line ) < 7 ) THEN
                      CALL SetErrStat( ErrID_Fatal, ' Unable to parse Line '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 7 columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                  END IF
                  
                   ! parse out entries: ID  LineType  AttachA  AttachB     UnstrLen  NumSegs   Outputs  (note: order changed Dec 13, 2021 before MDv2 release) 
                  IF (ErrStat2 == 0) THEN
                     READ(Line,*,IOSTAT=ErrStat2) m%LineList(l)%IdNum, tempString1, tempString2, tempString3, &
                        m%LineList(l)%UnstrLen, m%LineList(l)%N,  LineOutString
                  END IF
                                    
                  ! identify index of line type
                  DO J = 1,p%nLineTypes
                     IF (trim(tempString1) == trim(m%LineTypeList(J)%name)) THEN
                       m%LineList(l)%PropsIdNum = J
                       EXIT
                       END IF
                       IF (J == p%nLineTypes) THEN   ! call an error if there is no match
                           CALL SetErrStat( ErrID_Fatal, 'Unable to find matching line type name for Line '//trim(Num2LStr(l)), ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           RETURN
                       END IF
                  END DO
                  
                  ! account for states of line
                  m%LineStateIs1(l) = Nx + 1
                  Nx = Nx + 6*m%LineList(l)%N - 6       ! normal case, just 6 states per internal node   

                  if (m%LineTypeList(m%LineList(l)%PropsIdNum)%ElasticMod > 1) then ! todo add an error check here? or change to 2 or 3?
                     Nx = Nx + m%LineList(l)%N      ! if using viscoelastic model, need one more state per segment    
                     compVisco = .TRUE. ! turn of flag for linearization error checking
                  end if
                  
                  if (m%LineTypeList(m%LineList(l)%PropsIdNum)%Cl > 0) then 
                     Nx = Nx + m%LineList(l)%N+1      ! if using VIV model, need one more state per node (note here N is the num sgemnts, so N+1 is number of nodes).
                     compVIV = .TRUE. ! turn of flag for linearization error checking
                  endif

                  m%LineStateIsN(l) = Nx      
                  
                  ! Process attachment identfiers and attach line ends 
                  
                  ! First for the anchor (or end A)...
                  
                  call DecomposeString(tempString2, let1, num1, let2, num2, let3)
                  
                  if (len_trim(num1)<1) then
                     CALL SetErrStat( ErrID_Fatal,  "Error: no number provided for line "//trim(Num2LStr(l))//" end A attachment.", ErrStat, ErrMsg, RoutineName )  
                     CALL CleanUp()
                     return
                  end if 

                  READ(num1, *) J   ! convert to int
                     
                  ! if id starts with an "R" or "Rod"
                  if ((let1 == "R") .or. (let1 == "ROD")) then   
                  
                     if ((J <= p%nRods) .and. (J > 0)) then                  
                        if (let2 == "A") then
                           CALL Rod_AddLine(m%RodList(J), l, 0, 0, ErrStat2, ErrMsg2)   ! add line l (end A, denoted by 0) to rod J (end A, denoted by 0)
                           if (Failed()) return
                        else if (let2 == "B") then 
                           CALL Rod_AddLine(m%RodList(J), l, 0, 1, ErrStat2, ErrMsg2)   ! add line l (end A, denoted by 0) to rod J (end B, denoted by 1)
                           if (Failed()) return
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Error: rod end (A or B) must be specified for line "//trim(Num2LStr(l))//" end A attachment. Instead seeing "//let2, ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()  
                           return
                        end if
                     else
                        CALL SetErrStat( ErrID_Fatal,  " Rod ID out of bounds for line "//trim(Num2LStr(l))//" end A attachment.", ErrStat, ErrMsg, RoutineName )  
                        CALL CleanUp()
                        return
                     end if
                  
                     ! if J starts with a "P" or "Point" or goes straight ot the number then it's attached to a Point
                  else if ((len_trim(let1)==0) .or. (let1 == "P") .or. (let1 == "POINT")) then 

                     if ((J <= p%nPoints) .and. (J > 0)) then                  
                        CALL Point_AddLine(m%PointList(J), l, 0, ErrStat2, ErrMsg2)   ! add line l (end A, denoted by 0) to point J
                        if (Failed()) return
                     else
                        CALL SetErrStat( ErrID_Fatal,  "Error: point out of bounds for line "//trim(Num2LStr(l))//" end A attachment.", ErrStat, ErrMsg, RoutineName )  
                        CALL CleanUp() 
                        return
                     end if
                        
                  end if


                  ! Then again for the fairlead (or end B)...

                  call DecomposeString(tempString3, let1, num1, let2, num2, let3)

                  if (len_trim(num1)<1) then
                     CALL SetErrStat( ErrID_Fatal,  "Error: no number provided for line "//trim(Num2LStr(l))//" end B attachment.", ErrStat, ErrMsg, RoutineName )  
                     CALL CleanUp()
                     return
                  end if 

                  READ(num1, *) J   ! convert to int
                     
                  ! if id starts with an "R" or "Rod"
                  if ((let1 == "R") .or. (let1 == "ROD")) then   

                     if ((J <= p%nRods) .and. (J > 0)) then                  
                        if (let2 == "A") then
                           CALL Rod_AddLine(m%RodList(J), l, 1, 0, ErrStat2, ErrMsg2)   ! add line l (end B, denoted by 1) to rod J (end A, denoted by 0)
                           if (Failed()) return
                        else if (let2 == "B") then 
                           CALL Rod_AddLine(m%RodList(J), l, 1, 1, ErrStat2, ErrMsg2)   ! add line l (end B, denoted by 1) to rod J (end B, denoted by 1)
                           if (Failed()) return
                        else
                           CALL SetErrStat( ErrID_Fatal,  "Error: rod end (A or B) must be specified for line "//trim(Num2LStr(l))//" end B attachment. Instead seeing "//let2, ErrStat, ErrMsg, RoutineName )  
                           CALL CleanUp()
                           return
                        end if
                     else
                        CALL SetErrStat( ErrID_Fatal,  " Rod ID out of bounds for line "//trim(Num2LStr(l))//" end B attachment.", ErrStat, ErrMsg, RoutineName )  
                        CALL CleanUp()
                        return
                     end if

                  ! if J starts with a "P" or "Point" or goes straight ot the number then it's attached to a Point
                  else if ((len_trim(let1)==0) .or. (let1 == "P") .or. (let1 == "POINT")) then 

                     if ((J <= p%nPoints) .and. (J > 0)) then                  
                        CALL Point_AddLine(m%PointList(J), l, 1, ErrStat2, ErrMsg2)   ! add line l (end B, denoted by 1) to point J
                        if (Failed()) return
                     else
                        CALL SetErrStat( ErrID_Fatal,  "Error: point out of bounds for line "//trim(Num2LStr(l))//" end B attachment.", ErrStat, ErrMsg, RoutineName )  
                        CALL CleanUp()
                        return
                     end if
                        
                  end if
                
                
                  ! process output flag characters (LineOutString) and set line output flag array (OutFlagList)
                  m%LineList(l)%OutFlagList = 0  ! first set array all to zero
                  ! per node 3 component
                  IF ( scan( LineOutString, 'p') > 0 )  m%LineList(l)%OutFlagList(2)  = 1  ! node position (p)
                  IF ( scan( LineOutString, 'v') > 0 )  m%LineList(l)%OutFlagList(3)  = 1  ! node velocity (v)
                  IF ( scan( LineOutString, 'a') > 0 )  m%LineList(l)%OutFlagList(4)  = 1  ! node acceleration (a)
                  IF ( scan( LineOutString, 'U') > 0 )  m%LineList(l)%OutFlagList(5)  = 1  ! wave velocity (U)
                  IF ( scan( LineOutString, 'D') > 0 )  m%LineList(l)%OutFlagList(6)  = 1  ! hydrodynamic force (D)
                  IF ( scan( LineOutString, 'b') > 0 )  m%LineList(l)%OutFlagList(7)  = 1  ! seabed contact forces (b)
                  IF ( scan( LineOutString, 'V') > 0 )  m%LineList(l)%OutFlagList(8)  = 1  ! VIV forces
                  ! per node 1 component
                  IF ( scan( LineOutString, 'W') > 0 )  m%LineList(l)%OutFlagList(9)  = 1  ! node weight/buoyancy (positive up)
                  IF ( scan( LineOutString, 'K') > 0 )  m%LineList(l)%OutFlagList(10) = 1  ! curvature at node
                  ! per element 1 component
                  IF ( scan( LineOutString, 't') > 0 )  m%LineList(l)%OutFlagList(11) = 1  ! segment tension force (just EA)
                  IF ( scan( LineOutString, 'c') > 0 )  m%LineList(l)%OutFlagList(12) = 1  ! segment internal damping force
                  IF ( scan( LineOutString, 's') > 0 )  m%LineList(l)%OutFlagList(13) = 1  ! Segment strain
                  IF ( scan( LineOutString, 'd') > 0 )  m%LineList(l)%OutFlagList(14) = 1  ! Segment strain rate
                  IF ( scan( LineOutString, 'l') > 0 )  m%LineList(l)%OutFlagList(15) = 1  ! Segment stretched length

                  IF (SUM(m%LineList(l)%OutFlagList) > 0)   m%LineList(l)%OutFlagList(1) = 1  ! this first entry signals whether to create any output file at all
                  ! the above letter-index combinations define which OutFlagList entry corresponds to which output type

                  ! set flag to store node accelerations if needed for VIV or acceleration output
                  m%LineList(l)%store_rdd = (m%LineTypeList(m%LineList(l)%PropsIdNum)%Cl > 0) .OR. (m%LineList(l)%OutFlagList(4) == 1)


                  if (p%writeLog > 1) then
                     write(p%UnLog, '(A)'        ) "  - Line"//trim(num2lstr(m%LineList(l)%IdNum))//":"
                     write(p%UnLog, '(A15,I2)'   ) "   ID     : ", m%LineList(l)%IdNum
                     write(p%UnLog, '(A15,A)'    ) "   Type   : ", trim(m%LineTypeList(m%LineList(l)%PropsIdNum)%name)
                     write(p%UnLog, '(A15,f12.4)') "   Len    : ", m%LineList(l)%UnstrLen
                     write(p%UnLog, '(A15,A)'    ) "   Node A : ", " "//tempString2 
                     write(p%UnLog, '(A15,A)'    ) "   Node B : ", " "//tempString3
                     write(p%UnLog, '(A15,I4)'   ) "   NumSegs: ", m%LineList(l)%N
                  end if

                  ! check for sequential IdNums
                  IF ( m%LineList(l)%IdNum .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Line numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  
                  ! setup line
                  CALL SetupLine( m%LineList(l), m%LineTypeList(m%LineList(l)%PropsIdNum), p, ErrStat2, ErrMsg2)
                     CALL CheckError( ErrStat2, ErrMsg2 )
                     IF (ErrStat >= AbortErrLev) RETURN
                     

                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Failed to read line data for Line '//trim(Num2LStr(l)), ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF (wordy > 0) print *, "Set up Line", l, "of type",  m%LineList(l)%PropsIdNum

               END DO   ! l = 1,p%nLines
            
            !-------------------------------------------------------------------------------------------
            else if ((INDEX(Line, "SYROPE IC") > 0) ) then ! if Syrope initial conditions header
               hasSyropeICs = .false.
               do l = 1, p%nLineTypes
                  if (m%LineTypeList(l)%ElasticMod == 4) then
                     hasSyropeICs = .true.
                     exit
                  end if
               end do

               if (.not. hasSyropeICs) then
                  CALL SetErrStat( ErrID_Warn, 'No line type with Syrope model is defined, but SYROPE IC section is present.' , ErrStat, ErrMsg, RoutineName )
               end if

               if (wordy > 0) print *, "   Reading Syrope line initial inputs"

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               DO l = 1, p%nSyropeLineICs

                  !read into a line
                  Line = NextLine(i)

                  ! count commas to determine how many line IDs specified for this IC
                  N = count(transfer(Line, 'a', len(Line)) == ",") + 1   ! number of line IDs given

                  IF ( N > SIZE(TempIDnums) ) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Syrope line initial conditions '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Cannot list more than '//trim(Num2LStr(SIZE(TempIDnums)))//' lines in one row.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! check for correct number of columns in current line
                  IF ( CountWords( Line ) /= N+2 ) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Syrope line initial conditions '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be '//trim(Num2LStr(N+2))//' columns (<lineIDs>, Tmax, Tmean).', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! parse out entries: SyropeLineID  Tmax Tmean
                  ErrStat2 = 0
                  READ(Line,*,IOSTAT=ErrStat2) TempIDnums(1:N), Tmax0, Tmean0
                  IF (ErrStat2 /= 0) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Syrope line initial conditions '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  DO il = 1, N
                     if (TempIDnums(il) >= 1 .and. TempIDnums(il) <= p%nLines) then      ! ensure line ID is in range
                        if (m%LineTypeList(m%LineList(TempIDnums(il))%PropsIdNum)%ElasticMod == 4) then ! ensure line type is Syrope
                           DO j = 1, m%LineList(TempIDnums(il))%N
                              m%LineList(TempIDnums(il))%Tmax(j) = Tmax0
                              m%LineList(TempIDnums(il))%Tmean(j) = Tmean0
                           END DO
                        else
                           CALL SetErrStat( ErrID_Fatal, ' Unable to parse Syrope line initial conditions '//trim(Num2LStr(l))//'. Line number '//TRIM(Int2LStr(TempIDnums(il)))//' does not use a Syrope line type.', ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        end if
                     else
                        CALL SetErrStat( ErrID_Fatal, ' Unable to parse Syrope line initial conditions '//trim(Num2LStr(l))//'. Line number '//TRIM(Int2LStr(TempIDnums(il)))//' out of bounds.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        return
                     endif 
                  END DO
               END DO

            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "EXTERNAL LOADS") > 0) then ! if external load header

               IF (wordy > 0) print *, "   Reading external load entries";

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               ! process each line
               DO l = 1,p%nExtLds

                  !read into a line
                  Line = NextLine(i)

                  IF ( CountWords( Line ) /= 6) THEN
                      CALL SetErrStat( ErrID_Fatal, ' Unable to parse External Load '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 6 columns.', ErrStat, ErrMsg, RoutineName )
                      CALL CleanUp()
                      RETURN
                  END IF

                  IF (ErrStat2 == 0) THEN
                     READ(Line,*,IOSTAT=ErrStat2) m%ExtLdList(l)%IdNum, tempString1, tempString2, tempString3, tempString4, tempString5
                     ! Check for sequential IdNums
                     IF ( m%ExtLdList(l)%IdNum .NE. l ) THEN
                        CALL SetErrStat( ErrID_Fatal, 'External load ID numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF

                     ! read in object type
                     CALL Conv2UC(tempString1) ! convert to uppercase so that matching is not case-sensitive
                     CALL DecomposeString(tempString1, let1, num1, let2, num2, let3)

                     ! Read in CSys local or global
                     CALL Conv2UC(tempString5) ! convert to uppercase so that matching is not case-sensitive

                     ! Check if object type and coordinate system are valid
                     if (let1 == "BODY") then
                        if (tempString5 == "G") then
                           m%ExtLdList(l)%isGlobal = .true.
                        else if (tempString5 == "L") then
                           m%ExtLdList(l)%isGlobal = .false.
                        else
                           CALL SetErrStat( ErrID_Fatal, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Coordinate system (CSys) for BODY must be either G for global (earth fixed) or L for local (body fixed). ' , ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           RETURN
                        end if
                     else if ( (let1 == "ROD") .or. (let1 == "R") ) then
                        if (tempString5/="-") then
                           CALL SetErrStat( ErrID_Warn, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Coordinate system (CSys) cannot be specified for ROD. External force is always in the global earth-fixed system and applied to end A. Transverse and axial damping are always in the local body-fixed system. Enter "-" for CSys to avoid this warning. ' , ErrStat, ErrMsg, RoutineName )
                        end if
                        m%ExtLdList(l)%isGlobal = .false.
                     else if ( (let1 == "POINT") .or. (let1 == "P") ) then
                        if (tempString5/="-") then
                           CALL SetErrStat( ErrID_Warn, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Coordinate system (CSys) cannot be specified for POINT. Global earth-fixed system is always used. Enter "-" for CSys to avoid this warning. ' , ErrStat, ErrMsg, RoutineName )
                        end if
                        m%ExtLdList(l)%isGlobal = .true.
                     else
                        CALL SetErrStat( ErrID_Fatal, ' Unable to parse External Load '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. External load and damping can only be assigned to POINT, ROD, or BODY.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     end if

                     ! process translational force
                     CALL SplitByBars(tempString2, N, tempStrings)
                     if (SCAN(tempStrings(1), "abcdfghijklmnopqrstuvwxyzABCDFGHIJKLMNOPQRSTUVWXYZ") > 0) then
                        ! non E letter in force entry means time series file
                        if (N /= 1) then ! if bar-separated entries
                           CALL SetErrStat( ErrID_Fatal, 'External load '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Force entry can only have a file or numbers' , ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           RETURN
                        end if
                        if (let1 == "BODY") then
                           nComp = 6   ! bodies are 6 DOF
                        else
                           nComp = 3   ! rods and points are 3 DOF
                        end if
                        CALL ReadExtLdSeries( tempStrings(1), nComp, m%ExtLdList(l)%nFextTsSteps, &
                                              m%ExtLdList(l)%FextTsts, m%ExtLdList(l)%FextTsfs,         &
                                              ErrStat2, ErrMsg2, p%PriPath )
                        CALL CheckError( ErrStat2, ErrMsg2 )
                        IF (ErrStat >= AbortErrLev) RETURN
                        compExtLdTs = .TRUE. ! turn on flag for linearization error checking
                     else if (N==1) then ! one force provided; must be zero.
                        READ(tempStrings(1), *) m%ExtLdList(l)%Fext(1)
                        m%ExtLdList(l)%Fext(2) = m%ExtLdList(l)%Fext(1)
                        m%ExtLdList(l)%Fext(3) = m%ExtLdList(l)%Fext(1)
                        if (m%ExtLdList(l)%Fext(1) /= 0.0) then
                           CALL SetErrStat( ErrID_Fatal, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Force entry must be 0, have 3 numbers, or (for BODY only) have 6 numbers (3 forces and 3 moments)' , ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           RETURN
                        end if
                     elseif (N==3) then ! all three forces provided. Note rod forces will be applied to end A.
                        READ(tempStrings(1), *) m%ExtLdList(l)%Fext(1)
                        READ(tempStrings(2), *) m%ExtLdList(l)%Fext(2)
                        READ(tempStrings(3), *) m%ExtLdList(l)%Fext(3)
                     elseif ((N==6) .and. (let1 == "BODY")) then ! three forces and three moments provided, bodies only
                        DO J = 1,6
                           READ(tempStrings(J), *) m%ExtLdList(l)%Fext(J)
                        END DO
                     else
                        CALL SetErrStat( ErrID_Fatal, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Force entry must be filename, 0, have 3 numbers, or (for BODY only) have 6 numbers (3 forces and 3 moments)' , ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     end if

                     ! process linear damping coefficient
                     CALL SplitByBars(tempString3, N, tempStrings)
                     if (N==1) then                                                                                 ! if only one entry, use it for all directions
                        READ(tempString3, *) m%ExtLdList(l)%Blin(1)
                        m%ExtLdList(l)%Blin(2) = m%ExtLdList(l)%Blin(1)
                        m%ExtLdList(l)%Blin(3) = m%ExtLdList(l)%Blin(1)
                     else if ((N==2) .and. ((let1 == "ROD") .or. (let1 == "R"))) then                               ! two directions provided, this is for rods
                        READ(tempStrings(1), *) m%ExtLdList(l)%Blin(1)
                        READ(tempStrings(2), *) m%ExtLdList(l)%Blin(2)
                        m%ExtLdList(l)%Blin(3) = 0.0_DbKi 
                     else if ((N==3) .and. (let1 /= "ROD") .and. (let1 /= "R")) then                                ! all three directions provided, not rods
                        READ(tempStrings(1), *) m%ExtLdList(l)%Blin(1)
                        READ(tempStrings(2), *) m%ExtLdList(l)%Blin(2)
                        READ(tempStrings(3), *) m%ExtLdList(l)%Blin(3)
                     else
                        CALL SetErrStat( ErrID_Fatal, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Blin entry can have 1 number, 2 numbers (for rods only), or 3 numbers (for non-rod objects). ' , ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     end if

                     ! process quadratic damping coefficient
                     CALL SplitByBars(tempString4, N, tempStrings)
                     if (N==1) then                                                                                ! if only one entry, use it for all directions
                        READ(tempString4, *) m%ExtLdList(l)%Bquad(1)
                        m%ExtLdList(l)%Bquad(2) = m%ExtLdList(l)%Bquad(1)
                        m%ExtLdList(l)%Bquad(3) = m%ExtLdList(l)%Bquad(1)
                     else if ((N==2) .and. ((let1 == "ROD") .or. (let1 == "R"))) then                              ! two directions provided, this is for rods
                        READ(tempStrings(1), *) m%ExtLdList(l)%Bquad(1)
                        READ(tempStrings(2), *) m%ExtLdList(l)%Bquad(2)
                        m%ExtLdList(l)%Bquad(3) = 0.0_DbKi 
                     else if ((N==3) .and. (let1 /= "ROD") .and. (let1 /= "R")) then                               ! all three directions provided, not rods
                        READ(tempStrings(1), *) m%ExtLdList(l)%Bquad(1)
                        READ(tempStrings(2), *) m%ExtLdList(l)%Bquad(2)
                        READ(tempStrings(3), *) m%ExtLdList(l)%Bquad(3)
                     else
                        CALL SetErrStat( ErrID_Fatal, 'External load entry '//trim(Num2LStr(m%ExtLdList(l)%IdNum))//' Bquad entry can have 1 number, 2 numbers (for rods only), or 3 numbers (for non-rod objects). ' , ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     end if

                     IF ( ANY(m%ExtLdList(l)%Blin<0.0) .OR. ANY(m%ExtLdList(l)%Bquad<0.0) ) THEN
                         CALL SetErrStat( ErrID_Fatal, ' Unable to parse External Load '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Damping coefficients must be non-negative.', ErrStat, ErrMsg, RoutineName )
                         CALL CleanUp()
                         RETURN
                     END IF

                     IF (let1 == "BODY") THEN
                         IF (len_trim(num1) > 0) THEN
                            READ(num1, *) J   ! convert to int, representing parent body index
                            IF ((J <= p%nBodies) .and. (J > 0)) THEN
                               IF (m%ExtLdList(l)%isGlobal) THEN
                                  m%BodyList(J)%FextG  = m%BodyList(J)%FextG  + m%ExtLdList(l)%Fext
                                  m%BodyList(J)%BlinG  = m%BodyList(J)%BlinG  + m%ExtLdList(l)%Blin
                                  m%BodyList(J)%BquadG = m%BodyList(J)%BquadG + m%ExtLdList(l)%Bquad
                                  IF (m%ExtLdList(l)%nFextTsSteps > 0) THEN
                                     IF (m%BodyList(J)%nFextTsGsteps > 0) THEN ! check if a time series has already be assigned
                                        CALL SetErrStat( ErrID_Fatal, 'Only one force time series on body '//trim(Num2LStr(J))//' in the global frame.', ErrStat, ErrMsg, RoutineName )
                                        CALL CleanUp()
                                        RETURN
                                     END IF
                                     m%BodyList(J)%nFextTsGsteps = m%ExtLdList(l)%nFextTsSteps
                                     CALL AllocAry(m%BodyList(J)%FextTsGts,    m%ExtLdList(l)%nFextTsSteps, 'FextTsGts', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGts")) return
                                     CALL AllocAry(m%BodyList(J)%FextTsGfs, 6, m%ExtLdList(l)%nFextTsSteps, 'FextTsGfs', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGfs")) return
                                     m%BodyList(J)%FextTsGts = m%ExtLdList(l)%FextTsts
                                     m%BodyList(J)%FextTsGfs = m%ExtLdList(l)%FextTsfs
                                  END IF
                               ELSE
                                  m%BodyList(J)%FextL  = m%BodyList(J)%FextL  + m%ExtLdList(l)%Fext
                                  m%BodyList(J)%BlinL  = m%BodyList(J)%BlinL  + m%ExtLdList(l)%Blin
                                  m%BodyList(J)%BquadL = m%BodyList(J)%BquadL + m%ExtLdList(l)%Bquad
                                  IF (m%ExtLdList(l)%nFextTsSteps > 0) THEN
                                     IF (m%BodyList(J)%nFextTsLsteps > 0) THEN ! check if a time series has already be assigned
                                        CALL SetErrStat( ErrID_Fatal, 'Only one force time series on body '//trim(Num2LStr(J))//' in the local frame.', ErrStat, ErrMsg, RoutineName )
                                        CALL CleanUp()
                                        RETURN
                                     END IF
                                     m%BodyList(J)%nFextTsLsteps = m%ExtLdList(l)%nFextTsSteps
                                     CALL AllocAry(m%BodyList(J)%FextTsLts,    m%ExtLdList(l)%nFextTsSteps, 'FextTsLts', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsLts")) return
                                     CALL AllocAry(m%BodyList(J)%FextTsLfs, 6, m%ExtLdList(l)%nFextTsSteps, 'FextTsLfs', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsLfs")) return
                                     m%BodyList(J)%FextTsLts = m%ExtLdList(l)%FextTsts
                                     m%BodyList(J)%FextTsLfs = m%ExtLdList(l)%FextTsfs
                                  END IF
                               END IF
                               CALL CheckError( ErrStat2, ErrMsg2 )
                               IF (ErrStat >= AbortErrLev) RETURN
                            ELSE
                               CALL SetErrStat( ErrID_Fatal,  "Body ID out of bounds for External Load "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )
                               CALL CleanUp()
                               return
                            END IF
                         ELSE
                            CALL SetErrStat( ErrID_Fatal,  "No number provided for External Load "//trim(Num2LStr(l))//" BODY attachment.", ErrStat, ErrMsg, RoutineName )
                            CALL CleanUp()
                            return
                         END IF
                     ELSEIF (let1 == "POINT" .OR. let1 == "P") THEN
                        IF (len_trim(num1) > 0) THEN
                           READ(num1, *) J   ! convert to int, representing parent point index
                           IF ((J <= p%nPoints) .and. (J > 0)) THEN
                              m%PointList(J)%Fext = m%PointList(J)%Fext + m%ExtLdList(l)%Fext(1:3)
                              m%PointList(J)%Blin = m%PointList(J)%Blin + m%ExtLdList(l)%Blin
                              m%PointList(J)%Bquad = m%PointList(J)%Bquad + m%ExtLdList(l)%Bquad
                              IF (m%ExtLdList(l)%nFextTsSteps > 0) THEN
                                 IF (m%PointList(J)%nFextTsGsteps > 0) THEN ! check if a time series has already be assigned
                                    CALL SetErrStat( ErrID_Fatal, 'Only one force time series on point '//trim(Num2LStr(J))//'.', ErrStat, ErrMsg, RoutineName )
                                    CALL CleanUp()
                                    RETURN
                                 END IF
                                 m%PointList(J)%nFextTsGsteps = m%ExtLdList(l)%nFextTsSteps
                                 CALL AllocAry(m%PointList(J)%FextTsGts,    m%ExtLdList(l)%nFextTsSteps, 'FextTsGts', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGts")) return
                                 CALL AllocAry(m%PointList(J)%FextTsGfs, 3, m%ExtLdList(l)%nFextTsSteps, 'FextTsGfs', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGfs")) return
                                 m%PointList(J)%FextTsGts = m%ExtLdList(l)%FextTsts
                                 m%PointList(J)%FextTsGfs = m%ExtLdList(l)%FextTsfs
                              END IF
                              CALL CheckError( ErrStat2, ErrMsg2 )
                              IF (ErrStat >= AbortErrLev) RETURN
                           ELSE
                              CALL SetErrStat( ErrID_Fatal,  "Point ID out of bounds for External Load "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           END IF
                        ELSE
                           CALL SetErrStat( ErrID_Fatal,  "No number provided for External Load "//trim(Num2LStr(l))//" POINT attachment.", ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        END IF
                     ELSEIF (let1 == "ROD" .OR. let1 == "R") THEN
                        IF (len_trim(num1) > 0) THEN
                           READ(num1, *) J   ! convert to int, representing parent rod index
                           IF ((J <= p%nRods) .and. (J > 0)) THEN
                              m%RodList(J)%FextU = m%RodList(J)%FextU + m%ExtLdList(l)%Fext(1:3)
                              m%RodList(J)%Blin = m%RodList(J)%Blin(1:2) + m%ExtLdList(l)%Blin(1:2) ! rods only have axial and transverse
                              m%RodList(J)%Bquad = m%RodList(J)%Bquad(1:2) + m%ExtLdList(l)%Bquad(1:2) ! rods only have axial and transverse
                              IF (m%ExtLdList(l)%nFextTsSteps > 0) THEN
                                 IF (m%RodList(J)%nFextTsGsteps > 0) THEN ! check if a time series has already be assigned
                                    CALL SetErrStat( ErrID_Fatal, 'Only one force time series on rod '//trim(Num2LStr(J))//'.', ErrStat, ErrMsg, RoutineName )
                                    CALL CleanUp()
                                    RETURN
                                 END IF
                                 m%RodList(J)%nFextTsGsteps = m%ExtLdList(l)%nFextTsSteps
                                 CALL AllocAry(m%RodList(J)%FextTsGts,    m%ExtLdList(l)%nFextTsSteps, 'FextTsGts', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGts")) return
                                 CALL AllocAry(m%RodList(J)%FextTsGfs, 3, m%ExtLdList(l)%nFextTsSteps, 'FextTsGfs', ErrStat2, ErrMsg2); if(AllocateFailed("FextTsGfs")) return
                                 m%RodList(J)%FextTsGts = m%ExtLdList(l)%FextTsts
                                 m%RodList(J)%FextTsGfs = m%ExtLdList(l)%FextTsfs
                              END IF
                              CALL CheckError( ErrStat2, ErrMsg2 )
                              IF (ErrStat >= AbortErrLev) RETURN
                           ELSE
                              CALL SetErrStat( ErrID_Fatal,  "Rod ID out of bounds for External Load "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           END IF
                        ELSE
                           CALL SetErrStat( ErrID_Fatal,  "No number provided for External Load "//trim(Num2LStr(l))//" ROD attachment.", ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        END IF
                     END IF
                     
                  END IF

               END DO

               ! TODO: write inputs to log file

            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "ATTACHMENT EVENTS") > 0) then ! if attachment events header

               IF (wordy > 0) print *, "   Reading attachment events";

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               if (p%nAttachs > 0) compAttach = .TRUE. ! turn of flag for linearization error checking

               ! process each attachment event
               DO l = 1,p%nAttachs

                  !read into a line
                  Line = NextLine(i)

                  ! count commas to determine how many line IDs are specified for this event
                  N = count(transfer(Line, 'a', len(Line)) == ",") + 1   ! number of line IDs given

                  IF ( N > SIZE(TempIDnums) ) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Attachment Event '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Cannot list more than '//trim(Num2LStr(SIZE(TempIDnums)))//' lines in one event.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! check for correct number of columns (CountWords splits by comma and space, so the
                  ! 7 columns give N line IDs plus six more entries)
                  IF ( CountWords( Line ) /= N+6 ) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Attachment Event '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 7 columns.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! parse out entries:  ID  Point  Line  AttachTime  RampTime  RampFcn  RampCoef
                  READ(Line,*,IOSTAT=ErrStat2) Itemp, Itemp2, TempIDnums(1:N), tempArray(1), tempArray(2), tempString1, tempString2
                  IF ( ErrStat2 /= 0 ) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse Attachment Event '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! The events need to be sequentially numbered
                  IF ( Itemp .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Attachment event ID numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ( (Itemp2 < 1) .OR. (Itemp2 > p%nPoints) ) THEN ! checking valid point numbers
                     CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' has invalid point ID '//trim(Num2LStr(Itemp2))//'.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! read the ramp function, a bare "-" defaults to sigmoid
                  CALL Conv2UC(tempString1)
                  SELECT CASE (TRIM(tempString1))
                     CASE ("LINEAR")
                        il = MD_RampLinear
                     CASE ("SIN", "SINE", "COS", "COSINE")
                        il = MD_RampSine
                     CASE ("SIGMOID", "LOGISTIC", "-")
                        il = MD_RampSigmoid
                     CASE DEFAULT
                        CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' has unrecognized ramp function '//trim(tempString1)//'. Must be Linear, Sin, or Sigmoid.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                  END SELECT

                  ! ramp coefficient defaults to 5.0 if "-" is given
                  IF (trim(tempString2) == "-") THEN
                     tempArray(3) = 5.0_DbKi
                  ELSE
                     READ(tempString2, *, IOSTAT=ErrStat2) tempArray(3)
                     IF ( ErrStat2 /= 0 ) THEN
                        CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' has an unreadable ramp coefficient '//trim(tempString2)//'.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF
                  END IF

                  IF ( (tempArray(1) < 0.0_DbKi) .OR. (tempArray(2) < 0.0_DbKi) ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' times cannot be negative.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ( tempArray(3) < 0.0_DbKi ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' ramp coefficient cannot be negative.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  DO J = 1, N

                     IF ( (TempIDnums(J) < 1) .OR. (TempIDnums(J) > p%nLines) ) THEN
                        CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//' has invalid line ID '//trim(Num2LStr(TempIDnums(J)))//'.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF
                     
                     ! check that line is attached to point
                     Itemp = 0
                     DO iil = 1, m%PointList(Itemp2)%nAttached ! loop through attached lines
                        IF (m%PointList(Itemp2)%Attached(iil) == TempIDnums(J)) Itemp = iil
                     END DO
                     IF (Itemp == 0) THEN
                        CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//': line '//trim(Num2LStr(TempIDnums(J)))//' is not attached to point '//trim(Num2LStr(Itemp2))//'.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF

                     ! Check one attachment event per line per point.
                     IF (m%PointList(Itemp2)%AttachHasEvent(Itemp)) THEN
                        CALL SetErrStat( ErrID_Fatal, 'Attachment event '//trim(Num2LStr(l))//': line '//trim(Num2LStr(TempIDnums(J)))//' is already attached via point '//trim(Num2LStr(Itemp2))//'.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF

                     m%PointList(Itemp2)%AttachHasEvent(Itemp) = .TRUE.
                     m%PointList(Itemp2)%AttachTime(Itemp)     = tempArray(1)
                     m%PointList(Itemp2)%AttachRampTime(Itemp) = tempArray(2)
                     m%PointList(Itemp2)%AttachRampFcn(Itemp)  = il
                     m%PointList(Itemp2)%AttachRampCoef(Itemp) = tempArray(3)

                  END DO

                  m%PointList(Itemp2)%isAttachment = .TRUE.

               END DO

               ! TODO: write inputs to log file

            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "CONTROL") > 0) then ! if control inputs header

               IF (wordy > 0) print *, "   Reading control inputs";
               
               ! TODO: add stuff <<<<<<<<

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each line
               DO l = 1,p%nCtrlChans
                  
                  !read into a line
                  Line = NextLine(i)
                  
                  ! count commas to determine how many line IDs specified for this channel
                  N = count(transfer(Line, 'a', len(Line)) == ",") + 1   ! number of line IDs given

                  ! check for correct number of columns in current line (CountWords splits by comma and space, so 2 columns means number of line ID's plus one more for the control channel)
                  IF ( CountWords( Line ) /= N+1 ) THEN 
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse controls '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 2 columns.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                  
                  ! parse out entries:        CtrlChan, LineIdNums
                  read(Line, *) Itemp, TempIDnums(1:N)                                   ! parse out each line ID
                  
                  DO J = 1,N
                     if (TempIDnums(J) <= p%nLines) then      ! ensure line ID is in range
                        if (m%LineList( TempIDnums(J) )%CtrlChan == 0) then      ! ensure line doesn't already have a CtrlChan assigned 
                           m%LineList( TempIDnums(J) )%CtrlChan = Itemp
                           CALL WrScr('Assigned Line '//TRIM(Int2LStr(TempIDnums(J)))//' to control channel '//TRIM(Int2LStr(Itemp)))
                           if (p%writeLog > 0) then
                              write(p%UnLog,'(A)') 'Assigned Line '//TRIM(Int2LStr(TempIDnums(J)))//' to control channel '//TRIM(Int2LStr(Itemp))
                           end if
                        else
                           CALL SetErrStat( ErrID_Fatal, ' Line '//TRIM(Int2LStr(TempIDnums(J)))//' already is assigned to control channel '//TRIM(Int2LStr(m%LineList( TempIDnums(J) )%CtrlChan))//' so cannot also be assigned to channel '//TRIM(Int2LStr(Itemp)), ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        end if                     
                     else
                        CALL SetErrStat( ErrID_Fatal, ' Line ID '//TRIM(Int2LStr(TempIDnums(J)))//' of CtrlChan '//TRIM(Int2LStr(Itemp))//' is out of range', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        return
                     end if
                  
                  END DO
                  
               END DO
               

            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "FAILURE") > 0) then ! if failure conditions header
               
               IF (wordy > 0) then 
                  CALL WrScr("   Reading failure inputs")
               endif

               ! TODO: allocate fail list size (we need to do this before though right?)


               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)
               
               ! process each line
               DO l = 1,p%nFails
                  
                  !read into a line
                  Line = NextLine(i)

                  ! count commas to determine how many line IDs specified for this channel
                  N = count(transfer(Line, 'a', len(Line)) == ",") + 1   ! number of line IDs given
                  ! check for correct number of columns in current line (CountWords splits by comma and space, so 2 columns means number of line ID's plus 4 more for the other 4 channels)
                  
                  IF ( CountWords( Line ) /= N+4 ) THEN 
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse line failure '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Row has wrong number of columns. Must be 5 columns.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF
                 
                  ! parse out entries: FailID  Point  Lines   FailTime  FailTen
                  IF (ErrStat2 == 0) THEN                     

                     READ(Line,*,IOSTAT=ErrStat2) m%FailList(l)%IdNum, TempString1, TempIDnums(1:N), m%FailList(l)%failTime, m%FailList(l)%failTen

                     ! check for duplicate failure ID's
                     ! check for sequential IdNums
                     IF ( m%FailList(l)%IdNum .NE. l ) THEN
                        CALL SetErrStat( ErrID_Fatal, 'Failure ID numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                        CALL CleanUp()
                        RETURN
                     END IF
                     
                     CALL Conv2UC(TempString1) ! convert to uppercase so that matching is not case-sensitive
                     
                     call DecomposeString(TempString1, let1, num1, let2, num2, let3) ! divided failPoint into letters and numbers

                     if (len_trim(num1)<1) then
                        CALL SetErrStat( ErrID_Fatal,  "Error: no point number provided for line failure "//trim(Num2LStr(l))//".", ErrStat, ErrMsg, RoutineName )  
                        CALL CleanUp()
                        return
                     end if

                     READ(num1, *) m%FailList(l)%attachID   ! convert to int

                     ! if id starts with an "R" or "Rod"
                     if ((let1 == "R")  .OR. (let1 == "ROD")) then
                        if ((m%FailList(l)%attachID <= p%nRods)  .AND. (m%FailList(l)%attachID > 0)) then
                           if (let2 == "A") then
                              m%FailList(l)%isRod = 1
                           else if (let2 == "B") then
                              m%FailList(l)%isRod = 2
                           else
                              CALL SetErrStat( ErrID_Fatal, ' Unable to parse line failure '//trim(Num2LStr(l))//'. Rod end must be A or B.', ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           endif
                        else
                           CALL SetErrStat( ErrID_Fatal, ' Unable to parse line failure '//trim(Num2LStr(l))//'. Rod number out of bounds.', ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        endif

                     endif

                     if ((len_trim(let1)<1)  .OR. (let1 == "P")  .OR. (let1 == "POINT")) then
                        if ((m%FailList(l)%attachID <= p%nPoints)  .AND. (m%FailList(l)%attachID > 0)) then
                           m%FailList(l)%isRod = 0
                        else
                           CALL SetErrStat( ErrID_Fatal, ' Unable to parse line failure '//trim(Num2LStr(l))//'. Point number out of bounds.', ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        endif

                     endif

                     ! get lines 
                     m%FailList(l)%nLinesToDetach = N 

                     ! Check that N is less than MD_MaxFailLines -- this would result in an out bounds array access
                     if (m%FailList(l)%nLinesToDetach > MD_MaxFailLines) then
                        call SetErrStat( ErrID_Fatal, ' More than hard coded limit of '//trim(Num2LStr(MD_MaxFailLines))//' lines to detach specified for line failure '//trim(Num2LStr(l))//'.', ErrStat, ErrMsg, RoutineName )
                        call CleanUp()
                        return
                     endif
                     
                     DO il = 1, m%FailList(l)%nLinesToDetach
                        if (TempIDnums(il) <= p%nLines) then      ! ensure line ID is in range
                           m%FailList(l)%lineIDs(il) = TempIDnums(il)
                        else
                           CALL SetErrStat( ErrID_Fatal, ' Unable to parse line failure '//trim(Num2LStr(l))//'. Line number '//TRIM(Int2LStr(TempIDnums(il)))//' out of bounds.', ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return                     
                        endif 

                        ! a line end can be detached only once
                        if (any(m%FailList(l)%lineIDs(1:il-1) == TempIDnums(il))) then
                           CALL SetErrStat( ErrID_Fatal, ' Line '//TRIM(Int2LStr(TempIDnums(il)))//' is listed more than once in line failure '//trim(Num2LStr(l))//'.', ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        endif

                        ! check whether line is attached to fail point at fairlead or anchor and assing line tops
                        if (m%FailList(l)%isRod == 0) then ! point

                           Success = 0
                           DO iil = 1, m%PointList(m%FailList(l)%attachID)%nAttached ! find index of line 
                              if (m%PointList(m%FailList(l)%attachID)%Attached(iil) == m%FailList(l)%lineIDs(il)) then
                                 m%FailList(l)%lineTops(il) = m%PointList(m%FailList(l)%attachID)%Top(iil)
                                 Success = 1
                                 exit
                              endif
                           ENDDO

                           if (Success == 0) then
                              CALL SetErrStat( ErrID_Fatal, " Line "//trim(num2lstr(m%FailList(l)%lineIDs(il)))//" not attached to point "//trim(num2lstr(m%FailList(l)%attachID))//" for failure "//trim(num2lstr(m%FailList(l)%IdNum)), ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           endif  

                        elseif (m%FailList(l)%isRod == 1) then ! Rod end A

                           Success = 0
                           DO iil = 1, m%RodList(m%FailList(l)%attachID)%nAttachedA ! find index of line 
                              if (m%RodList(m%FailList(l)%attachID)%AttachedA(iil) == m%FailList(l)%lineIDs(il)) then
                                 m%FailList(l)%lineTops(il) = m%RodList(m%FailList(l)%attachID)%TopA(iil)
                                 Success = 1
                                 exit
                              endif
                           ENDDO

                           if (Success == 0) then 
                              CALL SetErrStat( ErrID_Fatal, " Line "//trim(num2lstr(m%FailList(l)%lineIDs(il)))//" not attached to R"//trim(num2lstr(m%FailList(l)%attachID))//"A for failure "//trim(num2lstr(m%FailList(l)%IdNum)), ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           endif  

                        elseif (m%FailList(l)%isRod == 2) then ! Rod end B

                           Success = 0
                           DO iil = 1, m%RodList(m%FailList(l)%attachID)%nAttachedB ! find index of line 
                              if (m%RodList(m%FailList(l)%attachID)%AttachedB(iil) == m%FailList(l)%lineIDs(il)) then
                                 m%FailList(l)%lineTops(il) = m%RodList(m%FailList(l)%attachID)%TopB(iil)
                                 Success = 1
                                 exit
                              endif
                           ENDDO

                           if (Success == 0) then 
                              CALL SetErrStat( ErrID_Fatal, " Line "//trim(num2lstr(m%FailList(l)%lineIDs(il)))//" not attached to R"//trim(num2lstr(m%FailList(l)%attachID))//"B for failure "//trim(num2lstr(m%FailList(l)%IdNum)), ErrStat, ErrMsg, RoutineName )
                              CALL CleanUp()
                              return
                           endif  

                        else
                           CALL SetErrStat( ErrID_Fatal, " isRod out of range for failure "//trim(num2lstr(m%FailList(l)%IdNum)), ErrStat, ErrMsg, RoutineName )
                           CALL CleanUp()
                           return
                        endif
                     ENDDO  

                     ! cant have both time and tension conditions, time is prioritized
                     if ((m%FailList(l)%failTime > 0) .AND. (m%FailList(l)%failTen > 0)) then 
                        CALL SetErrStat( ErrID_Info, ' MoorDyn failure condition checks time before tension. If time reached before tension, failure '//trim(Num2LStr(m%FailList(l)%IdNum))//' will trigger.', ErrStat, ErrMsg, RoutineName )
                     endif

                     ! (attachID is a Point number only if the failure is not on a Rod)
                     FailAllLines = .false.
                     if (m%FailList(l)%isRod == 0) FailAllLines = (m%PointList(m%FailList(l)%attachID)%typeNum == 0) .AND. (m%PointList(m%FailList(l)%attachID)%nAttached == m%FailList(l)%nLinesToDetach)

                     if (FailAllLines) then

                        ! if X lines called to fail from a free point with only X lines attached
                        Call SetErrStat(ErrID_Warn, trim(num2lstr(m%FailList(l)%nLinesToDetach))//" lines called to fail from a free point with only "//trim(num2lstr(m%FailList(l)%nLinesToDetach))//" lines attached. Failure "//trim(num2lstr(l))//" ignored.", ErrStat, ErrMsg, RoutineName )
                        m%FailList(l)%failStatus = 2

                     elseif ((m%FailList(l)%failTime == 0) .AND. (m%FailList(l)%failTen == 0)) then 

                        CALL SetErrStat( ErrID_Warn, ' MoorDyn failure condition must have non-zero time or tension. Failure condition '//trim(Num2LStr(m%FailList(l)%IdNum))//' ignored.', ErrStat, ErrMsg, RoutineName )
                        m%FailList(l)%failStatus = 2

                     else

                        m%FailList(l)%failStatus = 0; ! initialize as unfailed

                     endif

                  endif
               enddo 
               ! Two failures at the same attachment cannot detach the same line: a line end can be detached only once
               ! (a failure that is ignored never detaches a line)
               DO l = 1,p%nFails
                  if (m%FailList(l)%failStatus == 2) cycle
                  DO K = l+1,p%nFails
                     if (m%FailList(K)%failStatus == 2) cycle
                     if ((m%FailList(l)%attachID == m%FailList(K)%attachID) .AND. (m%FailList(l)%isRod == m%FailList(K)%isRod)) then
                        DO il = 1, m%FailList(l)%nLinesToDetach
                           DO iil = 1, m%FailList(K)%nLinesToDetach
                              if (m%FailList(l)%lineIDs(il) == m%FailList(K)%lineIDs(iil)) then
                                 CALL SetErrStat( ErrID_Fatal, ' Line failures '//trim(Num2LStr(l))//' and '//trim(Num2LStr(K))//' both detach line '//trim(Num2LStr(m%FailList(l)%lineIDs(il)))//' from the same attachment. A line end can be listed in one failure only; use the time and tension conditions of a single failure instead.', ErrStat, ErrMsg, RoutineName )
                                 CALL CleanUp()
                                 return
                              endif
                           ENDDO
                        ENDDO
                     endif
                  ENDDO
               ENDDO

            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "SLIP SUPPORT") > 0) then ! if slip support header

               IF (wordy > 0) CALL WrScr("   Reading slip supports")

               ! skip following two lines (label line and unit line)
               Line = NextLine(i)
               Line = NextLine(i)

               DO l = 1,p%nSlips

                  Line = NextLine(i)

                  ! ID  Point  Line  Width  K  Zeta  MuS  MuK  VTol  VS  StickDisp   (Width as a multiple of segment length)
                  READ(Line,*,IOSTAT=ErrStat2) m%SlipList(l)%IdNum, m%SlipList(l)%PointID, m%SlipList(l)%LineID, m%SlipList(l)%width, &
                                               m%SlipList(l)%kPerp, m%SlipList(l)%zeta, m%SlipList(l)%muS, &
                                               m%SlipList(l)%muK, m%SlipList(l)%vTol, m%SlipList(l)%vS, m%SlipList(l)%stickDisp
                  IF (ErrStat2 /= 0) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Unable to parse slip support '//trim(Num2LStr(l))//' on row '//trim(Num2LStr(i))//' in input file. Expecting: ID Point Line Width K Zeta MuS MuK VTol VS StickDisp.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF (m%SlipList(l)%width < 1.0_DbKi) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': Width must be at least 1 segment length (2 recommended).', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  ELSE IF (m%SlipList(l)%width < 2.0_DbKi) THEN
                     CALL SetErrStat( ErrID_Warn, ' Slip support '//trim(Num2LStr(l))//': Width is less than 2 segment lengths; contact forces may ripple as the line slides.', ErrStat, ErrMsg, RoutineName )
                  END IF

                  IF ( m%SlipList(l)%IdNum .NE. l ) THEN
                     CALL SetErrStat( ErrID_Fatal, 'Slip support ID numbers must be sequential starting from 1.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ((m%SlipList(l)%PointID < 1) .OR. (m%SlipList(l)%PointID > p%nPoints)) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': Point number out of bounds.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! the hoop reaction adds no mass, so a free hoop Point needs mass of its own or attached lines
                  IF ((m%PointList(m%SlipList(l)%PointID)%typeNum == 0) .AND. &
                      (m%PointList(m%SlipList(l)%PointID)%pointM <= 0.0_DbKi) .AND. &
                      (m%PointList(m%SlipList(l)%PointID)%pointV*m%PointList(m%SlipList(l)%PointID)%pointCa <= 0.0_DbKi) .AND. &
                      (m%PointList(m%SlipList(l)%PointID)%nAttached == 0)) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': free Point '// &
                        trim(Num2LStr(m%SlipList(l)%PointID))//' has no mass and no attached lines.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ((m%SlipList(l)%LineID < 1) .OR. (m%SlipList(l)%LineID > p%nLines)) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': Line number out of bounds.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF (.NOT. ALLOCATED(m%LineList(m%SlipList(l)%LineID)%r)) THEN
                     CALL SetErrStat( ErrID_Fatal, ' The SLIP SUPPORTS section must come after the LINES section.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  IF ((m%SlipList(l)%zeta < 0.0_DbKi) .OR. (m%SlipList(l)%muK < 0.0_DbKi) .OR. &
                      (m%SlipList(l)%muS < m%SlipList(l)%muK) .OR. (m%SlipList(l)%stickDisp < 0.0_DbKi) .OR. &
                      ((m%SlipList(l)%muS > 0.0_DbKi) .AND. (m%SlipList(l)%stickDisp <= 0.0_DbKi) .AND. (m%SlipList(l)%vTol <= 0.0_DbKi)) .OR. &
                      ((m%SlipList(l)%muS > m%SlipList(l)%muK) .AND. (m%SlipList(l)%vS <= 0.0_DbKi)) .OR. &
                      ((m%SlipList(l)%stickDisp > 0.0_DbKi) .AND. ((m%SlipList(l)%muS <= 0.0_DbKi) .OR. (m%SlipList(l)%vS <= 0.0_DbKi)))) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': require Zeta >= 0, 0 <= MuK <= MuS, StickDisp >= 0, VTol > 0 when MuS > 0 and StickDisp = 0, '// &
                        'VS > 0 when MuS > MuK, and MuS > 0 and VS > 0 when StickDisp > 0.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  ! LuGre bristle states are appended after all line states
                  IF (m%SlipList(l)%stickDisp > 0.0_DbKi) THEN
                     Nx = Nx + 1
                     m%SlipList(l)%stateIs = Nx
                  END IF

                  CALL SlipSupport_Setup(m%SlipList(l), m%LineList(m%SlipList(l)%LineID), p)

               END DO

               ! Width (read as a ratio) is scaled by the longest segment among all lines through the same hoop point
               DO l = 1,p%nSlips
                  hSeg = 0.0_DbKi
                  DO il = 1,p%nSlips
                     IF (m%SlipList(il)%PointID == m%SlipList(l)%PointID) hSeg = MAX(hSeg, MAXVAL(m%LineList(m%SlipList(il)%LineID)%l))
                  END DO
                  m%SlipList(l)%width = m%SlipList(l)%width*hSeg
               END DO

               DO l = 1,p%nSlips
                  ! kernel spans +-2*Width; mirroring at the line ends assumes it reaches less than half the line
                  IF (4.0_DbKi*m%SlipList(l)%width >= m%LineList(m%SlipList(l)%LineID)%UnstrLen) THEN
                     CALL SetErrStat( ErrID_Fatal, ' Slip support '//trim(Num2LStr(l))//': Width ('//trim(Num2LStr(m%SlipList(l)%width))// &
                        ' m) must be less than a quarter of the length of Line '//trim(Num2LStr(m%SlipList(l)%LineID))//'. Use more segments or a smaller Width.', ErrStat, ErrMsg, RoutineName )
                     CALL CleanUp()
                     RETURN
                  END IF

                  if (p%writeLog > 0) then
                     write(p%UnLog,'(A)') '   Slip support '//trim(Num2LStr(l))//': Point '//trim(Num2LStr(m%SlipList(l)%PointID))// &
                        ', Line '//trim(Num2LStr(m%SlipList(l)%LineID))//', Width = '//trim(Num2LStr(m%SlipList(l)%width))// &
                        ' m, K = '//trim(Num2LStr(m%SlipList(l)%kPerp))//' N/m, IC slip damping = '//trim(Num2LStr(m%SlipList(l)%cIC))//' N-s/m'
                  end if
               END DO

               
            !-------------------------------------------------------------------------------------------
            else if (INDEX(Line, "OUTPUT") > 0) then ! if output header

               IF (wordy > 0) print *, "Reading Outputs"
               
               ! (don't skip any lines)
                        
               ! allocate InitInp%Outliest (to a really big number for now...)
               CALL AllocAry( OutList, MaxAryLen, "MoorDyn Input File's Outlist", ErrStat2, ErrMsg2 ); if(Failed()) return

 
               ! Initialize some values
               p%NumOuts = 0    ! start counter at zero
               OutList = ''


               ! Read in all of the lines containing output parameters and store them in OutList(:)
               ! customm implementation to avoid need for "END" keyword line
               DO
                  ! read a line
                  Line = NextLine(i)
                  Line = adjustl(trim(Line))   ! remove leading whitespace

                  CALL Conv2UC(Line)   ! convert to uppercase for easy string matching

                  if ((INDEX(Line, "---") > 0) .or. (INDEX(Line, "END") > 0)) EXIT ! stop if we hit a header line or the keyword "END"
                     
                  ! Check if we have a quoted string at the beginning.  Ignore anything outside the quotes if so (this is the ReadVar behaviour for quoted strings).
                  IF (SCAN(Line(1:1), '''"' ) == 1_IntKi ) THEN
                     QuoteCh = SCAN( Line(2:), '''"' )            ! last quote
                     IF (QuoteCh < 1)  QuoteCh = LEN_TRIM(Line)   ! in case no end quote
                     Line(QuoteCh+2:) = ' '    ! blank out everything after last quote
                  END IF

                  NumWords = CountWords( Line )    ! The number of words in Line.

                  p%NumOuts = p%NumOuts + NumWords  ! The total number of output channels read in so far.


                  IF ( p%NumOuts > MaxAryLen )  THEN  ! Check to see if the maximum # allowable in the array has been reached.

                     ErrStat = ErrID_Fatal
                     ErrMsg = 'Error while reading output channels: The maximum number of output channels allowed is '//TRIM( Int2LStr(MaxAryLen) )//'.'
                     EXIT

                  ELSE
                     CALL GetWords ( Line, OutList((p%NumOuts - NumWords + 1):p%NumOuts), NumWords )

                  END IF

               END DO

               ! process the OutList array and set up the index arrays for the requested output quantities
               CALL MDIO_ProcessOutList(OutList, p, m, y, InitOut, ErrStat2, ErrMsg2 )
                  CALL CheckError( ErrStat2, ErrMsg2 )
                  IF (ErrStat >= AbortErrLev) RETURN

               if (p%writeLog > 1) then
                  write(p%UnLog, '(A)'        ) "  - Outputs List:"
                  DO J = 1, p%NumOuts
                     write(p%UnLog, '(A)'     ) "      "//OutList(J)
                  END DO
               end if
            !-------------------------------------------------------------------------------------------
            else  ! otherwise ignore this line that isn't a recognized header line and read the next line
               Line = NextLine(i)
            end if

            !-------------------------------------------------------------------------------------------
         
         else ! otherwise ignore this line, which doesn't have the "---" or header line and read the next line
            Line = NextLine(i)
         end if
     
      end do


      ! this is the end of parsing the input file, so cleanup anything we don't need anymore
      CALL CleanUp()
      
      ! End of input file parsing from the FileInfo_In data structure
      !-------------------------------------------------------------------------------------------------
      
      
      
      
      
      CALL CheckError( ErrStat2, ErrMsg2 )
      IF (ErrStat >= AbortErrLev) RETURN



      !-------------------------------------------------------------------------------------------------
      !          Point mooring system together and make necessary allocations
      !-------------------------------------------------------------------------------------------------

      CALL WrNr('   Created mooring system: ' )

!     p%NAnchs = 0   ! this is the number of "fixed" type Points. <<<<<<<<<<<<<<

      CALL WrScr(trim(Num2LStr(p%nLines))//' lines, '//trim(Num2LStr(p%NPoints))//' points, '//trim(Num2LStr(p%nRods))//' rods, '//trim(Num2LStr(p%nBodies))//' bodies.')
      if (p%writeLog > 0) then
         write(p%UnLog, '(A)') NewLine
         write(p%UnLog, '(A)')  '   Created mooring system: '//trim(Num2LStr(p%nLines))//' lines, '//trim(Num2LStr(p%NPoints))//' points, '//trim(Num2LStr(p%nRods))//' rods, '//trim(Num2LStr(p%nBodies))//' bodies.'
      end if



 !     ! now go back through and record the fairlead Id numbers (this >>>WAS<<< all the "connecting" that's required) <<<<
 !     J = 1  ! counter for fairlead number
 !     K = 1  ! counter for point number
 !     DO I = 1,p%NPoints
 !        IF (m%PointList(I)%typeNum == 1) THEN
 !          m%CpldPointIs(J) = I             ! if a vessel point, add ID to list
 !          J = J + 1
 !        ELSE IF (m%PointList(I)%typeNum == 2) THEN
 !          m%FreePointIs(K) = I             ! if a point, add ID to list
 !          K = K + 1
 !        END IF
 !     END DO

   IF (wordy > 1) print *, "nLineTypes     = ",p%nLineTypes    
   IF (wordy > 1) print *, "nRodTypes      = ",p%nRodTypes     
   IF (wordy > 1) print *, "nPoints      = ",p%nPoints     
   IF (wordy > 1) print *, "nPointsExtra = ",p%nPointsExtra
   IF (wordy > 1) print *, "nBodies        = ",p%nBodies       
   IF (wordy > 1) print *, "nRods          = ",p%nRods         
   IF (wordy > 1) print *, "nLines         = ",p%nLines        
   IF (wordy > 1) print *, "nExtLds        = ",p%nExtLds
   IF (wordy > 1) print *, "nCtrlChans     = ",p%nCtrlChans        
   IF (wordy > 1) print *, "nFails         = ",p%nFails        
   IF (wordy > 1) print *, "nFreeBodies    = ",p%nFreeBodies   
   IF (wordy > 1) print *, "nFreeRods      = ",p%nFreeRods     
   IF (wordy > 1) print *, "nFreePoints      = ",p%nFreePoints     
   IF (wordy > 1) print *, "nCpldBodies    = ",p%nCpldBodies   
   IF (wordy > 1) print *, "nCpldRods      = ",p%nCpldRods     
   IF (wordy > 1) print *, "nCpldPoints      = ",p%nCpldPoints     
   IF (wordy > 1) print *, "NConns         = ",p%NConns        
   IF (wordy > 1) print *, "NAnchs         = ",p%NAnchs              
      
   IF (wordy > 2) print *, "FreePointIs are ", m%FreePointIs
   IF (wordy > 2) print *, "CpldPointIs are ", m%CpldPointIs


   ! write system description to log file
   if (p%writeLog > 1) then
      write(p%UnLog, '(A)') "----- MoorDyn Model Summary (unfinished) -----"
   end if



      !------------------------------------------------------------------------------------
      !                          fill in state vector index record holders
      !------------------------------------------------------------------------------------

      ! allocate state vector index record holders...

      

 !    ! allocate list of starting and ending state vector indices for each free point
 !    ALLOCATE ( m%PointStateIs1(p%nFreePoints), m%PointStateIsN(p%nFreePoints), STAT = ErrStat )
 !    IF ( ErrStat /= ErrID_None ) THEN
 !      CALL CheckError(ErrID_Fatal, ' Error allocating PointStateIs array.')
 !      RETURN
 !    END IF
 !    
 !    ! allocate list of starting and ending state vector indices for each line  - does this belong elsewhere?
 !    ALLOCATE ( m%LineStateIs1(p%nLines), m%LineStateIsN(p%nLines), STAT = ErrStat )
 !    IF ( ErrStat /= ErrID_None ) THEN
 !      CALL CheckError(ErrID_Fatal, ' Error allocating LineStateIs arrays.')
 !      RETURN
 !    END IF
 !          
 !    
 !    ! fill in values for state vector index record holders...
 !    
 !    J=0 ! start off index counter at zero
 !    
 !    ! Free Bodies...
 !    ! Free Rods...
 !    
 !    ! Free Points...
 !    DO l = 1, p%nFreePoints
 !       J = J + 1            ! assign start index
 !       m%PointStateIs1(l) = J
 !       
 !       J = J + 5            ! assign end index (5 entries further, since nodes have 2*3 states)
 !       m%PointStateIsN(l) = J
 !    END DO
 !    
 !    ! Lines
 !    DO l = 1, p%nLines
 !       J = J + 1            ! assign start index
 !       m%LineStateIs1(l) = J
 !       
 !       J = J + 6*(m%LineList(l)%N - 1) - 1  ! !add 6 state variables for each internal node
 !       m%LineStateIsN(l) = J
 !    END DO
 !
 !
 !    ! record number of states
 !    m%Nx = J
 
 
      !------------------------------------------------------------------------------------
      !               add the points that take the line ends detached by line failures
      !------------------------------------------------------------------------------------
      ! Each valid line failure gets a massless free point here, so that the number of points and
      ! the number of states do not change during the simulation. The point has no lines attached
      ! and is held in place until its failure occurs. Which failures have occurred is held in the
      ! other states, and the line attachments are derived from them in MD_UpdateFailures.
      DO l = 1,p%nFails
         if (m%FailList(l)%failStatus /= 0) cycle           ! invalid failure

         p%nPoints     = p%nPoints + 1                      ! the number of the new point
         p%nFreePoints = p%nFreePoints + 1
         m%FreePointIs(  p%nFreePoints) = p%nPoints
         m%PointStateIs1(p%nFreePoints) = Nx+1              ! start and end index of this point's states
         m%PointStateIsN(p%nFreePoints) = Nx+6
         Nx = Nx + 6

         m%FailList(l)%pointID       = p%nPoints
         m%FailList(l)%pointStateIs1 = m%PointStateIs1(p%nFreePoints)

         m%PointList(p%nPoints)%IdNum     = p%nPoints
         m%PointList(p%nPoints)%typeNum   = 0_IntKi         ! free point
         m%PointList(p%nPoints)%failID    = l
         m%PointList(p%nPoints)%nAttached = 0_IntKi
         m%PointList(p%nPoints)%r         = 0.0_DbKi        ! set from the old attachment when the failure occurs
         m%PointList(p%nPoints)%rd        = 0.0_DbKi
         m%PointList(p%nPoints)%pointM    = 0.0_DbKi
         m%PointList(p%nPoints)%pointV    = 0.0_DbKi
         m%PointList(p%nPoints)%pointCa   = 0.0_DbKi
         m%PointList(p%nPoints)%pointCdA  = 0.0_DbKi
         m%PointList(p%nPoints)%pointFX   = 0.0_DbKi        ! not used
         m%PointList(p%nPoints)%pointFY   = 0.0_DbKi
         m%PointList(p%nPoints)%pointFZ   = 0.0_DbKi
      END DO

      ALLOCATE(other%FailStatus(p%nFails), STAT = ErrStat2); if(AllocateFailed("FailStatus")) return
      other%FailStatus = 0_IntKi                            ! no line failure has occurred
      !------------------------------------------------------------------------------------
      !                               prepare state vector etc.
      !------------------------------------------------------------------------------------

      ! the number of states is Nx (this includes the points for potential line failures, so Nxtra is the same)
      m%Nx = Nx
      m%Nxtra = m%Nx
      
      IF (wordy > 0) print *, "allocating state vectors to size ", m%Nxtra

      ! allocate state vector and temporary state vectors based on size just calculated
      ALLOCATE ( x%states(m%Nxtra), m%xTemp%states(m%Nxtra), m%xdTemp%states(m%Nxtra), STAT = ErrStat2 )

      x%states        = 0.0_DbKi
      m%xTemp%states  = 0.0_DbKi
      m%xdTemp%states = 0.0_DbKi

      ! Allocate kSum if using RK4 method. Not needed for RK2 becasue slopes not summed
      IF (p%tScheme == 1_Intki) THEN 
         ALLOCATE (m%kSum%states(m%Nxtra), STAT = ErrStat2)
         m%kSum%states = 0.0_DbKi
      END IF

      IF ( ErrStat2 /= ErrID_None ) THEN
         ErrMsg  = ' Error allocating state vectors.'
         !CALL CleanUp()
         RETURN
      END IF


      ! ================================ initialize system ================================
      ! This will also set the initial positions of any dependent (child) objects

      ! call ground body to update all the fixed things...
      m%GroundBody%r6(4:6) = 0.0_DbKi
      CALL Body_SetDependentKin(m%GroundBody, 0.0_DbKi, m)

    ! m%GroundBody%OrMat = EulerConstruct( m%GroundBody%r6(4:6) ) ! make sure it's OrMat is set up  <<< need to check this approach
      
   !   ! first set/update the kinematics of all the fixed things (>>>> eventually do this by using a ground body <<<<)
   !   ! only doing points so far
   !   DO J = 1,p%nPoints 
   !      if (m%PointList(J)%typeNum == 1) then
   !         ! set the attached line endpoint positions:
   !         CALL Point_SetKinematics(m%PointList(J), m%PointList(J)%r, (/0.0_DbKi,0.0_DbKi,0.0_DbKi/), 0.0_DbKi, m%LineList) 
   !      end if
   !   END DO 
      
      
      ! Initialize coupled objects based on passed kinematics
      ! (set up initial condition of each coupled object based on values specified by glue code) 
      ! Also create i/o meshes       
      
      ! Ports are numbered without gaps: every port up to the highest one in the file needs at least one coupled object
      if (.not. p%FarmMode .and. p%nTurbines > 1) then
         DO iTurb = 1,p%nTurbines
            if (p%nCpldBodies(iTurb) + p%nCpldRods(iTurb) + p%nCpldPoints(iTurb) == 0) then
               ErrMsg2 = ' No object is attached to Port'//trim(Num2LStr(iTurb))//', but the input file uses Port'// &
                         trim(Num2LStr(p%nTurbines))//'. Ports must be numbered from 1 without gaps ("Coupled" and "Vessel" objects are on port 1).'
               CALL CheckError(ErrID_Fatal, ErrMsg2)
               RETURN
            end if
         END DO
      end if

      ALLOCATE ( u%CoupledKinematics(p%nTurbines), STAT = ErrStat2 )
      IF ( ErrStat2 /= ErrID_None ) THEN
         ErrMsg2 = ' Error allocating CoupledKinematics input array.'
        CALL CheckError(ErrID_Fatal, ErrMsg2)
        RETURN
      END IF
      ALLOCATE ( y%CoupledLoads(p%nTurbines), STAT = ErrStat2 )
      IF ( ErrStat2 /= ErrID_None ) THEN
         ErrMsg2 = ' Error allocating CoupledLoads output array.'
        CALL CheckError(ErrID_Fatal, ErrMsg2)
        RETURN
      END IF
      
      ! Go through each turbine and set up its mesh and initial positions of coupled objects
      DO iTurb = 1,p%nTurbines

         ! calculate rotation matrix OrMat for the initial orientation provided for this turbine
         ! CALL SmllRotTrans('PtfmInit', InitInp%PtfmInit(4,iTurb),InitInp%PtfmInit(5,iTurb),InitInp%PtfmInit(6,iTurb), OrMat, '', ErrStat2, ErrMsg2)
         ! CALL CheckError( ErrStat2, ErrMsg2 )
         ! IF (ErrStat >= AbortErrLev) RETURN
         ! (a glue code that does not know the number of ports may pass fewer poses than there are ports: the others start at their reference position)
         PtfmInit6 = 0.0_ReKi
         if (iTurb <= size(InitInp%PtfmInit, 2)) PtfmInit6 = InitInp%PtfmInit(:,iTurb)
         OrMat = EulerConstructZYX((/PtfmInit6(4),PtfmInit6(5),PtfmInit6(6)/))

         ! count number of coupling nodes needed for the mesh of this turbine
         K = p%nCpldBodies(iTurb) + p%nCpldRods(iTurb) + p%nCpldPoints(iTurb)

         ! Optional initial-motion mesh: the structure the coupled objects attach to may not move as one rigid platform
         ! (e.g., several RigidDyn bodies). Map that mesh onto the coupled objects' reference points with the standard
         ! mesh mapping, so each object gets its own initial displacement and orientation. There is one such mesh per
         ! port (coupling mesh); a port without one uses PtfmInit. It is not used in FAST.Farm farm-level mode.
         UseInitMotion = .false.
         if (.not. p%FarmMode .and. K > 0 .and. allocated(InitInp%CplInitMotion)) then
            if (iTurb <= size(InitInp%CplInitMotion)) UseInitMotion = InitInp%CplInitMotion(iTurb)%Committed
         end if
         if (UseInitMotion) then
            CALL MeshCreate(BlankMesh=InitMotion, IOS=COMPONENT_INPUT, Nnodes=K, &
                            TranslationDisp=.TRUE., Orientation=.TRUE., ErrStat=ErrStat2, ErrMess=ErrMsg2)
            CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
            J = 0
            DO l = 1,p%nCpldBodies(iTurb)
               J = J + 1
               CALL MeshPositionNode(InitMotion, J, REAL(m%BodyList(m%CpldBodyIs(l,iTurb))%r6(1:3),ReKi), ErrStat2, ErrMsg2)
               CALL MeshConstructElement(InitMotion, ELEMENT_POINT, ErrStat2, ErrMsg2, J)
            END DO
            DO l = 1,p%nCpldRods(iTurb)
               J = J + 1
               CALL MeshPositionNode(InitMotion, J, REAL(m%RodList(m%CpldRodIs(l,iTurb))%r6(1:3),ReKi), ErrStat2, ErrMsg2)
               CALL MeshConstructElement(InitMotion, ELEMENT_POINT, ErrStat2, ErrMsg2, J)
            END DO
            DO l = 1,p%nCpldPoints(iTurb)
               J = J + 1
               CALL MeshPositionNode(InitMotion, J, REAL(m%PointList(m%CpldPointIs(l,iTurb))%r,ReKi), ErrStat2, ErrMsg2)
               CALL MeshConstructElement(InitMotion, ELEMENT_POINT, ErrStat2, ErrMsg2, J)
            END DO
            CALL MeshCommit(InitMotion, ErrStat2, ErrMsg2)
            CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
            CALL MeshMapCreate(InitInp%CplInitMotion(iTurb), InitMotion, InitMotionMap, ErrStat2, ErrMsg2)
            CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
            CALL Transfer_Point_to_Point(InitInp%CplInitMotion(iTurb), InitMotion, InitMotionMap, ErrStat2, ErrMsg2)
            CALL CheckError( ErrStat2, ErrMsg2 ); IF (ErrStat >= AbortErrLev) RETURN
         end if

         if (K == 0) K = 1         ! Always have at least one node (it will be a dummy node if no fairleads are attached)

         ! create input mesh for fairlead kinematics
         CALL MeshCreate(BlankMesh=u%CoupledKinematics(iTurb) , &
                       IOS= COMPONENT_INPUT, Nnodes = K, &
                       TranslationDisp=.TRUE., TranslationVel=.TRUE., &
                       Orientation=.TRUE., RotationVel=.TRUE., &
                       TranslationAcc=.TRUE., RotationAcc= .TRUE., &
                       ErrStat=ErrStat2, ErrMess=ErrMsg2)

         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN
      
         ! Note: in MoorDyn-F v2, the points in the mesh correspond in order to
         ! all the coupled bodies, then rods, then points. The below code makes
         ! sure all coupled objects have been offset correctly by the PtfmInit
         ! values (initial platform pose), including if using FAST.Farm.
         
         ! rRef and OrMatRef or the position and orientation matrix of the
         ! coupled object relative to the platform, based on the input file.
         ! They are used to set the "reference" pose of each coupled mesh
         ! entry before the initial offsets from PtfmInit are applied.
         
         J = 0 ! this is the counter through the mesh points for each turbine
         
         DO l = 1,p%nCpldBodies(iTurb)
            J = J + 1
         
            rRef = m%BodyList(m%CpldBodyIs(l,iTurb))%r6  ! set reference position as per input file
            OrMatRef = TRANSPOSE( m%BodyList(m%CpldBodyIs(l,iTurb))%OrMat )  ! reference orientation as per input file, as a DCM (global to local) like all orientations on a mesh
            CALL MeshPositionNode(u%CoupledKinematics(iTurb), J, rRef(1:3), ErrStat2, ErrMsg2, OrMatRef)

            if (UseInitMotion) then
               ! initial pose from the mapped initial-motion mesh. Its reference orientation is the identity, so
               ! its orientation is the DCM of the structure's rotation, which takes the place of OrMat below
               OrMat2 = MATMUL(OrMatRef, InitMotion%Orientation(:,:,J))
               u%CoupledKinematics(iTurb)%Orientation(:,:,J) = OrMat2
               u%CoupledKinematics(iTurb)%TranslationDisp(:,J) = InitMotion%TranslationDisp(:,J)
            else
            ! set absolute initial positions in MoorDyn
            OrMat2 = MATMUL(OrMatRef, OrMat)  ! combine the Body's relative orientation with the turbine's initial orientation (DCM of the reference orientation turned by the platform rotation; this is what the mesh mapping gives at run time)
            u%CoupledKinematics(iTurb)%Orientation(:,:,J) = OrMat2  ! set the result as the current orientation of the body

            ! calculate initial body relative position, adjusted due to initial platform translations
            u%CoupledKinematics(iTurb)%TranslationDisp(1,J) = PtfmInit6(1) + OrMat(1,1)*rRef(1) + OrMat(2,1)*rRef(2) + OrMat(3,1)*rRef(3) - rRef(1)
            u%CoupledKinematics(iTurb)%TranslationDisp(2,J) = PtfmInit6(2) + OrMat(1,2)*rRef(1) + OrMat(2,2)*rRef(2) + OrMat(3,2)*rRef(3) - rRef(2)
            u%CoupledKinematics(iTurb)%TranslationDisp(3,J) = PtfmInit6(3) + OrMat(1,3)*rRef(1) + OrMat(2,3)*rRef(2) + OrMat(3,3)*rRef(3) - rRef(3)
            end if
            m%BodyList(m%CpldBodyIs(l,iTurb))%r6(1:3) = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            m%BodyList(m%CpldBodyIs(l,iTurb))%r6(4:6) = EulerExtractZYX( OrMat2 )   ! apply rotation from PtfmInit onto input file's body orientation to get its true initial orientation (same conversion as at run time)

            CALL MeshConstructElement(u%CoupledKinematics(iTurb), ELEMENT_POINT, ErrStat2, ErrMsg2, J)      ! set node as point element
            
            ! lastly, do this to initialize any attached Rods or Points and set their positions
            CALL Body_InitializeUnfree( m%BodyList(m%CpldBodyIs(l,iTurb)), m )

         END DO 
         
         DO l = 1,p%nCpldRods(iTurb)   ! keeping this one simple for now, positioning at whatever is specified in input file <<<<< should change to glue code!
            J = J + 1
            
            rRef = m%RodList(m%CpldRodIs(l,iTurb))%r6          ! for now set reference position as per input file <<< 

            ! set absolute initial positions in MoorDyn
            OrMatRef = TRANSPOSE( m%RodList(m%CpldRodIs(l,iTurb))%OrMat )  ! reference orientation as per input file, as a DCM (global to local); its third row is the Rod axis
            CALL MeshPositionNode(u%CoupledKinematics(iTurb), J, rRef(1:3), ErrStat2, ErrMsg2, OrMatRef)  ! assign the reference position and orientation
            if (UseInitMotion) then
               ! initial pose from the mapped initial-motion mesh. Its reference orientation is the identity, so
               ! its orientation is the DCM of the structure's rotation, which takes the place of OrMat below
               OrMat2 = MATMUL(OrMatRef, InitMotion%Orientation(:,:,J))
               u%CoupledKinematics(iTurb)%Orientation(:,:,J) = OrMat2
               u%CoupledKinematics(iTurb)%TranslationDisp(:,J) = InitMotion%TranslationDisp(:,J)
            else
            OrMat2 = MATMUL(OrMatRef, OrMat)  ! combine the Rod's relative orientation with the turbine's initial orientation
            u%CoupledKinematics(iTurb)%Orientation(:,:,J) = OrMat2          ! set the result as the current orientation of the rod <<<

            ! calculate initial rod relative position, adjusted due to initial platform rotations and translations  <<< could convert to array math
            u%CoupledKinematics(iTurb)%TranslationDisp(1,J) = PtfmInit6(1) + OrMat(1,1)*rRef(1) + OrMat(2,1)*rRef(2) + OrMat(3,1)*rRef(3) - rRef(1)
            u%CoupledKinematics(iTurb)%TranslationDisp(2,J) = PtfmInit6(2) + OrMat(1,2)*rRef(1) + OrMat(2,2)*rRef(2) + OrMat(3,2)*rRef(3) - rRef(2)
            u%CoupledKinematics(iTurb)%TranslationDisp(3,J) = PtfmInit6(3) + OrMat(1,3)*rRef(1) + OrMat(2,3)*rRef(2) + OrMat(3,3)*rRef(3) - rRef(3)
            end if
            m%RodList(m%CpldRodIs(l,iTurb))%r6(1:3) = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            m%RodList(m%CpldRodIs(l,iTurb))%r6(4:6) = OrMat2(3,:)     ! apply rotation from PtfmInit onto input file's rod orientation to get its true initial orientation (the Rod axis is the third row of the DCM)

            CALL MeshConstructElement(u%CoupledKinematics(iTurb), ELEMENT_POINT, ErrStat2, ErrMsg2, J)
            
            ! lastly, do this to set the attached line endpoint positions:
            rRef = m%RodList(m%CpldRodIs(l,iTurb))%r6   ! the initial pose, including the initial platform offsets
            CALL Rod_SetKinematics(m%RodList(m%CpldRodIs(l,iTurb)), REAL(rRef,R8Ki), m%zeros6, m%zeros6, 0.0_DbKi, m)
         END DO 

         DO l = 1,p%nCpldPoints(iTurb)   ! keeping this one simple for now, positioning at whatever is specified by glue code <<<
            J = J + 1
            
            ! set reference position as per input file  <<< what about turbine positions in array?
            rRef(1:3) = m%PointList(m%CpldPointIs(l,iTurb))%r                           

            ! set absolute initial positions in MoorDyn
            CALL MeshPositionNode(u%CoupledKinematics(iTurb), J, rRef(1:3), ErrStat2, ErrMsg2)
            if (UseInitMotion) then
               ! initial displacement from the mapped initial-motion mesh
               u%CoupledKinematics(iTurb)%TranslationDisp(:,J) = InitMotion%TranslationDisp(:,J)
            else
            ! calculate initial point relative position, adjusted due to initial platform rotations and translations  <<< could convert to array math
            u%CoupledKinematics(iTurb)%TranslationDisp(1,J) = PtfmInit6(1) + OrMat(1,1)*rRef(1) + OrMat(2,1)*rRef(2) + OrMat(3,1)*rRef(3) - rRef(1)
            u%CoupledKinematics(iTurb)%TranslationDisp(2,J) = PtfmInit6(2) + OrMat(1,2)*rRef(1) + OrMat(2,2)*rRef(2) + OrMat(3,2)*rRef(3) - rRef(2)
            u%CoupledKinematics(iTurb)%TranslationDisp(3,J) = PtfmInit6(3) + OrMat(1,3)*rRef(1) + OrMat(2,3)*rRef(2) + OrMat(3,3)*rRef(3) - rRef(3)
            end if
            m%PointList(m%CpldPointIs(l,iTurb))%r = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            CALL MeshConstructElement(u%CoupledKinematics(iTurb), ELEMENT_POINT, ErrStat2, ErrMsg2, J)

            ! lastly, do this to set the attached line endpoint positions:
            rRefDub = m%PointList(m%CpldPointIs(l,iTurb))%r   ! the initial position, including the initial platform offsets
            CALL Point_SetKinematics(m%PointList(m%CpldPointIs(l,iTurb)), rRefDub, m%zeros6(1:3), m%zeros6(1:3), 0.0_DbKi, m)
         END DO

         if (UseInitMotion) then
            CALL MeshMapDestroy(InitMotionMap, ErrStat2, ErrMsg2)
            CALL MeshDestroy(InitMotion, ErrStat2, ErrMsg2)
         end if

         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN
      
         ! if no coupled objects exist for this turbine, add a single dummy element to keep I/O interp/extrap routines happy
         if (J == 0) then
            rRef = 0.0_DbKi       ! position at PRP
            CALL MeshPositionNode(u%CoupledKinematics(iTurb), 1, rRef, ErrStat2, ErrMsg2)
            CALL MeshConstructElement(u%CoupledKinematics(iTurb), ELEMENT_POINT, ErrStat2, ErrMsg2, 1)
            CALL CheckError( ErrStat2, ErrMsg2 )
            IF (ErrStat >= AbortErrLev) RETURN
         end if
         
         ! set velocities/accelerations of all mesh nodes to zero
         u%CoupledKinematics(iTurb)%TranslationVel = 0.0_ReKi
         u%CoupledKinematics(iTurb)%TranslationAcc = 0.0_ReKi
         u%CoupledKinematics(iTurb)%RotationVel    = 0.0_ReKi
         u%CoupledKinematics(iTurb)%RotationAcc    = 0.0_ReKi

         CALL MeshCommit ( u%CoupledKinematics(iTurb), ErrStat2, ErrMsg )
         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN

         ! copy the input fairlead kinematics mesh to make the output mesh for fairlead loads, PtFairleadLoad
         CALL MeshCopy ( SrcMesh  = u%CoupledKinematics(iTurb),   DestMesh = y%CoupledLoads(iTurb), &
                         CtrlCode = MESH_SIBLING,  IOS = COMPONENT_OUTPUT, &
                         Force = .TRUE.,  Moment = .TRUE.,  ErrStat  = ErrStat2, ErrMess=ErrMsg2 )

         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN

      end do  ! iTurb
   
      ! >>>>>> ensure the output mesh includes all elements from u%(Farm)CoupledKinematics, OR make a separate array of output meshes for each turbine <<<<<<<<<
      

      CALL CheckError( ErrStat2, ErrMsg2 )
      IF (ErrStat >= AbortErrLev) RETURN

      
      ! ----------------------------- Arrays for active tensioning ---------------------------
      
      ! size active tensioning inputs arrays based on highest channel number read from input file for now <<<<<<<
      
      ! find the highest channel number
      N = 0
      DO I = 1, p%NLines
         IF ( m%LineList(I)%CtrlChan > N ) then
            N = m%LineList(I)%CtrlChan       
         END IF
      END DO   
      
      ! note: it would be nice to just have input arrays of the number of control channels used, rather than from 1 up to N (the highest CtrlChan)
      
      ! allocate the input arrays (if any requested)
      if (N > 0) then
         call AllocAry( u%DeltaL, N, 'u%DeltaL', ErrStat2, ErrMsg2 )
            call CheckError( ErrStat2, ErrMsg2 )
            if (ErrStat >= AbortErrLev) return
            u%DeltaL =  0.0_ReKi
         call AllocAry( u%DeltaLdot, N, 'u%DeltaLdot', ErrStat2, ErrMsg2 )
            call CheckError( ErrStat2, ErrMsg2 )
            if (ErrStat >= AbortErrLev) return
            u%DeltaLdot =  0.0_ReKi
         call AllocAry( InitOut%CableCChanRqst, N, 'CableCChanRqst', ErrStat2, ErrMsg2 )
            call CheckError( ErrStat2, ErrMsg2 )
            if (ErrStat >= AbortErrLev) return
         InitOut%CableCChanRqst = .FALSE.    ! Initialize to false
         do J=1,p%NLines
            if (m%LineList(J)%CtrlChan > 0)  InitOut%CableCChanRqst(m%LineList(J)%CtrlChan) = .TRUE.  ! set the flag of the corresponding channel to true
         enddo
      endif
      
      
      ! >>> set up wave stuff here??? <<<
      
      
      m%WaveTi = 1   ! set initial wave grid time interpolation index to 1 to start with
      
      
   !   Frmt = '(A10,'//TRIM(Int2LStr(p%NumOuts))//'(A1,A12))'
   !
   !   WRITE(p%MDUnOut,Frmt, IOSTAT=ErrStat2)  TRIM( 'Time' ), ( p%Delim, TRIM( p%OutParam(I)%Name), I=1,p%NumOuts )
   !
   !   WRITE(p%MDUnOut,Frmt)  TRIM( '(s)' ), ( p%Delim, TRIM( p%OutParam(I)%Units ), I=1,p%NumOuts )
   !
   !
   !
   !   ! Write the output parameters to the file
   !
   !   Frmt = '(F10.4,'//TRIM(Int2LStr(p%NumOuts))//'(A1,e10.4))' 
   !
   !   WRITE(p%MDUnOut,Frmt)  Time, ( p%Delim, y%WriteOutput(I), I=1,p%NumOuts )
   
      
      
      ! :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::      


      ! if any of the coupled objects need initialization steps, that should have been taken care of already <<<<
      
      
      ! initialize objects with states, writing their initial states to the master state vector (x%states)
      
      
      !TODO: apply any initial adjustment of line length from active tensioning <<<<<<<<<<<<
      ! >>> maybe this should be skipped <<<<

      
      CALL MD_InitObjectStates(p, x, m, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN



      ! --------------------------------------------------------------------
      !          open output file(s) and write header lines
      CALL MDIO_OpenOutput( MD_ProgDesc, p, m, InitOut, ErrStat2, ErrMsg2 )
         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN
      ! --------------------------------------------------------------------


      IF (wordy > 2) THEN      
         print *,"Done setup of the system (before any dynamic relaxation. State vector is as follows:"
         
         DO I = 1, m%Nx
            print *, x%states(I)
         END DO
      END IF

!      ! try writing output for troubleshooting purposes (TEMPORARY)
!      CALL MDIO_WriteOutputs(-1.0_DbKi, p, m, y, ErrStat, ErrMsg)
!      IF ( ErrStat >= AbortErrLev ) THEN
!         ErrMsg = ' Error in MDIO_WriteOutputs: '//TRIM(ErrMsg)
!         RETURN
!      END IF
!      END DO

      ! -------------------------------------------------------------------
      !        if log file, compute and write some object properties
      ! -------------------------------------------------------------------
      if (p%writeLog > 1) then
         write(p%UnLog, '(A)'  ) "Values after initialization before dynamic relaxation"
         write(p%UnLog, '(A)'  ) "  Bodies:"         
         DO l = 1,p%nBodies
            write(p%UnLog, '(A)'  )         "    Body"//trim(num2lstr(l))//":"            
            write(p%UnLog, '(A12, f12.4)')  "      mass: ", m%BodyList(l)%M(1,1)
         END DO
         
         write(p%UnLog, '(A)'  ) "  Rods:"
         DO l = 1,p%nRods
            write(p%UnLog, '(A)'  )         "    Rod"//trim(num2lstr(l))//":"  
            write(p%UnLog, '(A12, f12.4)')  "      mass: ", m%RodList(l)%M6net(1,1)
            write(p%UnLog, '(A17, A)')  "      direction: ", trim(num2lstr(m%RodList(l)%q(1)))//", "//trim(num2lstr(m%RodList(l)%q(2)))//", "//trim(num2lstr(m%RodList(l)%q(3)))
         END DO
         
         write(p%UnLog, '(A)'  ) "  Points:"
         DO l = 1,p%nFreePoints
            write(p%UnLog, '(A)'  )         "    Point"//trim(num2lstr(l))//":"  
            write(p%UnLog, '(A12, f12.4)')  "      mass: ", m%PointList(l)%M
         END DO
         
         write(p%UnLog, '(A)'  ) "  Lines:"
         DO l = 1,p%nLines
            write(p%UnLog, '(A)'  )         "    Line"//trim(num2lstr(l))//":"  
         END DO
         write(p%UnLog, '(A)') "--------- End of Model Summary --------- "//NewLine
      end if


      ! --------------------------------------------------------------------
      !           do dynamic relaxation to get ICs
      ! --------------------------------------------------------------------

      ! only do this if TMaxIC > 0
      ! keep the settings of the dynamic relaxation in the parameters, so that MD_InitStatesFromInput can repeat it
      p%dtIC      = InputFileDat%dtIC
      p%TMaxIC    = InputFileDat%TMaxIC
      p%CdScaleIC = InputFileDat%CdScaleIC
      p%threshIC  = InputFileDat%threshIC
      CALL MD_RelaxStates(u, p, x, xd, z, other, m, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN

      other%dummy = 0
      xd%dummy    = 0
      z%dummy     = 0      

      ALLOCATE(other%slipKSeg(p%nSlips), STAT = ErrStat2); if(AllocateFailed("other%slipKSeg")) return
      ALLOCATE(other%slipStatus(p%nSlips), STAT = ErrStat2); if(AllocateFailed("other%slipStatus")) return
      IF (p%nSlips > 0) other%slipKSeg   = m%SlipList(:)%kSeg
      IF (p%nSlips > 0) other%slipStatus = m%SlipList(:)%status
      
      if (InitInp%Linearize .and. ((compVIV) .OR. (compVisco) .OR. (compExtLdTs) .OR. (compAttach))) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = "Linearization cannot be used with the VIV, Viscoelastic, external load time series, or attachment events in MoorDyn"
         CALL CheckError( ErrStat2, ErrMsg2 )
      endif
      if (InitInp%Linearize .and. (p%nFails > 0)) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = "Linearization cannot be used with line failures in MoorDyn"
         CALL CheckError( ErrStat2, ErrMsg2 )
      endif
      IF (ErrStat >= AbortErrLev) RETURN

      !--------------------------------------------------
      ! initialize line visualization meshes if needed
      if (p%VisMeshes) then
         if (p%NLines > 0) then
            call VisLinesMesh_Init(p,m,y,ErrStat2,ErrMsg2); if(Failed()) return
         endif
         if (p%NRods > 0) then
            call VisRodsMesh_Init(p,m,y,ErrStat2,ErrMsg2); if(Failed()) return
         endif
      endif

      ! Initialize module variables
      call MD_InitVars(InitOut%Vars, InitInp, u, p, x, z, y, m, InitOut, InitInp%Linearize, ErrStat2, ErrMsg2); if(Failed()) return
      
      CALL WrScr('  MoorDyn initialization completed.')
      if (p%writeLog > 0) then
         write(p%UnLog, '(A)') NewLine//"MoorDyn initialization completed."//NewLine
         if (ErrStat /= ErrID_None) then
            write(p%UnLog, '(A34)') "Initalization Errors and Warnings:"
            write(p%UnLog, '(A)'  ) ErrMsg
         end if
         write(p%UnLog, '(A)') NewLine
      end if
      
      m%LastOutTime = -1.0_DbKi    ! set to nonzero to ensure that output happens at the start of simulation at t=0
      
      ! TODO: add feature for automatic water depth increase based on max anchor depth!

   CONTAINS


      LOGICAL FUNCTION AllocateFailed(arrayName)

         CHARACTER(*), INTENT(IN   )      :: arrayName     ! The array name
         
         call SetErrStat(ErrStat2, "Error allocating space for "//trim(arrayName)//" array.", ErrStat, ErrMsg, 'MD_Init') 
         AllocateFailed = ErrStat2 >= AbortErrLev
         if (AllocateFailed) call CleanUp() !<<<<<<<<<< need to fix this up
      END FUNCTION AllocateFailed
      
      
      LOGICAL FUNCTION Failed()

         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_Init') 
         Failed = ErrStat >= AbortErrLev
         if (Failed) call CleanUp()
      END FUNCTION Failed


      SUBROUTINE CheckError(ErrID,Msg)
         ! This subroutine sets the error message and level and cleans up if the error is >= AbortErrLev

            ! Passed arguments
         INTEGER(IntKi), INTENT(IN) :: ErrID       ! The error identifier (ErrStat)
         CHARACTER(*),   INTENT(INOUT) :: Msg         ! The error message (ErrMsg)

         INTEGER(IntKi)             :: ErrStat3    ! The error identifier (ErrStat)
         CHARACTER(ErrMsgLen)       :: ErrMsg3     ! The error message (ErrMsg)

         ! Set error status/message;
         IF ( ErrID /= ErrID_None ) THEN

            IF (ErrStat /= ErrID_None) ErrMsg = TRIM(ErrMsg)//NewLine   ! if there's a pre-existing warning/error, retain the message and start a new line

            ErrMsg = TRIM(ErrMsg)//RoutineName//":"//TRIM(Msg)
            ErrStat = MAX(ErrStat, ErrID)

            Msg = "" ! Reset the error message now that it has been logged into ErrMsg

            ! Clean up if we're going to return on error: close files, deallocate local arrays


            IF ( ErrStat >= AbortErrLev ) THEN                
               IF (ALLOCATED(m%CpldPointIs      ))  DEALLOCATE(m%CpldPointIs      )
               IF (ALLOCATED(m%FreePointIs      ))  DEALLOCATE(m%FreePointIs      )
               IF (ALLOCATED(m%LineStateIs1     ))  DEALLOCATE(m%LineStateIs1     )
               IF (ALLOCATED(m%LineStateIsN     ))  DEALLOCATE(m%LineStateIsN     )
               IF (ALLOCATED(m%PointStateIs1    ))  DEALLOCATE(m%PointStateIs1    )
               IF (ALLOCATED(m%PointStateIsN    ))  DEALLOCATE(m%PointStateIsN    )
               IF (ALLOCATED(x%states           ))  DEALLOCATE(x%states           )
               IF (ALLOCATED(FairTensIC         ))  DEALLOCATE(FairTensIC         )

               call CleanUp()    ! make sure to close files 
            END IF
         END IF

      END SUBROUTINE CheckError

      SUBROUTINE CleanUp()
        ! ErrStat = ErrID_Fatal  
        call MD_DestroyInputFileType( InputFileDat, ErrStat2, ErrMsg2 )    ! Ignore any error messages from this
      END SUBROUTINE

      !> If for some reason the file is truncated, it is possible to get into an infinite loop
      !! in a while looking for the next section and accidentally overstep the end of the array
      !! resulting in a segfault.  This function will trap that issue and return a section break
      !> First pass through the file: if word number iWord of a table row is the attachment "Port<N>" or "Port<N>Pinned",
      !! raise the number of ports found in the file to N
      SUBROUTINE CountPort(RowLine, iWord)
         CHARACTER(*),   INTENT(IN) :: RowLine
         INTEGER(IntKi), INTENT(IN) :: iWord
         CHARACTER(40)              :: Words(3)
         CHARACTER(25)              :: l1, n1, l2, n2, l3
         INTEGER(IntKi)             :: ios, N
         Words = ''
         READ(RowLine, *, IOSTAT=ios) Words(1:iWord)
         if (ios /= 0) return     ! a row that cannot be read is reported in the second pass
         call DecomposeString(Words(iWord), l1, n1, l2, n2, l3)
         if (l1 /= "PORT" .or. len_trim(n1) == 0) return
         READ(n1, *, IOSTAT=ios) N
         if (ios == 0) nPortsInFile = max(nPortsInFile, N)
      END SUBROUTINE CountPort

      !> Attachment "Port<N>" or "Port<N>Pinned", as split by DecomposeString into let1, num1 and let2: returns the port
      !! number N and replaces let1 by the matching coupled attachment, so that the object is then set up like a "Coupled"
      !! or "CoupledPinned" object, on coupling mesh N. Any other attachment is left alone; coupled ones are on port 1.
      SUBROUTINE GetPort(ObjName, ObjNum, PortNum)
         CHARACTER(*),   INTENT(IN   ) :: ObjName
         INTEGER(IntKi), INTENT(IN   ) :: ObjNum
         INTEGER(IntKi), INTENT(  OUT) :: PortNum
         INTEGER(IntKi)                :: ios
         PortNum = 1
         if (let1 /= "PORT") return
         ios = -1
         if (len_trim(num1) > 0) READ(num1, *, IOSTAT=ios) PortNum
         if (ios /= 0 .or. PortNum < 1 .or. PortNum > p%nTurbines) then
            PortNum = 1
            CALL SetErrStat( ErrID_Fatal, "Invalid port number in the attachment of "//ObjName//" "//trim(Num2LStr(ObjNum))//" (expected Port<N> with N from 1).", ErrStat, ErrMsg, RoutineName )
            return
         end if
         if (len_trim(let2) == 0) then
            let1 = "COUPLED"
         else if (let2 == "PINNED") then
            let1 = "COUPLEDPINNED"
         else
            CALL SetErrStat( ErrID_Fatal, "Unidentified attachment of "//ObjName//" "//trim(Num2LStr(ObjNum))//": expected Port<N> or Port<N>Pinned.", ErrStat, ErrMsg, RoutineName )
         end if
      END SUBROUTINE GetPort

      CHARACTER(1024) function NextLine(i)
         integer, intent(inout) :: i      ! Current line number corresponding to contents of NextLine
         i=i+1             ! Increment to line next line.
         if (i>FileInfo_In%NumLines) then
            NextLine="---"       ! Set as a separator so we can escape some of the while loops
         else
            NextLine=trim(FileInfo_In%Lines(i))
            ! # is comment character handled by file loading stuff earlier on (in NWTC routine ProcessComFile)
         endif
      end function NextLine

   END SUBROUTINE MD_Init
   !-----------------------------------------------------------------------------------------------------------------------
   !> Writes the initial states of all objects from their current positions: free bodies, rods and points, then the
   !! internal nodes of the lines from the quasi-static model. Moved out of MD_Init without change, so that
   !! MD_InitStatesFromInput can repeat it.
   SUBROUTINE MD_InitObjectStates(p, x, m, ErrStat, ErrMsg)
      TYPE(MD_ParameterType),       INTENT(IN   )  :: p
      TYPE(MD_ContinuousStateType), INTENT(INOUT)  :: x
      TYPE(MD_MiscVarType),         INTENT(INOUT)  :: m
      INTEGER(IntKi),               INTENT(  OUT)  :: ErrStat
      CHARACTER(*),                 INTENT(  OUT)  :: ErrMsg

      CHARACTER(*), PARAMETER                      :: RoutineName = 'MD_InitObjectStates'
      INTEGER(IntKi)                               :: l, N, I, J
      INTEGER(IntKi)                               :: ErrStat2
      CHARACTER(ErrMsgLen)                         :: ErrMsg2

      ErrStat = ErrID_None
      ErrMsg  = ''

       ! Go through free Bodys (including pinned) and write the coordinates to the state vector
      DO l = 1,p%nFreeBodies
         CALL Body_Initialize(m%BodyList(m%FreeBodyIs(l)), x%states(m%BodyStateIs1(l) : m%BodyStateIsN(l)), m)
      END DO
      
      ! Set up points, lines, and rods attached to a fixed body
      DO l = 1,p%nBodies
         IF (m%BodyList(l)%typeNum == 1) THEN
            CALL Body_InitializeUnfree(m%BodyList(l), m)
         ENDIF
      END DO
      
      ! Go through independent (including pinned) Rods and write the coordinates to the state vector
      DO l = 1,p%nFreeRods
         CALL Rod_Initialize(m%RodList(m%FreeRodIs(l)), x%states(m%RodStateIs1(l):m%RodStateIsN(l)), m)
      END DO

      ! Go through independent points (Points) and write the coordinates to the state vector and set positions of attached line ends
      DO l = 1, p%nFreePoints
         CALL Point_Initialize(m%PointList(m%FreePointIs(l)), x%states(m%PointStateIs1(l) : m%pointStateIsN(l)), m, p, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
         IF (ErrStat >= AbortErrLev) RETURN
      END DO


      ! Lastly, go through lines and initialize internal node positions using quasi-static model
      DO l = 1, p%NLines

         N = m%LineList(l)%N ! for convenience

   !      ! set end node positions and velocities from point objects
   !      m%LineList(l)%r(:,N) = m%PointList(m%LineList(l)%FairPoint)%r
   !      m%LineList(l)%r(:,0) = m%PointList(m%LineList(l)%AnchPoint)%r
   !      m%LineList(l)%rd(:,N) = (/ 0.0, 0.0, 0.0 /)  ! set anchor end velocities to zero
   !      m%LineList(l)%rd(:,0) = (/ 0.0, 0.0, 0.0 /)  ! set fairlead end velocities to zero

         ! set initial line internal node positions using quasi-static model or straight-line interpolation from anchor to fairlead
         CALL Line_Initialize( m%LineList(l), m%LineTypeList(m%LineList(l)%PropsIdNum), p,  ErrStat2, ErrMsg2)
            CALL CheckError( ErrStat2, ErrMsg2 )
            IF (ErrStat >= AbortErrLev) RETURN

         IF (p%nSlips > 0) CALL SlipSupport_InitLineShape(m, p, l)

         IF (wordy > 2) print *, "Line ", l, " with NumSegs =", N
         IF (wordy > 2) print *, "its states range from index ", m%LineStateIs1(l), " to ", m%LineStateIsN(l)

         ! assign the resulting internal node positions to the integrator initial state vector! (velocities leave at 0)
         DO I = 1, N-1
!            print *, "I=", I
            DO J = 1, 3
!               print*, J, " ... writing position state to index ", 1*(m%LineStateIs1(l) + 3*N-3 + 3*I-3 + J-1)
               x%states(m%LineStateIs1(l) + 3*N-3 + 3*I-3 + J-1 ) = m%LineList(l)%r(J,I) ! assign position
               x%states(m%LineStateIs1(l)         + 3*I-3 + J-1 ) = 0.0_DbKi ! assign velocities (of zero)
            END DO
!            print *, m%LineList(l)%r(:,I)
         END DO
               
         ! if using viscoelastic model or Syrope model, initialize the internal states
         if (m%LineList(l)%ElasticMod == 2 .or. m%LineList(l)%ElasticMod == 4) then
            do I = 1,N
               x%states(m%LineStateIs1(l) + 6*N-6 + I-1) = m%LineList(l)%dl_1(I)   ! should be zero
            end do
         end if
         

      END DO    !l = 1, p%NLines

      DO l = 1, p%nSlips
         IF (m%SlipList(l)%stateIs > 0) x%states(m%SlipList(l)%stateIs) = 0.0_DbKi
      END DO

   CONTAINS
      SUBROUTINE CheckError(ErrID, Msg)
         INTEGER(IntKi), INTENT(IN) :: ErrID
         CHARACTER(*),   INTENT(IN) :: Msg
         CALL SetErrStat(ErrID, Msg, ErrStat, ErrMsg, RoutineName)
      END SUBROUTINE CheckError
   END SUBROUTINE MD_InitObjectStates
   !-----------------------------------------------------------------------------------------------------------------------
   !> Dynamic relaxation of the states to their initial conditions, with the coupled objects held where the inputs u place
   !! them. Moved out of MD_Init without change (the settings now come from p), so that MD_InitStatesFromInput can repeat it.
   SUBROUTINE MD_RelaxStates(u, p, x, xd, z, other, m, ErrStat, ErrMsg)
      TYPE(MD_InputType),           INTENT(INOUT)  :: u        ! INTENT(INOUT) only because its meshes are copied
      TYPE(MD_ParameterType),       INTENT(IN   )  :: p
      TYPE(MD_ContinuousStateType), INTENT(INOUT)  :: x
      TYPE(MD_DiscreteStateType),   INTENT(IN   )  :: xd
      TYPE(MD_ConstraintStateType), INTENT(IN   )  :: z
      TYPE(MD_OtherStateType),      INTENT(IN   )  :: other
      TYPE(MD_MiscVarType),         INTENT(INOUT)  :: m
      INTEGER(IntKi),               INTENT(  OUT)  :: ErrStat
      CHARACTER(*),                 INTENT(  OUT)  :: ErrMsg

      CHARACTER(*), PARAMETER                      :: RoutineName = 'MD_RelaxStates'
      INTEGER(IntKi)                               :: l, I, J, K
      INTEGER(IntKi)                               :: Converged      ! flag indicating whether the dynamic relaxation has converged
      REAL(DbKi), ALLOCATABLE                      :: FairTensIC(:,:)! latest fairlead tensions of each line
      REAL(DbKi)                                   :: t              ! time of the relaxation
      REAL(DbKi)                                   :: dtIC           ! convergence check time step
      REAL(DbKi)                                   :: dtM            ! actual mooring dynamics time step
      INTEGER(IntKi)                               :: NdtM           ! number of time steps to integrate through
      TYPE(MD_InputType)                           :: u_array(1)     ! a size-one array of inputs for the time integrator
      REAL(DbKi)                                   :: t_array(1)     ! its time
      TYPE(MD_InputType)                           :: u_interp       ! interpolated inputs for each mooring time step
      CHARACTER(MaxWrScrLen)                       :: Message
      INTEGER(IntKi)                               :: ErrStat2
      CHARACTER(ErrMsgLen)                         :: ErrMsg2

      ErrStat = ErrID_None
      ErrMsg  = ''
      dtIC    = p%dtIC

      if (p%TMaxIC > 0.0_DbKi) then

         CALL WrScr("   Finalizing initial conditions using dynamic relaxation."//NewLine)  ! newline because next line writes over itself
         if (p%writeLog > 0) then
            write(p%UnLog,'(A)') "Finalizing initial conditions using dynamic relaxation."//NewLine
         end if

         ! boost drag coefficient of each line type  <<<<<<<< does this actually do anything or do lines hold these coefficients???
         m%IC_gen = .True. ! turn on IC_gen flag. getWaterKin uses this to hold the water still
                           ! during IC gen when wave-kinematic ramping is active

         DO I = 1, p%nLines
            m%LineList(I)%Cdn = m%LineList(I)%Cdn * p%CdScaleIC
            m%LineList(I)%Cdt = m%LineList(I)%Cdt * p%CdScaleIC 
         END DO

         DO I = 1, p%nBodies
            m%BodyList(I)%bodyCdA = m%BodyList(I)%bodyCdA * p%CdScaleIC 
         END Do

         DO I =1, p%nRods
            m%RodList(I)%Cdn = m%RodList(I)%Cdn * p%CdScaleIC
            m%RodList(I)%Cdt = m%RodList(I)%Cdt * p%CdScaleIC
            m%RodList(I)%CdEnd = m%RodList(I)%CdEnd * p%CdScaleIC
         END Do

         DO I = 1, p%nPoints
            m%PointList(I)%pointCdA = m%PointList(I)%pointCdA * p%CdScaleIC
         END DO

         ! allocate array holding 10 latest fairlead tensions
         ALLOCATE ( FairTensIC(p%nLines, 10), STAT = ErrStat2 )
         IF ( ErrStat2 /= ErrID_None ) THEN
            CALL CheckError( ErrID_Fatal, ErrMsg2 )
            RETURN
         END IF

         ! initialize fairlead tension memory at changing values so things start unconverged
         DO J = 1,p%nLines
            DO I = 1, 10
               FairTensIC(J,I) = I
            END DO
         END DO

         ! dtIC set to fraction of input so convergence is over dtIC
         dtIC = dtIC / 10

         ! round dt to integer number of time steps  
         NdtM = ceiling(dtIC/p%dtM0)            ! get number of mooring time steps to do based on desired time step size
         dtM = dtIC/real(NdtM, DbKi)            ! adjust desired time step to satisfy dt with an integer number of time steps

         t = 0.0_DbKi     ! start time at zero

         ! because TimeStep wants an array...
         call MD_CopyInput( u, u_array(1), MESH_NEWCOPY, ErrStat2, ErrMsg2 )  ! make a size=1 array of inputs (since MD_RK2 and MD_RK4 expects an array to InterpExtrap)
         call MD_CopyInput( u,  u_interp, MESH_NEWCOPY, ErrStat2, ErrMsg2 )  ! also make an inputs object to interpExtrap to
         t_array(1) = t                                                       ! fill in the times "array" for u_array

         DO I = 1, ceiling(p%TMaxIC/dtIC)   ! loop through IC gen time steps, up to maximum


            !loop through line integration time steps
            DO J = 1, NdtM                                 ! for (double ts=t; ts<=t+ICdt-dts; ts+=dts)

               Call MD_Step(t, dtM, u_interp, u_array, t_array, p, x, xd, z, other, m, ErrStat2, ErrMsg2) ; if(Failed()) return
                              
               ! check for NaNs - is this a good place/way to do it?
               DO K = 1, m%Nx
                  IF (Is_NaN(x%states(K))) THEN
                     ErrStat = ErrID_Fatal
                     ErrMsg = ' NaN state detected.'
                     EXIT
                  END IF
               END DO
               
               IF (ErrStat == ErrID_Fatal) THEN
                  CALL WrScr("NaN detected at time "//TRIM(Num2LStr(t))//" during MoorDyn's dynamic relaxation process.")
                  if (p%writeLog > 0) then
                     write(p%UnLog,'(A)') "NaN detected at time "//TRIM(Num2LStr(t))//" during MoorDyn's dynamic relaxation process."//NewLine
                  end if
         
                  IF (wordy > 1) THEN
                     print *, "Here is the state vector: "
                     print *, x%states
                  END IF
                  EXIT
               END IF

            END DO  ! J  time steps

         !   ! integrate the EOMs one DTIC s time step
         !   CALL TimeStep ( t, dtIC, u_array, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg )
         !      CALL CheckError( ErrStat2, ErrMsg2 )
         !      IF (ErrStat >= AbortErrLev) RETURN

            ! store new fairlead tension (and previous fairlead tensions for comparison)
            DO l = 1, p%nLines
            
               DO K=0,8   ! we want to count down from 10 to 2 .
                  FairTensIC(l, 10-K) = FairTensIC(l, 9-K)   ! this pushes stored values up in the array
               END DO
                  
               ! now store latest value of each line's fairlead (end B) tension   
               FairTensIC(l,1) = TwoNorm(m%LineList(l)%Fnet(:, m%LineList(l)%N))
            END DO


            ! provide status message
            IF (p%disableOutTime == 0) THEN ! option to turn this off if users want (helpful for matlab)
               ! bjj: putting this in a string so we get blanks to cover up previous values (if current string is shorter than previous one)
               Message = '   t='//trim(Num2LStr(t))//'  FairTen 1: '//trim(Num2LStr(FairTensIC(1,1)))// &
                              ', '//trim(Num2LStr(FairTensIC(1,2)))//', '//trim(Num2LStr(FairTensIC(1,3))) 
               CALL WrOver( Message )
            ENDIF

            ! check for convergence (compare current tension at each fairlead with previous 9 values)
            IF (I > 9) THEN
               
               Converged = 1
               
               ! check for non-convergence
               
               DO l = 1, p%nLines   
                  DO K = 2,10
                     IF ( abs( FairTensIC(l,1)/FairTensIC(l,K) - 1.0 ) > p%threshIC ) THEN
                        Converged = 0
                        EXIT
                     END IF
                  END DO
                  
                  IF (Converged == 0) EXIT   ! make sure we exit this loop too
               END DO

               IF (Converged == 1)  THEN  ! if we made it with all cases satisfying the threshold
                  CALL WrScr('   Fairlead tensions converged to '//trim(Num2LStr(100.0*p%threshIC))//'% after '//trim(Num2LStr(t))//' seconds.')
                  if (p%writeLog > 0) then
                     write(p%UnLog,'(A)') ''
                     write(p%UnLog,'(A)') '   Fairlead tensions converged to '//trim(Num2LStr(100.0*p%threshIC))//'% after '//trim(Num2LStr(t))//' seconds.'//NewLine
                  end if
                  DO l = 1, p%nLines 
                      CALL WrScr('   Fairlead tension: '//trim(Num2LStr(FairTensIC(l,1))))
                      CALL WrScr('   Fairlead forces: '//trim(Num2LStr(m%LineList(l)%Fnet(1, m%LineList(l)%N)))//', '//trim(Num2LStr(m%LineList(l)%Fnet(2, m%LineList(l)%N)))//', '//trim(Num2LStr(m%LineList(l)%Fnet(3, m%LineList(l)%N))))
                      if (p%writeLog > 0) then
                        write(p%UnLog,'(A)') '   Fairlead tension: '//trim(Num2LStr(FairTensIC(l,1)))
                        write(p%UnLog,'(A)') '   Fairlead forces: '//trim(Num2LStr(m%LineList(l)%Fnet(1, m%LineList(l)%N)))//', '//trim(Num2LStr(m%LineList(l)%Fnet(2, m%LineList(l)%N)))//', '//trim(Num2LStr(m%LineList(l)%Fnet(3, m%LineList(l)%N)))
                      end if
                  ENDDO
                  EXIT  ! break out of the time stepping loop
               END IF
            END IF

            IF (I == ceiling(p%TMaxIC/dtIC) ) THEN
               CALL WrScr('') ! serves as line break from write over command in previous printed line
               CALL WrScr('   Fairlead tensions did not converge within TMaxIC='//trim(Num2LStr(p%TMaxIC))//' seconds.')
               if (p%writeLog > 0) then
                  write(p%UnLog,'(A)') ''
                  write(p%UnLog,'(A)') '   Fairlead tensions did not converge within TMaxIC='//trim(Num2LStr(p%TMaxIC))//' seconds.'
               end if

               !ErrStat = ErrID_Warn
               !ErrMsg = '  MD_Init: ran dynamic convergence to TMaxIC without convergence'
            END IF

         END DO ! I ... looping through time steps



         CALL MD_DestroyInput( u_array(1), ErrStat2, ErrMsg2 )

         ! Unboost drag coefficient of each line type   <<<
         m%IC_gen = .False. ! turn off IC_gen flag
         DO I = 1, p%nSlips
            IF (m%SlipList(I)%stateIs > 0) x%states(m%SlipList(I)%stateIs) = 0.0_DbKi
         END DO
         DO I = 1, p%nLines
            m%LineList(I)%Cdn = m%LineList(I)%Cdn / p%CdScaleIC
            m%LineList(I)%Cdt = m%LineList(I)%Cdt / p%CdScaleIC 
         END DO

         DO I = 1, p%nBodies
            m%BodyList(I)%bodyCdA = m%BodyList(I)%bodyCdA / p%CdScaleIC 
         END Do

         DO I =1, p%nRods
            m%RodList(I)%Cdn = m%RodList(I)%Cdn / p%CdScaleIC
            m%RodList(I)%Cdt = m%RodList(I)%Cdt / p%CdScaleIC
            m%RodList(I)%CdEnd = m%RodList(I)%CdEnd / p%CdScaleIC
         END Do

         DO I = 1, p%nPoints
            m%PointList(I)%pointCdA = m%PointList(I)%pointCdA / p%CdScaleIC
         END DO

      end if ! p%TMaxIC > 0

      CALL MD_DestroyInput( u_interp, ErrStat2, ErrMsg2 )

   CONTAINS
      LOGICAL FUNCTION Failed()
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         Failed = ErrStat >= AbortErrLev
      END FUNCTION Failed
      SUBROUTINE CheckError(ErrID, Msg)
         INTEGER(IntKi), INTENT(IN) :: ErrID
         CHARACTER(*),   INTENT(IN) :: Msg
         CALL SetErrStat(ErrID, Msg, ErrStat, ErrMsg, RoutineName)
      END SUBROUTINE CheckError
   END SUBROUTINE MD_RelaxStates
   !-----------------------------------------------------------------------------------------------------------------------
   !> Sets the states from the motion on the coupling inputs. MD_Init places the coupled objects from the initial platform
   !! pose (or initial-motion mesh) it is given and relaxes the lines to that. This routine repeats those steps from the
   !! positions and orientations on u%CoupledKinematics, for a glue code that knows the initial motion of the coupling
   !! points only after all modules are initialized. Velocities and accelerations on the inputs are not used: as in
   !! MD_Init, the system starts at rest. It does nothing when the coupled objects are already where the inputs place
   !! them, unless Force is set. Every port (coupling mesh) is covered; FAST.Farm array mode is not.
   SUBROUTINE MD_InitStatesFromInput(u, p, x, xd, z, other, m, Force, Changed, ErrStat, ErrMsg)
      TYPE(MD_InputType),           INTENT(INOUT)  :: u        ! INTENT(INOUT) only because its meshes are copied
      TYPE(MD_ParameterType),       INTENT(IN   )  :: p
      TYPE(MD_ContinuousStateType), INTENT(INOUT)  :: x
      TYPE(MD_DiscreteStateType),   INTENT(IN   )  :: xd
      TYPE(MD_ConstraintStateType), INTENT(IN   )  :: z
      TYPE(MD_OtherStateType),      INTENT(INOUT)  :: other
      TYPE(MD_MiscVarType),         INTENT(INOUT)  :: m
      LOGICAL,                      INTENT(IN   )  :: Force    !< set the states even if the coupled objects are already in place
      LOGICAL,                      INTENT(  OUT)  :: Changed  !< whether the states were set
      INTEGER(IntKi),               INTENT(  OUT)  :: ErrStat
      CHARACTER(*),                 INTENT(  OUT)  :: ErrMsg

      CHARACTER(*), PARAMETER                      :: RoutineName = 'MD_InitStatesFromInput'
      REAL(DbKi), PARAMETER                        :: Tol = 1.0E-6_DbKi  ! (m, rad, -) far below what the relaxation resolves
      INTEGER(IntKi)                               :: iTurb
      TYPE(MD_InputType)                           :: u0       ! the inputs with zero velocities and accelerations
      REAL(DbKi)                                   :: r(3), ang(3), q(3)
      REAL(DbKi)                                   :: r6(6)
      INTEGER(IntKi)                               :: l, J, iPass
      INTEGER(IntKi)                               :: ErrStat2
      CHARACTER(ErrMsgLen)                         :: ErrMsg2

      ErrStat = ErrID_None
      ErrMsg  = ''
      Changed = .false.
      if (p%FarmMode) return
      if (.not. allocated(u%CoupledKinematics)) return

      ! first pass: see whether any coupled object is away from where the inputs place it.
      ! second pass (only if so, or if forced): place the coupled objects, as MD_Init does.
      do iPass = 1, 2
         do iTurb = 1, p%nTurbines
            J = 0
            do l = 1, p%nCpldBodies(iTurb)
               J = J + 1
               r   = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
               ang = EulerExtractZYX( u%CoupledKinematics(iTurb)%Orientation(:,:,J) )
               if (iPass == 1) then
                  if (any(abs(m%BodyList(m%CpldBodyIs(l,iTurb))%r6(1:3) - r) > Tol)) Changed = .true.
                  if (m%BodyList(m%CpldBodyIs(l,iTurb))%typeNum /= 2) then   ! a pinned body keeps its own rotation
                     if (any(abs(m%BodyList(m%CpldBodyIs(l,iTurb))%r6(4:6) - ang) > Tol)) Changed = .true.
                  end if
               else
                  m%BodyList(m%CpldBodyIs(l,iTurb))%r6(1:3) = r
                  m%BodyList(m%CpldBodyIs(l,iTurb))%r6(4:6) = ang
                  CALL Body_InitializeUnfree( m%BodyList(m%CpldBodyIs(l,iTurb)), m )
               end if
            end do
            do l = 1, p%nCpldRods(iTurb)
               J = J + 1
               r = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
               q = u%CoupledKinematics(iTurb)%Orientation(3,:,J)   ! the rod axis is the third row of the DCM on the mesh
               if (iPass == 1) then
                  if (any(abs(m%RodList(m%CpldRodIs(l,iTurb))%r6(1:3) - r) > Tol)) Changed = .true.
                  if (m%RodList(m%CpldRodIs(l,iTurb))%typeNum == -2) then   ! a pinned rod keeps its own direction
                     if (any(abs(m%RodList(m%CpldRodIs(l,iTurb))%r6(4:6) - q) > Tol)) Changed = .true.
                  end if
               else
                  r6(1:3) = r
                  r6(4:6) = q
                  m%RodList(m%CpldRodIs(l,iTurb))%r6 = r6
                  CALL Rod_SetKinematics(m%RodList(m%CpldRodIs(l,iTurb)), r6, m%zeros6, m%zeros6, 0.0_DbKi, m)
               end if
            end do
            do l = 1, p%nCpldPoints(iTurb)
               J = J + 1
               r = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
               if (iPass == 1) then
                  if (any(abs(m%PointList(m%CpldPointIs(l,iTurb))%r - r) > Tol)) Changed = .true.
               else
                  m%PointList(m%CpldPointIs(l,iTurb))%r = r
                  CALL Point_SetKinematics(m%PointList(m%CpldPointIs(l,iTurb)), r, m%zeros6(1:3), m%zeros6(1:3), 0.0_DbKi, m)
               end if
            end do
         end do
         if (iPass == 1) then
            if (Force) Changed = .true.
            if (.not. Changed) return
         end if
      end do

      ! the states of all objects from these positions, then the relaxation with the coupled objects held at rest there
      CALL MD_InitObjectStates(p, x, m, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName); if (ErrStat >= AbortErrLev) return
      CALL MD_CopyInput(u, u0, MESH_NEWCOPY, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName); if (ErrStat >= AbortErrLev) return
      do iTurb = 1, p%nTurbines
         u0%CoupledKinematics(iTurb)%TranslationVel = 0.0_ReKi
         u0%CoupledKinematics(iTurb)%TranslationAcc = 0.0_ReKi
         u0%CoupledKinematics(iTurb)%RotationVel    = 0.0_ReKi
         u0%CoupledKinematics(iTurb)%RotationAcc    = 0.0_ReKi
      end do
      CALL MD_RelaxStates(u0, p, x, xd, z, other, m, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL MD_DestroyInput(u0, ErrStat2, ErrMsg2)
      IF (p%nSlips > 0) other%slipKSeg   = m%SlipList(:)%kSeg
      IF (p%nSlips > 0) other%slipStatus = m%SlipList(:)%status
   END SUBROUTINE MD_InitStatesFromInput
   !----------------------------------------------------------------------------------------======

   !-----------------------------------------------------------------------------------------------------------------------   
   !> This routine initializes module variables for use by the solver and linearization.
   subroutine MD_InitVars(Vars, InitInp, u, p, x, z, y, m, InitOut, Linearize, ErrStat, ErrMsg)
      type(ModVarsType),               intent(out)    :: Vars        !< Module variables
      type(MD_InitInputType),          intent(in)     :: InitInp     !< Initialization input
      type(MD_InputType),              intent(inout)  :: u           !< An initial guess for the input; input mesh must be defined
      type(MD_ParameterType),          intent(inout)  :: p           !< Parameters
      type(MD_ContinuousStateType),    intent(inout)  :: x           !< Continuous state
      type(MD_ConstraintStateType),    intent(inout)  :: z           !< Constraint state
      type(MD_OutputType),             intent(inout)  :: y           !< Initial system outputs (outputs are not calculated;
      type(MD_MiscVarType),            intent(inout)  :: m           !< Misc variables for optimization (not copied in glue code)
      type(MD_InitOutputType),         intent(inout)  :: InitOut     !< Output for initialization routine
      logical,                         intent(in)     :: Linearize   !< Flag to initialize linearization variables
      integer(IntKi),                  intent(out)    :: ErrStat     !< Error status of the operation
      character(*),                    intent(out)    :: ErrMsg      !< Error message if ErrStat /= ErrID_None

      character(*), parameter    :: RoutineName = 'MD_InitVars'
      integer(IntKi)             :: ErrStat2                     ! Temporary Error status
      character(ErrMsgLen)       :: ErrMsg2                      ! Temporary Error message
      integer(IntKi)             :: i, j, l, N
      real(R8Ki)                 :: Perturb
      real(R8Ki)                 :: dl_slack     ! how much a given line segment is stretched [m] 
      real(R8Ki)                 :: dl_slack_min ! minimum change in a node position for the least-strained segment in the simulation to go slack [m]
      character(32)              :: LinStr       ! Used for constructing linearization variable names
      logical                    :: LinCtrl      ! Is the current DeltaL channel associated with a line?
      type(ModVarType)           :: VarTmp       ! Temporary variable for velocity states
      character(20), parameter   :: TransDispSuffix(*) = [' Px, m', ' Py, m', ' Pz, m']
      character(20), parameter   :: TransVelSuffix(*)  = [' Vx, m/s', ' Vy, m/s', ' Vz, m/s']
      character(20), parameter   :: AngularDispSuffix(*) = [' rot_x, rad', ' rot_y, rad', ' rot_z, rad']
      character(20), parameter   :: AngularVelSuffix(*)  = [' omega_x, rad/s', ' omega_y, rad/s', ' omega_z, rad/s']

      ErrStat = ErrID_None
      ErrMsg = ""

      !-------------------------------------------------------------------------
      ! Perturbation sizes
      !-------------------------------------------------------------------------

      ! Figure out appropriate transverse perturbation size to avoid slack segments
      dl_slack_min = 0.1_ReKi  ! start at 0.1 m
      
      do l = 1,p%nLines
         do I = 1, m%LineList(l)%N
            dl_slack = m%LineList(l)%lstr(I) - m%LineList(l)%l(I)
         
            ! store the smallest positive length margin to a segment going slack
            if (( dl_slack > 0.0_ReKi) .and. (dl_slack < dl_slack_min)) then
               dl_slack_min = dl_slack  
            end if
         end do
      end do
      
      dl_slack_min = 0.5*dl_slack_min  ! apply 0.5 safety factor

      !-------------------------------------------------------------------------
      ! Continuous State Variables
      !-------------------------------------------------------------------------

      ! NOTE: the order is different than the order of the internal states.  This is to
      !       match what the OpenFAST framework is expecting: all positions first, then all
      !       derviatives of positions (velocity terms) second.  This adds slight complexity
      !       here, but considerably simplifies post processing of the full OpenFAST results
      !       for linearization.
      !       The p%dxIdx_map2_xStateIdx array holds the index for the x%states array
      !       corresponding to the current jacobian index.

      !-----------------
      ! position states
      !-----------------
   
      ! Free bodies
      DO l = 1, p%nFreeBodies                 ! Body m%BodyList(m%FreeBodyIs(l))
         LinStr = 'Body '//Num2LStr(m%FreeBodyIs(l))

         ! If coupled pinned body
         if (m%BodyList(m%FreeBodyIs(l))%typeNum == 2) then 
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularDisp, &
                           DL=DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+3, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.02_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularDispSuffix(j), j=1,3)])
         else
            ! Add translation displacement
            call MV_AddVar(Vars%x, LinStr, FieldTransDisp, &
                           DL=DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+6, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=dl_slack_min, &
                           LinNames=[(trim(LinStr)//TransDispSuffix(j), j=1,3)])
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularDisp, &
                           DL=DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+9, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.02_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularDispSuffix(j), j=1,3)])
         end if
      end do

      ! Rods
      DO l = 1,p%nFreeRods                   ! Rod m%RodList(m%FreeRodIs(l))
         LinStr = 'Rod '//Num2LStr(m%FreeRodIs(l))

         ! If pinned rod
         if (abs(m%RodList(m%FreeRodIs(l))%typeNum) == 1) then
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularDisp, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+3, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.02_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularDispSuffix(j), j=1,3)])
         else
            ! Add translation displacement
            call MV_AddVar(Vars%x, LinStr, FieldTransDisp, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+6, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=dl_slack_min, &
                           LinNames=[(trim(LinStr)//TransDispSuffix(j), j=1,3)])
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularDisp, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+9, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.02_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularDispSuffix(j), j=1,3)])
         end if
      end do

      ! Free Points
      do l = 1, p%nFreePoints                   ! Point m%PointList(m%FreePointIs(l))
         ! corresponds to state indices: (m%PointStateIs1(l)+3:m%PointStateIs1(l)+5)
         LinStr = 'Point '//Num2LStr(m%FreePointIs(l))
         call MV_AddVar(Vars%x, LinStr, FieldTransDisp, DatLoc(MD_x_states), &
                        iAry=m%PointStateIs1(l)+3, &  ! x%state index
                        Num=3, Flags=VF_DerivOrder2, &
                        Perturb=dl_slack_min, &
                        LinNames=[(trim(LinStr)//TransDispSuffix(j), j=1,3)])
      end do

      ! Lines
      do l = 1, p%nLines                      ! Line m%LineList(l)
         ! corresponds to state indices: (m%LineStateIs1(l)+3*N-3:m%LineStateIs1(l)+6*N-7) -- NOTE: end nodes not included 
         N = m%LineList(l)%N                 ! number of segments in the line
         do i = 0, N-2
            LinStr = 'Line '//trim(num2lstr(l))//' node '//trim(num2lstr(i+1))
            call MV_AddVar(Vars%x, LinStr, FieldTransDisp, DatLoc(MD_x_states), &
                           iAry=m%LineStateIs1(l) + 3*N + 3*i - 3, & ! x%state index
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=dl_slack_min, &
                           LinNames=[(trim(LinStr)//TransDispSuffix(j), j=1,3)])
         end do         
      end do

      !-----------------
      ! velocity states
      !-----------------

      ! Free bodies
      DO l = 1, p%nFreeBodies                 ! Body m%BodyList(m%FreeBodyIs(l))
         LinStr = 'Body '//Num2LStr(m%FreeBodyIs(l))

         ! If coupled pinned body
         if (m%BodyList(m%FreeBodyIs(l))%typeNum == 2) then 
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularVel, DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+0, &   
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularVelSuffix(j), j=1,3)])
         else
            ! Add translation displacement
            call MV_AddVar(Vars%x, LinStr, FieldTransVel, DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+0, &   
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//TransVelSuffix(j), j=1,3)])
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularVel, DatLoc(MD_x_states), &
                           iAry=m%BodyStateIs1(l)+3, &   
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularVelSuffix(j), j=1,3)])
         end if
      end do

      ! Rods
      DO l = 1,p%nFreeRods                   ! Rod m%RodList(m%FreeRodIs(l))
         LinStr = 'Rod '//Num2LStr(m%FreeRodIs(l))

         ! If pinned rod
         if (abs(m%RodList(m%FreeRodIs(l))%typeNum) == 1) then
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularVel, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+0, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularVelSuffix(j), j=1,3)])
         else
            ! Add translation displacement
            call MV_AddVar(Vars%x, LinStr, FieldTransVel, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+0, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//TransVelSuffix(j), j=1,3)])
            ! Add angular displacement
            call MV_AddVar(Vars%x, LinStr, FieldAngularVel, DatLoc(MD_x_states), &
                           iAry=m%RodStateIs1(l)+3, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.02_R8Ki, &
                           LinNames=[(trim(LinStr)//AngularVelSuffix(j), j=1,3)])
         end if
      end do

      ! Free Points
      do l = 1, p%nFreePoints                   ! Point m%PointList(m%FreePointIs(l))
         ! corresponds to state indices: (m%PointStateIs1(l)+3:m%PointStateIs1(l)+5)
         LinStr = 'Point '//Num2LStr(m%FreePointIs(l))
         call MV_AddVar(Vars%x, LinStr, FieldTransVel, DatLoc(MD_x_states), &
                        iAry=m%PointStateIs1(l)+0, & 
                        Num=3, Flags=VF_DerivOrder2, &
                        Perturb=0.1_R8Ki, &
                        LinNames=[(trim(LinStr)//TransVelSuffix(j), j=1,3)])
      end do

      ! Lines
      do l = 1, p%nLines                      ! Line m%LineList(l)
         ! corresponds to state indices: (m%LineStateIs1(l)+3*N-3:m%LineStateIs1(l)+6*N-7) -- NOTE: end nodes not included 
         N = m%LineList(l)%N                 ! number of segments in the line
         do i = 0, N-2
            LinStr = 'Line '//trim(num2lstr(l))//' node '//trim(num2lstr(i+1))
            call MV_AddVar(Vars%x, LinStr, FieldTransVel, DatLoc(MD_x_states), &
                           iAry=m%LineStateIs1(l) + 3*i + 0, &
                           Num=3, Flags=VF_DerivOrder2, &
                           Perturb=0.1_R8Ki, &
                           LinNames=[(trim(LinStr)//TransVelSuffix(j), j=1,3)])
         end do         
      end do

      !-----------------
      ! first-order states
      !-----------------

      ! LuGre bristle deflection of slip supports; perturbation scaled to the pre-sliding range
      do l = 1, p%nSlips
         if (m%SlipList(l)%stateIs > 0) then
            LinStr = 'Slip '//trim(Num2LStr(l))
            call MV_AddVar(Vars%x, LinStr, FieldScalar, DatLoc(MD_x_states), &
                           iAry=m%SlipList(l)%stateIs, &
                           Num=1, Flags=VF_DerivOrder1, &
                           Perturb=0.01_R8Ki*m%SlipList(l)%stickDisp, &
                           LinNames=[trim(LinStr)//' bristle z, m'])
         end if
      end do

      !-------------------------------------------------------------------------
      ! Input variables
      !-------------------------------------------------------------------------

      allocate(Vars%u(0))

      do i = 1, p%nTurbines
         call MV_AddMeshVar(Vars%u, "CoupledKinematics", MotionFields, &
                            DatLoc(MD_u_CoupledKinematics, i), &
                            Mesh=u%CoupledKinematics(i), &
                            Perturbs=[dl_slack_min, & ! FieldTransDisp
                                     0.1_R8Ki, &     ! FieldOrientation
                                     0.1_R8Ki, &     ! FieldTransVel
                                     0.1_R8Ki, &     ! FieldAngularVel
                                     0.1_R8Ki, &     ! FieldTransAcc
                                     0.1_R8Ki])      ! FieldAngularAcc
      end do

      ! This could be stored more efficiently, but maintains order compatible with previous implementation.
      if (allocated(u%DeltaL)) then

         ! Signals may be passed in without being requested for control
         do i = 1,size(u%DeltaL) 

            ! Figure out if this DeltaL control channel is associated with a line or multiple or none and label
            LinCtrl = .FALSE.
            LinStr = '(lines: '
            do j = 1, p%NLines
               if (m%LineList(j)%CtrlChan == i) then
                  LinCtrl = .TRUE.
                  LinStr = LinStr//trim(num2lstr(i))//' '
               endif
            enddo

            if (LinCtrl) then
               LinStr = LinStr//' )'
            else
               LinStr = '(lines: none)'
            end if

            call MV_AddVar(Vars%u, "DeltaL "//trim(num2lstr(i)), FieldTransDisp, &
                           DatLoc(MD_u_DeltaL), iAry=i, &
                           Perturb=dl_slack_min, &
                           LinNames=['CtrlChan DeltaL '//trim(num2lstr(i))//', m '//trim(LinStr)])

            call MV_AddVar(Vars%u, "DeltaLdot "//trim(num2lstr(i)), FieldTransVel, &
                           DatLoc(MD_u_DeltaLdot), iAry=i, &
                           Perturb=0.2_R8Ki, &
                           LinNames=['CtrlChan DeltaLdot '//trim(num2lstr(i))//', m/s'//trim(LinStr)])
         end do
      endif

      !-------------------------------------------------------------------------
      ! Output variables
      !-------------------------------------------------------------------------

      do i = 1, p%nTurbines
         call MV_AddMeshVar(Vars%y, "LinNames_y", LoadFields, &
                           DatLoc(MD_y_CoupledLoads, i), &
                           Mesh=y%CoupledLoads(i))
      end do

      ! Write outputs
      call MV_AddVar(Vars%y, "WriteOutput", FieldScalar, DatLoc(MD_y_WriteOutput), &
                     Flags=VF_WriteOut, &
                     Num=p%numOuts,&
                     LinNames=[(WriteOutputLinName(i), i = 1, p%numOuts)])

      !-------------------------------------------------------------------------
      ! Initialize Variables and Jacobian data
      !-------------------------------------------------------------------------

      CALL MV_InitVarsJac(Vars, m%Jac, Linearize, ErrStat2, ErrMsg2); if (Failed()) return

      call MD_CopyContState(x, m%x_perturb, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call MD_CopyContState(x, m%dxdt_lin, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call MD_CopyInput(u, m%u_perturb, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return
      call MD_CopyOutput(y, m%y_lin, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return

   contains
      character(LinChanLen) function WriteOutputLinName(idx)
         integer(IntKi), intent(in) :: idx
         WriteOutputLinName = trim(InitOut%WriteOutputHdr(idx))//', '//trim(InitOut%WriteOutputUnt(idx))
      end function
      logical function Failed()
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName) 
         Failed =  ErrStat >= AbortErrLev
      end function Failed
   end subroutine

   !----------------------------------------------------------------------------------------======
   SUBROUTINE MD_UpdateStates( t, n, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg)

      REAL(DbKi)                      , INTENT(IN   ) :: t
      INTEGER(IntKi)                  , INTENT(IN   ) :: n
      TYPE(MD_InputType)              , INTENT(INOUT) :: u(:)       ! INTENT(INOUT) ! had to change this to INOUT
      REAL(DbKi)                      , INTENT(IN   ) :: t_array(:)
      TYPE(MD_ParameterType)          , INTENT(IN   ) :: p          ! INTENT(IN   )
      TYPE(MD_ContinuousStateType)    , INTENT(INOUT) :: x          ! INTENT(INOUT)
      TYPE(MD_DiscreteStateType)      , INTENT(INOUT) :: xd         ! INTENT(INOUT)
      TYPE(MD_ConstraintStateType)    , INTENT(INOUT) :: z          ! INTENT(INOUT)
      TYPE(MD_OtherStateType)         , INTENT(INOUT) :: other      ! INTENT(INOUT)
      TYPE(MD_MiscVarType)            , INTENT(INOUT) :: m          ! INTENT(INOUT)
      INTEGER(IntKi)                  , INTENT(  OUT) :: ErrStat    ! Error status of the operation
      CHARACTER(*)                    , INTENT(  OUT) :: ErrMsg     ! Error message if ErrStat /= ErrID_None

      INTEGER(IntKi)                                  :: ErrStat2   ! Error status of the operation
      CHARACTER(ErrMsgLen)                            :: ErrMsg2    ! Error message if ErrStat2 /= ErrID_None

! moved to TimeStep      TYPE(MD_InputType)                              :: u_interp   !
      INTEGER(IntKi)                                  :: nTime
  
      TYPE(MD_InputType)                                  :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step

      REAL(DbKi)                                      :: t2          ! copy of time variable that will get advanced by the integrator (not sure this is necessary<<<)
      REAL(DbKi)                                      :: dtM         ! actual mooring dynamics time step
      INTEGER(IntKi)                                  :: NdtM        ! number of time steps to integrate through with RK2
      INTEGER(IntKi)                                  :: I
      INTEGER(IntKi)                                  :: J
      INTEGER(IntKi)                                  :: l, il                     ! index
      REAL(DbKi)                                      :: tension      ! tension at line attachment to failure point
      LOGICAL                                         :: failNow      ! whether a line failure occurs in this call
      REAL(DbKi)                                      :: endState(6)  ! velocity and position of the attachment the lines are detached from (in the order of a point's states)

      nTime = size(u) ! the number of times of input data provided? <<<<<<< not used

      t2 = t

! >>> removing this section and putting it inside loop of TimeStep (to be done at every time step) <<<
!      ! create space for arrays/meshes in u_interp
!      CALL MD_CopyInput(u(1), u_interp, MESH_NEWCOPY, ErrStat2, ErrMsg2)
!         CALL CheckError( ErrStat2, ErrMsg2 )
!         IF (ErrStat >= AbortErrLev) RETURN
!
!      ! interpolate input mesh to correct time
!      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t, ErrStat2, ErrMsg2)
!         CALL CheckError( ErrStat2, ErrMsg2 )
!         IF (ErrStat >= AbortErrLev) RETURN
!
!
!      ! go through fairleads and apply motions from driver
!      DO I = 1, p%nCpldPoints
!         DO J = 1,3
!            m%PointList(m%CpldPointIs(I))%r(J)  = u_interp%PtFairleadDisplacement%Position(J,I) + u_interp%PtFairleadDisplacement%TranslationDisp(J,I)
!            m%PointList(m%CpldPointIs(I))%rd(J) = u_interp%PtFairleadDisplacement%TranslationVel(J,I)  ! is this right? <<<
!         END DO
!      END DO
!



!      ! call function that loops through mooring model time steps
!      CALL TimeStep ( t2, p%dtCoupling, u, t_array, p, x, xd, z, other, m, ErrStat2, ErrMsg2 )
!         CALL CheckError( ErrStat2, ErrMsg2 )
!         IF (ErrStat >= AbortErrLev) RETURN

         
      ! create space for arrays/meshes in u_interp   ... is it efficient to do this every time step???
      CALL MD_CopyInput(u(1), u_interp, MESH_NEWCOPY, ErrStat, ErrMsg)


      ! round dt to integer number of time steps   <<<< should this be calculated only once, up front?
      NdtM = ceiling(p%dtCoupling/p%dtM0)            ! get number of mooring time steps to do based on desired time step size
      dtM = p%dtCoupling/REAL(NdtM,DbKi)             ! adjust desired time step to satisfy dt with an integer number of time steps

      ! restart the contact search and release status from the state at t, in case the glue code has stepped back in time
      IF (p%nSlips > 0) THEN
         m%SlipList(:)%kSeg   = other%slipKSeg
         m%SlipList(:)%status = other%slipStatus
      END IF

      !loop through line integration time steps
      DO I = 1, NdtM                                 ! for (double ts=t; ts<=t+ICdt-dts; ts+=dts)

         IF (p%nSlips > 0) CALL SlipSupport_ArmRelease(m, p)

         Call MD_Step(t2, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat2, ErrMsg2) 
         IF ( ErrStat2 /= ErrID_None ) THEN
            CALL CheckError(ErrStat2, ErrMsg2)
         END IF

         IF (p%nSlips > 0) CALL SlipSupport_CommitRelease(m, p, t2)
         
         ! check for NaNs - is this a good place/way to do it?
         DO J = 1, m%Nx
            IF (Is_NaN(x%states(J))) THEN
               ErrStat = ErrID_Fatal
               ErrMsg = ' NaN state detected at time '//TRIM(Num2LStr(t2))
               IF (wordy > 1) THEN
                  print *, ". Here is the state vector: "
                  print *, x%states
               END IF
               CALL CheckError(ErrStat, ErrMsg)
               RETURN
            END IF
         END DO
         
      END DO  ! I  time steps

      IF (p%nSlips > 0) THEN
         other%slipKSeg   = m%SlipList(:)%kSeg
         other%slipStatus = m%SlipList(:)%status
      END IF

      ! destroy dxdt and x2, and u_interp
      !CALL MD_DestroyContState( dxdt, ErrStat, ErrMsg)
      !CALL MD_DestroyContState( x2, ErrStat, ErrMsg)
      CALL MD_DestroyInput(u_interp, ErrStat, ErrMsg)
      IF ( ErrStat /= ErrID_None ) THEN
         ErrMsg  = ' Error destroying dxdt or x2.'
         CALL CheckError(ErrStat, ErrMsg)
      END IF
      !   CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_UpdateStates')

      ! do we want to check failures here (at the coupling step level? Or at the dtM level?) TODO: move this to the dtM level
      ! --------------- check for line failures (detachments!) ----------------
      ! NOTE: a failure is recorded in the other states, and the line attachments in m follow from them
      !       (MD_UpdateFailures). A failure is therefore undone if MoorDyn is returned to the states of
      !       an earlier time, for example when the glue code repeats a time step.
      DO l= 1,p%nFails 

         if (m%FailList(l)%failStatus /= 0) cycle   ! this failure has already occurred or is invalid

         failNow = .false.

         if ((t >= m%FailList(l)%failTime) .AND. (m%FailList(l)%failTime .NE. 0.0)) then

            ! step 1: check for time-triggered failures

            CALL WrScr("Failure number "//trim(Num2LStr(l))//" triggered by t = "//trim(Num2LStr(t)))
            if (p%writeLog > 0) then
               write(p%UnLog,'(A)') "Failure number "//trim(Num2LStr(l))//" triggered by t = "//trim(Num2LStr(t))
            end if

            failNow = .true.

         elseif (m%FailList(l)%failTen .NE. 0.0) then

            ! step 2: check for tension-triggered failures (this will require specifying max tension things)

            DO il = 1,m%FailList(l)%nLinesToDetach ! for each line in the failure, check the tension at the attachment

               ! check line ID is right
               if (m%FailList(l)%lineIDs(il) .NE. m%LineList(m%FailList(l)%lineIDs(il))%IdNum) then
                  CALL CheckError(ErrID_Fatal, " Line ID's dont match for failure "//trim(num2lstr(m%FailList(l)%IdNum)))
               endif

               ! if fairlead else anchor

               if (m%FailList(l)%lineTops(il) == 1) then
                  tension = Line_GetNodeTen(m%LineList(m%FailList(l)%lineIDs(il)), m%LineList(m%FailList(l)%lineIDs(il))%N)
               else
                  tension = Line_GetNodeTen(m%LineList(m%FailList(l)%lineIDs(il)), 0)
               endif

               if (tension >= m%FailList(l)%failTen) then
                  CALL WrScr("Failure number "//trim(Num2LStr(l))//" triggered by line "//trim(num2lstr(m%FailList(l)%lineIDs(il)))//" tension = "//trim(Num2LStr(tension))//" at time = "//trim(Num2LStr(t)))
                  if (p%writeLog > 0) then
                     write(p%UnLog,'(A)') "Failure number "//trim(Num2LStr(l))//" triggered by line "//trim(num2lstr(m%FailList(l)%lineIDs(il)))//" tension = "//trim(Num2LStr(tension))//" at time = "//trim(Num2LStr(t))
                  end if

                  failNow = .true.
                  exit ! dont need to check the other lines becasue failure already detected
               endif

            ENDDO ! il = 1,m%FailList(l)%nLinesToDetach

         endif

         if (failNow) then

            ! record the failure in the states and move the line ends to the point created for them
            other%FailStatus(l) = 1
            CALL MD_DetachLines(m%FailList(l), m, .true., endState, ErrStat2, ErrMsg2)
            CALL CheckError(ErrStat2, ErrMsg2)
            IF (ErrStat >= AbortErrLev) RETURN

            ! start that point with the kinematics of the old attachment (this also sets the positions of the attached line ends)
            x%states(m%FailList(l)%pointStateIs1 : m%FailList(l)%pointStateIs1+5) = endState
            CALL Point_SetState(m%PointList(m%FailList(l)%pointID), endState, t, m)

         endif

      ENDDO ! l= 0,nFails

   CONTAINS

      SUBROUTINE CheckError(ErrId, Msg)
        ! This subroutine sets the error message and level and cleans up if the error is >= AbortErrLev

         INTEGER(IntKi), INTENT(IN) :: ErrID       ! The error identifier (ErrStat)
         CHARACTER(*),   INTENT(IN) :: Msg         ! The error message (ErrMsg)


         IF ( ErrID /= ErrID_None ) THEN

            IF (ErrStat /= ErrID_None) ErrMsg = TRIM(ErrMsg)//NewLine  ! keep existing error message if there is one
            ErrMsg = TRIM(ErrMsg)//' MD_UpdateStates:'//TRIM(Msg)      ! add current error message
            ErrStat = MAX(ErrStat, ErrID)

            ! if (ErrStat <= ErrID_Warn) then
            !    CALL WrScr( ErrMsg )  ! do this always or only if warning level?
            ! endif

            IF( ErrStat > ErrID_Warn ) THEN
               if (p%writeLog > 0) then
                  write(p%UnLog,'(A)') ErrMsg
               end if
       !         CALL MD_DestroyInput( u_interp, ErrStat, ErrMsg )
               RETURN
            END IF
         END IF

      END SUBROUTINE CheckError

   END SUBROUTINE MD_UpdateStates

   !----------------------------------------------------------------------------------------======
   !> Makes the line attachments in the misc vars consistent with the line-failure states.
   !!
   !! A line failure moves the ends of its lines from their attachment (a Point or a Rod end) to a
   !! free Point that was created for this purpose at initialization. Which failures have occurred is
   !! held in the other states (FailStatus). The attachment lists in m are data derived from those
   !! states and are brought up to date here, so that they follow the states when MoorDyn is returned
   !! to an earlier time (the glue code repeating a time step) or is given the states of another time.
   SUBROUTINE MD_UpdateFailures(p, other, m, ErrStat, ErrMsg)

      TYPE(MD_ParameterType)          , INTENT(IN   ) :: p          ! parameters
      TYPE(MD_OtherStateType)         , INTENT(IN   ) :: other      ! other states, with the status of each line failure
      TYPE(MD_MiscVarType)            , INTENT(INOUT) :: m          ! misc vars, with the line attachments
      INTEGER(IntKi)                  , INTENT(  OUT) :: ErrStat    ! Error status of the operation
      CHARACTER(*)                    , INTENT(  OUT) :: ErrMsg     ! Error message if ErrStat /= ErrID_None

      INTEGER(IntKi)                                  :: l          ! index of the failure
      REAL(DbKi)                                      :: endState(6) ! kinematics of the old attachment (not used here: the states already hold those of the point)
      INTEGER(IntKi)                                  :: ErrStat2
      CHARACTER(ErrMsgLen)                            :: ErrMsg2

      ErrStat = ErrID_None
      ErrMsg  = ""

      DO l = 1,p%nFails

         if (m%FailList(l)%failStatus == 2) cycle                    ! invalid failure
         if (m%FailList(l)%failStatus == other%FailStatus(l)) cycle  ! the attachments are up to date

         if (other%FailStatus(l) == 0) then
            CALL WrScr("Failure number "//trim(Num2LStr(l))//" undone: MoorDyn was returned to states from before the failure.")
         end if

         CALL MD_DetachLines(m%FailList(l), m, other%FailStatus(l) == 1, endState, ErrStat2, ErrMsg2)
         CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_UpdateFailures')
         IF (ErrStat >= AbortErrLev) RETURN

      END DO

   END SUBROUTINE MD_UpdateFailures


   !----------------------------------------------------------------------------------------======
   !> Moves the line ends of a line failure from their attachment to the free Point of that failure
   !! (detach = true) or back to their attachment (detach = false). Only the attachment lists in the
   !! misc vars are changed; the states are not touched.
   SUBROUTINE MD_DetachLines(Fail, m, detach, endState, ErrStat, ErrMsg)

      TYPE(MD_Fail)                   , INTENT(INOUT) :: Fail        ! the line failure
      TYPE(MD_MiscVarType)            , INTENT(INOUT) :: m           ! misc vars, with the line attachments
      LOGICAL                         , INTENT(IN   ) :: detach      ! true: detach the lines; false: put them back
      REAL(DbKi)                      , INTENT(  OUT) :: endState(6) ! when detaching: velocity (1:3) and position (4:6) of the old attachment, in the order of a point's states
      INTEGER(IntKi)                  , INTENT(  OUT) :: ErrStat     ! Error status of the operation
      CHARACTER(*)                    , INTENT(  OUT) :: ErrMsg      ! Error message if ErrStat /= ErrID_None

      INTEGER(IntKi)                                  :: k           ! index of the line in the failure
      INTEGER(IntKi)                                  :: top         ! which end of the line was attached
      INTEGER(IntKi)                                  :: s           ! slot of the line in the attachment list of a Point
      INTEGER(IntKi)                                  :: n           ! number of lines attached to a Point
      REAL(DbKi)                                      :: tLine       ! time held by a line
      INTEGER(IntKi)                                  :: ErrStat2
      CHARACTER(ErrMsgLen)                            :: ErrMsg2

      ErrStat  = ErrID_None
      ErrMsg   = ""
      endState = 0.0_DbKi

      if ((Fail%isRod < 0) .or. (Fail%isRod > 2) .or. (Fail%pointID < 1)) then
         CALL SetErrStat(ErrID_Fatal, "Failure "//trim(Num2LStr(Fail%IdNum))//" is not valid.", ErrStat, ErrMsg, 'MD_DetachLines')
         RETURN
      end if

      if (detach) then

         ! detach the lines from the Rod or Point, and get the kinematics of that attachment
         DO k = 1,Fail%nLinesToDetach
            if (Fail%isRod == 1) then       ! Rod end A
               CALL Rod_RemoveLine(m%RodList(Fail%attachID), Fail%lineIDs(k), top, 0, endState(4:6), endState(1:3))
            elseif (Fail%isRod == 2) then   ! Rod end B
               CALL Rod_RemoveLine(m%RodList(Fail%attachID), Fail%lineIDs(k), top, 1, endState(4:6), endState(1:3))
            else                            ! Point
               ! Save the attachment event of the line at this Point (held per slot of the attachment list, and
               ! dropped by Point_RemoveLine) so that it is restored if the failure is undone.
               ASSOCIATE (Point => m%PointList(Fail%attachID))
               Fail%AttachHasEvent(k) = .false.
               DO s = 1,Point%nAttached
                  if (Point%Attached(s) == Fail%lineIDs(k)) then
                     Fail%AttachHasEvent(k) = Point%AttachHasEvent(s)
                     Fail%AttachTime(k)     = Point%AttachTime(s)
                     Fail%AttachRampTime(k) = Point%AttachRampTime(s)
                     Fail%AttachRampFcn(k)  = Point%AttachRampFcn(s)
                     Fail%AttachRampCoef(k) = Point%AttachRampCoef(s)
                     exit
                  end if
               END DO
               CALL Point_RemoveLine(Point, Fail%lineIDs(k), top, endState(4:6), endState(1:3))
               END ASSOCIATE
            endif
         ENDDO

         ! attach the lines to the free Point of this failure
         DO k = 1,Fail%nLinesToDetach
            CALL Point_AddLine(m%PointList(Fail%pointID), Fail%lineIDs(k), Fail%lineTops(k), ErrStat2, ErrMsg2)
            CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_DetachLines')
            IF (ErrStat >= AbortErrLev) RETURN
         ENDDO

         Fail%failStatus = 1

      else

         ! take the lines off the free Point of this failure
         DO k = 1,Fail%nLinesToDetach
            CALL Point_RemoveLine(m%PointList(Fail%pointID), Fail%lineIDs(k), top, endState(4:6), endState(1:3))
         ENDDO
         endState = 0.0_DbKi

         ! Put them back on the Rod or Point, in their original place in its list, and give the line ends the
         ! kinematics of that attachment again (an attachment that does not move sets them only at initialization).
         ! The time held by the line is left as it is.
         DO k = 1,Fail%nLinesToDetach
            ASSOCIATE (Line => m%LineList(Fail%lineIDs(k)))
            tLine = Line%time
            if (Fail%isRod == 1) then       ! Rod end A
               ASSOCIATE (Rod => m%RodList(Fail%attachID))
               CALL Rod_AddLine(Rod, Fail%lineIDs(k), Fail%lineTops(k), 0, ErrStat2, ErrMsg2)
               CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_DetachLines')
               IF (ErrStat >= AbortErrLev) RETURN
               CALL SortLastAttached(Rod%AttachedA, Rod%TopA, Rod%nAttachedA)
               CALL Line_SetEndKinematics(Line, Rod%r(:,0), Rod%rd(:,0), tLine, Fail%lineTops(k))
               CALL Line_SetEndOrientation(Line, Rod%q, Fail%lineTops(k), 0)
               END ASSOCIATE
            elseif (Fail%isRod == 2) then   ! Rod end B
               ASSOCIATE (Rod => m%RodList(Fail%attachID))
               CALL Rod_AddLine(Rod, Fail%lineIDs(k), Fail%lineTops(k), 1, ErrStat2, ErrMsg2)
               CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_DetachLines')
               IF (ErrStat >= AbortErrLev) RETURN
               CALL SortLastAttached(Rod%AttachedB, Rod%TopB, Rod%nAttachedB)
               CALL Line_SetEndKinematics(Line, Rod%r(:,Rod%N), Rod%rd(:,Rod%N), tLine, Fail%lineTops(k))
               CALL Line_SetEndOrientation(Line, Rod%q, Fail%lineTops(k), 1)
               END ASSOCIATE
            else                            ! Point
               ASSOCIATE (Point => m%PointList(Fail%attachID))
               CALL Point_AddLine(Point, Fail%lineIDs(k), Fail%lineTops(k), ErrStat2, ErrMsg2)
               CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_DetachLines')
               IF (ErrStat >= AbortErrLev) RETURN
               n = Point%nAttached
               CALL SortLastAttached(Point%Attached, Point%Top, n, s)
               ! The line moved from slot n to slot s, and the lines in slots s to n-1 each moved up one slot.
               ! Move their attachment events with them and restore the one of this line.
               Point%AttachHasEvent(s+1:n) = Point%AttachHasEvent(s:n-1)
               Point%AttachTime(    s+1:n) = Point%AttachTime(    s:n-1)
               Point%AttachRampTime(s+1:n) = Point%AttachRampTime(s:n-1)
               Point%AttachRampFcn( s+1:n) = Point%AttachRampFcn( s:n-1)
               Point%AttachRampCoef(s+1:n) = Point%AttachRampCoef(s:n-1)
               Point%AttachHasEvent(s) = Fail%AttachHasEvent(k)
               Point%AttachTime(    s) = Fail%AttachTime(k)
               Point%AttachRampTime(s) = Fail%AttachRampTime(k)
               Point%AttachRampFcn( s) = Fail%AttachRampFcn(k)
               Point%AttachRampCoef(s) = Fail%AttachRampCoef(k)
               CALL Line_SetEndKinematics(Line, Point%r, Point%rd, tLine, Fail%lineTops(k))
               END ASSOCIATE
            endif
            END ASSOCIATE
         ENDDO

         Fail%failStatus = 0

      end if

   CONTAINS

      !> Moves the last entry of an attachment list forward to keep the list ordered by line number
      !! (and then by line end), which is the order in which lines are attached at initialization.
      !! The entries from the new position of that entry onward each move one place back.
      SUBROUTINE SortLastAttached(Attached, Top, nAttached, iNew)
         INTEGER(IntKi), INTENT(INOUT) :: Attached(:)   ! lines attached
         INTEGER(IntKi), INTENT(INOUT) :: Top(:)        ! which end of each line is attached
         INTEGER(IntKi), INTENT(IN   ) :: nAttached     ! number of lines attached
         INTEGER(IntKi), OPTIONAL, INTENT(  OUT) :: iNew ! new position of the last entry
         INTEGER(IntKi)                :: i, iTmp

         i = nAttached
         DO WHILE (i > 1)
            if (Attached(i-1) < Attached(i)) exit
            if ((Attached(i-1) == Attached(i)) .and. (Top(i-1) <= Top(i))) exit
            iTmp = Attached(i-1);  Attached(i-1) = Attached(i);  Attached(i) = iTmp
            iTmp = Top(i-1);       Top(i-1)      = Top(i);       Top(i)      = iTmp
            i = i - 1
         END DO
         if (present(iNew)) iNew = i
      END SUBROUTINE SortLastAttached

   END SUBROUTINE MD_DetachLines
   !----------------------------------------------------------------------------------------



   !----------------------------------------------------------------------------------------
   SUBROUTINE MD_CalcOutput( t, u, p, x, xd, z, other, y, m, ErrStat, ErrMsg )

      REAL(DbKi)                     , INTENT(IN   ) :: t
      TYPE( MD_InputType )           , INTENT(IN   ) :: u       ! INTENT(IN   )
      TYPE( MD_ParameterType )       , INTENT(IN   ) :: p       ! INTENT(IN   )
      TYPE( MD_ContinuousStateType ) , INTENT(IN   ) :: x       ! INTENT(IN   )
      TYPE( MD_DiscreteStateType )   , INTENT(IN   ) :: xd      ! INTENT(IN   )
      TYPE( MD_ConstraintStateType ) , INTENT(IN   ) :: z       ! INTENT(IN   )
      TYPE( MD_OtherStateType )      , INTENT(IN   ) :: other   ! INTENT(IN   )
      TYPE( MD_OutputType )          , INTENT(INOUT) :: y       ! INTENT(INOUT)
      TYPE(MD_MiscVarType)           , INTENT(INOUT) :: m       ! INTENT(INOUT)
      INTEGER(IntKi)                 , INTENT(INOUT) :: ErrStat
      CHARACTER(*)                   , INTENT(INOUT) :: ErrMsg

   !   TYPE(MD_ContinuousStateType)                   :: dxdt    ! time derivatives of continuous states (initialized in CalcContStateDeriv)
      INTEGER(IntKi)                                 :: I         ! counter
      INTEGER(IntKi)                                 :: J         ! counter
      INTEGER(IntKi)                                 :: K         ! counter
      INTEGER(IntKi)                                 :: l         ! index used for objects
      INTEGER(IntKi)                                 :: iTurb   ! counter
      
      Real(DbKi)                                     :: F6net(6)  ! net force and moment calculated on coupled objects
    
      INTEGER(IntKi)                                 :: ErrStat2  ! Error status of the operation
      CHARACTER(ErrMsgLen)                           :: ErrMsg2   ! Error message if ErrStat2 /= ErrID_None


      ! below updated to make sure outputs are current (based on provided x and u)  - similar to what's in UpdateStates

    !  ! go through fairleads and apply motions from driver
    !  DO I = 1, p%nCpldPoints
    !     DO J = 1,3
    !        m%PointList(m%CpldPointIs(I))%r(J)  = u%CoupledKinematics%Position(J,I) + u%CoupledKinematics%TranslationDisp(J,I)
    !        m%PointList(m%CpldPointIs(I))%rd(J) = u%CoupledKinematics%TranslationVel(J,I)  ! is this right? <<<
    !     END DO
    !  END DO
      
      
    ! ! go through nodes and apply wave kinematics from driver (if water kinematics were passed in at each node in future)
    ! IF (p%WaterKin > 0) THEN
    ! 
    !    J=0
    !    ! Body reference point coordinates
    !    DO I = 1, p%nBodies
    !       J = J + 1                     
    !       m%BodyList(I)%U    = u%U(:,J)
    !       m%BodyList(I)%Ud   = u%Ud(:,J)
    !       m%BodyList(I)%zeta = u%zeta(J)
    !    END DO
    !    ! Rod node coordinates
    !    DO I = 1, p%nRods
    !       DO K = 0,m%RodList(I)%N  
    !          J = J + 1             
    !          m%RodList(I)%U (:,K) = u%U(:,J)
    !          m%RodList(I)%Ud(:,K) = u%Ud(:,J)
    !          m%RodList(I)%zeta(K) = u%zeta(J)
    !          m%RodList(I)%PDyn(K) = u%PDyn(J)
    !       END DO
    !    END DO
    !    ! Point reference point coordinates
    !    DO I = 1, p%nPoints
    !       J = J + 1
    !       m%PointList(I)%U    = u%U(:,J)
    !       m%PointList(I)%Ud   = u%Ud(:,J)
    !       m%PointList(I)%zeta = u%zeta(J)
    !    END DO      
    !    ! Line internal node coordinates
    !    DO I = 1, p%nLines
    !       DO K = 1, m%LineList(I)%N-1
    !          J = J + 1               
    !          m%LineList(I)%U (:,K) = u%U(:,J)
    !          m%LineList(I)%Ud(:,K) = u%Ud(:,J)
    !          m%LineList(I)%zeta(K) = u%zeta(J)
    !       END DO
    !    END DO   
    ! 
    ! END IF
      
      

      ! call CalcContStateDeriv in order to run model and calculate dynamics with provided x and u
      IF (p%nSlips > 0) THEN
         m%SlipList(:)%kSeg   = other%slipKSeg
         m%SlipList(:)%status = other%slipStatus
      END IF
      CALL MD_CalcContStateDeriv( t, u, p, x, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg )

    !  ! assign net force on fairlead Points to the fairlead force output mesh
    !  DO i = 1, p%nCpldPoints
    !     DO J=1,3
    !        y%PtFairleadLoad%Force(J,I) = m%PointList(m%CpldPointIs(I))%Fnet(J)
    !     END DO
    !  END DO
      
      ! now that forces have been updated, write them to the output mesh
      
      do iTurb = 1,p%nTurbines
      
         J = 0    ! mesh index
         DO l = 1,p%nCpldBodies(iTurb)
            J = J + 1
            CALL Body_GetCoupledForce(t, m%BodyList(m%CpldBodyIs(l,iTurb)), F6net, m, p)
            y%CoupledLoads(iTurb)%Force( :,J) = F6net(1:3)
            y%CoupledLoads(iTurb)%Moment(:,J) = F6net(4:6)
         END DO
               
         DO l = 1,p%nCpldRods(iTurb)
            J = J + 1
            CALL Rod_GetCoupledForce(t, m%RodList(m%CpldRodIs(l,iTurb)), F6net, m, p)
            y%CoupledLoads(iTurb)%Force( :,J) = F6net(1:3)
            y%CoupledLoads(iTurb)%Moment(:,J) = F6net(4:6)
         END DO
         
         DO l = 1,p%nCpldPoints(iTurb)
            J = J + 1
            CALL Point_GetCoupledForce(m%PointList(m%CpldPointIs(l,iTurb)), F6net(1:3), m, p)
            y%CoupledLoads(iTurb)%Force(:,J) = F6net(1:3)
         END DO
         
      end do
      
   !  ! write all node positions to the node positons output array (if water kinematics were passed in at each node in future)
   !  ! go through the nodes and fill in the data (this should maybe be turned into a global function)
   !  J=0
   !  ! Body reference point coordinates
   !  DO I = 1, p%nBodies
   !     J = J + 1                     
   !     y%rAll(:,J) = m%BodyList(I)%r6(1:3)         
   !  END DO
   !  ! Rod node coordinates
   !  DO I = 1, p%nRods
   !     DO K = 0,m%RodList(I)%N  
   !        J = J + 1             
   !        y%rAll(:,J) = m%RodList(I)%r(:,K)
   !     END DO
   !  END DO
   !  ! Point reference point coordinates
   !  DO I = 1, p%nPoints
   !     J = J + 1
   !     y%rAll(:,J) = m%PointList(I)%r
   !  END DO      
   !  ! Line internal node coordinates
   !  DO I = 1, p%nLines
   !     DO K = 1, m%LineList(I)%N-1
   !        J = J + 1               
   !        y%rAll(:,J) = m%LineList(I)%r(:,K)
   !     END DO
   !  END DO   
   

      ! calculate outputs (y%WriteOutput) for glue code and write any m outputs to MoorDyn output files
      CALL MDIO_WriteOutputs(REAL(t,DbKi) , p, m, y, ErrStat2, ErrMsg2)
      CALL CheckError(ErrStat2, 'In MDIO_WriteOutputs: '//trim(ErrMsg2))
      IF ( ErrStat >= AbortErrLev ) RETURN


  !    ! destroy dxdt
  !    CALL MD_DestroyContState( dxdt, ErrStat2, ErrMsg2)
  !    CALL CheckError(ErrStat2, 'When destroying dxdt: '//trim(ErrMsg2))
  !    IF ( ErrStat >= AbortErrLev ) RETURN


      !--------------------------------------------------
      ! update line visualization meshes if needed
      if (p%VisMeshes) then
         if (p%NLines > 0) then
            call VisLinesMesh_Update(p,m,y,ErrStat2,ErrMsg2)
            call CheckError(ErrStat2, ErrMsg2)
            if ( ErrStat >= AbortErrLev ) return
         endif
         if (p%NRods > 0) then
            call VisRodsMesh_Update(p,m,y,ErrStat2,ErrMsg2)
            call CheckError(ErrStat2, ErrMsg2)
            if ( ErrStat >= AbortErrLev ) return
         endif
      endif

   CONTAINS

      SUBROUTINE CheckError(ErrId, Msg)
        ! This subroutine sets the error message and level and cleans up if the error is >= AbortErrLev

         INTEGER(IntKi), INTENT(IN) :: ErrID       ! The error identifier (ErrStat)
         CHARACTER(*),   INTENT(IN) :: Msg         ! The error message (ErrMsg)


         IF ( ErrID /= ErrID_None ) THEN

            IF (ErrStat /= ErrID_None) ErrMsg = TRIM(ErrMsg)//NewLine  ! keep existing error message if there is one
            ErrMsg = TRIM(ErrMsg)//' MD_CalcOutput:'//TRIM(Msg)      ! add current error message
            ErrStat = MAX(ErrStat, ErrID)

            CALL WrScr( ErrMsg )  ! do this always or only if warning level? <<<<<<<<<<<<<<<<<<<<<< probably should remove all instances
            if (p%writeLog > 0) then
               write(p%UnLog,'(A)') ErrMsg
            end if

      !      IF( ErrStat > ErrID_Warn ) THEN
      !          CALL MD_DestroyContState( dxdt, ErrStat2, ErrMsg2)
      !      END IF
         END IF

      END SUBROUTINE CheckError

   END SUBROUTINE MD_CalcOutput
   !----------------------------------------------------------------------------------------


   !----------------------------------------------------------------------------------------
   SUBROUTINE MD_CalcContStateDeriv( t, u, p, x, xd, z, other, m, dxdt, ErrStat, ErrMsg )
   ! Tight coupling routine for computing derivatives of continuous states
   ! this is modelled off what used to be subroutine DoRHSmaster

      REAL(DbKi),                         INTENT(IN )    :: t       ! Current simulation time in seconds
      TYPE(MD_InputType),                 INTENT(IN )    :: u       ! Inputs at t
      TYPE(MD_ParameterType),             INTENT(IN )    :: p       ! Parameters
      TYPE(MD_ContinuousStateType),       INTENT(IN )    :: x       ! Continuous states at t
      TYPE(MD_DiscreteStateType),         INTENT(IN )    :: xd      ! Discrete states at t
      TYPE(MD_ConstraintStateType),       INTENT(IN )    :: z       ! Constraint states at t
      TYPE(MD_OtherStateType),            INTENT(IN )    :: other   ! Other states at t
      TYPE(MD_MiscVarType),               INTENT(INOUT)  :: m       ! misc/optimization variables
      TYPE(MD_ContinuousStateType),       INTENT(INOUT)  :: dxdt    ! Continuous state derivatives at t
      INTEGER(IntKi),                     INTENT( OUT)   :: ErrStat ! Error status of the operation
      CHARACTER(*),                       INTENT( OUT)   :: ErrMsg  ! Error message if ErrStat /= ErrID_None


      INTEGER(IntKi)                                     :: L       ! index
      INTEGER(IntKi)                                     :: I       ! index
      INTEGER(IntKi)                                     :: J       ! index
      INTEGER(IntKi)                                     :: K       ! index
      INTEGER(IntKi)                                     :: iTurb   ! index
!      INTEGER(IntKi)                                     :: iAry  ! start index of line/point in state vector
!      INTEGER(IntKi)                                     :: Iend    ! end index of line/point in state vector

!      REAL(DbKi)                                         :: temp(3) ! temporary for passing kinematics
      
      REAL(DbKi)                                         :: r6_in(6) ! temporary for passing kinematics
      REAL(DbKi)                                         :: v6_in(6) ! temporary for passing kinematics
      REAL(DbKi)                                         :: a6_in(6) ! temporary for passing kinematics
      REAL(DbKi)                                         :: r_in(3)  ! temporary for passing kinematics
      REAL(DbKi)                                         :: rd_in(3) ! temporary for passing kinematics
      REAL(DbKi)                                         :: a_in(3)  ! temporary for passing kinematics

      INTEGER(IntKi)                                     :: ErrStat2 ! Error status of the operation
      CHARACTER(ErrMsgLen)                               :: ErrMsg2  ! Error message if ErrStat2 /= ErrID_None
      character(*), parameter                            :: RoutineName = 'MD_CalcContStateDeriv'
      
      ! Initialize ErrStat
      ErrStat = ErrID_None
      ErrMsg = ""

      ! make the line attachments in m consistent with the line-failure states in other
      IF (p%nFails > 0) THEN
         CALL MD_UpdateFailures(p, other, m, ErrStat2, ErrMsg2)
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         IF ( ErrStat >= AbortErrLev ) RETURN
      END IF
      ! allocate dxdt if not already allocated (e.g. if called for linearization)
      IF (.NOT. ALLOCATED(dxdt%states) ) THEN
         CALL AllocAry( dxdt%states,  SIZE(x%states),  'dxdt%states',  ErrStat2, ErrMsg2 )
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         IF ( ErrStat >= AbortErrLev ) RETURN
      END IF

      ! clear point force and mass values <M<<<<<<<<<<<<<<<<<<<<<<<
      DO L = 1, p%NPoints
        DO J = 1,3
          m%PointList(L)%Fnet(J) = 0.0_DbKi
          m%PointList(L)%Fnet(J) = 0.0_DbKi
          DO K = 1,3
            m%PointList(L)%M   (K,J) = 0.0_DbKi
            m%PointList(L)%M   (K,J) = 0.0_DbKi
          END DO
        END DO
      END DO


      ! call ground body to update all the fixed things...
      !GroundBody->updateFairlead( t );                  <<<< manually set anchored point stuff for now here
      r6_in = 0.0_DbKi
      v6_in = 0.0_DbKi
      CALL Body_SetKinematics(m%GroundBody, r6_in, v6_in, m%zeros6, t, m)
      
      ! ---------------------------------- coupled things ---------------------------------
      ! Apply displacement and velocity terms here. Accelerations will be considered to calculate inertial loads at the end.      
      ! Note: TurbineRefPos is to offset into farm's true global reference based on turbine X and Y reference positions (these should be 0 for regular FAST use)
         
      
      DO iTurb = 1, p%nTurbines
         
         J = 0  ! J is the index of the coupling points in the input mesh CoupledKinematics
         ! any coupled bodies (type -1)
         DO l = 1,p%nCpldBodies(iTurb)
            J = J + 1
            r6_in(1:3) = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            r6_in(4:6) = EulerExtractZYX( u%CoupledKinematics(iTurb)%Orientation(:,:,J) )   ! roll, pitch and yaw of the body (yaw-pitch-roll sequence), from the DCM on the mesh
            v6_in(1:3) = u%CoupledKinematics(iTurb)%TranslationVel(:,J)
            v6_in(4:6) = u%CoupledKinematics(iTurb)%RotationVel(:,J)
            a6_in(1:3) = u%CoupledKinematics(iTurb)%TranslationAcc(:,J)
            a6_in(4:6) = u%CoupledKinematics(iTurb)%RotationAcc(:,J)
         
            CALL Body_SetKinematics(m%BodyList(m%CpldBodyIs(l,iTurb)), r6_in, v6_in, a6_in, t, m)
         END DO
         
         ! any coupled rods (type -1 or -2)    note, rotations ignored if it's a pinned rod
         DO l = 1,p%nCpldRods(iTurb)
            J = J + 1

            r6_in(1:3) = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            r6_in(4:6) = u%CoupledKinematics(iTurb)%Orientation(3,:,J)   ! rod's rotational entries are a unit vector, q: the rod axis is the third row of the DCM (global to local) on the mesh
            v6_in(1:3) = u%CoupledKinematics(iTurb)%TranslationVel(:,J)
            v6_in(4:6) = u%CoupledKinematics(iTurb)%RotationVel(:,J)
            a6_in(1:3) = u%CoupledKinematics(iTurb)%TranslationAcc(:,J)
            a6_in(4:6) = u%CoupledKinematics(iTurb)%RotationAcc(:,J)
         
            CALL Rod_SetKinematics(m%RodList(m%CpldRodIs(l,iTurb)), r6_in, v6_in, a6_in, t, m)
    
         END DO
         
         ! any coupled points (type -1)
         DO l = 1, p%nCpldPoints(iTurb)
            J = J + 1
            
            r_in  = u%CoupledKinematics(iTurb)%Position(:,J) + u%CoupledKinematics(iTurb)%TranslationDisp(:,J) + p%TurbineRefPos(:,iTurb)
            rd_in = u%CoupledKinematics(iTurb)%TranslationVel(:,J)
            a_in(1:3) = u%CoupledKinematics(iTurb)%TranslationAcc(:,J)
            CALL Point_SetKinematics(m%PointList(m%CpldPointIs(l,iTurb)), r_in, rd_in, a_in, t, m)
            
            !print "(f8.5, f12.6, f12.6, f8.4, f8.4, f8.4, f8.4)", t, r_in(1), r_in(3), rd_in(1), rd_in(3), a_in(1), a_in(3)
            
         END DO
         
      end do  ! iTurb
      
      
      ! >>>>> in theory I would repeat the above but for each turbine in the case of array use here <<<<<
      !  DO I = 1,p%nTurbines
      !     J = 0?
      !     other logic?
      !     nvm: need to get kinematics from entries in u%FarmCoupledKinematics(I)%Position etc.
      !     nvm: using knowledge of p%meshIndex or something
      !   in theory might also support individual line tensioning control commands from turbines this way too, or maybe it's supercontroller level (not a short term problem though)
      
      
      ! apply line length changes from active tensioning if applicable
      DO L = 1, p%NLines
         IF (m%LineList(L)%CtrlChan > 0) then

            ! do a bounds check to prohibit excessive segment length changes (until a method to add/remove segments is created)
            IF ( u%DeltaL(m%LineList(L)%CtrlChan) > m%LineList(L)%UnstrLen / m%LineList(L)%N ) then
                ErrStat = ErrID_Fatal
                ErrMsg  = ' Active tension command will make a segment longer than the limit of twice its original length.'
                call WrScr(trim(Num2LStr(u%DeltaL(m%LineList(L)%CtrlChan)))//" is an increase of more than "//trim(Num2LStr(m%LineList(L)%UnstrLen / m%LineList(L)%N)))
                if (p%writeLog > 0) then
                  write(p%UnLog,'(A)') trim(Num2LStr(u%DeltaL(m%LineList(L)%CtrlChan)))//" is an increase of more than "//trim(Num2LStr(m%LineList(L)%UnstrLen / m%LineList(L)%N))
                end if
                IF (wordy > 0) print *, u%DeltaL
                IF (wordy > 0) print*, m%LineList(L)%CtrlChan
                RETURN
            END IF
            IF ( u%DeltaL(m%LineList(L)%CtrlChan) < -0.5 * m%LineList(L)%UnstrLen / m%LineList(L)%N ) then
             ErrStat = ErrID_Fatal
                ErrMsg  = ' Active tension command will make a segment shorter than the limit of half its original length.'
                call WrScr(trim(Num2LStr(u%DeltaL(m%LineList(L)%CtrlChan)))//" is a reduction of more than half of "//trim(Num2LStr(m%LineList(L)%UnstrLen / m%LineList(L)%N)))
                if (p%writeLog > 0) then
                  write(p%UnLog,'(A)') trim(Num2LStr(u%DeltaL(m%LineList(L)%CtrlChan)))//" is a reduction of more than half of "//trim(Num2LStr(m%LineList(L)%UnstrLen / m%LineList(L)%N))
                end if
                IF (wordy > 0) print *, u%DeltaL
                IF (wordy > 0) print*, m%LineList(L)%CtrlChan
                RETURN
            END IF                

            ! for now this approach only acts on the fairlead end segment, and assumes all segment lengths are otherwise equal size
            m%LineList(L)%l( m%LineList(L)%N) = m%LineList(L)%UnstrLen/m%LineList(L)%N + u%DeltaL(m%LineList(L)%CtrlChan)       
            m%LineList(L)%ld(m%LineList(L)%N) =                                       u%DeltaLdot(m%LineList(L)%CtrlChan)       
         END IF
      END DO      
      
      
   !  ! go through nodes and apply wave kinematics from driver (if water kinematics were passed in at each node in future)
   !  IF (p%WaterKin > 0) THEN
   !  
   !     J=0
   !     ! Body reference point coordinates
   !     DO I = 1, p%nBodies
   !        J = J + 1                     
   !        m%BodyList(I)%U    = u%U(:,J)
   !        m%BodyList(I)%Ud   = u%Ud(:,J)
   !        m%BodyList(I)%zeta = u%zeta(J)
   !     END DO
   !     ! Rod node coordinates
   !     DO I = 1, p%nRods
   !        DO K = 0,m%RodList(I)%N  
   !           J = J + 1             
   !           m%RodList(I)%U (:,K) = u%U(:,J)
   !           m%RodList(I)%Ud(:,K) = u%Ud(:,J)
   !           m%RodList(I)%zeta(K) = u%zeta(J)
   !           m%RodList(I)%PDyn(K) = u%PDyn(J)
   !        END DO
   !     END DO
   !     ! Point reference point coordinates
   !     DO I = 1, p%nPoints
   !        J = J + 1
   !        m%PointList(I)%U    = u%U(:,J)
   !        m%PointList(I)%Ud   = u%Ud(:,J)
   !        m%PointList(I)%zeta = u%zeta(J)
   !     END DO      
   !     ! Line internal node coordinates
   !     DO I = 1, p%nLines
   !        DO K = 1, m%LineList(I)%N-1
   !           J = J + 1               
   !           m%LineList(I)%U (:,K) = u%U(:,J)
   !           m%LineList(I)%Ud(:,K) = u%Ud(:,J)
   !           m%LineList(I)%zeta(K) = u%zeta(J)
   !        END DO
   !     END DO   
   !  
   !  END IF
      
      
      ! independent or semi-independent things with their own states...
      
      ! give Bodies latest state variables (kinematics will also be assigned to dependent points and rods, and thus line ends)
      DO l = 1,p%nFreeBodies
         CALL Body_SetState(m%BodyList(m%FreeBodyIs(l)), x%states(m%BodyStateIs1(l):m%BodyStateIsN(l)), t, m)
      END DO
      
      ! give independent or pinned rods' latest state variables (kinematics will also be assigned to attached line ends)
      DO l = 1,p%nFreeRods
         CALL Rod_SetState(m%RodList(m%FreeRodIs(l)), x%states(m%RodStateIs1(l):m%RodStateIsN(l)), t, m)
      END DO
      
      ! give Points (independent points) latest state variable values (kinematics will also be assigned to attached line ends)
      DO l = 1,p%nFreePoints
  !       Print *, "calling SetState for free point, point#", m%FreePointIs(l), " with state range: ", m%PointStateIs1(l), "-", m%PointStateIsN(l)
         !K=K+1
         CALL Point_SetState(m%PointList(m%FreePointIs(l)), x%states(m%PointStateIs1(l):m%PointStateIsN(l)), t, m)
      END DO
      
      ! give Lines latest state variable values for internal nodes
      DO l = 1,p%nLines
         CALL Line_SetState(m%LineList(l), x%states(m%LineStateIs1(l):m%LineStateIsN(l)), t, m)
      END DO

      ! A zero-length Rod gets its orientation from the end segments of its lines. Set it again now that all line
      ! nodes have the kinematics of this call (the nodes of an end segment may be set after the Rod).
      DO l = 1,p%nRods
         if (m%RodList(l)%N == 0)  CALL Rod_SetDependentKin(m%RodList(l), t, m, .FALSE.)
      END DO

      IF (p%nSlips > 0) THEN
         DO l = 1, p%nSlips
            IF (m%SlipList(l)%stateIs > 0) m%SlipList(l)%z = x%states(m%SlipList(l)%stateIs)
         END DO
         CALL SlipSupport_CalcForces(m, p)
         DO l = 1, p%nSlips
            IF (m%SlipList(l)%stateIs > 0) dxdt%states(m%SlipList(l)%stateIs) = m%SlipList(l)%zdot
         END DO
      END IF

      ! calculate dynamics of free objects (will also calculate forces (doRHS()) from any child/dependent objects)...
         
      ! calculate line dynamics (and calculate line forces and masses attributed to points)
      DO l = 1,p%nLines
         CALL Line_GetStateDeriv(m%LineList(l), dxdt%states(m%LineStateIs1(l):m%LineStateIsN(l)), m, p, ErrStat, ErrMsg)  !dt might also be passed for fancy friction models
         if (ErrStat == ErrID_Fatal) then
            return
         endif
      END DO
      
      ! calculate point dynamics (including contributions from attached lines
      ! as well as hydrodynamic forces etc. on point object itself if applicable)
      DO l = 1,p%nFreePoints
         ! a point that takes the line ends of a line failure is held in place until that failure occurs
         if (m%PointList(m%FreePointIs(l))%failID > 0) then
            if (m%FailList(m%PointList(m%FreePointIs(l))%failID)%failStatus /= 1) then
               dxdt%states(m%PointStateIs1(l):m%PointStateIsN(l)) = 0.0_DbKi
               cycle
            end if
         end if
         CALL Point_GetStateDeriv(m%PointList(m%FreePointIs(l)), dxdt%states(m%PointStateIs1(l):m%PointStateIsN(l)), m, p)
      END DO
      
      ! calculate dynamics of independent Rods 
      DO l = 1,p%nFreeRods
         CALL Rod_GetStateDeriv(m%RodList(m%FreeRodIs(l)), dxdt%states(m%RodStateIs1(l):m%RodStateIsN(l)), m, p)
      END DO
      
      ! calculate dynamics of Bodies
      DO l = 1,p%nFreeBodies
         CALL Body_GetStateDeriv(m%BodyList(m%FreeBodyIs(l)), dxdt%states(m%BodyStateIs1(l):m%BodyStateIsN(l)), m, p)
      END DO
      
      
      
      ! get dynamics/forces (doRHS()) of coupled objects, which weren't addressed in above calls (this includes inertial loads)
      ! note: can do this in any order since there are no dependencies among coupled objects
      
      DO iTurb = 1,p%nTurbines
         DO l = 1,p%nCpldPoints(iTurb)
         
            !        >>>>>>>> here we should pass along accelerations and include inertial loads in the calculation!!! <<<??
            !               in other words are the below good enough or do I need to call _getCoupledFOrce??
         
            CALL Point_DoRHS(m%PointList(m%CpldPointIs(l,iTurb)), m, p)
         END DO
         
         DO l = 1,p%nCpldRods(iTurb)
            IF (m%RodList(m%CpldRodIs(l,iTurb))%typeNum /= -1) THEN ! For a coupled pinned rod, Rod_GetStateDeriv already calls doRHS 
               CALL Rod_DoRHS(m%RodList(m%CpldRodIs(l,iTurb)), m, p)
               ! NOTE: this won't compute net loads on Rod. Need Rod_GetNetForceAndMass for that. Change? <<<<
            ENDIF
         END DO
         
         DO l = 1,p%nCpldBodies(iTurb)
            IF (m%BodyList(m%CpldBodyIs(l,iTurb))%typeNum /= -1) THEN ! For a coupled pinned body, Body_GetStateDeriv already calls doRHS 
               CALL Body_DoRHS(m%BodyList(m%CpldBodyIs(l,iTurb)), m, p)
            ENDIF
         END DO
      end do

      ! call ground body to update all the fixed things
      CALL Body_DoRHS(m%GroundBody, m, p)
      
      
      !print *, t, m%LineList(1)%T(1,9), m%LineList(1)%T(2,9), m%LineList(1)%T(3,9), m%LineList(3)%T(1,9), m%LineList(3)%T(2,9), m%LineList(3)%T(3,9)

   
   END SUBROUTINE MD_CalcContStateDeriv
   !----------------------------------------------------------------------------------------=====


   !----------------------------------------------------------------------------------------=======
   SUBROUTINE MD_End(u, p, x, xd, z, other, y, m, ErrStat , ErrMsg)
   
      TYPE(MD_InputType) ,            INTENT(INOUT) :: u
      TYPE(MD_ParameterType) ,        INTENT(INOUT) :: p
      TYPE(MD_ContinuousStateType) ,  INTENT(INOUT) :: x
      TYPE(MD_DiscreteStateType) ,    INTENT(INOUT) :: xd
      TYPE(MD_ConstraintStateType) ,  INTENT(INOUT) :: z
      TYPE(MD_OtherStateType) ,       INTENT(INOUT) :: other
      TYPE(MD_OutputType) ,           INTENT(INOUT) :: y
      TYPE(MD_MiscVarType),           INTENT(INOUT) :: m      
      INTEGER(IntKi),                 INTENT(  OUT) :: ErrStat
      CHARACTER(*),                   INTENT(  OUT) :: ErrMsg

!      INTEGER(IntKi)                                :: i=0

      INTEGER(IntKi)                               :: ErrStat2      ! Error status of the operation
      CHARACTER(ErrMsgLen)                         :: ErrMsg2       ! Error message if ErrStat2 /= ErrID_None

      ErrStat = ErrID_None
      ErrMsg  = ""



      ! deallocate data associated with file output
      CALL MDIO_CloseOutput ( p, m, ErrStat2, ErrMsg2 )
         CALL CheckError( ErrStat2, ErrMsg2 )
         !IF (ErrStat >= AbortErrLev) RETURN


      ! deallocate FAST data structures
      CALL MD_DestroyInput(u, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyParam(p, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyContState(x, ErrStat2, ErrMsg2)  ! <--- getting access violation
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyDiscState(xd, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyConstrState(z, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyOtherState(other,ErrStat2,ErrMsg2) ! <--- getting access violation
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyOutput(y, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
      CALL MD_DestroyMisc(m, ErrStat2, ErrMsg2)
         CALL CheckError( ErrStat2, ErrMsg2 )
         
      IF (p%UnLog > 0_IntKi) then
         CLOSE( p%UnLog )  ! close log file if it's open
         p%UnLog = -1      ! in case we call end a second time for whatever reason
      endif

   CONTAINS

      SUBROUTINE CheckError(ErrId, Msg)
        ! This subroutine sets the error message and level and cleans up if the error is >= AbortErrLev

         INTEGER(IntKi), INTENT(IN) :: ErrID       ! The error identifier (ErrStat)
         CHARACTER(*),   INTENT(IN) :: Msg         ! The error message (ErrMsg)


         IF ( ErrID /= ErrID_None ) THEN

            IF (ErrStat /= ErrID_None) ErrMsg = TRIM(ErrMsg)//NewLine  ! keep existing error message if there is one
            ErrMsg = TRIM(ErrMsg)//' MD_End:'//TRIM(Msg)      ! add current error message
            ErrStat = MAX(ErrStat, ErrID)

            CALL WrScr( ErrMsg )  ! do this always or only if warning level?
            if (p%writeLog > 0) then
               write(p%UnLog,'(A)') ErrMsg
             end if

         END IF

      END SUBROUTINE CheckError


   END SUBROUTINE MD_End                                                                         !   -------+
   !----------------------------------------------------------------------------------------==================


!!==========   MD_CheckError   =======     <---------------------------------------------------------------+
! SUBROUTINE MD_CheckError(InMsg,OutMsg)
!   ! Passed arguments
!!   CHARACTER(*), INTENT(IN   ) :: InMsg       ! The input string
!   CHARACTER(*), INTENT(INOUT) :: OutMsg      ! The error message (ErrMsg)!
!
 !  OutMsg = InMsg
 !  RETURN
 !END SUBROUTINE MD_CheckError                                                                  !   -------+
 !----------------------------------------------------------------------------------------==================


   ! Advances the state one time step using the integration scheme specified in the input file
   SUBROUTINE MD_Step ( t, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg )
   
      REAL(DbKi)                     , INTENT(INOUT)      :: t          ! intial time (s) for this integration step
      REAL(DbKi)                     , INTENT(IN   )      :: dtM        ! single time step  size (s) for this integration step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u(:)       ! INTENT(IN   )
      REAL(DbKi)                     , INTENT(IN   )      :: t_array(:)  ! times corresponding to elements of u(:)?
      TYPE( MD_ParameterType )       , INTENT(IN   )      :: p          ! INTENT(IN   )
      TYPE( MD_ContinuousStateType ) , INTENT(INOUT)      :: x
      TYPE( MD_DiscreteStateType )   , INTENT(IN   )      :: xd         ! INTENT(IN   )
      TYPE( MD_ConstraintStateType ) , INTENT(IN   )      :: z          ! INTENT(IN   )
      TYPE( MD_OtherStateType )      , INTENT(IN   )      :: other      ! INTENT(INOUT)
      TYPE(MD_MiscVarType)           , INTENT(INOUT)      :: m          ! INTENT(INOUT)
      INTEGER(IntKi)                 , INTENT(  OUT)      :: ErrStat
      CHARACTER(*)                   , INTENT(  OUT)      :: ErrMsg

      IF (p%tScheme == 0_Intki) THEN
         CALL MD_RK2(t, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg)
      ELSEIF (p%tScheme == 1_Intki) THEN
         CALL MD_RK4(t, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg)
      ELSE
         ErrStat = ErrID_Fatal
         ErrMsg = ' Unrecognized tScheme option in MD_Step'
      ENDIF

      IF ( ErrStat >= AbortErrLev ) RETURN

   END SUBROUTINE MD_Step

   ! RK2 integrator (part of what was in TimeStep)
   !--------------------------------------------------------------
   SUBROUTINE MD_RK2 ( t, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg )
   
      REAL(DbKi)                     , INTENT(INOUT)      :: t          ! initial time (s) for this integration step
      REAL(DbKi)                     , INTENT(IN   )      :: dtM        ! single time step  size (s) for this integration step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u(:)       ! INTENT(IN   )
      REAL(DbKi)                     , INTENT(IN   )      :: t_array(:)  ! times corresponding to elements of u(:)?
      TYPE( MD_ParameterType )       , INTENT(IN   )      :: p          ! INTENT(IN   )
      TYPE( MD_ContinuousStateType ) , INTENT(INOUT)      :: x
      TYPE( MD_DiscreteStateType )   , INTENT(IN   )      :: xd         ! INTENT(IN   )
      TYPE( MD_ConstraintStateType ) , INTENT(IN   )      :: z          ! INTENT(IN   )
      TYPE( MD_OtherStateType )      , INTENT(IN   )      :: other      ! INTENT(INOUT)
      TYPE(MD_MiscVarType)           , INTENT(INOUT)      :: m          ! INTENT(INOUT)
      INTEGER(IntKi)                 , INTENT(  OUT)      :: ErrStat
      CHARACTER(*)                   , INTENT(  OUT)      :: ErrMsg


      INTEGER(IntKi)                                      :: I          ! counter
      INTEGER(IntKi)                                      :: J          ! counter
         
   
      ! -------------------------------------------------------------------------------
      !       RK2 integrator written here, now calling CalcContStateDeriv
      !--------------------------------------------------------------------------------

      ! step 1

      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t          , ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t)
      if ( ErrStat >= AbortErrLev ) return

      CALL MD_CalcContStateDeriv( t, u_interp, p, x, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg )
      if ( ErrStat >= AbortErrLev ) return
        ! k0 = m%xdTemp
      DO J = 1, m%Nx
         m%xTemp%states(J) = x%states(J) + 0.5_DbKi*dtM*m%xdTemp%states(J)                                           !x1 = x0 + dt*k0/2.0;
      END DO

      ! step 2

      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t + 0.5_DbKi*dtM, ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t+0.5*dtM)
      if ( ErrStat >= AbortErrLev ) return

      CALL MD_CalcContStateDeriv( (t + 0.5_DbKi*dtM), u_interp, p, m%xTemp, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg )       !called with updated states x2 and time = t + dt/2.0
      if ( ErrStat >= AbortErrLev ) return
         ! k1 = m%xdTemp
      DO J = 1, m%Nx
         x%states(J) = x%states(J) + dtM*m%xdTemp%states(J)
      END DO

      t = t + dtM  ! update time
      
      !TODO error check? <<<<

   END SUBROUTINE MD_RK2
   !--------------------------------------------------------------

   ! RK4 integrator
   !--------------------------------------------------------------
   SUBROUTINE MD_RK4 ( t, dtM, u_interp, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg )
   
      REAL(DbKi)                     , INTENT(INOUT)      :: t          ! intial time (s) for this integration step
      REAL(DbKi)                     , INTENT(IN   )      :: dtM        ! single time step  size (s) for this integration step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step
      TYPE( MD_InputType )           , INTENT(INOUT)      :: u(:)       ! INTENT(IN   )
      REAL(DbKi)                     , INTENT(IN   )      :: t_array(:)  ! times corresponding to elements of u(:)?
      TYPE( MD_ParameterType )       , INTENT(IN   )      :: p          ! INTENT(IN   )
      TYPE( MD_ContinuousStateType ) , INTENT(INOUT)      :: x
      TYPE( MD_DiscreteStateType )   , INTENT(IN   )      :: xd         ! INTENT(IN   )
      TYPE( MD_ConstraintStateType ) , INTENT(IN   )      :: z          ! INTENT(IN   )
      TYPE( MD_OtherStateType )      , INTENT(IN   )      :: other      ! INTENT(INOUT)
      TYPE(MD_MiscVarType)           , INTENT(INOUT)      :: m          ! INTENT(INOUT)
      INTEGER(IntKi)                 , INTENT(  OUT)      :: ErrStat
      CHARACTER(*)                   , INTENT(  OUT)      :: ErrMsg


      INTEGER(IntKi)                                      :: I          ! counter
      INTEGER(IntKi)                                      :: J          ! counter

      ! -------------------------------------------------------------------------------
      !       RK4 integrator written here, calling CalcContStateDeriv
      !--------------------------------------------------------------------------------

      ! k0
      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t          , ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t)
      if ( ErrStat >= AbortErrLev ) return

      CALL MD_CalcContStateDeriv( t, u_interp, p, x, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg ) 
      if ( ErrStat >= AbortErrLev ) return
         ! k0 = m%xdTemp 

      ! k1
      DO J = 1, m%Nx
         m%kSum%states(J) = m%xdTemp%states(J) ! k0 - In loop to avoid unecessary extra loop
         m%xTemp%states(J) = x%states(J) + 0.5_DbKi*dtM*m%xdTemp%states(J)   !x1 = x0 + dt*k0/2.0 = m%xTemp;
      END DO

      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t + 0.5_DbKi*dtM, ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t)
      if ( ErrStat >= AbortErrLev ) return

      CALL MD_CalcContStateDeriv( (t + 0.5_DbKi*dtM), u_interp, p, m%xTemp, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg ) 
      if ( ErrStat >= AbortErrLev ) return
         ! k1 = m%xdTemp 

      ! k2
      DO J = 1, m%Nx
         m%kSum%states(J) = m%kSum%states(J) + 2.0_DbKi * m%xdTemp%states(J) ! 2 * k1 - In loop to avoid unecessary extra loop
         m%xTemp%states(J) = x%states(J) + 0.5_DbKi*dtM*m%xdTemp%states(J)   !x2 = x0 + dt*k1/2.0 = m%xTemp;
      END DO

      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t + 0.5_DbKi*dtM, ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t) TODO: is this needed, it is already called for k1
      if ( ErrStat >= AbortErrLev ) return

      CALL MD_CalcContStateDeriv( (t + 0.5_DbKi*dtM), u_interp, p, m%xTemp, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg ) 
      if ( ErrStat >= AbortErrLev ) return
         ! k2 = m%xdTemp 

      ! k3
      DO J = 1, m%Nx
         m%kSum%states(J) = m%kSum%states(J) + 2.0_DbKi * m%xdTemp%states(J) ! 2 * k2 -  In loop to avoid unecessary extra loop
         m%xTemp%states(J) = x%states(J) + dtM*m%xdTemp%states(J)   !x3 = x0 + dt*k2 = m%xTemp;
      END DO

      CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t + dtM, ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t)
      if ( ErrStat >= AbortErrLev ) return
      
      CALL MD_CalcContStateDeriv( (t + dtM), u_interp, p, m%xTemp, xd, z, other, m, m%xdTemp, ErrStat, ErrMsg ) 
      if ( ErrStat >= AbortErrLev ) return
         ! k3 = m%xdTemp

      ! Apply
      DO J = 1, m%Nx
         m%kSum%states(J) = m%kSum%states(J) + m%xdTemp%states(J) ! k3 - In loop to avoid unecessary extra loop

         ! x(t+dtM) =  x(t) + dtM * kSum / 6 = x(t) + dtM * (k0 + 2*k1 + 2*k2 + k3) / 6
         x%states(J) = x%states(J) + dtM*(m%kSum%states(J)) / 6.0_DbKi
      END DO

      t = t + dtM  ! update time
      
      !TODO error check? <<<<

   END SUBROUTINE MD_RK4
   !--------------------------------------------------------------

   ! !----------------------------------------------------------------------------------------================
   ! ! this would do a full (coupling) time step and is no longer used
   ! SUBROUTINE TimeStep ( t, dtStep, u, t_array, p, x, xd, z, other, m, ErrStat, ErrMsg )
   
   !    REAL(DbKi)                     , INTENT(INOUT)      :: t
   !    REAL(DbKi)                     , INTENT(IN   )      :: dtStep     ! how long to advance the time for
   !    TYPE( MD_InputType )           , INTENT(INOUT)      :: u(:)       ! INTENT(IN   )
   !    REAL(DbKi)                     , INTENT(IN   )      :: t_array(:)  ! times corresponding to elements of u(:)?
   !    TYPE( MD_ParameterType )       , INTENT(IN   )      :: p          ! INTENT(IN   )
   !    TYPE( MD_ContinuousStateType ) , INTENT(INOUT)      :: x
   !    TYPE( MD_DiscreteStateType )   , INTENT(IN   )      :: xd         ! INTENT(IN   )
   !    TYPE( MD_ConstraintStateType ) , INTENT(IN   )      :: z          ! INTENT(IN   )
   !    TYPE( MD_OtherStateType )      , INTENT(IN   )      :: other      ! INTENT(INOUT)
   !    TYPE(MD_MiscVarType)           , INTENT(INOUT)      :: m          ! INTENT(INOUT)
   !    INTEGER(IntKi)                 , INTENT(  OUT)      :: ErrStat
   !    CHARACTER(*)                   , INTENT(  OUT)      :: ErrMsg


   !    TYPE(MD_ContinuousStateType)                        :: dxdt       ! time derivatives of continuous states (initialized in CalcContStateDeriv)
   !    TYPE(MD_ContinuousStateType)                        :: x2         ! temporary copy of continuous states used in RK2 calculations
   !    INTEGER(IntKi)                                      :: NdtM       ! the number of time steps to make with the mooring model
   !    Real(DbKi)                                          :: dtM        ! the actual time step size to use
   !    INTEGER(IntKi)                                      :: Nx         ! size of states vector
   !    INTEGER(IntKi)                                      :: I          ! counter
   !    INTEGER(IntKi)                                      :: J          ! counter
   !    TYPE(MD_InputType)                                  :: u_interp   ! interpolated instantaneous input values to be calculated for each mooring time step

   !    ! Real(DbKi)                                          :: tDbKi   ! double version because that's what MD_Input_ExtrapInterp needs.
      
      
   !    ! allocate space for x2
   !    CALL MD_CopyContState( x, x2, 0, ErrStat, ErrMsg)
         
   !    ! create space for arrays/meshes in u_interp   ... is it efficient to do this every time step???
   !    CALL MD_CopyInput(u(1), u_interp, MESH_NEWCOPY, ErrStat, ErrMsg)
         

   !    Nx = size(x%states)   ! <<<< should this be the m%Nx parameter instead?


   !    ! round dt to integer number of time steps
   !    NdtM = ceiling(dtStep/p%dtM0)                  ! get number of mooring time steps to do based on desired time step size
   !    dtM = dtStep/REAL(NdtM,DbKi)                   ! adjust desired time step to satisfy dt with an integer number of time steps


   !    !loop through line integration time steps
   !    DO I = 1, NdtM                                 ! for (double ts=t; ts<=t+ICdt-dts; ts+=dts)
      
      
   !       ! tDbKi = t        ! get DbKi version of current time (why does ExtrapInterp except different time type than UpdateStates?)
         
      
   !       ! -------------------------------------------------------------------------------
   !       !       RK2 integrator written here, now calling CalcContStateDeriv
   !       !--------------------------------------------------------------------------------

   !       ! step 1

   !       CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t          , ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t)
      
   !       CALL MD_CalcContStateDeriv( t, u_interp, p, x, xd, z, other, m, dxdt, ErrStat, ErrMsg )
   !       DO J = 1, Nx
   !          x2%states(J) = x%states(J) + 0.5*dtM*dxdt%states(J)                                           !x1 = x0 + dt*f0/2.0;
   !       END DO

   !       ! step 2
   
   !       CALL MD_Input_ExtrapInterp(u, t_array, u_interp, t + 0.5_DbKi*dtM, ErrStat, ErrMsg)   ! interpolate input mesh to correct time (t+0.5*dtM)
            
   !       CALL MD_CalcContStateDeriv( (t + 0.5_DbKi*dtM), u_interp, p, x2, xd, z, other, m, dxdt, ErrStat, ErrMsg )       !called with updated states x2 and time = t + dt/2.0
   !       DO J = 1, Nx
   !          x%states(J) = x%states(J) + dtM*dxdt%states(J)
   !       END DO

   !       t = t + dtM  ! update time

   !       !----------------------------------------------------------------------------------

   !       ! >>> below should no longer be necessary thanks to using ExtrapInterp of u(:) within the mooring time stepping loop.. <<<
   !       !      ! update Fairlead positions by integrating velocity and last position (do this AFTER the processing of the time step rather than before)
   !       !      DO J = 1, p%nCpldPoints
   !       !         DO K = 1, 3
   !       !          m%PointList(m%CpldPointIs(J))%r(K) = m%PointList(m%CpldPointIs(J))%r(K) + m%PointList(m%CpldPointIs(J))%rd(K)*dtM
   !       !         END DO
   !       !      END DO
      
   
   !    END DO  ! I  time steps


   !    ! destroy dxdt and x2, and u_interp
   !    CALL MD_DestroyContState( dxdt, ErrStat, ErrMsg)
   !    CALL MD_DestroyContState( x2, ErrStat, ErrMsg)
   !    CALL MD_DestroyInput(u_interp, ErrStat, ErrMsg)
   !    IF ( ErrStat /= ErrID_None ) THEN
   !       ErrMsg  = ' Error destroying dxdt or x2.'
   !    END IF
   !    !   CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, 'MD_UpdateStates')

      
   !    ! check for NaNs - is this a good place/way to do it?
   !    DO J = 1, Nx
   !       IF (Is_NaN(x%states(J))) THEN
   !          ErrStat = ErrID_Fatal
   !          ErrMsg = ' NaN state detected.'
   !       END IF
   !    END DO
 

   ! END SUBROUTINE TimeStep
   ! !--------------------------------------------------------------



!--------------------------------------------------------------
!            Point-Specific Subroutines
!--------------------------------------------------------------




!--------------------------------------------------------------
!            Rod-Specific Subroutines
!--------------------------------------------------------------








!--------------------------------------------------------------
!            Body-Specific Subroutines
!--------------------------------------------------------------



!++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! ###### The following four routines are Jacobian routines for linearization capabilities #######
! If the module does not implement them, set ErrStat = ErrID_Fatal in SD_Init() when InitInp%Linearize is .true.
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine to compute the Jacobians of the output (Y), continuous- (X), discrete- (Xd), and constraint-state (Z) functions
!! with respect to the inputs (u). The partial derivatives dY/du, dX/du, dXd/du, and DZ/du are returned.
SUBROUTINE MD_JacobianPInput(Vars, t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdu, dXdu, dXddu, dZdu)
   type(ModVarsType),                 INTENT(IN   ) :: Vars               !< Module variables for packing arrays
   REAL(DbKi),                        INTENT(IN   ) :: t                  !< Time in seconds at operating point
   TYPE(MD_InputType),                INTENT(INOUT) :: u                  !< Inputs at operating point (may change to inout if a mesh copy is required)
   TYPE(MD_ParameterType),            INTENT(IN   ) :: p                  !< Parameters
   TYPE(MD_ContinuousStateType),      INTENT(IN   ) :: x                  !< Continuous states at operating point
   TYPE(MD_DiscreteStateType),        INTENT(IN   ) :: xd                 !< Discrete states at operating point
   TYPE(MD_ConstraintStateType),      INTENT(IN   ) :: z                  !< Constraint states at operating point
   TYPE(MD_OtherStateType),           INTENT(IN   ) :: OtherState         !< Other states at operating point
   TYPE(MD_OutputType),               INTENT(INOUT) :: y                  !< Output (change to inout if a mesh copy is required); Output fields are not used by this routine, but type is available here so that mesh parameter information (i.e., connectivity) does not have to be recalculated for dYdu.
   TYPE(MD_MiscVarType),              INTENT(INOUT) :: m                  !< Misc/optimization variables
   INTEGER(IntKi),                    INTENT(  OUT) :: ErrStat            !< Error status of the operation
   CHARACTER(*),                      INTENT(  OUT) :: ErrMsg             !< Error message if ErrStat /= ErrID_None
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dYdu(:,:)          !< Partial derivatives of output functions (Y) wrt the inputs (u) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXdu(:,:)          !< Partial derivatives of continuous state functions (X) wrt the inputs (u) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXddu(:,:)         !< Partial derivatives of discrete state functions (Xd) wrt the inputs (u) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dZdu(:,:)          !< Partial derivatives of constraint state functions (Z) wrt the inputs (u) [intent in to avoid deallocation]
   
   ! local variables
   character(*), parameter       :: RoutineName = 'MD_JacobianPInput'
   integer(intKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   INTEGER(IntKi)                :: i, j, iCol

   ErrStat = ErrID_None
   ErrMsg  = ''

   ! Get OP values here
   call MD_CalcOutput(t, u, p, x, xd, z, OtherState, y, m, ErrStat2, ErrMsg2); if(Failed()) return
   
   ! Copy inputs to perturb
   call MD_CopyInput(u, m%u_perturb, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
   call MD_VarsPackInput(Vars, u, m%Jac%u)
   
   ! Calculate the partial derivative of the output functions (Y) with respect to the inputs (u) here:
   if (present(dYdu)) then

      ! Allocate dYdu if not allocated
      if (.not. allocated(dYdu)) then
         call AllocAry(dYdu, m%Jac%Ny, m%Jac%Nu, 'dYdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if

      ! Loop through input variables
      do i = 1, size(Vars%u)

         ! Loop through number of linearization perturbations in variable
         do j = 1, Vars%u(i)%Num

            ! Calculate column index
            iCol = Vars%u(i)%iLoc(1) + j - 1

            ! Calculate positive perturbation
            call MV_Perturb(Vars%u(i), j, 1, m%Jac%u, m%Jac%u_perturb)
            call MD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call MD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_pos)

            ! Calculate negative perturbation
            call MV_Perturb(Vars%u(i), j, -1, m%Jac%u, m%Jac%u_perturb)
            call MD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call MD_CalcOutput(t, m%u_perturb, p, x, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_neg)

            ! Get partial derivative via central difference and store in full linearization array
            call MV_ComputeCentralDiff(Vars%y, Vars%u(i)%Perturb, m%Jac%y_pos, m%Jac%y_neg, dYdu(:,iCol))
         end do
      end do
   END IF

   ! Calculate the partial derivative of the continuous state functions (X) with respect to the inputs (u) here:
   if (present(dXdu)) then

      ! Allocate dXdu if not allocated
      if (.not. allocated(dXdu)) then
         call AllocAry(dXdu, m%Jac%Nx, m%Jac%Nu, 'dXdu', ErrStat2, ErrMsg2); if (Failed()) return
      end if

      ! Loop through input variables
      do i = 1, size(Vars%u)

         ! Loop through number of linearization perturbations in variable
         do j = 1, Vars%u(i)%Num

            ! Calculate column index
            iCol = Vars%u(i)%iLoc(1) + j - 1

            ! Calculate positive perturbation
            call MV_Perturb(Vars%u(i), j, 1, m%Jac%u, m%Jac%u_perturb)
            call MD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call MD_CalcContStateDeriv(t, m%u_perturb, p, x, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_pos)

            ! Calculate negative perturbation
            call MV_Perturb(Vars%u(i), j, -1, m%Jac%u, m%Jac%u_perturb)
            call MD_VarsUnpackInput(Vars, m%Jac%u_perturb, m%u_perturb)
            call MD_CalcContStateDeriv(t, m%u_perturb, p, x, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackContState(Vars, m%dxdt_lin, m%Jac%x_neg)

            ! Get partial derivative via central difference and store in full linearization array
            dXdu(:,iCol) = (m%Jac%x_pos - m%Jac%x_neg) / (2.0_R8Ki * Vars%u(i)%Perturb)
         end do
      end do

   end if ! dXdu

   if (present(dxddu)) then
      if (allocated(dxddu)) deallocate(dxddu)
   end if

   if (present(dzdu)) then
      if (allocated(dzdu)) deallocate(dzdu)
   end if

contains
   logical function Failed()
        call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName) 
        Failed =  ErrStat >= AbortErrLev
   end function Failed
END SUBROUTINE MD_JacobianPInput
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine to compute the Jacobians of the output (Y), continuous- (X), discrete- (Xd), and constraint-state (Z) functions
!! with respect to the continuous states (x). The partial derivatives dY/dx, dX/dx, dXd/dx, and dZ/dx are returned.
SUBROUTINE MD_JacobianPContState(Vars, t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdx, dXdx, dXddx, dZdx)
   type(ModVarsType),                 INTENT(IN   ) :: Vars               !< Module variables for packing arrays
   REAL(DbKi),                        INTENT(IN   ) :: t                  !< Time in seconds at operating point
   TYPE(MD_InputType),                INTENT(INOUT) :: u                  !< Inputs at operating point (may change to inout if a mesh copy is required)
   TYPE(MD_ParameterType),            INTENT(IN   ) :: p                  !< Parameters
   TYPE(MD_ContinuousStateType),      INTENT(IN   ) :: x                  !< Continuous states at operating point
   TYPE(MD_DiscreteStateType),        INTENT(IN   ) :: xd                 !< Discrete states at operating point
   TYPE(MD_ConstraintStateType),      INTENT(IN   ) :: z                  !< Constraint states at operating point
   TYPE(MD_OtherStateType),           INTENT(IN   ) :: OtherState         !< Other states at operating point
   TYPE(MD_OutputType),               INTENT(INOUT) :: y                  !< Output (change to inout if a mesh copy is required); Output fields are not used by this routine, but type is available here so that mesh parameter information (i.e., connectivity) does not have to be recalculated for dYdx.
   TYPE(MD_MiscVarType),              INTENT(INOUT) :: m                  !< Misc/optimization variables
   INTEGER(IntKi),                    INTENT(  OUT) :: ErrStat            !< Error status of the operation
   CHARACTER(*),                      INTENT(  OUT) :: ErrMsg             !< Error message if ErrStat /= ErrID_None
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dYdx(:,:)          !< Partial derivatives of output functions wrt the continuous states (x) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXdx(:,:)          !< Partial derivatives of continuous state functions (X) wrt the continuous states (x) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXddx(:,:)         !< Partial derivatives of discrete state functions (Xd) wrt the continuous states (x) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dZdx(:,:)          !< Partial derivatives of constraint state functions (Z) wrt the continuous states (x) [intent in to avoid deallocation]

   ! local variables
   character(*), parameter      :: RoutineName = 'MD_JacobianPContState'
   integer(IntKi)               :: ErrStat2
   character(ErrMsgLen)         :: ErrMsg2
   integer(IntKi)               :: i, j, iCol

   ErrStat = ErrID_None
   ErrMsg  = ''
   
   ! Copy state values
   call MD_CopyContState(x, m%x_perturb, MESH_UPDATECOPY, ErrStat2, ErrMsg2); if (Failed()) return
   call MD_VarsPackContState(Vars, x, m%Jac%x)
   
   ! Calculate the partial derivative of the output functions (Y) with respect to the continuous states (x) here:
   if (present(dYdx)) then

      ! Allocate dYdx if not allocated
      if (.not. allocated(dYdx)) then
         call AllocAry(dYdx, m%Jac%Ny, m%Jac%Nx, 'dYdx', ErrStat2, ErrMsg2); if (Failed()) return
      end if

      ! Loop through state variables
      do i = 1, size(Vars%x)

         ! Loop through number of linearization perturbations in variable
         do j = 1, Vars%x(i)%Num

            ! Calculate column index
            iCol = Vars%x(i)%iLoc(1) + j - 1

            ! Calculate positive perturbation
            call MV_Perturb(Vars%x(i), j, 1, m%Jac%x, m%Jac%x_perturb)
            call MD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call MD_CalcOutput(t, u, p, m%x_perturb, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_pos)

            ! Calculate negative perturbation
            call MV_Perturb(Vars%x(i), j, -1, m%Jac%x, m%Jac%x_perturb)
            call MD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call MD_CalcOutput(t, u, p, m%x_perturb, xd, z, OtherState, m%y_lin, m, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackOutput(Vars, m%y_lin, m%Jac%y_neg)

            ! Get partial derivative via central difference and store in full linearization array
            call MV_ComputeCentralDiff(Vars%y, Vars%x(i)%Perturb, m%Jac%y_pos, m%Jac%y_neg, dYdx(:,iCol))
         end do
      end do
   end if

   ! Calculate the partial derivative of the continuous state functions (X) with respect to the continuous states (x) here:
   if (present(dXdx)) then

      ! Allocate dXdx if not allocated
      if (.not. allocated(dXdx)) then
         call AllocAry(dXdx, m%Jac%Nx, m%Jac%Nx, 'dXdx', ErrStat2, ErrMsg2); if (Failed()) return
      end if

      ! Loop through state variables
      do i = 1, size(Vars%x)

         ! Loop through number of linearization perturbations in variable
         do j = 1, Vars%x(i)%Num

            ! Calculate column index
            iCol = Vars%x(i)%iLoc(1) + j - 1

            ! Calculate positive perturbation
            call MV_Perturb(Vars%x(i), j, 1, m%Jac%x, m%Jac%x_perturb)
            call MD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call MD_CalcContStateDeriv(t, u, p, m%x_perturb, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackContStateDeriv(Vars, m%dxdt_lin, m%Jac%x_pos)

            ! Calculate negative perturbation
            call MV_Perturb(Vars%x(i), j, -1, m%Jac%x, m%Jac%x_perturb)
            call MD_VarsUnpackContState(Vars, m%Jac%x_perturb, m%x_perturb)
            call MD_CalcContStateDeriv(t, u, p, m%x_perturb, xd, z, OtherState, m, m%dxdt_lin, ErrStat2, ErrMsg2); if (Failed()) return
            call MD_VarsPackContStateDeriv(Vars, m%dxdt_lin, m%Jac%x_neg)

            ! Get partial derivative via central difference and store in full linearization array
            dXdx(:,iCol) = (m%Jac%x_pos - m%Jac%x_neg) / (2.0_R8Ki * Vars%x(i)%Perturb)
         end do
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
        Failed =  ErrStat >= AbortErrLev
   end function Failed
END SUBROUTINE MD_JacobianPContState

!----------------------------------------------------------------------------------------------------------------------------------
!> Routine to compute the Jacobians of the output (Y), continuous- (X), discrete- (Xd), and constraint-state (Z) functions
!! with respect to the discrete states (xd). The partial derivatives dY/dxd, dX/dxd, dXd/dxd, and DZ/dxd are returned.
SUBROUTINE MD_JacobianPDiscState( t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdxd, dXdxd, dXddxd, dZdxd )
   REAL(DbKi),                        INTENT(IN   ) :: t                  !< Time in seconds at operating point
   TYPE(MD_InputType),                INTENT(INOUT) :: u                  !< Inputs at operating point (may change to inout if a mesh copy is required)
   TYPE(MD_ParameterType),            INTENT(IN   ) :: p                  !< Parameters
   TYPE(MD_ContinuousStateType),      INTENT(IN   ) :: x                  !< Continuous states at operating point
   TYPE(MD_DiscreteStateType),        INTENT(IN   ) :: xd                 !< Discrete states at operating point
   TYPE(MD_ConstraintStateType),      INTENT(IN   ) :: z                  !< Constraint states at operating point
   TYPE(MD_OtherStateType),           INTENT(IN   ) :: OtherState         !< Other states at operating point
   TYPE(MD_OutputType),               INTENT(INOUT) :: y                  !< Output (change to inout if a mesh copy is required); Output fields are not used by this routine, but type is available here so that mesh parameter information (i.e., connectivity) does not have to be recalculated for dYdx.
   TYPE(MD_MiscVarType),              INTENT(INOUT) :: m                  !< Misc/optimization variables
   INTEGER(IntKi),                    INTENT(  OUT) :: ErrStat    !< Error status of the operation
   CHARACTER(*),                      INTENT(  OUT) :: ErrMsg     !< Error message if ErrStat /= ErrID_None
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dYdxd(:,:) !< Partial derivatives of output functions (Y) wrt the discrete states (xd) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXdxd(:,:) !< Partial derivatives of continuous state functions (X) wrt the  discrete states (xd) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXddxd(:,:)!< Partial derivatives of discrete state functions (Xd) wrt the discrete states (xd) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dZdxd(:,:) !< Partial derivatives of constraint state functions (Z) wrt discrete states (xd) [intent in to avoid deallocation]
   ! Initialize ErrStat
   ErrStat = ErrID_None
   ErrMsg  = ''
   IF ( PRESENT( dYdxd ) ) THEN
   END IF
   IF ( PRESENT( dXdxd ) ) THEN
   END IF
   IF ( PRESENT( dXddxd ) ) THEN
   END IF
   IF ( PRESENT( dZdxd ) ) THEN
   END IF
END SUBROUTINE MD_JacobianPDiscState
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine to compute the Jacobians of the output (Y), continuous- (X), discrete- (Xd), and constraint-state (Z) functions
!! with respect to the constraint states (z). The partial derivatives dY/dz, dX/dz, dXd/dz, and DZ/dz are returned.
SUBROUTINE MD_JacobianPConstrState( t, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg, dYdz, dXdz, dXddz, dZdz )
   REAL(DbKi),                        INTENT(IN   ) :: t                  !< Time in seconds at operating point
   TYPE(MD_InputType),                INTENT(INOUT) :: u                  !< Inputs at operating point (may change to inout if a mesh copy is required)
   TYPE(MD_ParameterType),            INTENT(IN   ) :: p                  !< Parameters
   TYPE(MD_ContinuousStateType),      INTENT(IN   ) :: x                  !< Continuous states at operating point
   TYPE(MD_DiscreteStateType),        INTENT(IN   ) :: xd                 !< Discrete states at operating point
   TYPE(MD_ConstraintStateType),      INTENT(IN   ) :: z                  !< Constraint states at operating point
   TYPE(MD_OtherStateType),           INTENT(IN   ) :: OtherState         !< Other states at operating point
   TYPE(MD_OutputType),               INTENT(INOUT) :: y                  !< Output (change to inout if a mesh copy is required); Output fields are not used by this routine, but type is available here so that mesh parameter information (i.e., connectivity) does not have to be recalculated for dYdx.
   TYPE(MD_MiscVarType),              INTENT(INOUT) :: m                  !< Misc/optimization variables
   INTEGER(IntKi),                    INTENT(  OUT) :: ErrStat    !< Error status of the operation
   CHARACTER(*),                      INTENT(  OUT) :: ErrMsg     !< Error message if ErrStat /= ErrID_None
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dYdz(:,:)  !< Partial derivatives of output functions (Y) with respect to the constraint states (z) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXdz(:,:)  !< Partial derivatives of continuous state functions (X) with respect to the constraint states (z) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dXddz(:,:) !< Partial derivatives of discrete state functions (Xd) with respect to the constraint states (z) [intent in to avoid deallocation]
   REAL(R8Ki), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: dZdz(:,:)  !< Partial derivatives of constraint state functions (Z) with respect to the constraint states (z) [intent in to avoid deallocation]
   ! local variables
   character(*), parameter                                       :: RoutineName = 'MD_JacobianPConstrState'
   ! Initialize ErrStat
   ErrStat = ErrID_None
   ErrMsg  = ''
   IF ( PRESENT( dYdz ) ) THEN
   END IF
   IF ( PRESENT( dXdz ) ) THEN
      if (allocated(dXdz)) deallocate(dXdz)
   END IF
   IF ( PRESENT( dXddz ) ) THEN
      if (allocated(dXddz)) deallocate(dXddz)
   END IF
   IF ( PRESENT(dZdz) ) THEN
   END IF
END SUBROUTINE MD_JacobianPConstrState

SUBROUTINE MD_ReadSyropeWorkingCurves(inputString, owcPath, wcFormula, k1, k2, ErrStat3, ErrMsg3)

   CHARACTER(*),      INTENT(IN)  :: inputString
   CHARACTER(*),      INTENT(OUT) :: owcPath
   CHARACTER(*),      INTENT(OUT) :: wcFormula
   REAL(DbKi),        INTENT(OUT) :: k1
   REAL(DbKi),        INTENT(OUT) :: k2

   INTEGER(IntKi),    INTENT(OUT) :: ErrStat3
   CHARACTER(*),      INTENT(OUT) :: ErrMsg3

   ! local variables
   TYPE(FileInfoType)             :: FileInfo
   CHARACTER(1024)                :: NextLine
   CHARACTER(64)                  :: OptString
   CHARACTER(256)                 :: OptValue
   CHARACTER(256)                 :: Words(2)
   LOGICAL                        :: FoundOWC
   LOGICAL                        :: FoundWCFormula
   LOGICAL                        :: FoundK1
   LOGICAL                        :: FoundK2
   CHARACTER(*), PARAMETER        :: RoutineName = 'MD_ReadSyropeWorkingCurves'

   INTEGER(IntKi)                 :: i, ios
   INTEGER(IntKi)                 :: ErrStat4
   CHARACTER(1024)                :: ErrMsg4

   ! initialize outputs
   owcPath   = ''
   wcFormula = ''
   k1        = 0.0_DbKi
   k2        = 0.0_DbKi
   ErrStat3  = ErrID_None
   ErrMsg3   = ''
   FoundOWC = .false.
   FoundWCFormula = .false.
   FoundK1 = .false.
   FoundK2 = .false.

   ! read file
   
   CALL ProcessComFile(inputString, FileInfo, ErrStat4, ErrMsg4)
   IF (ErrStat4 /= ErrID_None) THEN
      CALL SetErrStat(ErrID_Fatal, &
         'Error processing Syrope working curve file ' // TRIM(inputString) // ': ' // TRIM(ErrMsg4), &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN
   END IF

   CALL WrScr('  Loading SYROPE working curves from ' // TRIM(inputString))

   ! parse lines
   DO i = 1, FileInfo%NumLines

      NextLine = TRIM(FileInfo%Lines(i))
      IF (LEN_TRIM(NextLine) == 0) CYCLE

      OptValue = ''
      OptString = ''
      Words = ''
      CALL GetWords(NextLine, Words, 2)
      IF (LEN_TRIM(Words(1)) == 0 .OR. LEN_TRIM(Words(2)) == 0) THEN
         CALL SetErrStat(ErrID_Fatal, &
            'Failed to read options in Syrope working curve file ' // TRIM(inputString) // &
            '. Expected lines in the form "<value> <keyword>". Line was: ' // TRIM(NextLine), &
            ErrStat3, ErrMsg3, RoutineName)
         RETURN
      END IF
      OptValue = TRIM(Words(1))
      OptString = TRIM(Words(2))

      CALL Conv2UC(OptString)

      IF (OptString == 'OWC') THEN
         owcPath = TRIM(OptValue)
         FoundOWC = .true.
      ELSE IF (OptString == 'WCTYPE') THEN
         wcFormula = TRIM(OptValue)
         FoundWCFormula = .true.
      ELSE IF (OptString == 'K1') THEN
         READ(OptValue, *, IOSTAT=ios) k1
         IF (ios /= 0) THEN
            CALL SetErrStat(ErrID_Fatal, &
               'Invalid K1 value in Syrope working curve file ' // TRIM(inputString) // '.', &
               ErrStat3, ErrMsg3, RoutineName)
            RETURN
         END IF
         FoundK1 = .true.
      ELSE IF (OptString == 'K2') THEN
         READ(OptValue, *, IOSTAT=ios) k2
         IF (ios /= 0) THEN
            CALL SetErrStat(ErrID_Fatal, &
               'Invalid K2 value in Syrope working curve file ' // TRIM(inputString) // '.', &
               ErrStat3, ErrMsg3, RoutineName)
            RETURN
         END IF
         FoundK2 = .true.
      ELSE
         CALL SetErrStat(ErrID_Warn, &
            'Unknown keyword "' // TRIM(OptString) // '" in Syrope working curve file ' // TRIM(inputString) // '.', &
            ErrStat3, ErrMsg3, RoutineName)
      END IF

   END DO

   ! required checks
   IF (.NOT. FoundOWC) THEN
      CALL SetErrStat(ErrID_Fatal, &
         'OWC option not found in Syrope working curve file ' // TRIM(inputString) // '.', &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN
   END IF

   IF (.NOT. FoundWCFormula) THEN
      CALL SetErrStat(ErrID_Fatal, &
         'WCTYPE option not found in Syrope working curve file ' // TRIM(inputString) // '.', &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN
   END IF

   IF (.NOT. FoundK1) THEN
      CALL SetErrStat(ErrID_Fatal, &
         'K1 option not found in Syrope working curve file ' // TRIM(inputString) // '.', &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN
   END IF

   IF (.NOT. FoundK2) THEN
      CALL SetErrStat(ErrID_Fatal, &
         'K2 option not found in Syrope working curve file ' // TRIM(inputString) // '.', &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN
   END IF

   ! validate formula
   CALL Conv2UC(wcFormula)

   IF (wcFormula == 'LINEAR') THEN

      IF (k1 < 0.0_DbKi) THEN
         CALL SetErrStat(ErrID_Fatal, &
            'LINEAR working curve requires k1 >= 0.', &
            ErrStat3, ErrMsg3, RoutineName)
         RETURN
      END IF

   ELSE IF (wcFormula == 'QUADRATIC') THEN

      IF (k1 < 0.0_DbKi .OR. k1 >= 1.0_DbKi .OR. k2 <= 0.0_DbKi .OR. k2 > 1.0_DbKi) THEN
         CALL SetErrStat(ErrID_Fatal, &
            'QUADRATIC working curve requires 0 <= k1 < 1 and 0 < k2 <= 1.', &
            ErrStat3, ErrMsg3, RoutineName)
         RETURN
      END IF

   ELSE IF (wcFormula == 'EXP') THEN

      IF (k1 < 0.0_DbKi .OR. k1 >= 1.0_DbKi .OR. k2 <= 0.0_DbKi) THEN
         CALL SetErrStat(ErrID_Fatal, &
            'EXP working curve requires 0 <= k1 < 1 and k2 > 0.', &
            ErrStat3, ErrMsg3, RoutineName)
         RETURN
      END IF

   ELSE

      CALL SetErrStat(ErrID_Fatal, &
         'Invalid WCTYPE value "' // TRIM(wcFormula) // '" in Syrope working curve file ' // TRIM(inputString) // '.', &
         ErrStat3, ErrMsg3, RoutineName)
      RETURN

   END IF

END SUBROUTINE MD_ReadSyropeWorkingCurves

END MODULE MoorDyn
