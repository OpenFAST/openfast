!**********************************************************************************************************************************
! The WAMIT and WAMIT_Types modules make up a template for creating user-defined calculations in the FAST Modularization 
! Framework. WAMITs_Types will be auto-generated based on a description of the variables for the module.
!..................................................................................................................................
! LICENSING
! Copyright (C) 2012-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of WAMIT.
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
!    
!**********************************************************************************************************************************
MODULE WAMIT

   USE Waves
   USE WAMIT_Types 
   USE WAMIT_Interp
   USE NWTC_Library
   USE Conv_Radiation
   USE SS_Radiation
   USE SS_Excitation
   USE NWTC_FFTPACK
   USE YawOffset
   
   IMPLICIT NONE
   
   PRIVATE
   
   REAL(DbKi), PARAMETER, PRIVATE       :: OnePlusEps  = 1.0 + EPSILON(OnePlusEps)   ! The number slighty greater than unity in the precision of DbKi.

   TYPE(ProgDesc), PARAMETER            :: WAMIT_ProgDesc = ProgDesc( 'WAMIT', '', '' )

   
      ! ..... Public Subroutines ...................................................................................................

   PUBLIC :: WAMIT_Init                           ! Initialization routine
   PUBLIC :: WAMIT_End                            ! Ending routine (includes clean up)
   
   PUBLIC :: WAMIT_UpdateStates                   ! Loose coupling routine for solving for constraint states, integrating 
                                                    !   continuous states, and updating discrete states
   PUBLIC :: WAMIT_CalcOutput                     ! Routine for computing outputs
   
   PUBLIC :: WAMIT_CalcConstrStateResidual        ! Tight coupling routine for returning the constraint state residual
   PUBLIC :: WAMIT_CalcContStateDeriv             ! Tight coupling routine for computing derivatives of continuous states
   PUBLIC :: WAMIT_UpdateDiscState                ! Tight coupling routine for updating discrete states
        
   INTERFACE GetAngleInRange
      MODULE PROCEDURE GetAngleInRangeR4
      MODULE PROCEDURE GetAngleInRangeR8
   END INTERFACE GetAngleInRange

CONTAINS

!----------------------------------------------------------------------------------------------------------------------------------
!> This routine transforms  WAMIT input file data from a local (heading-angle, based) coordinate system to the global system. 
   subroutine TransformWAMITMatrices( p, RotZ, M )
!..................................................................................................................................

      TYPE(WAMIT_ParameterType), intent(in   ) :: p        ! Parameters
      real(R8Ki),                intent(in   ) :: RotZ(:)  ! NBody heading angles (radians)
      real(SiKi),                intent(inout) :: M(:,:)   ! Matrix data to be transformed, if NBodyMOD = 1 and NBody > 1 then we will be transforming the individual sub (6+NAddDOF)x(6+NAddDOF) matrices
      
      integer(IntKi)   :: i,j,ii,jj,iSub,jSub
      real(R8Ki)       :: Rj(6,6)
      real(R8Ki)       :: Ri(6,6)
      
      do j = 1, p%NBody

         jSub = p%BDOFStrt(j)

         Rj(1,:) = [ cos(RotZ(j)), sin(RotZ(j)), 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
         Rj(2,:) = [-sin(RotZ(j)), cos(RotZ(j)), 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
         Rj(3,:) = [     0.0_R8Ki,     0.0_R8Ki, 1.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
         Rj(4,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki, cos(RotZ(j)), sin(RotZ(j)), 0.0_R8Ki]
         Rj(5,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki,-sin(RotZ(j)), cos(RotZ(j)), 0.0_R8Ki]
         Rj(6,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 1.0_R8Ki]

         do i = 1, p%NBody

            if ( (.not. EqualRealNos(RotZ(i), 0.0_R8Ki)) .or. (.not. EqualRealNos(RotZ(j), 0.0_R8Ki)) ) then

               iSub = p%BDOFStrt(i)

               Ri(1,:) = [ cos(RotZ(i)), sin(RotZ(i)), 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
               Ri(2,:) = [-sin(RotZ(i)), cos(RotZ(i)), 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
               Ri(3,:) = [     0.0_R8Ki,     0.0_R8Ki, 1.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki]
               Ri(4,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki, cos(RotZ(i)), sin(RotZ(i)), 0.0_R8Ki]
               Ri(5,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki,-sin(RotZ(i)), cos(RotZ(i)), 0.0_R8Ki]
               Ri(6,:) = [     0.0_R8Ki,     0.0_R8Ki, 0.0_R8Ki,     0.0_R8Ki,     0.0_R8Ki, 1.0_R8Ki]

               ! Rigid-body to rigid-body modes
               M(iSub:iSub+5,jSub:jSub+5)                   = matmul( transpose(Ri), matmul( M(iSub:iSub+5,jSub:jSub+5),        Rj ) )
               ! Rigid-body to generalized modes
               if ( p%NAddDOF(i) > 0_IntKi ) then
                  M(iSub+6:iSub+5+p%NAddDOF(i),jSub:jSub+5) = matmul(                M(iSub+6:iSub+5+p%NAddDOF(i),jSub:jSub+5), Rj   )
               end if
               ! Generalized to rigid-body modes
               if ( p%NAddDOF(j) > 0_IntKi ) then
                  M(iSub:iSub+5,jSub+6:jSub+5+p%NAddDOF(j)) = matmul( transpose(Ri), M(iSub:iSub+5,jSub+6:jSub+5+p%NAddDOF(j))       )
               end if
               ! No transformation needed for generalized to generalized modes

            end if

         end do

      end do

   end subroutine TransformWAMITMatrices
   
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is called at the start of the simulation to perform initialization steps. 
!! The parameters are set here and not changed during the simulation.
!! The initial states and initial guess for the input are defined.
SUBROUTINE WAMIT_Init( InitInp, u, p, x, xd, z, OtherState, y, m, Interval, ErrStat, ErrMsg )
!..................................................................................................................................

      TYPE(WAMIT_InitInputType),       INTENT(INOUT)  :: InitInp       !< Input data for initialization routine.  NOTE: we need INOUT because we may be moving the allocation of SS_Excitation data
      TYPE(WAMIT_InputType),           INTENT(  OUT)  :: u             !< An initial guess for the input; input mesh must be defined
      TYPE(WAMIT_ParameterType),       INTENT(  OUT)  :: p             !< Parameters      
      TYPE(WAMIT_ContinuousStateType), INTENT(  OUT)  :: x             !< Initial continuous states
      TYPE(WAMIT_DiscreteStateType),   INTENT(  OUT)  :: xd            !< Initial discrete states
      TYPE(WAMIT_ConstraintStateType), INTENT(  OUT)  :: z             !< Initial guess of the constraint states
      TYPE(WAMIT_OtherStateType),      INTENT(  OUT)  :: OtherState    !< Initial other states            
      TYPE(WAMIT_OutputType),          INTENT(  OUT)  :: y             !< Initial system outputs (outputs are not calculated; 
                                                                       !!   only the output mesh is initialized)
      TYPE(WAMIT_MiscVarType),         INTENT(  OUT)  :: m             !< Initial misc/optimization variables            
      REAL(DbKi),                      INTENT(IN   )  :: Interval      !< Coupling interval in seconds: the rate that 
                                                                       !!   (1) WAMIT_UpdateStates() is called in loose coupling &
                                                                       !!   (2) WAMIT_UpdateDiscState() is called in tight coupling.
                                                                       !!   Input is the suggested time from the glue code; 
                                                                       !!   Output is the actual coupling interval that will be used 
                                                                       !!   by the glue code.
      INTEGER(IntKi),                  INTENT(  OUT)  :: ErrStat       !< Error status of the operation
      CHARACTER(*),                    INTENT(  OUT)  :: ErrMsg        !< Error message if ErrStat /= ErrID_None


     
         
      
         ! These are dummy variables to satisfy the framework, but are not used 
      TYPE(Conv_Rdtn_InitInputType)            :: Conv_Rdtn_InitInp                     ! Local version of the initialization data for the radiation module
      TYPE(Conv_Rdtn_InitOutputType)           :: Conv_Rdtn_InitOut                     ! Initialization Outputs from the Conv_Rdtn module initialization
      !TYPE(Conv_Rdtn_InitOutputType)          :: Conv_RdtnInitOutData                     
      TYPE(SS_Rad_InitInputType)               :: SS_Rdtn_InitInp                       ! Local version of the initialization data for the radiation module
      TYPE(SS_Rad_InitOutputType)              :: SS_Rdtn_InitOut                       ! Initialization Outputs from the SS_Rdtn module initialization
      TYPE(SS_Exc_InitInputType)               :: SS_Exctn_InitInp                       ! Local version of the initialization data for the SS wave excitation module
      TYPE(SS_Exc_InitOutputType)              :: SS_Exctn_InitOut                       ! Initialization Outputs from the SS wave excitation module initialization
     
       
         ! Local Variables
      REAL(DbKi)                             :: Interval_Sub                         ! Local timestep for the SS_Rad and SS_Exc modules, based on RdtnDT   
      COMPLEX(SiKi), ALLOCATABLE             :: HdroExctn (:,:,:)                    ! Frequency- and direction-dependent complex hydrodynamic wave excitation force per unit wave amplitude vector (kg/s^2, kg-m/s^2)
      COMPLEX(SiKi), ALLOCATABLE             :: WaveExctnC(:,:,:)                    ! Discrete Fourier transform of the instantaneous value of the total excitation force on the support platfrom from incident waves (N, N-m)
      COMPLEX(SiKi), ALLOCATABLE             :: WaveExctnCGrid(:,:,:,:)              ! Discrete Fourier transform of the instantaneous value of the total excitation force on the grid points from incident waves (N, N-m)
      REAL(ReKi)                             :: DffrctDim (6)                        ! Matrix used to redimensionalize WAMIT hydrodynamic wave excitation force  output (kg/s^2, kg-m/s^2            )
      REAL(ReKi)                             :: DffrctDimAdd                         ! Redimensionalization factor for WAMIT hydrodynamic wave excitation force  output for generalized DOF
      REAL(SiKi), ALLOCATABLE                :: HdroAddMs (:,:,:)                    ! The frequency-dependent hydrodynamic added mass matrix from the radiation problem (kg  , kg-m  , kg-m^2  )
      REAL(SiKi), ALLOCATABLE                :: HdroDmpng (:,:,:)                    ! The frequency-dependent hydrodynamic damping    matrix from the radiation problem (kg/s, kg-m/s, kg-m^2/s)
      REAL(SiKi), ALLOCATABLE                :: HdroFreq  (:)                        ! Frequency components inherent in the hydrodynamic added mass matrix, hydrodynamic daming matrix, and complex wave excitation force per unit wave amplitude vector (rad/s)
      REAL(SiKi), ALLOCATABLE                :: HdroWvDir (:)                        ! Incident wave propagation heading direction components inherent in the complex wave excitation force per unit wave amplitude vector (degrees)
      REAL(ReKi)                             :: HighFreq                             ! The highest frequency component in the WAMIT file, not counting infinity.
      REAL(SiKi)                             :: Omega                                ! Wave frequency (rad/s)
      REAL(ReKi)                             :: PRPHdg                               ! Platform reference heading (rad)
      REAL(ReKi)                             :: PrvDir                               ! The value of TmpDir from the previous line (degrees)
      REAL(ReKi)                             :: PrvPer                               ! The value of TmpPer from the previous line (sec    )
      REAL(ReKi)                             :: SttcDim   (6,6)                      ! Matrix used to redimensionalize WAMIT hydrostatic  restoring              output (kg/s^2, kg-m/s^2, kg-m^2/s^2)
      REAL(ReKi)                             :: SttcDimAdd                           ! Redimensionalization factor for WAMIT hydrostatic  restoring              output for generalized DOF
      REAL(ReKi)                             :: RdtnDim   (6,6)                      ! Matrix used to redimensionalize WAMIT hydrodynamic added mass and damping output (kg    , kg-m    , kg-m^2    )
      REAL(ReKi)                             :: RdtnDimAdd                           ! Redimensionalization factor for WAMIT hydrodynamic added mass and damping output for generalized DOF
      REAL(ReKi)                             :: TmpData1                             ! A temporary           value  read in from a WAMIT file (-      )
      REAL(ReKi)                             :: TmpData2                             ! A temporary           value  read in from a WAMIT file (-      )
      REAL(ReKi)                             :: TmpDir                               ! A temporary direction        read in from a WAMIT file (degrees)
      REAL(ReKi)                             :: TmpIm                                ! A temporary imaginary value  read in from a WAMIT file (-      ) - stored as a REAL value
      REAL(ReKi)                             :: TmpPer                               ! A temporary period           read in from a WAMIT file (sec    )
      REAL(ReKi)                             :: TmpRe                                ! A temporary real      value  read in from a WAMIT file (-      )
      REAL(SiKi)                             :: TmpCoord(2)                          ! A temporary real array to hold the (Omega,WaveDir) pair for interpolation
      COMPLEX(SiKi),ALLOCATABLE              :: tmpComplexArr(:)                     ! A temporary array (0:NStepWave2-1) for FFT use. 
      REAL(ReKi), ALLOCATABLE                :: WAMITFreq (:)                        ! Frequency      components as ordered in the WAMIT output files (rad/s  )
      REAL(ReKi), ALLOCATABLE                :: WAMITPer  (:)                        ! Period         components as ordered in the WAMIT output files (sec    )
      REAL(ReKi), ALLOCATABLE                :: WAMITWvDir(:)                        ! Wave direction components as ordered in the WAMIT output files (degrees)

      INTEGER                                :: I,iGrid,iX,iY,iHdg,iBdy,iStp,iDOF    ! Generic index
      INTEGER                                :: InsertInd                            ! The lowest sorted index whose associated frequency component is higher than the current frequency component -- this is to sort the frequency components from lowest to highest
      INTEGER                                :: J                                    ! Generic index
      INTEGER                                :: K                                    ! Generic index
      INTEGER                                :: LastInd                              ! Index into the arrays saved from the last call as a starting point for this call
      INTEGER                                :: LastInd2(2)                          ! Index into the arrays saved from the last call as a starting point for this call. 2D
      INTEGER                                :: NInpFreq                             ! Number of input frequency components inherent in the hydrodynamic added mass matrix, hydrodynamic daming matrix, and complex wave excitation force per unit wave amplitude vector (-)
      INTEGER                                :: NInpWvDir                            ! Number of input incident wave propagation heading direction components inherent in the complex wave excitation force per unit wave amplitude vector (-)
      INTEGER,    ALLOCATABLE                :: SortFreqInd (:)                      ! The array of indices such that WAMITFreq (SortFreqInd (:)) is sorted from lowest to highest frequency (-)
      INTEGER,    ALLOCATABLE                :: SortWvDirInd(:)                      ! The array of indices such that WAMITWvDir(SortWvDirInd(:)) is sorted from lowest to highest agnle     (-)
      INTEGER                                :: Sttus                                ! Status returned by an attempted allocation or READ.
      INTEGER                                :: UnW1                                 ! I/O unit number for the WAMIT output file with the .1   extension; this file contains the linear, nondimensionalized, frequency-dependent solution to the radiation   problem.
      INTEGER                                :: UnW3                                 ! I/O unit number for the WAMIT output file with the .3/.3sc extension; this file contains the linear, nondimensionalized, frequency-dependent solution to the diffraction problem.
      INTEGER                                :: UnWh                                 ! I/O unit number for the WAMIT output file with the .hst extension; this file contains the linear, nondimensionalized hydrostatic restoring matrix.

      LOGICAL                                :: FirstFreq                            ! When .TRUE., indicates we're still looping through the first frequency component.
      LOGICAL                                :: FirstPass                            ! When .TRUE., indicates we're on the first pass through a loop.
      LOGICAL                                :: InfFreq                              ! When .TRUE., indicates that the infinite-frequency limit of added mass is contained within the WAMIT output files.
      LOGICAL                                :: NewPer                               ! When .TRUE., indicates that the period has just changed.
      LOGICAL                                :: ZeroFreq                             ! When .TRUE., indicates that the zero    -frequency limit of added mass is contained within the WAMIT output files.
      
      CHARACTER(MaxFileInfoLineLen)          :: Line                                 ! String to temporarily hold the value of a line within a WAMIT output file.

      TYPE(FFT_DataType)                     :: FFT_Data                             ! the instance of the FFT module we're using
      integer(IntKi)                         :: iSub, jSub                           ! indices into the 6x6 sub-matrices used to redimensionalize the WAMIT data (Needed because NBodyMod=1 could have WAMIT matrices which are 6N x 6N)
      integer(IntKi)                         :: iBody                                ! WAMIT body index
      real(ReKi)                             :: BdyPos0(3)                           ! Initial translational displacement of the WAMIT body
      real(R8Ki)                             :: orientation(3,3)                     ! Initial orientation of the WAMIT body 
      real(R8Ki)                             :: theta(3)                             ! Euler angle rotations of the WAMIT body
      real(ReKi)                             :: WaveNmbr                             ! Frequency-dependent wave number
      COMPLEX(SiKi)                          :: Fxy                                  ! Phase correction term for Wave excitation forces
      real(ReKi)                             :: tmpAngle                             ! Frequency and heading and platform offset dependent phase shift angle for Euler's Equation e^(-j*tmpAngle)
      real(SiKi)                             :: tmpVec3(3)
      REAL(ReKi)                             :: RotateZdegOffset                     ! PtfmRefZtRot converted to degrees
      REAL(SiKi)                             :: MinAllowedWvDir                      ! Minimum allowed wave heading in the global frame
      REAL(SiKi)                             :: MaxAllowedWvDir                      ! Maximum allowed wave heading in the global frame
      REAL(SiKi)                             :: unusedReal
      REAL(SiKi)                             :: tmpDir2
      REAL(SiKi)                             :: AvgInpWvDirSpcg                      ! Average spacing of input wave directions used to check for potential gaps (deg)
      LOGICAL                                :: dirInRange
      REAL(SiKi),              PARAMETER     :: WvDirTol = 0.001                     ! Tolerance for wave heading in degrees
         ! Error handling
      CHARACTER(ErrMsgLen)                   :: ErrMsg2                              ! Temporary error message for calls
      INTEGER(IntKi)                         :: ErrStat2                             ! Temporary error status for calls
      COMPLEX(SiKi)                          :: Ctmp1, Ctmp2, Ctmp4, Ctmp5           ! Temporary COMPLEX transformation terms
      character(*), parameter                :: RoutineName = 'WAMIT_Init'

      character(4)                           :: dot3ext

         ! Initialize data
         
      HighFreq    = 0.0
      UnW1        = -1
      UnW3        = -1
      UnWh        = -1
      LastInd     = 1
      LastInd2    = 0
      InfFreq     = .FALSE.    
      ZeroFreq    = .FALSE.
      
      
         ! Initialize ErrStat
         
      ErrStat  = ErrID_None         
      ErrMsg   = ""               
      
         ! Copy Output Init data from Waves Module Init call
      p%ExctnMod     = InitInp%ExctnMod
      p%ExctnDisp    = InitInp%ExctnDisp
      p%ExctnCutOff  = InitInp%ExctnCutOff
      p%NExctnHdg    = InitInp%NExctnHdg
      p%NBodyMod     = InitInp%NBodyMod
      p%NBody        = InitInp%NBody            ! In the context of this WAMIT object NBody is 1 if NBodyMod > 1 [there are NBody different WAMIT objects in this case]
      p%WaveField   => InitInp%WaveField
      p%PtfmYMod     = InitInp%PtfmYMod
      
      ! Set up wave excitation grid - Can no longer use the WaveField parameters due to different headings
      ! Copy WaveField grid parameters
      call GridInterp_CopyParam(p%WaveField%VolGridParams, p%ExctnGridParams, 0, ErrStat2, ErrMsg2); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if ( p%ExctnDisp == 0 ) then
         p%ExctnGridParams%n(2:3)     =  1_IntKi
         p%ExctnGridParams%delta(2:3) =  0.0_SiKi
         p%ExctnGridParams%pZero(2:3) =  0.0_SiKi
      end if
      ! Set the fourth index based on PRP heading
      if ( InitInp%PtfmYMod .EQ. 0) then      ! Constant reference yaw offset
         p%NExctnHdg = 0_IntKi
         p%ExctnGridParams%delta(4) = 0.0
         p%ExctnGridParams%pZero(4) = InitInp%PtfmRefY
      else if ( InitInp%PtfmYMod .EQ. 1 ) then      ! Drifting reference yaw offset
         p%ExctnGridParams%delta(4) =  TwoPi/Real(MAX(p%NExctnHdg,1_IntKi),ReKi)
         p%ExctnGridParams%pZero(4) = -Pi
      end if
      p%ExctnGridParams%n(4)    =  p%NExctnHdg+1

         ! This module's implementation requires that if NBodyMod = 2 or 3, then there is one instance of a WAMIT module for each body, therefore, HydroDyn may have NBody > 1, but this WAMIT module will have NBody = 1
      if ( (p%NBodyMod > 1) .and. (p%NBody > 1) ) then
         CALL SetErrStat( ErrID_Fatal, "DEVELOPER ERROR: If NBodyMod = 2 or 3, then NBody for the a WAMIT object must be equal to 1", ErrStat, ErrMsg, RoutineName) 
         return
      end if     

      call AllocAry( p%NAddDOF , p%NBody, 'p%NAddDOF' , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( p%BDOFStrt, p%NBody, 'p%BDOFStrt', ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      p%NAddDOF   = InitInp%NAddDOF
      p%NDOF      = 0_IntKi
      do iBody = 1, p%NBody
         p%BDOFStrt(iBody) = p%NDOF + 1_IntKi
         p%NDOF = p%NDOF + 6_IntKi + p%NAddDOF(iBody)
      end do
      p%HasAddDOF = ( p%NDOF > 6*p%NBody )
      
      call AllocAry( p%FKMod , p%NBody, 'p%FKMod' , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      p%FKMod = InitInp%FKMod
      if (all(p%FKMod==FKMod_full)) then
         dot3ext = '.3sc'
      else if (all(p%FKMod==FKMod_none)) then
         dot3ext = '.3'
      else
         ErrStat = ErrID_Fatal
         ErrMsg = RoutineName//": When simulating multiple potential-flow bodies with NBodyMod=1, all bodies must have the same FKMod. "
         call cleanup()
         return
      end if

         ! Allocate misc var and parameter vectors/matrices
      call AllocAry( p%F_HS_Moment_Offset,  6, p%NBody, 'p%F_HS_Moment_Offset', ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( m%F_HS              ,  p%NDOF, 'm%F_HS'              , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( m%F_Waves1          ,  p%NDOF, 'm%F_Waves1'          , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( m%F_Rdtn            ,  p%NDOF, 'm%F_Rdtn'            , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( m%F_PtfmAM          ,  p%NDOF, 'm%F_PtfmAM'          , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( p%HdroAdMsI,    p%NDOF,p%NDOF, 'p%HdroAdMsI'         , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      call AllocAry( p%HdroSttc ,    p%NDOF,p%NDOF, 'p%HdroSttc'          , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)

         ! Allocate input/output arrays
      if ( p%HasAddDOF ) then
         call AllocAry( u%qAddDOF,       p%NDOF-6*p%NBody, 'u%qAddDOF'       , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         call AllocAry( u%qAddDOFDot,    p%NDOF-6*p%NBody, 'u%qAddDOFDot'    , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         call AllocAry( u%qAddDOFDotDot, p%NDOF-6*p%NBody, 'u%qAddDOFDotDot' , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         call AllocAry( y%FAddDOF,       p%NDOF-6*p%NBody, 'y%FAddDOF'       , ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      end if

      do iBody = 1, p%NBody
         if (p%FKMod(iBody)==FKMod_full) then
            p%F_HS_Moment_Offset(:,iBody) = 0.0_ReKi
         else
            p%F_HS_Moment_Offset(1,iBody) = 0.0_ReKi
            p%F_HS_Moment_Offset(2,iBody) = 0.0_ReKi
            p%F_HS_Moment_Offset(3,iBody) =  p%WaveField%RhoXg*InitInp%PtfmVol0(iBody)                                             ! except for the hydrostatic buoyancy force from Archimede's Principle when the support platform is in its undisplaced position
            p%F_HS_Moment_Offset(4,iBody) =  p%WaveField%RhoXg*InitInp%PtfmVol0(iBody)*( InitInp%PtfmCOByt(iBody) - InitInp%PtfmRefyt(iBody)  )  ! and the moment about X due to the COB being offset from the local WAMIT reference point
            p%F_HS_Moment_Offset(5,iBody) = -p%WaveField%RhoXg*InitInp%PtfmVol0(iBody)*( InitInp%PtfmCOBxt(iBody) - InitInp%PtfmRefxt(iBody)  )  ! and the moment about Y due to the COB being offset from the localWAMIT reference point
            p%F_HS_Moment_Offset(6,iBody) = 0.0_ReKi
         end if
      end do 
         
         ! Tell our nice users what is about to happen that may take a while:

      CALL WrScr ( ' Reading in WAMIT output with root name "'//TRIM(InitInp%WAMITFile)//'".' )

         ! Let's set up the matrices used to redimensionalize the hydrodynamic data
         !   from WAMIT; all these matrices are symmetric and need to be used with
         !   element-by-element multiplication, instead of matrix-by-matrix
         !   multiplication:

      SttcDim(1,1) = p%WaveField%RhoXg  *InitInp%WAMITULEN**2  ! Force-translation
      SttcDim(1,4) = p%WaveField%RhoXg  *InitInp%WAMITULEN**3  ! Force-rotation/Moment-translation - Hydrostatic restoring
      SttcDim(4,4) = p%WaveField%RhoXg  *InitInp%WAMITULEN**4  ! Moment-rotation

      RdtnDim(1,1) = p%WaveField%WtrDens*InitInp%WAMITULEN**3  ! Force-translation
      RdtnDim(1,4) = p%WaveField%WtrDens*InitInp%WAMITULEN**4  ! Force-rotation/Moment-translation - Hydrodynamic added mass and damping
      RdtnDim(4,4) = p%WaveField%WtrDens*InitInp%WAMITULEN**5  ! Moment-rotation

      DffrctDim(1) = p%WaveField%RhoXg  *InitInp%WAMITULEN**2  ! Force-translation - Hydrodynamic wave excitation force
      DffrctDim(4) = p%WaveField%RhoXg  *InitInp%WAMITULEN**3  ! Moment-rotation

      DO I = 1,3     ! Loop through all force-translation elements (rows)

         DO J = 1,3  ! Loop through all force-translation elements (columns)

            SttcDim(I,J) = SttcDim(1,1)

            RdtnDim(I,J) = RdtnDim(1,1)

         END DO       ! J - All force-translation elements (columns)

         DffrctDim (I  ) = DffrctDim(1)

      END DO          ! I - All force-translation elements (rows)

      DO I = 1,3     ! Loop through all force-rotation/moment-translation elements (rows/columns)

         DO J = 4,6  ! Loop through all force-rotation/moment-translation elements (columns/rows)

            SttcDim(I,J) = SttcDim(1,4)
            SttcDim(J,I) = SttcDim(1,4)

            RdtnDim(I,J) = RdtnDim(1,4)
            RdtnDim(J,I) = RdtnDim(1,4)

         END DO       ! J - All force-rotation/moment-translation elements (rows/columns)

      END DO          ! I - All force-rotation/moment-translation elements (columns/rows)

      DO I = 4,6     ! Loop through all moment-rotation elements (rows)

         DO J = 4,6  ! Loop through all moment-rotation elements (columns)

            SttcDim(I,J) = SttcDim(4,4)

            RdtnDim(I,J) = RdtnDim(4,4)

         END DO       ! J - All moment-rotation elements (columns)

         DffrctDim (I  ) = DffrctDim(4)

      END DO          ! I - All moment-rotation elements (rows)

      ! For additional generalized DOF - requires WAMITULEN = 1.0
      SttcDimAdd   = p%WaveField%RhoXg
      RdtnDimAdd   = p%WaveField%WtrDens
      DffrctDimAdd = p%WaveField%RhoXg

         ! Let's read in and redimensionalize the hydrodynamic data from the WAMIT
         !   output files:



         ! Linear restoring from the hydrostatics problem:
<<<<<<< HEAD
=======

      CALL GetNewUnit( UnWh, ErrStat2, ErrMsg2 )
      CALL OpenFInpFile ( UnWh, TRIM(InitInp%WAMITFile)//'.hst', ErrStat2, ErrMsg2 ); IF (Failed()) RETURN  ! Open file.
>>>>>>> OpenFAST/main
      p%HdroSttc (:,:) = 0.0 ! Initialize to zero

      if (p%FKMod(1)==FKMod_none) then ! Currently requires all coupled bodies to have the same FKMod

         CALL OpenFInpFile ( UnWh, TRIM(InitInp%WAMITFile)//'.hst', ErrStat2, ErrMsg2 ); IF (Failed()) RETURN  ! Open file.

         DO    ! Loop through all rows in the file

            READ (UnWh,*,IOSTAT=Sttus)  I, J, TmpData1   ! Read in the row index, column index, and nondimensional data from the WAMIT file

            IF ( Sttus == 0 )  THEN                ! .TRUE. when data is read in successfully

<<<<<<< HEAD
            ! In case NBodyMod = 1, we now have WAMIT matrices which are potentially larger than 6x6, so we need to determine how the SttcDim multiplier matrix (a 6x6)
            !   should be applied to the larger WAMIT matrix.
=======
            IF ( I < 1 .or. J < 1 .or. I > p%NDOF .or. J > p%NDOF ) THEN
               CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.hst'//'" contains mode indices outside the expected range of 1 to '//trim(num2lstr(p%NDOF))//'. ', ErrStat, ErrMsg, RoutineName)
               CALL Cleanup()
               RETURN
            END IF
            
            IF ( p%HasAddDOF ) THEN
>>>>>>> OpenFAST/main

               IF ( I > p%NDOF .or. J > p%NDOF ) THEN
                  CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.hst'//'" contains more modes than expected ('//trim(num2lstr(p%NDOF))//'). ', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

               IF ( p%HasAddDOF ) THEN

                  p%HdroSttc (I,J) = TmpData1*SttcDimAdd      ! Redimensionalize the data and place it at the appropriate location within the array

               ELSE

                  iSub = mod(I-1,6)+1                         ! Finds the 6x6 sub-matrix indexing for the SttcDim multiplier matrix
                  jSub = mod(J-1,6)+1

                  p%HdroSttc (I,J) = TmpData1*SttcDim(iSub,jSub)    ! Redimensionalize the data and place it at the appropriate location within the array

               END IF

            ELSE                                           ! We must have reached the end of the file, so stop reading in data

               EXIT

            END IF

         END DO ! End loop through all rows in the file

         CLOSE ( UnWh ) ! Close file.

<<<<<<< HEAD
            ! need to transform p%HdroSttc when PtfmRefztRot is nonzero per plan
         call TransformWAMITMatrices( p, InitInp%PtfmRefztRot, p%HdroSttc )
=======
         END IF

      END DO ! End loop through all rows in the file

      CLOSE ( UnWh ) ! Close file.
      UnWh = -1

         ! need to transform p%HdroSttc when PtfmRefztRot is nonzero per plan
      call TransformWAMITMatrices( p, InitInp%PtfmRefztRot, p%HdroSttc )
>>>>>>> OpenFAST/main

      end if


         ! Linear, frequency-dependent hydrodynamic added mass and damping from the
         !   radiation problem:

      CALL GetNewUnit( UnW1, ErrStat2, ErrMsg2 )
      CALL OpenFInpFile ( UnW1, TRIM(InitInp%WAMITFile)//'.1', ErrStat2, ErrMsg2   )  ! Open file.
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)      
         IF ( ErrStat >= AbortErrLev )  THEN
            CALL Cleanup()
            RETURN
         END IF


         ! First find the number of input frequency components inherent in the
         !   hydrodynamic added mass matrix, hydrodynamic daming matrix, and complex
         !   wave excitation force per unit wave amplitude vector:

      NInpFreq  = 0        ! Initialize to zero
      PrvPer    = 0.0      ! Initialize to a don't care
      FirstPass = .TRUE.   ! Initialize to .TRUE. for the first pass

      DO    ! Loop through all rows in the file


         READ (UnW1,*,IOSTAT=Sttus)  TmpPer  ! Read in only the period from the WAMIT file

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully

            IF ( FirstPass .OR. ( TmpPer /= PrvPer ) )  THEN   ! .TRUE. if we are on the first pass or if the period currently read in is different than the previous period read in; thus we found a new frequency in the WAMIT file!
               NInpFreq  = NInpFreq + 1      ! Since we found a new frequency, count it in the total
               PrvPer    = TmpPer            ! Store the current period as the previous period for the next pass
               FirstPass = .FALSE.           ! Sorry, you can only have one first pass
            END IF

         ELSE                    ! We must have reached the end of the file, so stop reading in data  !bjj -- this isn't necessarially true....

            EXIT

         END IF


      END DO ! End loop through all rows in the file


      REWIND (UNIT=UnW1)   ! REWIND the file so we can read it in a second time.


      ! Now that we know how many frequencies there are, we can ALLOCATE the arrays
      !   to store the frequencies and frequency-dependent hydrodynamic added mass
      !   and damping matrices:

      CALL AllocAry( WAMITFreq,    NInpFreq,    'WAMITFreq',    ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL AllocAry( WAMITPer,     NInpFreq,    'WAMITPer',     ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL AllocAry( SortFreqInd,  NInpFreq,    'SortFreqInd',  ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL AllocAry( HdroFreq,     NInpFreq,    'HdroFreq',     ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL AllocAry( HdroAddMs,    NInpFreq, p%NDOF, p%NDOF, 'HdroAddMs', ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      CALL AllocAry( HdroDmpng,    NInpFreq, p%NDOF, p%NDOF, 'HdroDmpng', ErrStat2, ErrMsg2 ); CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            
         IF ( ErrStat >= AbortErrLev )  THEN
            CALL Cleanup()
            RETURN
         END IF



         ! Now find out how the frequencies are ordered in the file.  When we read in
         !   the added mass and damping matrices, we need to have them sorted by
         !   increasing frequency.  Thus, find the array of indices, SortFreqInd(),
         !   such that WAMITFreq(SortFreqInd(:)) is sorted from lowest to highest
         !   frequency:

      K         = 0        ! Initialize to zero
      PrvPer    = 0.0      ! Initialize to a don't care
      FirstPass = .TRUE.   ! Initialize to .TRUE. for the first pass

      DO    ! Loop through all rows in the file


         READ (UnW1,*,IOSTAT=Sttus)  TmpPer  ! Read in only the period from the WAMIT file

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully

            IF ( FirstPass .OR. ( TmpPer /= PrvPer ) )  THEN   ! .TRUE. if we are on the first pass or if the period currently read in is different than the previous period read in; thus we found a new frequency in the WAMIT file!

               K               = K + 1       ! This is current count of which frequency component we are on
               PrvPer          = TmpPer      ! Store the current period as the previous period for the next pass
               FirstPass       = .FALSE.     ! Sorry, you can only have one first pass

               WAMITPer    (K) = TmpPer         ! Store the periods                         in the order they appear in the WAMIT file
               IF (     TmpPer <  0.0 )  THEN   ! Periods less than zero in WAMIT represent infinite period = zero frequency
                  WAMITFreq(K) = 0.0
                  ZeroFreq     = .TRUE.
               ELSEIF ( TmpPer == 0.0 )  THEN   ! Periods equal to  zero in WAMIT represent infinite frequency
                  WAMITFreq(K) = HUGE(TmpPer)   ! Use HUGE() to approximate infinity in the precision of ReKi
                  InfFreq      = .TRUE.
               ELSE                             ! We must have positive, non-infinite frequency
                  WAMITFreq(K) = TwoPi/TmpPer   ! Store the periods as frequencies in rad/s in the order they appear in the WAMIT file
                  HighFreq     = MAX( HighFreq, WAMITFreq(K) ) ! Find the highest frequency (HighFreq) in the WAMIT output file, not counting infinity (even if the infinite frequency limit is in the file).
               END IF

               InsertInd       = K           ! Initialize as the K'th component
               DO I = 1,K-1   ! Loop throuh all previous frequencies
                  IF ( ( WAMITFreq(I) > WAMITFreq(K) ) )  THEN ! .TRUE. if a previous frequency component is higher than the current frequency component
                     InsertInd      = MIN( InsertInd, SortFreqInd(I) )  ! Store the lowest sorted index whose associated frequency component is higher than the current frequency component
                     SortFreqInd(I) = SortFreqInd(I) + 1                ! Shift all of the sorted indices up by 1 whose associated frequency component is higher than the current frequency component
                  END IF
               END DO          ! I - All previous frequencies
               SortFreqInd(K)  = InsertInd   ! Store the index such that WAMITFreq(SortFreqInd(:)) is sorted from lowest to highest frequency

            END IF

         ELSE                    ! We must have reached the end of the file, so stop reading in data

            EXIT

         END IF


      END DO ! End loop through all rows in the file


      REWIND (UNIT=UnW1)   ! REWIND the file so we can read it in a third time.  (This is getting ridiculous!)


         ! Now we can finally read in the frequency-dependent added mass and damping
         !   matrices; only store the upper-triangular portions (diagonal and above)
         !   of these matrices:

      K              = 0      ! Initialize to zero
      PrvPer         = 0.0    ! Initialize to a don't care
      FirstPass      = .TRUE. ! Initialize to .TRUE. for the first pass

      HdroAddMs = 0.0    ! Initialize to zero
      HdroDmpng = 0.0    ! Initialize to zero

      DO    ! Loop through all rows in the file


         READ (UnW1,'(A)',IOSTAT=Sttus)  Line   ! Read in the entire line

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully


            IF ( LEN_TRIM(Line) == 0 ) CYCLE    ! Skip blank lines (the list-directed reads of the first two passes skip them too)
            READ (Line,*,IOSTAT=Sttus)  TmpPer  ! Read in only the period from the WAMIT file
            IF ( Sttus /= 0 ) THEN
               CALL SetErrStat( ErrID_Fatal, 'Error reading the period from WAMIT file "'//TRIM(InitInp%WAMITFile)//'.1".', ErrStat, ErrMsg, RoutineName)
               CALL Cleanup()
               RETURN
            END IF


            IF ( FirstPass .OR. ( TmpPer /= PrvPer ) )  THEN   ! .TRUE. if we are on the first pass or if the period currently read in is different than the previous period read in; thus we found a new frequency in the WAMIT file!

               K              = K + 1           ! This is current count of which frequency component we are on
               PrvPer         = TmpPer          ! Store the current period as the previous period for the next pass
               FirstPass      = .FALSE.         ! Sorry, you can only have one first pass

               IF (     TmpPer <  0.0 )  THEN   ! Periods less than zero in WAMIT represent infinite period = zero frequency
                  HdroFreq (SortFreqInd(K)) = 0.0
               ELSEIF ( TmpPer == 0.0 )  THEN   ! Periods equal to  zero in WAMIT represent infinite frequency; a value slightly larger than HighFreq is returned to approximate infinity while still maintaining an effective interpolation later on.
                  HdroFreq (SortFreqInd(K)) = NEAREST( REAL(HighFreq,SiKi), 1.0_SiKi ) ! Set the infinite frequency to the next value larger than HighFreq in the precision of HdroFreq
               ELSE                             ! We must have positive, non-infinite frequency
                  HdroFreq (SortFreqInd(K)) = TwoPi/TmpPer  ! Convert the period in seconds to a frequency in rad/s and store them sorted from lowest to highest
               END IF

            END IF


            IF ( TmpPer <= 0.0 )  THEN          ! .TRUE. if the current period is less than or equal to zero, which in WAMIT represents the zero and infinite frequency limits, respectively; in these cases, only the added mass matrix is computed and output by WAMIT (and based on hydrodynamic theory, the damping matrix is zero as initialized above)

               READ (Line,*,IOSTAT=Sttus)  TmpPer, I, J, TmpData1           ! Read in the period, row index, column index, and nondimensional data from the WAMIT file

               IF ( Sttus /= 0 ) THEN
                  CALL SetErrStat( ErrID_Fatal, "Error reading line from WAMIT file", ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF
               IF ( I < 1 .or. J < 1 .or. I > p%NDOF .or. J > p%NDOF ) THEN
                  CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.1'//'" contains mode indices outside the expected range of 1 to '//trim(num2lstr(p%NDOF))//'. ', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF
                  
              IF ( p%HasAddDOF )  THEN

                  HdroAddMs(SortFreqInd(K),I,J) = TmpData1*RdtnDimAdd                             ! Redimensionalize the data and place it at the appropriate location within the array

              ELSE

                  iSub = mod(I-1,6)+1                                                              ! Finds the 6x6 sub-matrix indexing for the RdtnDim multiplier matrix
                  jSub = mod(J-1,6)+1  

                  HdroAddMs(SortFreqInd(K),I,J) = TmpData1*RdtnDim(iSub,jSub)                     ! Redimensionalize the data and place it at the appropriate location within the array

              END IF

            ELSE                                ! We must have a positive, non-infinite frequency.

               READ (Line,*,IOSTAT=Sttus)  TmpPer, I, J, TmpData1, TmpData2                        ! Read in the period, row index, column index, and nondimensional data from the WAMIT file
               IF ( Sttus /= 0 ) THEN
                  CALL SetErrStat( ErrID_Fatal, "Error reading line from WAMIT file", ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF              
               IF ( I < 1 .or. J < 1 .or. I > p%NDOF .or. J > p%NDOF ) THEN
                  CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.1'//'" contains mode indices outside the expected range of 1 to '//trim(num2lstr(p%NDOF))//'. ', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

               IF ( p%HasAddDOF )  THEN

                  HdroAddMs(SortFreqInd(K),I,J) = TmpData1*RdtnDimAdd                           ! Redimensionalize the data and place it at the appropriate location within the array
                  HdroDmpng(SortFreqInd(K),I,J) = TmpData2*RdtnDimAdd*HdroFreq(SortFreqInd(K))  ! Redimensionalize the data and place it at the appropriate location within the array

               ELSE

                  iSub = mod(I-1,6)+1                                                                    ! Finds the 6x6 sub-matrix indexing for the RdtnDim multiplier matrix
                  jSub = mod(J-1,6)+1
                  HdroAddMs(SortFreqInd(K),I,J) = TmpData1*RdtnDim(iSub,jSub)                           ! Redimensionalize the data and place it at the appropriate location within the array
                  HdroDmpng(SortFreqInd(K),I,J) = TmpData2*RdtnDim(iSub,jSub)*HdroFreq(SortFreqInd(K))  ! Redimensionalize the data and place it at the appropriate location within the array

               END IF

            END IF


         ELSE                    ! We must have reached the end of the file, so stop reading in data


            EXIT


         END IF


      END DO ! End loop through all rows in the file


      CLOSE ( UnW1 ) ! Close file.
      UnW1 = -1

         ! need to transform HdroAddMs and HdroDmpng when PtfmRefztRot is nonzero per plan
      do I = 1, NInpFreq
         call TransformWAMITMatrices( p, InitInp%PtfmRefztRot, HdroAddMs(I,:,:) )
         call TransformWAMITMatrices( p, InitInp%PtfmRefztRot, HdroDmpng(I,:,:) )
      end do
      
      
         ! Linear, frequency- and direction-dependent complex hydrodynamic wave
         !   excitation force per unit wave amplitude vector from the diffraction
         !   problem:

<<<<<<< HEAD
      CALL OpenFInpFile ( UnW3, TRIM(InitInp%WAMITFile)//trim(dot3ext), ErrStat2, ErrMsg2   )  ! Open file.
=======
      CALL GetNewUnit( UnW3, ErrStat2, ErrMsg2 )
      CALL OpenFInpFile ( UnW3, TRIM(InitInp%WAMITFile)//'.3', ErrStat2, ErrMsg2   )  ! Open file.
>>>>>>> OpenFAST/main
         CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)      
         IF ( ErrStat >= AbortErrLev )  THEN
            CALL Cleanup()
            RETURN
         END IF
            

         ! First find the number of input incident wave propagation heading direction
         !   components inherent in the complex wave excitation force per unit wave
         !   amplitude vector:

      NInpWvDir = 0        ! Initialize to zero
      PrvDir    = 0.0      ! Initialize to a don't care
      FirstPass = .TRUE.   ! Initialize to .TRUE. for the first pass

      DO    ! Loop through all rows in the file


         READ (UnW3,'(A)',IOSTAT=Sttus)  Line   ! Read in the entire line

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully


            IF ( LEN_TRIM(Line) == 0 ) CYCLE    ! Skip blank lines
            READ (Line,*,IOSTAT=Sttus)  TmpPer, TmpDir ! Read in only the period and direction from the WAMIT file
            IF ( Sttus /= 0 ) THEN
               CALL SetErrStat( ErrID_Fatal, 'Error reading period and direction from WAMIT file "'//TRIM(InitInp%WAMITFile)//'.3".', ErrStat, ErrMsg, RoutineName)
               CALL Cleanup()
               RETURN
            END IF


            IF ( FirstPass                           )  THEN   ! .TRUE. if we are on the first pass
               PrvPer = TmpPer            ! Store the current period    as the previous period    for the next pass
            END IF


            IF (                  TmpPer /= PrvPer   )  THEN   ! .TRUE.                                if the period    currently read in is different than the previous period    read in; thus we found a new period    in the WAMIT file, so stop reading in data
               EXIT
            END IF


            IF ( FirstPass .OR. ( TmpDir /= PrvDir ) )  THEN   ! .TRUE. if we are on the first pass or if the direction currently read in is different than the previous direction read in; thus we found a new direction in the WAMIT file!
               NInpWvDir = NInpWvDir + 1  ! Since we found a new direction, count it in the total
               PrvDir    = TmpDir         ! Store the current direction as the previous direction for the next pass
               FirstPass = .FALSE.        ! Sorry, you can only have one first pass
            END IF


         ELSE                    ! We must have reached the end of the file, so stop reading in data


            EXIT


         END IF


      END DO ! End loop through all rows in the file


      IF ( NInpWvDir == 0 )  THEN  ! No data lines were found
         CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.3" contains no data.', ErrStat, ErrMsg, RoutineName)
         CALL Cleanup()
         RETURN
      END IF

      REWIND (UNIT=UnW3)   ! REWIND the file so we can read it in a second time.


      ! Now that we know how many directions there are, we can ALLOCATE the arrays to
      !   to store the directions and frequency- and direction-dependent complex wave
      !   excitation force per unit wave amplitude vector:

      CALL AllocAry(  WAMITWvDir,    NInpWvDir, 'WAMITWvDir',   ErrStat2, ErrMsg2 );  IF(Failed()) RETURN
      CALL AllocAry(  SortWvDirInd,  NInpWvDir, 'SortWvDirInd', ErrStat2, ErrMsg2 );  IF(Failed()) RETURN
      CALL AllocAry(  HdroWvDir,     NInpWvDir, 'HdroWvDir',    ErrStat2, ErrMsg2 );  IF(Failed()) RETURN
            
      ALLOCATE ( HdroExctn   (NInpFreq,NInpWvDir,p%NDOF) , STAT=ErrStat2 ) ! complex so we don't have a built in subroutine
      IF ( ErrStat2 /= 0 )  THEN
         CALL SetErrStat( ErrID_Fatal, 'Error allocating space for HdroExctn array', ErrStat, ErrMsg, RoutineName)
         CALL Cleanup()
         RETURN
      END IF


         ! Now find out how the directions are ordered in the file.  When we read in
         !   the wave excitation force vector, we need to have them sorted by
         !   increasing angle.  Thus, find the array of indices, SortWvDirInd(),
         !   such that WAMITWvDir(SortWvDirInd(:)) is sorted from lowest to highest
         !   angle.  At the same time, make sure that the frequencies in the .3 file are
         !   ordered in the same way they are in the .1 file and make sure that the
         !   directions are the same for each frequency component:

      K         = 0        ! Initialize to zero
      J         = 0        ! Initialize to zero (count of directions of the current frequency)
      PrvPer    = 0.0      ! Initialize to a don't care
      PrvDir    = 0.0      ! Initialize to a don't care
      FirstPass = .TRUE.   ! Initialize to .TRUE. for the first pass

      DO    ! Loop through all rows in the file


         READ (UnW3,'(A)',IOSTAT=Sttus)  Line   ! Read in the entire line

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully


            IF ( LEN_TRIM(Line) == 0 ) CYCLE    ! Skip blank lines
            READ (Line,*,IOSTAT=Sttus)  TmpPer, TmpDir ! Read in only the period and direction from the WAMIT file
               IF ( Sttus /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error reading period and direction from WAMIT file.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF


            IF ( FirstPass .OR. ( TmpPer /= PrvPer ) )  THEN   ! .TRUE. if we are on the first pass or if the period    currently read in is different than the previous period    read in; thus we found a new period    in the WAMIT file!

               IF ( .NOT. FirstPass .AND. J /= NInpWvDir ) THEN  ! The previous frequency had fewer directions than the first one
                  CALL SetErrStat( ErrID_Fatal, ' Not every frequency component in "'//TRIM(InitInp%WAMITFile)//'.3"'// &
                               ' contains the same listing of direction angles.  Check for errors in the WAMIT output file.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF
               J         = 0           ! Reset the count of directions to zero
               K         = K + 1       ! This is current count of which frequency component we are on
               PrvPer    = TmpPer      ! Store the current period    as the previous period    for the next pass
               FirstFreq = FirstPass   ! Sorry, you can only loop through the first frequency once
               NewPer    = .TRUE.      ! Reset the new period flag
               DO WHILE ( K <= NInpFreq )  ! Periods less than or equal to zero in WAMIT represent infinite period = zero frequency and infinite frequency, respectively.  However, only the added mass is output by WAMIT at these limits.  The damping and wave excitation are left blank, so skip them!
                  IF ( WAMITPer(K) > 0.0 ) EXIT
                  K = K + 1
               END DO
               IF ( K > NInpFreq )  THEN
                  CALL SetErrStat( ErrID_Fatal, ' "'//TRIM(InitInp%WAMITFile)//'.3" contains more frequency components than "'// &
                               TRIM(InitInp%WAMITFile)//'.1". Both WAMIT output files must be generated from the same run.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

               IF ( ABS(TmpPer - WAMITPer(K))>1.0e-4_ReKi*WAMITPer(K) )  THEN  ! Abort if the .3 and .1 files do not contain the same frequency components (not counting zero and infinity); allow for some difference due to formatting
                  ErrMsg2  = ' Other than zero and infinite frequencies, "'//TRIM(InitInp%WAMITFile)//trim(dot3ext)//'",' // &
                               ' contains different frequency components than "'//TRIM(InitInp%WAMITFile)//'.1". '// &
                               ' Both WAMIT output files must be generated from the same run.'
                  CALL SetErrStat( ErrID_Fatal, ErrMsg2, ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

            END IF


            IF ( FirstPass .OR. ( TmpDir /= PrvDir ) .OR. NewPer )  THEN   ! .TRUE. if we are on the first pass, or if this is new period, or if the direction currently read in is different than the previous direction read in; thus we found a new direction in the WAMIT file!

               J         = J + 1       ! This is current count of which direction component we are on
               PrvDir    = TmpDir      ! Store the current direction as the previous direction for the next pass
               FirstPass = .FALSE.     ! Sorry, you can only have one first pass
               NewPer    = .FALSE.     ! Disable the new period flag

               IF ( J > NInpWvDir )  THEN  ! A later frequency has more directions than the first one
                  CALL SetErrStat( ErrID_Fatal, ' Not every frequency component in "'//TRIM(InitInp%WAMITFile)//'.3"'// &
                               ' contains the same listing of direction angles.  Check for errors in the WAMIT output file.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF
               IF ( FirstFreq )  THEN                    ! .TRUE. while we are still looping through all directions for the first frequency component
                  WAMITWvDir(J)   = TmpDir      ! Store the directions in the order they appear in the WAMIT file

                  InsertInd       = J           ! Initialize as the J'th component
                  DO I = 1,J-1   ! Loop throuh all previous directions
                     IF ( ( WAMITWvDir(I) > WAMITWvDir(J) ) )  THEN  ! .TRUE. if a previous direction component is higher than the current direction component
                        InsertInd       = MIN( InsertInd, SortWvDirInd(I) )   ! Store the lowest sorted index whose associated direction component is higher than the current direction component
                        SortWvDirInd(I) = SortWvDirInd(I) + 1                 ! Shift all of the sorted indices up by 1 whose associated direction component is higher than the current direction component
                     END IF
                  END DO          ! I - All previous directions
                  SortWvDirInd(J) = InsertInd   ! Store the index such that WAMITWvDir(SortWvDirInd(:)) is sorted from lowest to highest direction
               ELSEIF ( TmpDir /= WAMITWvDir(J) )  THEN  ! We must have looped through all directions at least once; so check to make sure all subsequent directions are consistent with the directions from the first frequency component, otherwise Abort
                  ErrMsg2  = ' Not every frequency component in "'//TRIM(InitInp%WAMITFile)//trim(dot3ext)//'"'// &
                               ' contains the same listing of direction angles.  Check for' // &
                               ' errors in the WAMIT output file.'
                  CALL SetErrStat( ErrID_Fatal, ErrMsg2, ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

            END IF


         ELSE                    ! We must have reached the end of the file, so stop reading in data


            EXIT


         END IF


      END DO ! End loop through all rows in the file

      IF ( J /= NInpWvDir ) THEN  ! The last frequency had fewer directions than the first one
         CALL SetErrStat( ErrID_Fatal, ' Not every frequency component in "'//TRIM(InitInp%WAMITFile)//'.3"'// &
                      ' contains the same listing of direction angles.  Check for errors in the WAMIT output file.', ErrStat, ErrMsg, RoutineName)
         CALL Cleanup()
         RETURN
      END IF
      DO I = K+1,NInpFreq
         IF ( WAMITPer(I) > 0.0 ) THEN  ! A positive, finite frequency of the .1 file is missing from the .3 file
            CALL SetErrStat( ErrID_Fatal, ' Other than zero and infinite frequencies, "'//TRIM(InitInp%WAMITFile)//'.3"'// &
                         ' contains fewer frequency components than "'//TRIM(InitInp%WAMITFile)//'.1".'// &
                         ' Both WAMIT output files must be generated from the same run.', ErrStat, ErrMsg, RoutineName)
            CALL Cleanup()
            RETURN
         END IF
      END DO

if (p%ExctnMod == 1 ) then
      REWIND (UNIT=UnW3)   ! REWIND the file so we can read it in a third time.  (This is getting ridiculous!)


         ! Now we can finally read in the frequency- and direction-dependent complex
         !   wave excitation force per unit wave amplitude vector:

      K                = 0       ! Initialize to zero
      PrvPer           = 0.0     ! Initialize to a don't care
      PrvDir           = 0.0     ! Initialize to a don't care
      FirstPass        = .TRUE.  ! Initialize to .TRUE. for the first pass

      HdroExctn(:,:,:) = 0.0     ! Initialize to zero

      DO    ! Loop through all rows in the file


         READ (UnW3,'(A)',IOSTAT=Sttus)  Line   ! Read in the entire line

         IF ( Sttus == 0 )  THEN ! .TRUE. when data is read in successfully


            IF ( LEN_TRIM(Line) == 0 ) CYCLE    ! Skip blank lines
            READ (Line,*,IOSTAT=Sttus)  TmpPer, TmpDir, I, TmpData1, TmpData2, TmpRe, TmpIm   ! Read in the period, direction, row index, and nondimensional data from the WAMIT file
               IF ( Sttus /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error reading period and direction, row index, and nondimensional data from the WAMIT file.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF
<<<<<<< HEAD
               IF ( I > p%NDOF ) THEN
                  CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//trim(dot3ext)//'" contains more modes than expected ('//trim(num2lstr(p%NDOF))//'). ', ErrStat, ErrMsg, RoutineName)
=======
               IF ( I < 1 .or. I > p%NDOF ) THEN
                  CALL SetErrStat( ErrID_Fatal, ' WAMIT file "'//TRIM(InitInp%WAMITFile)//'.3'//'" contains mode indices outside the expected range of 1 to '//trim(num2lstr(p%NDOF))//'. ', ErrStat, ErrMsg, RoutineName)
>>>>>>> OpenFAST/main
                  CALL Cleanup()
                  RETURN
               END IF


            IF ( FirstPass .OR. ( TmpPer /= PrvPer ) )  THEN   ! .TRUE. if we are on the first pass or if the period    currently read in is different than the previous period    read in; thus we found a new period    in the WAMIT file!

               J            = 0           ! Reset the count of directions to zero
               K            = K + 1       ! This is current count of which frequency component we are on
               PrvPer       = TmpPer      ! Store the current period    as the previous period    for the next pass
               FirstFreq    = FirstPass   ! Sorry, you can only loop through the first frequency once
               NewPer       = .TRUE.      ! Reset the new period flag

               DO WHILE ( K < NInpFreq )  ! Periods less than or equal to zero in WAMIT represent infinite period = zero frequency and infinite frequency, respectively.  However, only the added mass is output by WAMIT at these limits.  The damping and wave excitation are left blank, so skip them! (The second pass checked the frequencies.)
                  IF ( WAMITPer(K) > 0.0 ) EXIT
                  K = K + 1
               END DO

            END IF


            IF ( FirstPass .OR. ( TmpDir /= PrvDir ) .OR. NewPer )  THEN   ! .TRUE. if we are on the first pass, or if this is new period, or if the direction currently read in is different than the previous direction read in; thus we found a new direction in the WAMIT file!

               J            = J + 1       ! This is current count of which direction component we are on
               PrvDir       = TmpDir      ! Store the current direction as the previous direction for the next pass
               FirstPass    = .FALSE.     ! Sorry, you can only have one first pass
               NewPer       = .FALSE.     ! Disable the new period flag

               IF ( FirstFreq )  THEN  ! .TRUE. while we are still looping through all directions for the first frequency component
                  HdroWvDir(SortWvDirInd(J)) = TmpDir ! Store the directions sorted from lowest to highest
               END IF

            END IF

            IF ( p%HasAddDOF ) THEN

               HdroExctn(SortFreqInd(K),SortWvDirInd(J),I) = CMPLX( TmpRe, TmpIm )*DffrctDimAdd    ! Redimensionalize the data and place it at the appropriate location within the array

            ELSE

               iSub = mod(I-1,6)+1                                                                 ! Finds the 6x6 sub-matrix indexing for the DffrctDim multiplier matrix
               HdroExctn(SortFreqInd(K),SortWvDirInd(J),I) = CMPLX( TmpRe, TmpIm )*DffrctDim(iSub) ! Redimensionalize the data and place it at the appropriate location within the array

            END IF

         ELSE                    ! We must have reached the end of the file, so stop reading in data


            EXIT


         END IF


      END DO ! End loop through all rows in the file
end if
      CLOSE ( UnW3 ) ! Close file.
      UnW3 = -1

      ! For some reason, WAMIT computes the zero- and infinite- frequency limits for
      !   only the added mass.  Based on hydrodynamic theory, the damping is zero at
      !   these limits (as initialized).  Hydrodynamic theory also says that the
      !   infinite-frequency limit of the diffraction force is zero (as initialized);
      !   however, the zero-frequency limit need not be zero.  Thus, if necessary
      !   (i.e., if we have read in a WAMIT output file that contains the
      !   zero-frequency limit of the added mass), compute the zero-frequency limit
      !   of the diffraction problem using the known values at the lowest
      !   nonzero-valued frequency available:

      DO I = 1,NInpFreq       ! Loop through all input frequency components

         IF ( HdroFreq(I) > 0.0 )  THEN ! .TRUE. at the lowest nonzero-valued frequency component

            DO J = I-1,1,-1   ! Loop through all zero-valued frequency components
               HdroExctn(J,:,:) = HdroExctn(I,:,:) ! Set the zero-frequency limits to equal the known values at the lowest nonzero-valued frequency available
            END DO             ! J - All zero-valued frequency components

            EXIT  ! Since HdroFreq(:) is sorted from lowest to highest frequency, there is no reason to continue on once we have found the lowest nonzero-valued frequency component

         END IF

      END DO                   ! I - All input frequency components


      
            ! Tell our nice users what is about to happen that may take a while:

      CALL WrScr ( ' Computing radiation impulse response functions and wave diffraction forces.' )



         ! Abort if the WAMIT files do not contain both the zero- and and infinite-
         !   frequency limits of added mass.  

      IF ( .NOT. ( ZeroFreq .AND. InfFreq ) )  THEN   ! .TRUE. if both the zero- and infinite-frequency limits of added mass are contained within the WAMIT file
         ErrMsg2  = ' "'//TRIM(InitInp%WAMITFile)// &
                          '.1" must contain both the zero- and infinite-frequency limits of added mass.'
         CALL SetErrStat( ErrID_Fatal, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         CALL Cleanup()
         RETURN         
      END IF

         ! Set the infinite-frequency limit of the frequency-dependent hydrodynamic
         !   added mass matrix, HdroAdMsI, based on the highest frequency available:
      p%HdroAdMsI = HdroAddMs(NInpFreq,:,:)

      if ( ( p%ExctnMod == 0 ) ) then
         
         ! no need to allocate the p%WaveExctnGrid array because it won't be used
         
      else
           ! Initialize the variables associated with the incident wave:

         SELECT CASE ( p%WaveField%WaveMod ) ! Which incident wave kinematics model are we using?
         
         CASE ( WaveMod_None )  ! No waves, NOTE: for this case we are forcing ExctnDisp = 0
            if ( p%ExctnMod == 1 ) then

                  ! Initialize everything to zero:
               ALLOCATE ( p%WaveExctnGrid (0:p%WaveField%NStepWave, p%ExctnGridParams%n(2),p%ExctnGridParams%n(3),p%ExctnGridParams%n(4),p%NDOF) , STAT=ErrStat2 )
               IF ( ErrStat2 /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the WaveExctnGrid array.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN
               END IF

               p%WaveExctnGrid = 0.0   
         
            else if ( p%ExctnMod == 2 ) then
               Interval_Sub                  = InitInp%Conv_Rdtn%RdtnDT
               SS_Exctn_InitInp%InputFile    = InitInp%WAMITFile    
               SS_Exctn_InitInp%NBody        = InitInp%NBody
               SS_Exctn_InitInp%PtfmRefztRot = InitInp%PtfmRefztRot 
               SS_Exctn_InitInp%ExctnDisp    = InitInp%ExctnDisp
               SS_Exctn_InitInp%WvDirOffset  = InitInp%PtfmRefY*R2D
               if ( p%NBodyMod == 2 ) SS_Exctn_InitInp%WvDirOffset = SS_Exctn_InitInp%WvDirOffset + InitInp%PtfmRefztRot(1)*R2D
               
!TODO: Verify what happens within SS_Exctn when we have no waves. 
               SS_Exctn_InitInp%WaveField => p%WaveField
               
               call SS_Exc_Init(SS_Exctn_InitInp, m%SS_Exctn_u, p%SS_Exctn, x%SS_Exctn, xd%SS_Exctn, z%SS_Exctn, OtherState%SS_Exctn, &
                                      m%SS_Exctn_y, m%SS_Exctn, Interval_Sub, SS_Exctn_InitOut, ErrStat2, ErrMsg2)
               if(Failed()) return
            end if
            
         CASE ( WaveMod_ExtFull )              ! User wave data.

            CALL SetErrStat( ErrID_Fatal, 'User input wave data not applicable for floating platforms.', ErrStat, ErrMsg, RoutineName)
            CALL Cleanup()
            RETURN

         CASE DEFAULT ! remaining cases: ( 1, 2, 3, 4, 5, 7, 10 )    ! Plane progressive (regular) wave, JONSWAP/Pierson-Moskowitz spectrum (irregular) wave, white-noise wave,  or user-defined spectrum (irregular) wave.


            if ( p%ExctnMod == 1 ) then
               
               ! Abort if we have chosen a wave heading direction that is outside the range
               !   of directions where the complex wave excitation force per unit wave
               !   amplitude vector has been defined, else interpolate to find the complex
               !   wave excitation force per unit wave amplitude vector at the chosen wave
               !   heading direction:
               ! NOTE: we may end up inadvertantly aborting if the wave direction crosses
               !   the -Pi / Pi boundary (-180/180 degrees).

               ! First do some check on the input wave heading angles
               IF ( (HdroWvDir(NInpWvDir)-HdroWvDir(1)) > (360.0+WvDirTol) ) THEN
                  CALL SetErrStat( ErrID_Fatal,' The difference between any pair of wave directions in '//TRIM(InitInp%WAMITFile)//trim(dot3ext)//' should be less than or equal to 360 deg.',ErrStat,ErrMsg,RoutineName)
               END IF
               ! The input wave headings should cover a contiguous region of directions. Check for gaps and warn user.
               IF (NInpWvDir>1) THEN
                  AvgInpWvDirSpcg = (HdroWvDir(NInpWvDir)-HdroWvDir(1))/REAL(NInpWvDir-1,SiKi)
                  DO I = 2,NInpWvDir
                     IF ( (HdroWvDir(I)-HdroWvDir(I-1)) > (3.0*AvgInpWvDirSpcg) ) THEN
                        CALL SetErrStat( ErrID_Warn,'The wave headings in '//TRIM(InitInp%WAMITFile)//trim(dot3ext)//' is likely not contiguous with a gap between '//TRIM(Num2LStr(HdroWvDir(I-1)))//' and '//TRIM(Num2LStr(HdroWvDir(I)))//' degs.', &
                           ErrStat, ErrMsg, RoutineName)
                     END IF
                  END DO
               END IF

               ! Need to account for PtfmRefZtRot if NBodyMod=2 (NBody=1 in the case)
               IF ( p%NBodyMod == 2 ) THEN
                  RotateZdegOffset = InitInp%PtfmRefztRot(1)*R2D
               ELSE
                  RotateZdegOffset = 0.0
               END IF
               IF ( InitInp%PtfmYMod == 0 ) THEN
                  ! Range of allowed wave headings in the global frame
                  MinAllowedWvDir = HdroWvDir(1)        +RotateZdegOffset+InitInp%PtfmRefY*R2D
                  MaxAllowedWvDir = HdroWvDir(NInpWvDir)+RotateZdegOffset+InitInp%PtfmRefY*R2D
                  ! For robustness, check every single incident wave direction
                  DO I = 0,InitInp%WaveField%NStepWave2
                     ! Skip components with exactly zero amplitude: their direction is not meaningful (e.g., WaveMod=7 leaves the
                     !   zero-frequency component and every frequency not listed in the wave-component file at WaveDirArr = 0)
                     IF ( (InitInp%WaveField%WaveElevC0(1,I) == 0.0_SiKi) .AND. (InitInp%WaveField%WaveElevC0(2,I) == 0.0_SiKi) ) CYCLE
                     IF (.NOT. GetAngleInRange(InitInp%WaveField%WaveDirArr(I),MinAllowedWvDir,MaxAllowedWvDir,unusedReal)) THEN
                        CALL SetErrStat( ErrID_Fatal,TRIM(InitInp%WAMITFile)//trim(dot3ext)//' does not cover the wave heading of '//TRIM(Num2LStr(InitInp%WaveField%WaveDirArr(I)))//' deg (in the global frame).', &
                           ErrStat, ErrMsg, RoutineName)
                        CALL Cleanup()
                        RETURN
                     END IF
                  END DO
               ELSE IF ( InitInp%PtfmYMod == 1 ) THEN
                  IF ( (.not. EqualRealNos( HdroWvDir(1),REAL(-180,SiKi))) .OR. (.not. EqualRealNos( HdroWvDir(NInpWvDir),REAL(180,SiKi))) )  THEN
                     ErrMsg2  = 'With PtfmYMod=1, we need the lowest and highest wave headings to be exactly -180 deg and 180 deg, respectively, in "' &
                                    //TRIM(InitInp%WAMITFile)//trim(dot3ext)//'" (inclusive).'
                     CALL SetErrStat( ErrID_Fatal, ErrMsg2, ErrStat, ErrMsg, RoutineName)
                     CALL Cleanup()
                     RETURN
                  END IF
               END IF
                  ! Calculate the WaveExctn data from WAMIT data if ExctnMod = 1
               
                  ! ALLOCATE the arrays:

               ALLOCATE ( WaveExctnC(0:p%WaveField%NStepWave2,p%NExctnHdg+1,p%NDOF) , STAT=ErrStat2 )
               IF ( ErrStat2 /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the WaveExctnC array.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN            
               END IF

               if (p%ExctnDisp > 0 ) then
                  ALLOCATE (  WaveExctnCGrid (0:p%WaveField%NStepWave2,p%ExctnGridParams%n(2)*p%ExctnGridParams%n(3),p%ExctnGridParams%n(4),p%NDOF) , STAT=ErrStat2 )
                  IF ( ErrStat2 /= 0 )  THEN
                     CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the WaveExctnCGrid array.', ErrStat, ErrMsg, RoutineName)
                     CALL Cleanup()
                     RETURN            
                  END IF
               end if
               
               ALLOCATE ( p%WaveExctnGrid (0:p%WaveField%NStepWave, p%ExctnGridParams%n(2),p%ExctnGridParams%n(3),p%ExctnGridParams%n(4),p%NDOF) , STAT=ErrStat2 )
               IF ( ErrStat2 /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the WaveExctnGrid array.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN            
               END IF

               !====================================
               ! Transform the wave excitation coefs
               !====================================
               
               if ( p%NBodyMod == 2 ) then
                  
                  ! Since NBodyMod = 2, then NBody = 1 for this WAMIT object (this requirement is encoded at the HydroDyn module level)
                  ! HdroWvDir from WAMIT is effectively in the body-local coordinate system. Need to offset HdroWvDir to be back in the global frame
                  HdroWvDir = HdroWvDir + InitInp%PtfmRefztRot(1)*R2D

                  ! Now apply rotation and phase shift
                  do J = 1, NInpWvDir  
                     do I = 1, NInpFreq
                        ! Fxy = exp(-j * k(w) * ( X*cos(Beta(w)) + Y*sin(Beta(w)) )
                        WaveNmbr   = WaveNumber ( HdroFreq(I), InitInp%Gravity, p%WaveField%EffWtrDpth )
                        tmpAngle   = WaveNmbr * ( InitInp%PtfmRefxt(1)*cos(HdroWvDir(J)*D2R) + InitInp%PtfmRefyt(1)*sin(HdroWvDir(J)*D2R) )
                        TmpRe =  cos(tmpAngle)
                        TmpIm = -sin(tmpAngle)
                        Fxy   = CMPLX( TmpRe, TmpIm )

                        Ctmp1 = Fxy*( HdroExctn(I,J,1)*cos(InitInp%PtfmRefztRot(1)) -  HdroExctn(I,J,2)*sin(InitInp%PtfmRefztRot(1)) )
                        Ctmp2 = Fxy*( HdroExctn(I,J,1)*sin(InitInp%PtfmRefztRot(1)) +  HdroExctn(I,J,2)*cos(InitInp%PtfmRefztRot(1)) )
                        Ctmp4 = Fxy*( HdroExctn(I,J,4)*cos(InitInp%PtfmRefztRot(1)) -  HdroExctn(I,J,5)*sin(InitInp%PtfmRefztRot(1)) )
                        Ctmp5 = Fxy*( HdroExctn(I,J,4)*sin(InitInp%PtfmRefztRot(1)) +  HdroExctn(I,J,5)*cos(InitInp%PtfmRefztRot(1)) )

                        HdroExctn(I,J,1) = Ctmp1
                        HdroExctn(I,J,2) = Ctmp2
                        HdroExctn(I,J,4) = Ctmp4
                        HdroExctn(I,J,5) = Ctmp5

                        HdroExctn(I,J,3) = Fxy*( HdroExctn(I,J,3) )
                        HdroExctn(I,J,6) = Fxy*( HdroExctn(I,J,6) )
                        HdroExctn(I,J,7:p%NDOF) = Fxy*HdroExctn(I,J,7:p%NDOF)

                     end do
                  end do  

               else
                  
                     ! Apply rotation only for NBodyMod = 1,3
                  do J = 1, NInpWvDir  
                     do I = 1, NInpFreq
                        do iBody = 1, p%NBody
                           K = p%BDOFStrt(iBody) - 1_IntKi
                           Ctmp1 = ( HdroExctn(I,J,K+1)*cos(InitInp%PtfmRefztRot(iBody)) ) - ( HdroExctn(I,J,K+2)*sin(InitInp%PtfmRefztRot(iBody)) )
                           Ctmp2 = ( HdroExctn(I,J,K+1)*sin(InitInp%PtfmRefztRot(iBody)) ) + ( HdroExctn(I,J,K+2)*cos(InitInp%PtfmRefztRot(iBody)) )
                           Ctmp4 = ( HdroExctn(I,J,K+4)*cos(InitInp%PtfmRefztRot(iBody)) ) - ( HdroExctn(I,J,K+5)*sin(InitInp%PtfmRefztRot(iBody)) )
                           Ctmp5 = ( HdroExctn(I,J,K+4)*sin(InitInp%PtfmRefztRot(iBody)) ) + ( HdroExctn(I,J,K+5)*cos(InitInp%PtfmRefztRot(iBody)) )

                           HdroExctn(I,J,K+1) = Ctmp1
                           HdroExctn(I,J,K+2) = Ctmp2
                           HdroExctn(I,J,K+4) = Ctmp4
                           HdroExctn(I,J,K+5) = Ctmp5
                        end do
                     end do
                  end do  
                  
               end if

             if (p%ExctnDisp == 0 ) then  
               ! Compute the positive-frequency components (including zero) of the discrete
               !   Fourier transform of the wave excitation force:

               DO I = 0,p%WaveField%NStepWave2  ! Loop through the positive frequency components (including zero) of the discrete Fourier transform

                  ! Compute the frequency of this component:
                  Omega = I*p%WaveField%WaveDOmega
                  
                  DO iHdg = 1,p%NExctnHdg+1
                     ! Compute the PRP heading angle
                     IF (p%PtfmYMod .EQ. 0) THEN
                        PRPHdg = InitInp%PtfmRefY
                     ELSE IF (p%PtfmYMod .EQ. 1) THEN
                        PRPHdg = -PI + (iHdg-1) * TwoPi/REAL(p%NExctnHdg,ReKi)
                     END IF

                     ! Compute the discrete Fourier transform of the instantaneous value of the
                     !   total excitation force on the support platfrom from incident waves:
                     DO J = 1,p%NDOF           ! Loop through all wave excitation forces and moments
                        TmpCoord(1) = Omega
                        TmpCoord(2) = p%WaveField%WaveDirArr(I) - PRPHdg*R2D
                        dirInRange = GetAngleInRange(TmpCoord(2),HdroWvDir(1),HdroWvDir(NInpWvDir),tmpDir2); TmpCoord(2) = tmpDir2
                        IF (.NOT. dirInRange) THEN ! Somewhat redundant check. Can be removed in the future.
                           IF ( (p%WaveField%WaveElevC0(1,I) == 0.0_SiKi) .AND. (p%WaveField%WaveElevC0(2,I) == 0.0_SiKi) ) THEN
                              TmpCoord(2) = HdroWvDir(1)   ! zero-amplitude component: any in-range heading gives the same (zero) force
                           ELSE
                              CALL SetErrStat(ErrID_Fatal,' Wave heading out of range.', ErrStat, ErrMsg, RoutineName)
                           END IF
                        END IF
                        CALL WAMIT_Interp2D_Cplx( TmpCoord, HdroExctn(:,:,J), HdroFreq, HdroWvDir, LastInd2, WaveExctnC(I,iHdg,J), ErrStat2, ErrMsg2 ); IF (Failed()) RETURN
                        WaveExctnC(I,iHdg,J) = WaveExctnC(I,iHdg,J) * CMPLX(p%WaveField%WaveElevC0(1,I), p%WaveField%WaveElevC0(2,I))
                     END DO                ! J - All wave excitation forces and moments
                  END DO                ! iHdg - All PRP heading
               END DO                ! I - The positive frequency components (including zero) of the discrete Fourier transform
               ! Compute the inverse discrete Fourier transform to find the time-domain
                  !   representation of the wave excitation force:
               CALL InitFFT ( p%WaveField%NStepWave, FFT_Data, .TRUE., ErrStat2 )
                  CALL SetErrStat( ErrStat2, 'Error in call to InitFFT.', ErrStat, ErrMsg, RoutineName)
                  IF ( ErrStat >= AbortErrLev) THEN
                     CALL Cleanup()
                     RETURN
                  END IF
               DO iHdg = 1,p%NExctnHdg+1
                  DO J = 1,p%NDOF           ! Loop through all wave excitation forces and moments
                     CALL ApplyFFT_cx ( p%WaveExctnGrid(0:p%WaveField%NStepWave-1,1_IntKi,1_IntKi,iHdg,J), WaveExctnC(:,iHdg,J), FFT_Data, ErrStat2 )
                     CALL SetErrStat( ErrStat2, ' An error occurred while applying an FFT to WaveExctnC.', ErrStat, ErrMsg, RoutineName)
                     IF ( ErrStat >= AbortErrLev) THEN
                        CALL Cleanup()
                        RETURN
                     END IF
            
                     ! Append first datpoint as the last as aid for repeated wave data
                     p%WaveExctnGrid(p%WaveField%NStepWave,1_IntKi,1_IntKi,iHdg,J) = p%WaveExctnGrid(0,1_IntKi,1_IntKi,iHdg,J)
                  END DO                ! J - All wave excitation forces and moments
               END DO                 ! iHdg - All PRP headings

               CALL ExitFFT(FFT_Data, ErrStat2)
                  CALL SetErrStat( ErrStat2, 'Error in call to ExitFFT.', ErrStat, ErrMsg, RoutineName)
                  IF ( ErrStat >= AbortErrLev) THEN
                     CALL Cleanup()
                     RETURN
                  END IF

               DO iHdg = 1,p%NExctnHdg+1
                  ! Compute the PRP heading angle
                  IF (p%PtfmYMod .EQ. 0) THEN
                     PRPHdg = InitInp%PtfmRefY
                  ELSE IF (p%PtfmYMod .EQ. 1) THEN
                     PRPHdg = -PI + (iHdg-1) * TwoPi/REAL(p%NExctnHdg,ReKi)
                  END IF
                  DO J = 0,p%WaveField%NStepWave
                     DO iBdy = 1,p%NBody
                        iDOF = p%BDOFStrt(iBdy)-1_IntKi
                        call hiFrameTransform(h2i,PRPHdg,p%WaveExctnGrid(J,1_IntKi,1_IntKi,iHdg,(iDOF+1):(iDOF+3)),tmpVec3,ErrStat2,ErrMsg2);  call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                        p%WaveExctnGrid(J,1_IntKi,1_IntKi,iHdg,(iDOF+1):(iDOF+3)) = tmpVec3
                        call hiFrameTransform(h2i,PRPHdg,p%WaveExctnGrid(J,1_IntKi,1_IntKi,iHdg,(iDOF+4):(iDOF+6)),tmpVec3,ErrStat2,ErrMsg2);  call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                        p%WaveExctnGrid(J,1_IntKi,1_IntKi,iHdg,(iDOF+4):(iDOF+6)) = tmpVec3
                     END DO
                  END DO
               END DO
            else  ! p%ExctnDisp > 0
               DO I = 0,p%WaveField%NStepWave2  ! Loop through the positive frequency components (including zero) of the discrete Fourier transform

                  ! Compute the frequency of this component:
                  Omega = I*p%WaveField%WaveDOmega

                  DO iHdg = 1,p%ExctnGridParams%n(4)
                     ! Compute the current PRP heading
                     IF (p%PtfmYMod .EQ. 0) THEN
                        PRPHdg = InitInp%PtfmRefY
                     ELSE IF (p%PtfmYMod .EQ. 1) THEN
                        PRPHdg = -PI + (iHdg-1) * TwoPi/REAL(p%NExctnHdg,ReKi)
                     END IF

                     ! Compute the discrete Fourier transform of the instantaneous value of the
                     !   total excitation force on the support platfrom from incident waves:
                     DO J = 1,p%NDOF           ! Loop through all wave excitation forces and moments
                        TmpCoord(1) = Omega
                        TmpCoord(2) = p%WaveField%WaveDirArr(I) - PRPHdg*R2D
                        dirInRange = GetAngleInRange(TmpCoord(2),HdroWvDir(1),HdroWvDir(NInpWvDir),tmpDir2); TmpCoord(2) = tmpDir2
                        IF (.NOT. dirInRange) THEN ! Somewhat redundant check. Can be removed in the future.
                           IF ( (p%WaveField%WaveElevC0(1,I) == 0.0_SiKi) .AND. (p%WaveField%WaveElevC0(2,I) == 0.0_SiKi) ) THEN
                              TmpCoord(2) = HdroWvDir(1)   ! zero-amplitude component: any in-range heading gives the same (zero) force
                           ELSE
                              CALL SetErrStat(ErrID_Fatal,' Wave heading out of range.', ErrStat, ErrMsg, RoutineName)
                           END IF
                        END IF
                        CALL WAMIT_Interp2D_Cplx( TmpCoord, HdroExctn(:,:,J), HdroFreq, HdroWvDir, LastInd2, WaveExctnC(I,iHdg,J), ErrStat2, ErrMsg2 ); IF(FAILED()) RETURN
                        do iGrid = 1, p%ExctnGridParams%n(2)*p%ExctnGridParams%n(3)
                           WaveExctnCGrid(I,iGrid,iHdg,J) = WaveExctnC(I,iHdg,J) * CMPLX(p%WaveField%WaveElevC(1,I,iGrid), p%WaveField%WaveElevC(2,I,iGrid))
                        end do
                     END DO                ! J - All wave excitation forces and moments
                  END DO                 ! iHdg - All PRP headings
               END DO                ! I - The positive frequency components (including zero) of the discrete Fourier transform

               ! Compute the inverse discrete Fourier transform to find the time-domain
                  !   representation of the wave excitation force:

               CALL InitFFT ( p%WaveField%NStepWave, FFT_Data, .TRUE., ErrStat2 )
                  CALL SetErrStat( ErrStat2, 'Error in call to InitFFT.', ErrStat, ErrMsg, RoutineName)
                  IF ( ErrStat >= AbortErrLev) THEN
                     CALL Cleanup()
                     RETURN
                  END IF
         
               DO iHdg = 1,p%ExctnGridParams%n(4)
                  DO iGrid = 1, p%ExctnGridParams%n(2)*p%ExctnGridParams%n(3)
                     iX = mod(iGrid-1, p%ExctnGridParams%n(2)) + 1  ! 1st n index is time
                     iY = (iGrid-1) / p%ExctnGridParams%n(2) + 1
                     DO J = 1,p%NDOF           ! Loop through all wave excitation forces and moments
                        CALL ApplyFFT_cx ( p%WaveExctnGrid(0:p%WaveField%NStepWave-1,iX,iY,iHdg,J), WaveExctnCGrid(:,iGrid,iHdg,J), FFT_Data, ErrStat2 )
                        CALL SetErrStat( ErrStat2, ' An error occurred while applying an FFT to WaveExctnC.', ErrStat, ErrMsg, RoutineName)
                        IF ( ErrStat >= AbortErrLev) THEN
                           CALL Cleanup()
                           RETURN
                        END IF
                           ! Append first datpoint as the last as aid for repeated wave data
                        p%WaveExctnGrid(p%WaveField%NStepWave,iX,iY,iHdg,J) = p%WaveExctnGrid(0,iX,iY,iHdg,J)
                     END DO                  ! J - All wave excitation forces and moments
                  END DO                 ! iGrid - All wave grid points
               END DO                ! iHdg - All wave heading

               CALL ExitFFT(FFT_Data, ErrStat2)
                  CALL SetErrStat( ErrStat2, 'Error in call to ExitFFT.', ErrStat, ErrMsg, RoutineName)
                  IF ( ErrStat >= AbortErrLev) THEN
                     CALL Cleanup()
                     RETURN
                  END IF
                  
               DO iHdg = 1,p%ExctnGridParams%n(4)
                  ! Compute the PRP heading angle
                  IF (p%PtfmYMod .EQ. 0) THEN
                     PRPHdg = InitInp%PtfmRefY
                  ELSE IF (p%PtfmYMod .EQ. 1) THEN
                     PRPHdg = -PI + (iHdg-1) * TwoPi/REAL(p%NExctnHdg,ReKi)
                  END IF
                  DO iGrid = 1, p%ExctnGridParams%n(2)*p%ExctnGridParams%n(3)
                     iX = mod(iGrid-1, p%ExctnGridParams%n(2)) + 1  ! 1st n index is time
                     iY = (iGrid-1) / p%ExctnGridParams%n(2) + 1
                     DO J = 0,p%WaveField%NStepWave
                        DO iBdy = 1,p%NBody
                           iDOF = p%BDOFStrt(iBdy)-1_IntKi
                           call hiFrameTransform(h2i,PRPHdg,p%WaveExctnGrid(J,iX,iY,iHdg,(iDOF+1):(iDOF+3)),tmpVec3,ErrStat2,ErrMsg2);  call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                           p%WaveExctnGrid(J,iX,iY,iHdg,(iDOF+1):(iDOF+3)) = tmpVec3
                           call hiFrameTransform(h2i,PRPHdg,p%WaveExctnGrid(J,iX,iY,iHdg,(iDOF+4):(iDOF+6)),tmpVec3,ErrStat2,ErrMsg2);  call SetErrStat(ErrStat2,ErrMsg2,ErrStat,ErrMsg,RoutineName)
                           p%WaveExctnGrid(J,iX,iY,iHdg,(iDOF+4):(iDOF+6)) = tmpVec3
                        END DO
                     END DO
                  END DO
               END DO

            end if
            

            else if ( p%ExctnMod == 2 ) then
               Interval_Sub                  = InitInp%Conv_Rdtn%RdtnDT
               SS_Exctn_InitInp%InputFile    = InitInp%WAMITFile    
               SS_Exctn_InitInp%NBody        = InitInp%NBody
               SS_Exctn_InitInp%PtfmRefztRot = InitInp%PtfmRefztRot
               SS_Exctn_InitInp%ExctnDisp    = InitInp%ExctnDisp

               SS_Exctn_InitInp%WaveField => p%WaveField

               ! The state-space excitation file is for one wave direction relative to the body: subtract the reference yaw and,
               ! for NBodyMod=2 (WAMIT data in the body frame), the body heading.
               SS_Exctn_InitInp%WvDirOffset = InitInp%PtfmRefY*R2D
               if ( p%NBodyMod == 2 ) SS_Exctn_InitInp%WvDirOffset = SS_Exctn_InitInp%WvDirOffset + InitInp%PtfmRefztRot(1)*R2D

               ! With ExctnDisp=0 the state-space model is driven by the wave elevation at the origin (WaveField%WaveElev0). For
               ! NBodyMod=2 the WAMIT data are relative to the body reference point, so an offset body needs the elevation at that
               ! point. The offset rotates with the platform reference yaw (as in the excitation tables), so the phase uses the wave
               ! direction relative to PtfmRefY. The shifted elevation is kept by this object only; WaveField%WaveElev0 is shared.
               if (p%ExctnDisp == 0 ) then
                  if (allocated(p%WaveField%WaveElev0)) then
                     if ( p%NBodyMod==2 .and. (.not. EqualRealNos(InitInp%PtfmRefxt(1), 0.0_ReKi) .or. .not. EqualRealNos(InitInp%PtfmRefyt(1), 0.0_ReKi)) ) then

                        ALLOCATE ( tmpComplexArr(0:p%WaveField%NStepWave2), SS_Exctn_InitInp%WaveElev0(0:p%WaveField%NStepWave), STAT=ErrStat2 )
                        IF ( ErrStat2 /= 0 )  THEN
                           CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the body wave elevation.', ErrStat, ErrMsg, RoutineName)
                           CALL Cleanup()
                           RETURN
                        END IF

                        do I = 0,p%WaveField%NStepWave2  ! Loop through the positive frequency components (including zero) of the discrete Fourier transform
                           ! Phase shift of this component, Fxy = exp(-j * k(w) * ( X*cos(Beta(w)-PtfmRefY) + Y*sin(Beta(w)-PtfmRefY) ):
                           Omega    = I*p%WaveField%WaveDOmega
                           WaveNmbr = WaveNumber ( Omega, InitInp%Gravity, p%WaveField%EffWtrDpth )
                           tmpAngle = WaveNmbr * ( InitInp%PtfmRefxt(1)*cos(p%WaveField%WaveDirArr(I)*D2R - InitInp%PtfmRefY) &
                                                 + InitInp%PtfmRefyt(1)*sin(p%WaveField%WaveDirArr(I)*D2R - InitInp%PtfmRefY) )
                           Fxy      = CMPLX( cos(tmpAngle), -sin(tmpAngle), SiKi )
                           tmpComplexArr(I) = Fxy*CMPLX(p%WaveField%WaveElevC0(1,I), p%WaveField%WaveElevC0(2,I), SiKi)
                        end do
                        ! The zero and Nyquist components must stay real for the real inverse FFT
                        tmpComplexArr(0)                       = CMPLX( REAL(tmpComplexArr(0)), 0.0_SiKi, SiKi )
                        tmpComplexArr(p%WaveField%NStepWave2)  = CMPLX( REAL(tmpComplexArr(p%WaveField%NStepWave2)), 0.0_SiKi, SiKi )

                        CALL InitFFT ( p%WaveField%NStepWave, FFT_Data, .TRUE., ErrStat2 )
                        CALL SetErrStat(ErrStat2,'Error occurred while initializing the FFT.',ErrStat,ErrMsg,RoutineName)
                        IF ( ErrStat >= AbortErrLev ) THEN
                           CALL CleanUp()
                           RETURN
                        END IF

                        CALL ApplyFFT_cx ( SS_Exctn_InitInp%WaveElev0(0:p%WaveField%NStepWave-1), tmpComplexArr(:), FFT_Data, ErrStat2 )
                        CALL SetErrStat(ErrStat2,'Error occurred while applying the FFT to the body wave elevation.',ErrStat,ErrMsg,RoutineName)
                        IF ( ErrStat >= AbortErrLev ) THEN
                           CALL CleanUp()
                           RETURN
                        END IF
                        SS_Exctn_InitInp%WaveElev0(p%WaveField%NStepWave) = SS_Exctn_InitInp%WaveElev0(0)   ! periodic

                        CALL ExitFFT(FFT_Data, ErrStat2)
                        CALL SetErrStat( ErrStat2, 'Error in call to ExitFFT.', ErrStat, ErrMsg, RoutineName)
                        IF ( ErrStat >= AbortErrLev) THEN
                           CALL Cleanup()
                           RETURN
                        END IF
                        DEALLOCATE(tmpComplexArr)

                     end if
                  else
                     call SetErrStat( ErrID_Fatal, 'State-space wave excitation with ExctnDisp=0 needs the wave elevation WaveElev0, which is not available.', ErrStat, ErrMsg, RoutineName )
                     CALL Cleanup()
                     RETURN
                  end if
               end if

               call SS_Exc_Init(SS_Exctn_InitInp, m%SS_Exctn_u, p%SS_Exctn, x%SS_Exctn, xd%SS_Exctn, z%SS_Exctn, OtherState%SS_Exctn, &
                                      m%SS_Exctn_y, m%SS_Exctn, Interval_Sub, SS_Exctn_InitOut, ErrStat2, ErrMsg2)
                  if (Failed()) return
            end if
            
            IF ( (p%ExctnMod>0) .AND. (p%ExctnDisp==2) ) THEN ! Allocate and initialize array for filtered potential-flow body positions
               p%ExctnFiltConst = exp(-2.0*Pi*p%ExctnCutOff * Interval)
               ALLOCATE ( xd%BdyPosFilt(1:2, 1:p%NBody, 1:3) , STAT=ErrStat2 )
               IF ( ErrStat2 /= 0 )  THEN
                  CALL SetErrStat( ErrID_Fatal, 'Error allocating memory for the BdyPosFilt array.', ErrStat, ErrMsg, RoutineName)
                  CALL Cleanup()
                  RETURN            
               END IF
               orientation  = EulerConstructZYX(InitInp%PlatformPos(4:6));
               DO iBdy = 1,p%NBody
                  ! Initial WAMIT body position
                  BdyPos0 = InitInp%PlatformPos(1:3) &
                            + matmul((/InitInp%PtfmRefxt(iBdy),InitInp%PtfmRefyt(iBdy),InitInp%PtfmRefzt(iBdy)/),orientation) &
                            - (/InitInp%PtfmRefxt(iBdy),InitInp%PtfmRefyt(iBdy),InitInp%PtfmRefzt(iBdy)/)
                  DO iStp = 1,3
                     xd%BdyPosFilt(1:2,iBdy,iStp) = BdyPos0(1:2)
                  END DO
               END DO
            END IF

         ENDSELECT   
      end if
      
      IF ( InitInp%RdtnTMax == 0.0 )  THEN   ! .TRUE. when we don't want to model wave radiation damping; set RdtnTMax to some minimum value greater than zero to avoid an error in the calculations below.
      
         p%RdtnMod   = 0
         
      ELSE                                    ! We will be modeling wave radiation damping.
                 
         p%RdtnMod   = InitInp%RdtnMod
         
         if ( InitInp%RdtnMod == 1 ) THEN
            
            ! this check used to occur with equivalent variables after calling Conv_Rdtn_Init
            if (.not. EqualRealNos( InitInp%Conv_Rdtn%RdtnDT, Interval) ) then
               call SetErrStat(ErrID_Fatal,'RdtnDT must be the same as the HD time step', ErrStat, ErrMsg, RoutineName)
               call Cleanup()
               return
            end if
               
            ! Set Initialization data for the Conv_Rdtn submodule
            CALL MOVE_ALLOC( HdroFreq,  Conv_Rdtn_InitInp%HdroFreq  )
            CALL MOVE_ALLOC( HdroAddMs, Conv_Rdtn_InitInp%HdroAddMs )
            CALL MOVE_ALLOC( HdroDmpng, Conv_Rdtn_InitInp%HdroDmpng )
            Conv_Rdtn_InitInp%NBody               = InitInp%NBody
            conv_rdtn_InitInp%NDOF                = p%NDOF
            Conv_Rdtn_InitInp%RdtnTMax            = InitInp%RdtnTMax
            Conv_Rdtn_InitInp%RdtnDT              = InitInp%Conv_Rdtn%RdtnDT
            Conv_Rdtn_InitInp%HighFreq            = HighFreq
            Conv_Rdtn_InitInp%WAMITFile           = InitInp%WAMITFile
            Conv_Rdtn_InitInp%NInpFreq            = NInpFreq

            CALL Conv_Rdtn_Init(Conv_Rdtn_InitInp, m%Conv_Rdtn_u, p%Conv_Rdtn, x%Conv_Rdtn, xd%Conv_Rdtn, z%Conv_Rdtn, OtherState%Conv_Rdtn, &
                                   m%Conv_Rdtn_y, m%Conv_Rdtn, Conv_Rdtn_InitOut, ErrStat2, ErrMsg2); IF (Failed()) RETURN
            
         ELSE IF ( InitInp%RdtnMod == 2 ) THEN
            
            SS_Rdtn_InitInp%InputFile    = InitInp%WAMITFile    

            call AllocAry(SS_Rdtn_InitInp%enabledDOFs, 6*p%NBody, 'SS_Rdtn_InitInp%enabledDOFs', ErrStat2, ErrMsg2); if (Failed()) return
            SS_Rdtn_InitInp%enabledDOFs  = 1                        !  Set to 1 (True) for all DOFs, meaning each DOF is to be used in the analysis.   
            Interval_Sub                 = InitInp%Conv_Rdtn%RdtnDT
            SS_Rdtn_InitInp%NBody        = InitInp%NBody
            call AllocAry(SS_Rdtn_InitInp%PtfmRefztRot, p%NBody, 'SS_Rdtn_InitInp%PtfmRefztRot', ErrStat2, ErrMsg2); if (Failed()) return
            SS_Rdtn_InitInp%PtfmRefztRot = InitInp%PtfmRefztRot
            CALL SS_Rad_Init(SS_Rdtn_InitInp, m%SS_Rdtn_u, p%SS_Rdtn, x%SS_Rdtn, xd%SS_Rdtn, z%SS_Rdtn, OtherState%SS_Rdtn, &
                                   m%SS_Rdtn_y, m%SS_Rdtn, Interval_Sub, SS_Rdtn_InitOut, ErrStat2, ErrMsg2); IF (Failed()) RETURN
            
         END IF
         
      END IF
      
         ! create the input and output meshes
         ! CALL MeshCreate(u%MeshData, COMPONENT_INPUT, 1, ErrStat2, ErrMsg2, .TRUE.)
         ! deallocate arrays

      IF ( ALLOCATED( HdroExctn    ) ) DEALLOCATE( HdroExctn    )
      IF ( ALLOCATED( WaveExctnC   ) ) DEALLOCATE( WaveExctnC   )
      IF ( ALLOCATED( HdroAddMs    ) ) DEALLOCATE( HdroAddMs    )
      IF ( ALLOCATED( HdroDmpng    ) ) DEALLOCATE( HdroDmpng    )
      IF ( ALLOCATED( HdroFreq     ) ) DEALLOCATE( HdroFreq     )
      IF ( ALLOCATED( HdroWvDir    ) ) DEALLOCATE( HdroWvDir    )
      
      IF ( ALLOCATED( WAMITFreq    ) ) DEALLOCATE( WAMITFreq    )
      IF ( ALLOCATED( WAMITPer     ) ) DEALLOCATE( WAMITPer     )
      IF ( ALLOCATED( WAMITWvDir   ) ) DEALLOCATE( WAMITWvDir   )
      IF ( ALLOCATED( SortFreqInd  ) ) DEALLOCATE( SortFreqInd  )
      IF ( ALLOCATED( SortWvDirInd ) ) DEALLOCATE( SortWvDirInd )

      
      
      ! Define system output initializations (set up meshes) here:
      
     
          ! Create the input and output meshes associated with lumped loads
     
      
     
         call MeshCreate( BlankMesh        = u%Mesh            &
                        ,IOS               = COMPONENT_INPUT   &
                        ,Nnodes            = p%NBody           &
                        ,ErrStat           = ErrStat2          &
                        ,ErrMess           = ErrMsg2           &
                        ,TranslationDisp   = .TRUE.            &
                        ,Orientation       = .TRUE.            &
                        ,TranslationVel    = .TRUE.            &
                        ,RotationVel       = .TRUE.            &
                        ,TranslationAcc    = .TRUE.            &
                        ,RotationAcc       = .TRUE.); if (Failed()) return
         
      do iBody = 1, p%NBody

         theta = (/ 0.0_R8Ki, 0.0_R8Ki, 0.0_R8Ki /)
         orientation = EulerConstruct(theta)
         
         
            ! Create the node on the mesh
         CALL MeshPositionNode (u%Mesh                                &
                                 , iBody                              &
                                 , (/InitInp%PtfmRefxt(iBody), InitInp%PtfmRefyt(iBody), InitInp%PtfmRefzt(iBody)/)   &  
                                 , ErrStat2                           &
                                 , ErrMsg2                            &
                                 , orientation ); if (Failed()) return
      
            ! Create the mesh element
         CALL MeshConstructElement (  u%Mesh              &
                                     , ELEMENT_POINT      &                         
                                     , ErrStat2           &
                                     , ErrMsg2            &
                                     , iBody              &
                                                 ); if (Failed()) return
            
      end do

      CALL MeshCommit ( u%Mesh              &
                      , ErrStat2            &
                      , ErrMsg2             ); if (Failed()) return

        call MeshCopy ( SrcMesh   = u%Mesh           &
                       ,DestMesh  = y%Mesh           &
                       ,CtrlCode  = MESH_SIBLING     &
                       ,IOS       = COMPONENT_OUTPUT &
                       ,ErrStat   = ErrStat2         &
                       ,ErrMess   = ErrMsg2          &
                       ,Force     = .TRUE.           &
                       ,Moment    = .TRUE.           ); if (Failed()) return

      u%Mesh%RemapFlag  = .TRUE.
      y%Mesh%RemapFlag  = .TRUE.
      
         ! Define initialization-routine output here:

      ! initialize misc vars:      
      m%LastIndWave = 1
       
       CALL Cleanup()
       
CONTAINS

   LOGICAL FUNCTION Failed()
      CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
      Failed = ErrStat >= AbortErrLev
      IF (Failed) THEN
         CALL Cleanup()
      END IF
   END FUNCTION Failed

   SUBROUTINE Cleanup()
   
      ! destroy local variables that are types in the framework:
      
      CALL Conv_Rdtn_DestroyInitInput(  Conv_Rdtn_InitInp,  ErrStat2, ErrMsg2 )
      CALL Conv_Rdtn_DestroyInitOutput( Conv_Rdtn_InitOut,  ErrStat2, ErrMsg2 )

      CALL SS_Rad_DestroyInitInput(     SS_Rdtn_InitInp,    ErrStat2, ErrMsg2 )
      CALL SS_Rad_DestroyInitOutput(    SS_Rdtn_InitOut,    ErrStat2, ErrMsg2 )
      CALL SS_Exc_DestroyInitInput(     SS_Exctn_InitInp,   ErrStat2, ErrMsg2 )
      CALL SS_Exc_DestroyInitOutput(    SS_Exctn_InitOut,   ErrStat2, ErrMsg2 )
      
      
      ! destroy local variables that are allocatable arrays:
      
      IF ( ALLOCATED( HdroExctn   ) ) DEALLOCATE(HdroExctn   )
      IF ( ALLOCATED( WaveExctnC  ) ) DEALLOCATE(WaveExctnC  )
      
      IF ( ALLOCATED( HdroAddMs   ) ) DEALLOCATE(HdroAddMs   )
      IF ( ALLOCATED( HdroDmpng   ) ) DEALLOCATE(HdroDmpng   )
      IF ( ALLOCATED( HdroFreq    ) ) DEALLOCATE(HdroFreq    )
      IF ( ALLOCATED( HdroWvDir   ) ) DEALLOCATE(HdroWvDir   )
      
      IF ( ALLOCATED( WAMITFreq   ) ) DEALLOCATE(WAMITFreq   )
      IF ( ALLOCATED( WAMITPer    ) ) DEALLOCATE(WAMITPer    )
      IF ( ALLOCATED( WAMITWvDir  ) ) DEALLOCATE(WAMITWvDir  )
      IF ( ALLOCATED( SortFreqInd ) ) DEALLOCATE(SortFreqInd )
      IF ( ALLOCATED( SortWvDirInd) ) DEALLOCATE(SortWvDirInd)
      IF ( ALLOCATED( tmpComplexArr) ) DEALLOCATE(tmpComplexArr)

      ! close any WAMIT file left open by an error return
      IF ( UnWh > 0 ) CLOSE ( UnWh )
      IF ( UnW1 > 0 ) CLOSE ( UnW1 )
      IF ( UnW3 > 0 ) CLOSE ( UnW3 )
      UnWh = -1
      UnW1 = -1
      UnW3 = -1
   
   END SUBROUTINE Cleanup
            
END SUBROUTINE WAMIT_Init
!----------------------------------------------------------------------------------------------------------------------------------
!> This routine is called at the end of the simulation.
SUBROUTINE WAMIT_End( u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg )
!..................................................................................................................................

      TYPE(WAMIT_InputType),             INTENT(INOUT)  :: u           !< System inputs
      TYPE(WAMIT_ParameterType),         INTENT(INOUT)  :: p           !< Parameters     
      TYPE(WAMIT_ContinuousStateType),   INTENT(INOUT)  :: x           !< Continuous states
      TYPE(WAMIT_DiscreteStateType),     INTENT(INOUT)  :: xd          !< Discrete states
      TYPE(WAMIT_ConstraintStateType),   INTENT(INOUT)  :: z           !< Constraint states
      TYPE(WAMIT_OtherStateType),        INTENT(INOUT)  :: OtherState  !< Other states            
      TYPE(WAMIT_OutputType),            INTENT(INOUT)  :: y           !< System outputs
      TYPE(WAMIT_MiscVarType),           INTENT(INOUT)  :: m           !< Initial misc/optimization variables            
      INTEGER(IntKi),                    INTENT(  OUT)  :: ErrStat     !< Error status of the operation
      CHARACTER(*),                      INTENT(  OUT)  :: ErrMsg      !< Error message if ErrStat /= ErrID_None



         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               
      
      
         ! Place any last minute operations or calculations here:


         ! Close files here:     
                  
                  

         ! Destroy the input data:
         
      CALL WAMIT_DestroyInput( u, ErrStat, ErrMsg )


         ! Destroy the parameter data:
      CALL WAMIT_DestroyParam( p, ErrStat, ErrMsg )


         ! Destroy the state data:
         
      CALL WAMIT_DestroyContState(   x,           ErrStat, ErrMsg )
      CALL WAMIT_DestroyDiscState(   xd,          ErrStat, ErrMsg )
      CALL WAMIT_DestroyConstrState( z,           ErrStat, ErrMsg )
      CALL WAMIT_DestroyOtherState(  OtherState,  ErrStat, ErrMsg )
         
         ! Destroy misc vars:
      CALL WAMIT_DestroyMisc(  m,  ErrStat, ErrMsg )
      
         ! Destroy the output data:
         
      CALL WAMIT_DestroyOutput( y, ErrStat, ErrMsg )


      

END SUBROUTINE WAMIT_End
!----------------------------------------------------------------------------------------------------------------------------------
!> Loose coupling routine for solving constraint states, integrating continuous states, and updating discrete states.
!! Continuous, constraint, and discrete states are updated to values at t + Interval.
SUBROUTINE WAMIT_UpdateStates( t, n, Inputs, InputTimes, p, x, xd, z, OtherState, m, ErrStat, ErrMsg )
!..................................................................................................................................

      REAL(DbKi),                         INTENT(IN   ) :: t               !< Current simulation time in seconds
      INTEGER(IntKi),                     INTENT(IN   ) :: n               !< Current step of the simulation: t = n*Interval
      TYPE(WAMIT_InputType),              INTENT(INOUT) :: Inputs(:)       !< Inputs at InputTimes
      REAL(DbKi),                         INTENT(IN   ) :: InputTimes(:)   !< Times in seconds associated with Inputs
      TYPE(WAMIT_ParameterType),          INTENT(IN   ) :: p               !< Parameters
      TYPE(WAMIT_ContinuousStateType),    INTENT(INOUT) :: x               !< Input: Continuous states at t;
                                                                           !!   Output: Continuous states at t + Interval
      TYPE(WAMIT_DiscreteStateType),      INTENT(INOUT) :: xd              !< Input: Discrete states at t;
                                                                           !!   Output: Discrete states at t + Interval
      TYPE(WAMIT_ConstraintStateType),    INTENT(INOUT) :: z               !< Input: Constraint states at t;
                                                                           !!   Output: Constraint states at t + Interval
      TYPE(WAMIT_OtherStateType),         INTENT(INOUT) :: OtherState      !< Input: Other states at t;
                                                                           !!   Output: Other states at t + Interval
      TYPE(WAMIT_MiscVarType),            INTENT(INOUT) :: m               !< Misc/optimization variables            
      INTEGER(IntKi),                     INTENT(  OUT) :: ErrStat         !< Error status of the operation
      CHARACTER(*),                       INTENT(  OUT) :: ErrMsg          !< Error message if ErrStat /= ErrID_None

         ! Local variables

      INTEGER                                           :: I               ! Generic loop counter
      INTEGER                                           :: nTime           ! Number of inputs
      integer(IntKi)                                    :: iBody           ! WAMIT body index
      integer(IntKi)                                    :: AddDOFCntr      ! Counter for additional DOF

      integer(IntKi)                                    :: indxStart, indxEnd                   ! Starting and ending indices for the iBody_th sub vector in an NBody long vector

      INTEGER(IntKi)                                    :: ErrStat2        ! Error status of the operation (secondary error)
      CHARACTER(ErrMsgLen)                              :: ErrMsg2         ! Error message if ErrStat2 /= ErrID_None
      CHARACTER(*), PARAMETER                           :: RoutineName = 'WAMIT_UpdateStates'
      REAL(ReKi)                                        :: bodyPosition(2)
      REAL(ReKi)                                        :: refBodyPosition(3)
      REAL(ReKi)                                        :: tmpVec6(6)      

          ! Create dummy variables required by framework but which are not used by the module
      
      TYPE(Conv_Rdtn_InputType), ALLOCATABLE :: Conv_Rdtn_u(:)         ! Inputs
      
      TYPE(SS_Rad_InputType), ALLOCATABLE    :: SS_Rdtn_u(:)           ! Inputs
      TYPE(SS_Exc_InputType), ALLOCATABLE    :: SS_Exctn_u(:)          ! Inputs
      TYPE(WAMIT_InputType)                  :: WAMIT_u_t
      
                        
         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               
      
      nTime = size(Inputs)   
      
      
      IF ( p%RdtnMod == 1 ) THEN       ! Update the convolution radiation memory effect sub-module's state  
         
            ! Allocate array of Conv_Rdtn inputs
        
         ALLOCATE( Conv_Rdtn_u(nTime), STAT = ErrStat2 )
         IF (ErrStat2 /=0) THEN
            CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array Conv_Rdtn_u.', ErrStat, ErrMsg, RoutineName )
            RETURN
         END IF
         
         DO I=1,nTime
            ALLOCATE( Conv_Rdtn_u(I)%Velocity(size(m%Conv_Rdtn_u%Velocity)), STAT = ErrStat2  )
            IF (ErrStat2 /=0) THEN
               CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array Conv_Rdtn_u(I)%Velocity.', ErrStat, ErrMsg, RoutineName )
               RETURN
            END IF
            AddDOFCntr = 0_IntKi
            do iBody=1,p%NBody
               indxStart = p%BDOFStrt(iBody)
               indxEnd   = indxStart+5
               call hiFrameTransform( i2h, Inputs(I)%PtfmRefY, Inputs(I)%Mesh%TranslationVel(:,iBody), tmpVec6(1:3), ErrStat2, ErrMsg2)
               call hiFrameTransform( i2h, Inputs(I)%PtfmRefY, Inputs(I)%Mesh%RotationVel(:,iBody),    tmpVec6(4:6), ErrStat2, ErrMsg2)
               Conv_Rdtn_u(I)%Velocity(indxStart:indxEnd) = tmpVec6
               if ( p%NAddDOF(iBody) > 0_IntKi ) then
                  indxStart = p%BDOFStrt(iBody)+6
                  indxEnd   = indxStart-1+p%NAddDOF(iBody)
                  Conv_Rdtn_u(I)%Velocity(indxStart:indxEnd) = Inputs(I)%qAddDOFDot(AddDOFCntr+1:AddDOFCntr+p%NAddDOF(iBody))
                  AddDOFCntr = AddDOFCntr + p%NAddDOF(iBody)
               end if
            end do
         END DO

         CALL Conv_Rdtn_UpdateStates( t, n, Conv_Rdtn_u, InputTimes, p%Conv_Rdtn, x%Conv_Rdtn, xd%Conv_Rdtn, &
                                      z%Conv_Rdtn, OtherState%Conv_Rdtn, m%Conv_Rdtn, ErrStat2, ErrMsg2 )
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )

         DEALLOCATE(Conv_Rdtn_u)
         IF ( ErrStat >= AbortErrLev ) RETURN

      ELSE IF ( p%RdtnMod == 2 )  THEN       ! Update the state-space radiation memory effect sub-module's state      
          
           ! Allocate array of SS_Rdtn inputs
        
         ALLOCATE( SS_Rdtn_u(nTime), STAT = ErrStat2 )
         IF (ErrStat2 /=0) THEN
            CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array SS_Rdtn_u.', ErrStat, ErrMsg, RoutineName )
            RETURN
         END IF
         
         DO I=1,nTime
            ALLOCATE( SS_Rdtn_u(I)%dq(size(m%SS_Rdtn_u%dq)), STAT = ErrStat2  )
            IF (ErrStat2 /=0) THEN
               CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array SS_Rdtn_u(I)%dq.', ErrStat, ErrMsg, RoutineName )
               RETURN
            END IF
            do iBody=1,p%NBody
               indxStart = (iBody-1)*6+1
               call hiFrameTransform( i2h, Inputs(I)%PtfmRefY, Inputs(I)%Mesh%TranslationVel(:,iBody), tmpVec6(1:3), ErrStat2, ErrMsg2)
               call hiFrameTransform( i2h, Inputs(I)%PtfmRefY, Inputs(I)%Mesh%RotationVel(:,iBody),    tmpVec6(4:6), ErrStat2, ErrMsg2)
               SS_Rdtn_u(I)%dq(indxStart:indxStart+5)   = tmpVec6
            end do
         END DO
         
         CALL SS_Rad_UpdateStates( t, n, SS_Rdtn_u, InputTimes, p%SS_Rdtn, x%SS_Rdtn, xd%SS_Rdtn, z%SS_Rdtn, OtherState%SS_Rdtn, m%SS_Rdtn, ErrStat2, ErrMsg2 )
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         
         DEALLOCATE(SS_Rdtn_u)
         IF ( ErrStat >= AbortErrLev ) RETURN
         
      END IF
      
      IF ( (p%ExctnMod>0).AND.(p%ExctnDisp==2) ) THEN
         ! Advance the low-pass filter of the body positions with the input at time t. WAMIT_CalcOutput applies one more
         ! filter step with its current input (the same convention as the PtfmRefY and PtfmRefXY filters in HydroDyn).
         CALL WAMIT_CopyInput(Inputs(1), WAMIT_u_t, MESH_NEWCOPY, ErrStat2, ErrMsg2)
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         CALL WAMIT_Input_ExtrapInterp(Inputs, InputTimes, WAMIT_u_t, t, ErrStat2, ErrMsg2)
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         IF ( ErrStat >= AbortErrLev ) THEN
            CALL WAMIT_DestroyInput( WAMIT_u_t, ErrStat2, ErrMsg2)
            RETURN
         END IF
         DO iBody = 1,p%NBody
            ! Current unfiltered body position at time t
            bodyPosition(1) = WAMIT_u_t%Mesh%TranslationDisp(1,iBody)
            bodyPosition(2) = WAMIT_u_t%Mesh%TranslationDisp(2,iBody)
            ! Filtered body position
            xd%BdyPosFilt(:,iBody,3) = xd%BdyPosFilt(:,iBody,2)
            xd%BdyPosFilt(:,iBody,2) = xd%BdyPosFilt(:,iBody,1)
            xd%BdyPosFilt(1,iBody,1) = p%ExctnFiltConst * xd%BdyPosFilt(1,iBody,1) + (1.0_ReKi - p%ExctnFiltConst) * bodyPosition(1)
            xd%BdyPosFilt(2,iBody,1) = p%ExctnFiltConst * xd%BdyPosFilt(2,iBody,1) + (1.0_ReKi - p%ExctnFiltConst) * bodyPosition(2)  
         END DO
         CALL WAMIT_DestroyInput( WAMIT_u_t, ErrStat2, ErrMsg2)
      END IF
      IF ( p%ExctnMod == 2 )  THEN       ! Update the state-space wave excitation sub-module's states      
          
           ! Allocate array of dummy SS_Excitation inputs for the framework
        
         allocate( SS_Exctn_u(nTime), STAT = ErrStat2 )
         if (ErrStat2 /=0) then
            CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array SS_Exctn_u.', ErrStat, ErrMsg, RoutineName )
            return
         end if
         ! Position at which the wave elevation is taken. NBodyMod=2: the actual body position, because the WAMIT data are
         ! relative to the body reference point. NBodyMod=1 or 3: the WAMIT data already contain the phase of the body offset,
         ! so the position is the displacement from the reference position, which has rotated with the reference yaw PtfmRefY
         ! (as for the excitation tables in WAMIT_CalcOutput).
         if (p%ExctnDisp == 1 .or. p%ExctnDisp == 2) then
            DO I=1,nTime
               ALLOCATE( SS_Exctn_u(I)%PtfmPos(3,p%NBody), STAT = ErrStat2  )
               IF (ErrStat2 /=0) THEN
                  CALL SetErrStat( ErrID_Fatal, 'Failed to allocate array SS_Exctn_u(I)%PtfmPos.', ErrStat, ErrMsg, RoutineName )
                  RETURN
               END IF
               SS_Exctn_u(I)%PtfmPos = 0.0_ReKi
               do iBody=1,p%NBody
                  if (p%ExctnDisp == 1) then ! Use unfiltered position
                     SS_Exctn_u(I)%PtfmPos(1:2,iBody) = Inputs(I)%Mesh%TranslationDisp(1:2,iBody)
                  else                       ! Use filtered position (only need x and y coordinates)
                     SS_Exctn_u(I)%PtfmPos(1:2,iBody) = xd%BdyPosFilt(:,iBody,I)
                  end if
                  if (p%NBodyMod == 2) then
                     SS_Exctn_u(I)%PtfmPos(1:2,iBody) = SS_Exctn_u(I)%PtfmPos(1:2,iBody) + Inputs(I)%Mesh%Position(1:2,iBody)
                  else
                     call hiFrameTransform( h2i, Inputs(I)%PtfmRefY, Inputs(I)%Mesh%Position(1:3,iBody), refBodyPosition, ErrStat2, ErrMsg2 )
                     SS_Exctn_u(I)%PtfmPos(1:2,iBody) = SS_Exctn_u(I)%PtfmPos(1:2,iBody) - ( refBodyPosition(1:2) - Inputs(I)%Mesh%Position(1:2,iBody) )
                  end if
               end do
            END DO
         end if
         
         call SS_Exc_UpdateStates( t, n, SS_Exctn_u, InputTimes, p%SS_Exctn, x%SS_Exctn, xd%SS_Exctn, z%SS_Exctn, OtherState%SS_Exctn, m%SS_Exctn, ErrStat2, ErrMsg2 )
            CALL SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         
         deallocate(SS_Exctn_u)
         
      END IF
      
END SUBROUTINE WAMIT_UpdateStates
!----------------------------------------------------------------------------------------------------------------------------------
!> Routine for computing outputs, used in both loose and tight coupling.
SUBROUTINE WAMIT_CalcOutput( Time, u, p, x, xd, z, OtherState, y, m, ErrStat, ErrMsg )   
!..................................................................................................................................
   
      REAL(DbKi),                      INTENT(IN   )  :: Time        !< Current simulation time in seconds
      TYPE(WAMIT_InputType),           INTENT(IN   )  :: u           !< Inputs at Time
      TYPE(WAMIT_ParameterType),       INTENT(IN   )  :: p           !< Parameters
      TYPE(WAMIT_ContinuousStateType), INTENT(IN   )  :: x           !< Continuous states at Time
      TYPE(WAMIT_DiscreteStateType),   INTENT(IN   )  :: xd          !< Discrete states at Time
      TYPE(WAMIT_ConstraintStateType), INTENT(IN   )  :: z           !< Constraint states at Time
      TYPE(WAMIT_OtherStateType),      INTENT(IN   )  :: OtherState  !< Other states at Time
      TYPE(WAMIT_OutputType),          INTENT(INOUT)  :: y           !< Outputs computed at Time (Input only so that mesh con-
                                                                     !!   nectivity information does not have to be recalculated)
      TYPE(WAMIT_MiscVarType),         INTENT(INOUT)  :: m           !< Misc/optimization variables            
      INTEGER(IntKi),                  INTENT(  OUT)  :: ErrStat     !< Error status of the operation
      CHARACTER(*),                    INTENT(  OUT)  :: ErrMsg      !< Error message if ErrStat /= ErrID_None

      
            
         ! Local Variables:
      INTEGER(IntKi)                       :: I                                       ! Generic index
      REAL(ReKi)                           :: q(p%NDOF), qdot(p%NDOF), qdotdot(p%NDOF)! kinematics for all WAMIT bodies
      REAL(ReKi)                           :: rotdisp(3)                              ! small angle rotational displacements
      INTEGER(IntKi)                       :: iBody                                   ! Counter for WAMIT bodies.  If NBodyMod > 1 then NBody = 1, and hence iBody = 1
      INTEGER(IntKi)                       :: indxStart, indxEnd                      ! Starting and ending indices for the iBody_th sub vector in an NBody long vector
      INTEGER(IntKi)                       :: AddDOFCntr                              ! Aggregated counter for additional DOF forcing outputs
      REAL(ReKi)                           :: bodyPosition(3)                         ! x-y displaced location of a WAMIT body (relative to 
      REAL(ReKi)                           :: refBodyPosition(3)
      REAL(ReKi)                           :: tmpVec3(3),tmpVec6(6)
      REAL(ReKi),      PARAMETER           :: LrgAngle = 0.261799387799149            ! Threshold for platform roll and pitch rotation (15 deg). This is consistent with the ElastoDyn check.

        ! Error handling
      CHARACTER(1024)                      :: ErrMsg2                                 ! Temporary error message for calls
      INTEGER(IntKi)                       :: ErrStat2                                ! Temporary error status for calls
      CHARACTER(*),    PARAMETER           :: RoutineName = 'WAMIT_CalcOutput'

         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               

         ! Compute the load contribution from incident waves (i.e., the diffraction problem):
      if ( p%ExctnMod == 0 ) then
         
         m%F_Waves1 = 0.0_ReKi
         
      else if ( p%ExctnMod == 1 ) then

         ! Abort if the wave excitation loads have not been computed yet:
         IF ( .NOT. ALLOCATED ( p%WaveExctnGrid ) )  THEN
            ErrMsg  = ' Routine WAMIT_Init() must be called before routine WAMIT_CalcOutput().'
            ErrStat = ErrID_Fatal
            RETURN
         END IF

         if ( p%ExctnDisp == 0 ) then         

            DO iBody  = 1,p%NBody
               bodyPosition(1) = 0.0
               bodyPosition(2) = 0.0
               bodyPosition(3) = WrapToPi(u%PtfmRefY)

               indxStart = p%BDOFStrt(iBody)
               indxEnd   = indxStart+5+p%NAddDOF(iBody)
               ! WaveExctnGrid dimensions are: 1st: wavetime, 2nd: X, 3rd: Y, 4th: PRP yaw offset, 5th: Force component for each WAMIT Body
               m%F_Waves1(indxStart:indxEnd) = WAMIT_ForceWaves_Interp( 6+p%NAddDOF(iBody), Time, bodyPosition, p%WaveExctnGrid(:,:,:,:,indxStart:indxEnd), p%ExctnGridParams, m%WaveField_m, ErrStat2, ErrMsg2 )
                  call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            END DO

         else ! p%ExctnDisp > 0; we are using the displaced x,y location of the WAMIT bodies to determine the wave exication force

            DO iBody  = 1,p%NBody
               IF ( p%ExctnDisp == 1 ) THEN
                  ! Current unfiltered body position
                  bodyPosition(1) = u%Mesh%TranslationDisp(1,iBody)
                  bodyPosition(2) = u%Mesh%TranslationDisp(2,iBody)
               ELSE IF ( p%ExctnDisp == 2 ) THEN
                  ! Use filtered body position
                  bodyPosition(1) = p%ExctnFiltConst * xd%BdyPosFilt(1,iBody,1) + (1.0_ReKi - p%ExctnFiltConst) * u%Mesh%TranslationDisp(1,iBody)
                  bodyPosition(2) = p%ExctnFiltConst * xd%BdyPosFilt(2,iBody,1) + (1.0_ReKi - p%ExctnFiltConst) * u%Mesh%TranslationDisp(2,iBody)
               END IF
               bodyPosition(3) = WrapToPi(u%PtfmRefY)

               ! Remove baseline displacement due to non-zero yaw orientation and body offset from PRP
               CALL hiFrameTransform(h2i,u%PtfmRefY,u%Mesh%Position(1:3,iBody), refBodyPosition, ErrStat2, ErrMsg2 )
               bodyPosition(1) = bodyPosition(1) - (refBodyPosition(1) - u%Mesh%Position(1,iBody))
               bodyPosition(2) = bodyPosition(2) - (refBodyPosition(2) - u%Mesh%Position(2,iBody))

               indxStart = p%BDOFStrt(iBody)
               indxEnd   = indxStart+5+p%NAddDOF(iBody)
               ! WaveExctnGrid dimensions are: 1st: wavetime, 2nd: X, 3rd: Y, 4th: PRP yaw offset, 5th: Force component for each WAMIT Body
               m%F_Waves1(indxStart:indxEnd) = WAMIT_ForceWaves_Interp( 6+p%NAddDOF(iBody), Time, bodyPosition, p%WaveExctnGrid(:,:,:,:,indxStart:indxEnd), p%ExctnGridParams, m%WaveField_m, ErrStat2, ErrMsg2 )
                  call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            END DO

         end if

      else if ( p%ExctnMod == 2 ) then
         
         call SS_Exc_CalcOutput( Time, m%SS_Exctn_u, p%SS_Exctn, x%SS_Exctn, xd%SS_Exctn,  &
                                z%SS_Exctn, OtherState%SS_Exctn, m%SS_Exctn_y, m%SS_Exctn, ErrStat2, ErrMsg2 )
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         m%F_Waves1  (:) = m%SS_Exctn_y%y
            ! The state-space model gives the loads in the frame of the platform reference yaw; rotate them to the global frame
         do iBody = 1, p%NBody
            indxStart = (iBody-1)*6
            call hiFrameTransform( h2i, u%PtfmRefY, m%F_Waves1(indxStart+1:indxStart+3), tmpVec3, ErrStat2, ErrMsg2 )
            m%F_Waves1(indxStart+1:indxStart+3) = tmpVec3
            call hiFrameTransform( h2i, u%PtfmRefY, m%F_Waves1(indxStart+4:indxStart+6), tmpVec3, ErrStat2, ErrMsg2 )
            m%F_Waves1(indxStart+4:indxStart+6) = tmpVec3
         end do
         
      end if
      
      AddDOFCntr = 0_IntKi
      do iBody = 1, p%NBody
         
         ! Determine the rotational angles from the direction-cosine matrix
         ! rotdisp   = GetRotAngs ( u%PtfmRefY, u%Mesh%Orientation(:,:,iBody), ErrStat, ErrMsg )
         ! rotdisp(3) = rotdisp(3) - u%PtfmRefY ! Remove the large yaw offset
         rotdisp    = EulerExtractZYX ( u%Mesh%Orientation(:,:,iBody) )
         IF ( (ABS(rotdisp(1)) > LrgAngle) .AND. m%FrstWarn_LrgR ) THEN
            ErrStat2 = ErrID_Severe
            ErrMsg2  = 'Roll angle of a potential-flow body violated the small angle assumption. The solution might be inaccurate. Simulation continuing, but future warnings will be suppressed.'
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            m%FrstWarn_LrgR = .FALSE.
         END IF
         IF ( (ABS(rotdisp(2)) > LrgAngle) .AND. m%FrstWarn_LrgP ) THEN
            ErrStat2 = ErrID_Severe
            ErrMsg2  = 'Pitch angle of a potential-flow body violated the small angle assumption. The solution might be inaccurate. Simulation continuing, but future warnings will be suppressed.'
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            m%FrstWarn_LrgP = .FALSE.
         END IF
         IF ( (ABS( WrapToPi(rotDisp(3)-u%PtfmRefY) ) > LrgAngle) .AND. m%FrstWarn_LrgY ) THEN
            ErrStat2 = ErrID_Severe
            ErrMsg2  = 'Yaw angle of a potential-flow body relative to the reference yaw position (PtfmRefY) violated the small angle assumption. The solution might be inaccurate. Consider using PtfmYMod=1 and adjust PtfmYCutOff. Simulation continuing, but future warnings will be suppressed.'
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
            m%FrstWarn_LrgY = .FALSE.
         END IF

         indxStart = p%BDOFStrt(iBody)
         indxEnd   = indxStart+5

         ! Displacement with Tait-Bryan angles following the intrinsic Z-Y-X convention
         q(indxStart:indxEnd) = reshape((/real(u%Mesh%TranslationDisp(:,iBody),ReKi),rotdisp(:)/),(/6/))

         ! Get velocity and acceleration in the heading frame
         call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%TranslationVel(:,iBody), tmpVec6(1:3), ErrStat2, ErrMsg2)
         call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%RotationVel(:,iBody),    tmpVec6(4:6), ErrStat2, ErrMsg2)
         qdot   (indxStart:indxEnd)   = tmpVec6
         call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%TranslationAcc(:,iBody), tmpVec6(1:3), ErrStat2, ErrMsg2)
         call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%RotationAcc(:,iBody),    tmpVec6(4:6), ErrStat2, ErrMsg2)
         qdotdot(indxStart:indxEnd)   = tmpVec6

         if ( p%NAddDOF(iBody) > 0_IntKi ) then
            indxStart = p%BDOFStrt(iBody) + 6
            indxEnd   = indxStart - 1 + p%NAddDOF(iBody)
            q      (indxStart:indxEnd) = u%qAddDOF      (AddDOFCntr+1:AddDOFCntr+p%NAddDOF(iBody))
            qdot   (indxStart:indxEnd) = u%qAddDOFDot   (AddDOFCntr+1:AddDOFCntr+p%NAddDOF(iBody))
            qdotdot(indxStart:indxEnd) = u%qAddDOFDotDot(AddDOFCntr+1:AddDOFCntr+p%NAddDOF(iBody))
            AddDOFCntr = AddDOFCntr + p%NAddDOF(iBody)
         end if
         
      end do
      
      ! Compute the load contribution from hydrostatics:
      ! Hydrostatic load in the yaw-offset frame
      ! m%F_HS = -matmul(p%HdroSttc,q)
      m%F_HS = 0.
      do iBody = 1, p%NBody
         indxStart = p%BDOFStrt(iBody)
         indxEnd   = p%BDOFStrt(iBody)+5
         m%F_HS((indxStart+2):(indxEnd-1)) = -matmul(p%HdroSttc((indxStart+2):(indxEnd-1),(indxStart+2):(indxEnd-1)),&
                                                              q((indxStart+2):(indxEnd-1)))
         if ( p%NAddDOF(iBody) > 0_IntKi ) then
            m%F_HS((indxEnd+1):(indxEnd+p%NAddDOF(iBody))) = -matmul(p%HdroSttc((indxEnd+1):(indxEnd+p%NAddDOF(iBody)),(indxStart+2):(indxEnd-1)),          &
                                                              q((indxStart+2):(indxEnd-1)))
            m%F_HS(indxStart:indxEnd+p%NAddDOF(iBody))     =  m%F_HS(indxStart:indxEnd+p%NAddDOF(iBody))                                                    &
                                                             -matmul(p%HdroSttc(indxStart:indxEnd+p%NAddDOF(iBody),(indxEnd+1):(indxEnd+p%NAddDOF(iBody))), &
                                                              q((indxEnd+1):(indxEnd+p%NAddDOF(iBody))))
         end if
         m%F_HS(indxStart:indxEnd) =  m%F_HS(indxStart:indxEnd) + p%F_HS_Moment_Offset(:,iBody)
      end do 

      ! Transform hydrostatic loads back to the inertial frame
      do iBody = 1, p%NBody
         indxStart = p%BDOFStrt(iBody)
         indxEnd   = indxStart+2
         ! call hiFrameTransform( h2i, u%PtfmRefY, m%F_HS(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         call hiFrameTransform( h2i, q(p%BDOFStrt(iBody)+5), m%F_HS(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_HS(indxStart:indxEnd) = tmpVec3
         indxStart = indxEnd+1
         indxEnd   = indxStart+2
         ! call hiFrameTransform( h2i, u%PtfmRefY, m%F_HS(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         call hiFrameTransform( h2i, q(p%BDOFStrt(iBody)+5), m%F_HS(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_HS(indxStart:indxEnd) = tmpVec3
      end do   
      
     
         ! If necessary, compute the load contribution from wave radiation damping
         !   (i.e., the radiation problem):

      IF ( p%RdtnMod == 1 )  THEN ! .TRUE. when we will be modeling wave radiation damping.
         m%Conv_Rdtn_u%Velocity = qdot
         CALL Conv_Rdtn_CalcOutput( Time, m%Conv_Rdtn_u, p%Conv_Rdtn, x%Conv_Rdtn, xd%Conv_Rdtn,  &
                                z%Conv_Rdtn, OtherState%Conv_Rdtn, m%Conv_Rdtn_y, m%Conv_Rdtn, ErrStat2, ErrMsg2 )
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         m%F_Rdtn  (:) = m%Conv_Rdtn_y%F_Rdtn

      ELSE IF ( p%RdtnMod == 2 )  THEN 
         m%SS_Rdtn_u%dq = qdot
         CALL SS_Rad_CalcOutput( Time, m%SS_Rdtn_u, p%SS_Rdtn, x%SS_Rdtn, xd%SS_Rdtn,  &
                                z%SS_Rdtn, OtherState%SS_Rdtn, m%SS_Rdtn_y, m%SS_Rdtn, ErrStat2, ErrMsg2 )
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )
         m%F_Rdtn  (:) = m%SS_Rdtn_y%y
      ELSE ! We must not be modeling wave radiation damping.

      ! Set the total load contribution from radiation damping to zero:

         m%F_Rdtn        (:) = 0.0

      END IF       
      
      do iBody = 1, p%NBody
         indxStart = p%BDOFStrt(iBody)
         indxEnd   = indxStart+2
         call hiFrameTransform( h2i, u%PtfmRefY, m%F_Rdtn(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_Rdtn(indxStart:indxEnd) = tmpVec3

         indxStart = indxEnd+1
         indxEnd   = indxStart+2
         call hiFrameTransform( h2i, u%PtfmRefY, m%F_Rdtn(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_Rdtn(indxStart:indxEnd) = tmpVec3
      end do

      ! Compute Added Mass Forces
      
         ! Set the platform added mass matrix, PtfmAM, to be the infinite-frequency
         !   limit of the frequency-dependent hydrodynamic added mass matrix,
         !   HdroAdMsI:
         
         !added mass:

      m%F_PtfmAM     =   -matmul(p%HdroAdMsI, qdotdot) ! In h-frame
      do iBody = 1, p%NBody
         indxStart = p%BDOFStrt(iBody)
         indxEnd   = indxStart+2
         call hiFrameTransform( h2i, u%PtfmRefY, m%F_PtfmAM(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_PtfmAM(indxStart:indxEnd) = tmpVec3

         indxStart = indxEnd+1
         indxEnd   = indxStart+2
         call hiFrameTransform( h2i, u%PtfmRefY, m%F_PtfmAM(indxStart:indxEnd), tmpVec3, ErrStat2, ErrMsg2 )
         m%F_PtfmAM(indxStart:indxEnd) = tmpVec3
      end do
      
         ! Compute outputs here:
      AddDOFCntr = 0_IntKi
      do iBody = 1, p%NBody
         indxStart = p%BDOFStrt(iBody) - 1_IntKi
         DO I=1,3
            y%Mesh%Force(I,iBody)    = m%F_PtfmAM(indxStart+I)   + m%F_Rdtn(indxStart+I)   + m%F_Waves1(indxStart+I)   + m%F_HS(indxStart+I) 
         END DO
         DO I=1,3
            y%Mesh%Moment(I,iBody)   = m%F_PtfmAM(indxStart+I+3) + m%F_Rdtn(indxStart+I+3) + m%F_Waves1(indxStart+I+3) + m%F_HS(indxStart+I+3)
         END DO
         IF (p%NAddDOF(iBody) > 0_IntKi) THEN
            indxStart   = p%BDOFStrt(iBody) + 6_IntKi
            indxEnd     = p%BDOFStrt(iBody) + 5_IntKi + p%NAddDOF(iBody)
            y%FAddDOF(AddDOFCntr+1_IntKi:AddDOFCntr+p%NAddDOF(iBody)) = m%F_PtfmAM(indxStart:indxEnd) + m%F_Rdtn(indxStart:indxEnd) + m%F_Waves1(indxStart:indxEnd) + m%F_HS(indxStart:indxEnd)
            AddDOFCntr  = AddDOFCntr + p%NAddDOF(iBody)
         END IF
      end do
      
      
      ! Output channels will be dealt with by the HydroDyn module
             
END SUBROUTINE WAMIT_CalcOutput


!----------------------------------------------------------------------------------------------------------------------------------
!> Tight coupling routine for computing derivatives of continuous states
SUBROUTINE WAMIT_CalcContStateDeriv( Time, u, p, x, xd, z, OtherState, m, dxdt, ErrStat, ErrMsg )  
!..................................................................................................................................
   
      REAL(DbKi),                        INTENT(IN   )  :: Time        !< Current simulation time in seconds
      TYPE(WAMIT_InputType),             INTENT(IN   )  :: u           !< Inputs at Time                    
      TYPE(WAMIT_ParameterType),         INTENT(IN   )  :: p           !< Parameters                             
      TYPE(WAMIT_ContinuousStateType),   INTENT(IN   )  :: x           !< Continuous states at Time
      TYPE(WAMIT_DiscreteStateType),     INTENT(IN   )  :: xd          !< Discrete states at Time
      TYPE(WAMIT_ConstraintStateType),   INTENT(IN   )  :: z           !< Constraint states at Time
      TYPE(WAMIT_OtherStateType),        INTENT(IN   )  :: OtherState  !< Other states                    
      TYPE(WAMIT_MiscVarType),           INTENT(INOUT)  :: m           !< Misc/optimization variables            
      TYPE(WAMIT_ContinuousStateType),   INTENT(  OUT)  :: dxdt        !< Continuous state derivatives at Time
      INTEGER(IntKi),                    INTENT(  OUT)  :: ErrStat     !< Error status of the operation     
      CHARACTER(*),                      INTENT(  OUT)  :: ErrMsg      !< Error message if ErrStat /= ErrID_None

      integer(IntKi)                                    :: iBody                ! WAMIT body index
      integer(IntKi)                                    :: indxStart            ! Starting and ending indices for the iBody_th sub vector in an NBody long vector
      real(SiKi)                                        :: waveElev0(p%NBody)   
      real(ReKi)                                        :: tmpVec6(6)
      integer(IntKi)                                    :: ErrStat2
      character(ErrMsgLen)                              :: ErrMsg2
      character(*), parameter                           :: RoutineName = 'WAMIT_CalcContStateDeriv'


         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               
      
      
         ! Compute the first time derivatives of the continuous states here:
      if (p%RdtnMod == 2) then
         do iBody = 1, p%NBody
            indxStart = (iBody-1)*6+1 
            call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%TranslationVel(:,iBody), tmpVec6(1:3), ErrStat2, ErrMsg2)
            call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%RotationVel(:,iBody),    tmpVec6(4:6), ErrStat2, ErrMsg2)
            m%SS_Rdtn_u%dq(indxStart:indxStart+5) = tmpVec6
         end do
      
         CALL SS_Rad_CalcContStateDeriv( Time, m%SS_Rdtn_u, p%SS_Rdtn, x%SS_Rdtn, xd%SS_Rdtn, z%SS_Rdtn, OtherState%SS_Rdtn, m%SS_Rdtn, dxdt%SS_Rdtn, ErrStat2, ErrMsg2 )
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )      
      end if
         
         ! NOTE: The input below (0.0) will only work as part of a linearization Get_OP call! If this routine (WAMIT_CalcContStateDeriv) is called in another context, then the following
         ! input needs to be implemented generically. As of Aug 10, 2020, this is only called for Get_OP related work. GJH
      if (p%ExctnMod == 2) then
         waveElev0 = 0.0_SiKi
         CALL SS_Exc_CalcContStateDeriv( Time, waveElev0, p%SS_Exctn, x%SS_Exctn, xd%SS_Exctn, z%SS_Exctn, OtherState%SS_Exctn, m%SS_Exctn, dxdt%SS_Exctn, ErrStat2, ErrMsg2 )
            call SetErrStat( ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName )      
      end if

END SUBROUTINE WAMIT_CalcContStateDeriv
!----------------------------------------------------------------------------------------------------------------------------------
!> Tight coupling routine for updating discrete states
SUBROUTINE WAMIT_UpdateDiscState( Time, n, u, p, x, xd, z, OtherState, m, ErrStat, ErrMsg )   
!..................................................................................................................................
   
      REAL(DbKi),                         INTENT(IN   )  :: Time        !< Current simulation time in seconds 
      INTEGER(IntKi),                     INTENT(IN   )  :: n           !< Current step of the simulation: t = n*Interval
      TYPE(WAMIT_InputType),              INTENT(IN   )  :: u           !< Inputs at Time                       
      TYPE(WAMIT_ParameterType),          INTENT(IN   )  :: p           !< Parameters                                 
      TYPE(WAMIT_ContinuousStateType),    INTENT(IN   )  :: x           !< Continuous states at Time
      TYPE(WAMIT_DiscreteStateType),      INTENT(INOUT)  :: xd          !< Input: Discrete states at Time; 
                                                                        !<   Output: Discrete states at Time + Interval
      TYPE(WAMIT_ConstraintStateType),    INTENT(IN   )  :: z           !< Constraint states at Time
      TYPE(WAMIT_OtherStateType),         INTENT(INOUT)  :: OtherState  !< Other states at Time (THIS [intent out] VIOLATES THE FRAMEWORK)          
      TYPE(WAMIT_MiscVarType),            INTENT(INOUT)  :: m           !< Misc/optimization variables            
      INTEGER(IntKi),                     INTENT(  OUT)  :: ErrStat     !< Error status of the operation
      CHARACTER(*),                       INTENT(  OUT)  :: ErrMsg      !< Error message if ErrStat /= ErrID_None
      
      integer(IntKi)                                     :: iBody               ! WAMIT body index
      integer(IntKi)                                     :: indxStart, indxEnd  ! Starting and ending indices for the iBody_th sub vector in an NBody long vector
      integer(IntKi)                                     :: AddDOFCntr          ! Counter for additional DOF
      REAL(ReKi)                                         :: tmpVec6(6)

         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               
      
      
         ! Update discrete states here:
      IF ( p%RdtnMod == 1 )  THEN ! .TRUE. when we will be modeling wave radiation damping.
         AddDOFCntr = 0_IntKi
         do iBody=1,p%NBody
               indxStart = p%BDOFStrt(iBody)
               indxEnd   = indxStart+5
               call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%TranslationVel(:,iBody), tmpVec6(1:3), ErrStat, ErrMsg)
               call hiFrameTransform( i2h, u%PtfmRefY, u%Mesh%RotationVel(:,iBody),    tmpVec6(4:6), ErrStat, ErrMsg)
               m%Conv_Rdtn_u%Velocity(indxStart:indxEnd) = tmpVec6
               if ( p%NAddDOF(iBody) > 0_IntKi ) then
                  indxStart = p%BDOFStrt(iBody)+6
                  indxEnd   = indxStart-1+p%NAddDOF(iBody)
                  m%Conv_Rdtn_u%Velocity(indxStart:indxEnd) = u%qAddDOFDot(AddDOFCntr+1:AddDOFCntr+p%NAddDOF(iBody))
                  AddDOFCntr = AddDOFCntr + p%NAddDOF(iBody)
               end if
         end do
         CALL Conv_Rdtn_UpdateDiscState( Time, n, m%Conv_Rdtn_u, p%Conv_Rdtn, x%Conv_Rdtn, xd%Conv_Rdtn, z%Conv_Rdtn, &
                                         OtherState%Conv_Rdtn, m%Conv_Rdtn, ErrStat, ErrMsg )
         
      END IF
         
       
END SUBROUTINE WAMIT_UpdateDiscState
!----------------------------------------------------------------------------------------------------------------------------------
!> Tight coupling routine for solving for the residual of the constraint state equations
SUBROUTINE WAMIT_CalcConstrStateResidual( Time, u, p, x, xd, z, OtherState, m, z_residual, ErrStat, ErrMsg )   
!..................................................................................................................................
   
      REAL(DbKi),                        INTENT(IN   )  :: Time        !< Current simulation time in seconds   
      TYPE(WAMIT_InputType),             INTENT(IN   )  :: u           !< Inputs at Time                       
      TYPE(WAMIT_ParameterType),         INTENT(IN   )  :: p           !< Parameters                           
      TYPE(WAMIT_ContinuousStateType),   INTENT(IN   )  :: x           !< Continuous states at Time
      TYPE(WAMIT_DiscreteStateType),     INTENT(IN   )  :: xd          !< Discrete states at Time
      TYPE(WAMIT_ConstraintStateType),   INTENT(IN   )  :: z           !< Constraint states at Time (possibly a guess)
      TYPE(WAMIT_OtherStateType),        INTENT(IN   )  :: OtherState  !< Other states                    
      TYPE(WAMIT_MiscVarType),           INTENT(INOUT)  :: m           !< Misc/optimization variables            
      TYPE(WAMIT_ConstraintStateType),   INTENT(  OUT)  :: z_residual  !< Residual of the constraint state equations using  
                                                                       !!     the input values described above      
      INTEGER(IntKi),                    INTENT(  OUT)  :: ErrStat     !< Error status of the operation
      CHARACTER(*),                      INTENT(  OUT)  :: ErrMsg      !< Error message if ErrStat /= ErrID_None

               
         ! Initialize ErrStat
         
      ErrStat = ErrID_None         
      ErrMsg  = ""               
      
      
         ! Solve for the constraint states here:
      call SS_Rad_CalcConstrStateResidual( Time, m%SS_Rdtn_u, p%SS_Rdtn, x%SS_Rdtn, xd%SS_Rdtn, z%SS_Rdtn, OtherState%SS_Rdtn, m%SS_Rdtn, z_residual%SS_Rdtn, ErrStat, ErrMsg ) 

END SUBROUTINE WAMIT_CalcConstrStateResidual
!----------------------------------------------------------------------------------------------------------------------------------
!> Other supporting subroutines
!..................................................................................................................................
FUNCTION GetAngleInRangeR8(inAngle,minAngle,maxAngle,outAngle)
   REAL(R8Ki), INTENT(IN   ) :: inAngle
   REAL(R8Ki), INTENT(IN   ) :: minAngle
   REAL(R8Ki), INTENT(IN   ) :: maxAngle
   REAL(R8Ki), INTENT(  OUT) :: outAngle
   LOGICAL                   :: GetAngleInRangeR8
   REAL(R8Ki), PARAMETER     :: Tol = 0.001  ! deg

   GetAngleInRangeR8 = .FALSE.
   if ( ( inAngle > (minAngle-Tol) ) .AND. ( inAngle < (maxAngle+Tol) ) ) then
      GetAngleInRangeR8 = .TRUE.
      outAngle = inAngle
   else if (inAngle < minAngle ) then
      outAngle = inAngle + ceiling((minAngle-Tol-inAngle)/360.0)*360.0  ! smallest number of turns that brings the angle within the tolerance of the range
      if ( outAngle < (maxAngle+Tol) ) then
         GetAngleInRangeR8 = .TRUE.
      end if
   else ! inAngle > maxAngle
      outAngle = inAngle - ceiling((inAngle-maxAngle-Tol)/360.0)*360.0  ! smallest number of turns that brings the angle within the tolerance of the range
      if ( outAngle > (minAngle-Tol) ) then
         GetAngleInRangeR8 = .TRUE.
      end if
   end if

END FUNCTION GetAngleInRangeR8

FUNCTION GetAngleInRangeR4(inAngle,minAngle,maxAngle,outAngle)
   REAL(SiKi), INTENT(IN   ) :: inAngle
   REAL(SiKi), INTENT(IN   ) :: minAngle
   REAL(SiKi), INTENT(IN   ) :: maxAngle
   REAL(SiKi), INTENT(  OUT) :: outAngle
   LOGICAL                   :: GetAngleInRangeR4
   REAL(SiKi), PARAMETER     :: Tol = 0.001  ! deg

   GetAngleInRangeR4 = .FALSE.
   if ( ( inAngle > (minAngle-Tol) ) .AND. ( inAngle < (maxAngle+Tol) ) ) then
      GetAngleInRangeR4 = .TRUE.
      outAngle = inAngle
   else if (inAngle < minAngle ) then
      outAngle = inAngle + ceiling((minAngle-Tol-inAngle)/360.0)*360.0  ! smallest number of turns that brings the angle within the tolerance of the range
      if ( outAngle < (maxAngle+Tol) ) then
         GetAngleInRangeR4 = .TRUE.
      end if
   else ! inAngle > maxAngle
      outAngle = inAngle - ceiling((inAngle-maxAngle-Tol)/360.0)*360.0  ! smallest number of turns that brings the angle within the tolerance of the range
      if ( outAngle > (minAngle-Tol) ) then
         GetAngleInRangeR4 = .TRUE.
      end if
   end if

END FUNCTION GetAngleInRangeR4
!----------------------------------------------------------------------------------------------------------------------------------
END MODULE WAMIT
!**********************************************************************************************************************************
