.. _api_change:

API changes between versions
============================

This page lists the main changes in the OpenFAST API (input files) between different versions.

The changes are tabulated according to the module input file, line number, and flag name.
The line number corresponds to the resulting line number after all changes are implemented.
Thus, be sure to implement each in order so that subsequent line numbers are correct.

<<<<<<< HEAD
OpenFAST v5.0.x to OpenFAST  v5.1.0
-----------------------------------

Under-relaxation is introduced for the tight-coupling iterative solver to improve numerical stability, requiring two new inputs in the main OpenFAST input file.

The generalized support-structure (GS) influence model was added to AeroDyn. This introduces three new switches (``GSPotent``, ``GSShadow``, ``GSAero``) after ``TwrAero`` in the AeroDyn primary input file, and two new sections (``General support structure joints`` and ``General support structure members``) after the ``Tower Influence and Aerodynamics`` section. The two new sections are required even when the GS model is disabled (set ``NumGSJoints`` and ``NumGSMembers`` to 0, keeping the table header lines).

OLAF now selects the regularization function for the vortex particles separately from the vortex segments. The new ``RegFunctionPart`` input on line 26 of the OLAF input file controls the particle kernel, and ``RegFunction`` now applies only to the segments. Setting ``RegFunctionPart=1`` reproduces the exponential kernel previously used with ``RegFunction`` greater than 0. Setting ``RegFunctionPart=0`` restores an unregularized particle kernel previously used with ``RegFunction=0``. The newly added default compact particle regularization (``RegFunctionPart=2``) provides significant speed up compared to the exponential kernel (``RegFunctionPart=1``).

MoorDyn now includes slip supports that only constrain motion in the line normal direction, like a hoop the line goes through, and apply only friction in the line tangent direction. Slip supports can be added in the input file under an optional new section called ``Slip Supports``. See :ref:`MD-SlipSupport` for details.

Mirrored (counter-clockwise) rotors are supported through the ``MirrorRotor`` flag of the main OpenFAST input file; see :numref:`glue-code-mirror-rotor` for what the flag does and does not do. Two driver input files gained a matching line, which is required even for clockwise rotors: ``MirrorRotor(i)`` after each ``BasicHAWTFormat(i)`` entry in the AeroDyn driver, and ``MirrorRotor`` after ``WrVTK`` in the Simplified-ElastoDyn driver. Existing driver decks without these lines are rejected at initialization.

The Simplified-ElastoDyn shaft-acceleration outputs ``RotAcc`` and ``GenAcc`` (and their aliases) are now reported in deg/s^2, as their registered units have always stated; previous versions wrote them as rpm/s, a factor of six smaller.

Several AeroDisk output channels are corrected for every rotor, clockwise included: the disk-frame wind and structural-velocity channels (``ADVWindx/y/z``, ``ADSTVx/y/z``) were previously rotated with the transpose of the intended transformation, the inertial-frame force channels (``ADFxi``, ``ADFyi``, ``ADFzi``) likewise, and the inertial-frame moment channels (``ADMxi``, ``ADMyi``, ``ADMzi``) were computed from the force vector rather than the moment. Comparisons against AeroDisk outputs from earlier versions may differ on these channels.

============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
Added in OpenFAST `5.1.0`
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
OpenFAST                                      14       AutoRelax            default  AutoRelax   - Adaptive under-relaxation for the tight-coupling iterative solver (flag) [default=true]
OpenFAST                                      15       RelaxFactor          default  RelaxFactor - Constant or initial (if AutoRelax) under-relaxation factor for the tight-coupling iterative solver (-) [>0 and <=1; default=0.7 if AutoRelax=false; default=0.3 if AutoRelax=true]
HydroDyn                                      28       FKMod                      0  FKMod       - Nonlinear Froude-Krylov and hydrostatic load model {0: none, 1: nonlinear F-K and hydrostatics} (switch) [1 to NBody if NBodyMod>1; only used when PotMod=1; must provide GeoFile if FKMod=1]
HydroDyn                                      29       GeoFile              "unused" GeoFile     - Full name(s) of geometry file (ASCII STL format) for nonlinear Froude-Krylov and hydrostatic load integration [1 to NBody; only used when PotMod=1 and when the corresponding FKMod=1]
AeroDyn                                       10       GSPotent                   0  GSPotent    - Type generalized support (GS) structure influence on wind based on potential flow around the GS members (switch) {0=none, 1=baseline potential flow, 2=potential flow with Bak correction}
AeroDyn                                       11       GSShadow                   0  GSShadow    - Calculate GS influence on wind based on downstream shadow (switch) {0=none, 1=Powles model, 2=Eames model}
AeroDyn                                       12       GSAero                 False  GSAero      - Calculate GS aerodynamic loads? (flag)
AeroDyn                                       \*                            ======  General support structure joints  =========================================================== [new section, added after the "Tower Influence and Aerodynamics" section]
AeroDyn                                       \*       NumGSJoints          0   NumGSJoints  - Number of general support joints (-)
AeroDyn                                       \*                            GSJointID      GSJointxi      GSJointyi      GSJointzi
AeroDyn                                       \*                            (-)            (m)            (m)            (m)
AeroDyn                                       \*                            ======  General support structure members  ========================================================== [new section, added after the joints section]
AeroDyn                                       \*       NumGSMembers         0   NumGSMembers - Number of general support members (-)
AeroDyn                                       \*                            GSMemberID  GSMJointID1  GSMJointID2     GSMDia1       GSMDia2     GSMCd1        GSMCd2        GSMTI1       GSMTI2       GSMDiv
AeroDyn                                       \*                            (-)            (-)          (-)           (m)           (m)          (-)           (-)          (-)          (-)           (m)
OLAF                                          26       RegFunctionPart      default  RegFunctionPart - Particle regularization function {0: None, 1: Exponential, 2: Compact, "default": 2} [only if VelocityMethod=2,3] (switch)
AeroDyn driver                                30       MirrorRotor(1)       False           MirrorRotor(1) - Flag indicating the rotor rotation direction is mirrored (counter-clockwise viewed from upwind) [one line per turbine, after BasicHAWTFormat(i)]
SED driver                                    10       MirrorRotor          False                            MirrorRotor    - Rotor rotation direction is mirrored (counter-clockwise viewed from upwind) (flag)
MoorDyn                                       \*                            ---------------------- SLIP SUPPORTS ------------------------------------------------
MoorDyn                                       \*                              ID   Point   Line   Width     K     Zeta    MuS    MuK    VTol      VS    StickDisp
MoorDyn                                       \*                              (-)   (-)    (-)     (h)    (N/m)    (-)    (-)    (-)    (m/s)    (m/s)     (m)
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================

The meaning of the HydroDyn ``WaveDisp`` input has changed, although its valid values (0 and 1) are unchanged.
``WaveDisp`` now controls both where the wave kinematics and dynamic pressure are evaluated and the orientation
of the strip-theory (Morison) members and joints. With ``WaveDisp=0``, the strip-theory members are placed at a
reference configuration consistent with the potential-flow model—the reference yaw (from ``PtfmYMod``,
``PtfmRefY``, and ``PtfmYCutOff``) plus a horizontal x-y drift of the platform reference point governed by
``ExctnDisp`` and ``ExctnCutOff``—rather than being held at the undisplaced position rotated by a constant
``PtfmRefY``. These five inputs are honored by strip-theory members when ``WaveDisp=0`` even if no potential-flow
model is present (``PotMod=0``). The previous ``WaveDisp=0`` behavior is recovered by setting ``PtfmYMod=0`` and
``ExctnDisp=0``. With ``WaveDisp=1``, the exact instantaneous displaced position and orientation are used, including
the vertical displacement, which was previously ignored unless ``WaveStMod>0``.

A new experimental rigid multibody module, RigidDyn, has been added; see :ref:`RigidDyn`.
It is selected with ``CompElast=4`` in the main OpenFAST input file, and the RigidDyn
input file is given in ``EDFile``. RigidDyn is designed for systems that do not need the
elastic horizontal-axis turbine model of ElastoDyn, such as floating bodies and
articulated mechanisms coupled to HydroDyn and MoorDyn. It has no rotor, so it requires
``NRotors=0``, which is allowed only with RigidDyn.

============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
Modified in OpenFAST `5.1.0`                             
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
OpenFAST                                      19       NRotors              1     NRotors        - Number of rotors in turbine (-) [0 only with CompElast=4]
OpenFAST                                      20       CompElast            1     CompElast      - Compute structural dynamics (switch) {1=ElastoDyn; 2=ElastoDyn + BeamDyn for blades; 3=Simplified ElastoDyn; 4=RigidDyn}
OpenFAST                                      43       EDFile               "ElastoDyn.dat"   EDFile - Name of file containing ElastoDyn, Simplified-ElastoDyn, or RigidDyn input parameters (quoted string)
HydroDyn                                      7        ExctnDisp            0     ExctnDisp      - Method of computing Wave Excitation {0: use undisplaced position, 1: use displaced position, 2: use low-pass filtered displaced position} [used by potential flow when PotMod=1, ExctnMod>0, and SeaState's WaveMod>0; also used by strip theory when WaveDisp=0] (switch)
HydroDyn                                      8        ExctnCutOff          0.01  ExctnCutOff    - Cutoff (corner) frequency of the low-pass time-filtered displaced position (Hz) [>0.0; only used when ExctnDisp=2]
HydroDyn                                      \*       WaveDisp             0   WaveDisp       - Method of displacing strip-theory members and joints {0: use potential-flow consistent displacement, 1: use exact instantaneous displacement} (switch)
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================

In previous versions of OpenFAST, HydroDyn's input file included the ``AMMod`` option to control the method of computing
distributed strip-theory added-mass force. Setting ``AMMod`` to 0 forces HydroDyn to always compute the added-mass
force up to the still water level (SWL). This switch was added because of numerical stability issues encountered when
evaluating the added-mass force up to the instantaneous free surface with some hydroelastic models. With the improved
solver stability of OpenFAST `5.1.0`, the ``AMMod`` option was deemed no longer necessary based on user feedback and was
removed.

============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
Removed in OpenFAST `5.1.0`                             
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
HydroDyn                                      \*       AMMod                0   AMMod       - Method of computing distributed strip-theory added-mass force {0: evaluate up to SWL, 1: evaluate up to instantaneous free surface if WaveStMod > 0} (switch)
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
=======
OpenFAST v5.0.0 to OpenFAST v5.0.1
----------------------------------

The SubDyn member-node inertial load output channels (``MαNβFMxe``, ``MαNβFMye``,
``MαNβFMze``, ``MαNβMMxe``, ``MαNβMMye``, and ``MαNβMMze``) were removed. SubDyn
stops with a fatal error when the ``OutList`` contains a channel that is not
available, so these channels must be removed from existing SubDyn input files.
No other input file changes are required.

MoorDyn can contain an optional ``WAVEKIN_RAMPT`` entry in the ``OPTIONS`` section,
which sets the time over which the water kinematics are ramped up linearly at the start of the
simulation (s) [default 0, no ramp] (freeform file, see the MoorDyn documentation for
details `here <https://moordyn.readthedocs.io/en/latest/inputs.html#the-v2-input-file>`__).

In the grid output table of the OLAF input file, the ``XStart``, ``YStart``, and ``ZStart``
columns can each contain a quoted file name instead of a number. That axis then uses the
coordinates listed in the file, which need not be equally spaced, and the ``End`` and ``n``
columns for that axis are ignored (see :ref:`OLAF-Input-Files`, "Non-equidistant grid points").

============================================= ==== ================== ====================================================================================================
Removed in OpenFAST `v5.0.1`
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line Flag Name          Example Value
============================================= ==== ================== ====================================================================================================
SubDyn                                        na   OutList names      M1N1FMxe, M1N1FMye, M1N1FMze, M1N1MMxe, M1N1MMye, M1N1MMze [member-node inertial load output channels, all members and nodes]
============================================= ==== ================== ====================================================================================================


>>>>>>> OpenFAST/main

OpenFAST v4.2.x to OpenFAST  v5.0.0
-----------------------------------

Added mass and fluid inertia loads were added to the rotor blades and tower in AeroDyn. 
This results in new columns in the AeroDyn blade input file and new columns in the 
"Tower Influence and Aerodynamics" section of the AeroDyn primary input file. Given the
addition of these loads, the Buoyancy flag was also removed, and the buoyancy, added mass,
and inertia loads can all be turned off by setting the appropriate coefficients to zero
rather than via a separate flag for each.

Superposition of wave and current velocities between InflowWind and SeaState was enabled,
which requires a "SeaState Data" section in the AeroDyn driver input file.

Changes to the OpenFAST input file support multiple rotors in one turbine. Line 16, NRotors,
is required to specify the number of rotors in the turbine. Lines 50-56 specify the 
ElastoDyn, BeamDyn, and ServoDyn input files for the second rotor; all other modules use 
the input files specified in the first section. The `MirrorRotor` line sets a flag to 
reverse the direction the rotor is spinning. The first rotor always spins in the typical direction. 
These lines are specified only if NRotors is greater than 1 and are repeated for subsequent rotors.

============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
Added in OpenFAST `5.0.0`                             
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
OpenFAST                                      8        ModCoupling          3    ModCoupling  - Module coupling method (switch) {1=loose; 2=tight with fixed Jacobian updates (DT_UJac); 3=tight with automatic Jacobian updates}
OpenFAST                                      11       RhoInf               1.0  RhoInf       - Numerical damping parameter for tight coupling generalized-alpha integrator (-) [0.0 to 1.0]
OpenFAST                                      12       ConvTol              1e-4 ConvTol      - Convergence iteration error tolerance for tight coupling generalized alpha integrator (-)
OpenFAST                                      13       MaxConvIter          6    MaxConvIter  - Maximum number of convergence iterations for tight coupling generalized alpha integrator (-)
OpenFAST                                      17       NRotors              2   NRotors      - Number of rotors in turbine (-)
OpenFAST                                      20       CompSoil             0   CompSoil     - Compute soil-structural dynamics (switch) {0=None; 1=SoilDyn}
OpenFAST                                      29       MirrorRotor          F   MirrorRotor  - Flag to reverse rotor rotation direction [1 to NRotors] {F=Normal, T=Mirror}
OpenFAST                                      53       SoilFile             "SoilDyn.dat"     SoilFile        - Name of the file containing the SoilDyn input parameters (quoted string)
OpenFAST                                      54                            ---------------------- INPUT FILES Rotor 2 -------------------------------------
OpenFAST                                      55       EDFile               "ElastoDyn.dat"   EDFile          - Name of file containing ElastoDyn input parameters (quoted string)
OpenFAST                                      56       BDBldFile(1)         "BeamDyn.dat"     BDBldFile(1)    - Name of file containing BeamDyn input parameters for blade 1 (quoted string)
OpenFAST                                      57       BDBldFile(2)         "BeamDyn.dat"     BDBldFile(2)    - Name of file containing BeamDyn input parameters for blade 2 (quoted string)
OpenFAST                                      58       BDBldFile(3)         "BeamDyn.dat"     BDBldFile(3)    - Name of file containing BeamDyn input parameters for blade 3 (quoted string)
OpenFAST                                      59       ServoFile            "ServoDyn_R2.dat" ServoFile       - Name of file containing control and electrical-drive input parameters (quoted string)
AeroDyn blade file                                     t_c                  0.8651      [additional column in *Blade Properties* table]
AeroDyn blade file                                     BlCpn                1.0         [additional column in *Blade Properties* table]
AeroDyn blade file                                     BlCpt                1.0         [additional column in *Blade Properties* table]
AeroDyn blade file                                     BlCan                6.8459E+00  [additional column in *Blade Properties* table]
AeroDyn blade file                                     BlCat                5.4605E-01  [additional column in *Blade Properties* table]
AeroDyn blade file                                     BlCam                5.5180E-02  [additional column in *Blade Properties* table]
AeroDyn driver                                23                            ----- SeaState Data [used only when MHK = 1 or 2] ---------------------------------------
AeroDyn driver                                24       CompSeaSt            1     CompSeaSt     - Compute wave velocities (switch) {0=No Waves; 1=SeaState}
AeroDyn driver                                25       SeaStFile            "MHK_RM1_Fixed_SeaState.dat"     SeaStFile     - Name of the SeaState input file [used only when CompSeaSt=1]
AeroDyn                                       \*       TwrCp                1.0         [additional column in *Tower Influence and Aerodynamics* table]
AeroDyn                                       \*       TwrCa                1.0         [additional column in *Tower Influence and Aerodynamics* table]
SeaState                                      18       WvCrntMod            0     WvCrntMod     - Combined wave-current modeling option {0: simple superposition, 1: include Doppler effect, 2: include both Doppler effect and wave amplitude/spectrum scaling} (switch)
ElastoDyn                                     11       PitchDOF             False         PitchDOF    - Blade pitch DOF (flag)
ElastoDyn                                     70       PtfmRefxt            0             PtfmRefxt   - Downwind distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)
ElastoDyn                                     71       PtfmRefyt            0             PtfmRefyt   - Lateral distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)
ElastoDyn                                     77       PBrIner(1)           200           PBrIner(1)  - Pitch bearing/actuator inertia, blade 1 (kg m^2)
ElastoDyn                                     78       PBrIner(2)           200           PBrIner(2)  - Pitch bearing/actuator inertia, blade 2 (kg m^2)
ElastoDyn                                     79       PBrIner(3)           200           PBrIner(3)  - Pitch bearing/actuator inertia, blade 3 (kg m^2) [unused for 2 blades]
ElastoDyn                                     80       BlPIner(1)           28578         BlPIner(1)  - Pitch inertia of an undeflected blade, blade 1 (kg m^2)
ElastoDyn                                     81       BlPIner(2)           28578         BlPIner(2)  - Pitch inertia of an undeflected blade, blade 2 (kg m^2)
ElastoDyn                                     82       BlPIner(3)           28578         BlPIner(3)  - Pitch inertia of an undeflected blade, blade 3 (kg m^2) [unused for 2 blades]
ExtPtfm                                       8        RBMod                0             RBMod       - Method for handling rigid-body motion (switch) {0: No special handling for rigid-body motion; 1: Transform to rigid-body frame of reference; 2: Transform to rigid-body frame of reference and add fictitious forces and exact self-weight}
ExtPtfm                                       16                            ---------------------- CONNECTION INPUTS ---------------------------------------
ExtPtfm                                       17       Connections          False         Connections     - Flag for connection points on the structure (flag)
ExtPtfm                                       18       Conn_FileName        "not_used"    Conn_FileName   - Path of the file containing connection points (-)
ExtPtfm                                       19                            ---------------------- USER FORCING INPUTS ---------------------------------------
ExtPtfm                                       20       UserForcing          False         UserForcing     - Flag for user-prescribed modal forcing (flag)
ExtPtfm                                       21       Force_FileName       "not_used"    Force_FileName  - Path of the file containing user forcing time series (-)
ExtPtfm                                       22       ConnForcing          False         ConnForcing     - Flag for user-prescribed connection forcing (flag)
ExtPtfm                                       23       FCOnn_FileName       "not_used"    FConn_FileName  - Path of the file containing user connection force time series (-)
ExtPtfm superelement input file                                             Redesigned input file. See ExtPtfm user documentation.
ExtPtfm connection input file                                               New input file. See ExtPtfm user documentation.
ExtPtfm user modal forcing file                                             New input file. See ExtPtfm user documentation.
ExtPtfm user connection forcing file                                        New input file. See ExtPtfm user documentation.
BeamDyn blade file                            10                            ------ Modal Damping [used only if damp_type=2] --------------------------------
BeamDyn blade file                            11       n_modes              3             n_modes     - Number of modal damping coefficients (-)
BeamDyn blade file                            12       zeta                 0.1, 0.2, 0.3 zeta        - Damping coefficients for mode 1 through n_modes
ServoDyn                                      9        PitNeut(1)           0             PitNeut(1)  - Blade 1 neutral pitch position--pitch spring moment is zero at this position *[unused when* **PCMode>0** and **t>=TPCOn** *]*
ServoDyn                                      10       PitNeut(2)           0             PitNeut(2)  - Blade 2 neutral pitch position--pitch spring moment is zero at this position *[unused when* **PCMode>0** and **t>=TPCOn** *]*
ServoDyn                                      11       PitNeut(3)           0             PitNeut(3)  - Blade 3 neutral pitch position--pitch spring moment is zero at this position *[unused when* **PCMode>0** and **t>=TPCOn** *]* *[unused for 2 blades]*
ServoDyn                                      12       PitSpr(1)            3.6E7         PitSpr(1)   - Blade 1 pitch spring constant
ServoDyn                                      13       PitSpr(2)            3.6E7         PitSpr(2)   - Blade 2 pitch spring constant
ServoDyn                                      14       PitSpr(3)            3.6E7         PitSpr(3)   - Blade 3 pitch spring constant *[unused for 2 blades]*
ServoDyn                                      15       PitDamp(1)           1.4E6         PitDamp(1)  - Blade 1 pitch damping constant
ServoDyn                                      16       PitDamp(2)           1.4E6         PitDamp(2)  - Blade 2 pitch damping constant
ServoDyn                                      17       PitDamp(3)           1.4E6         PitDamp(3)  - Blade 3 pitch damping constant *[unused for 2 blades]*
SubDyn driver input file                      12       NTPs                 3             NTPs          - Number of transition pieces
SubDyn driver input file                      13       TP_RefPoint_X        0  1  2       TP_RefPoint_X - X location of the TP reference points in global coordinates (m) {require NTPs entries}
SubDyn driver input file                      14       TP_RefPoint_Y        0  0  0       TP_RefPoint_Y - Y location of the TP reference points in global coordinates (m) {require NTPs entries}
SubDyn driver input file                      15       TP_RefPoint_Z        0  0  0       TP_RefPoint_Z - Z location of the TP reference points in global coordinates (m) {require NTPs entries}
SubDyn                                        \*                            ------- INITIAL RIGID-BODY POSITION [used only for floating structures with more than one transition pieces] -------
SubDyn                                        \*                            RBSurge    RBSway     RBHeave    RBRoll     RBPitch    RBYaw
SubDyn                                        \*                              (m)        (m)        (m)      (deg)      (deg)      (deg)
SubDyn                                        \*                              0.0        0.0        0.0       0.0        0.0        0.0
HydroDyn driver input file                    18       NAddDOF              0             NAddDOF     - Number of additional generalized DOF of the WAMIT body (-)
HydroDyn                                      27       NAddDOF              0             NAddDOF     - Number of additional generalized DOF of each WAMIT body (-) [1 to NBody] [>=0; =0 if NBody>1; only used when PotMod=1]
HydroDyn                                      \*       HstMod               1             HstMod      - Method of computing hydrostatic loads. (0: Up to the still water level. 1: Up to the instantaneous free surface) *[overwrite to 0 when WaveStMod = 0 in SeaState]*
FAST.Farm                                     35                            --- AMBIENT WIND: AMReX MODULE --- [used only for Mod_AmbWind=4]
FAST.Farm                                     36       WindDirPrefix        "inflow/ffboxes"   WindDirPrefix - Directory prefix of AMReX wind sub-volumes {0=low-res, 1+=high-res} (quoted string)
FAST.Farm                                     37       DirStartIndex        00110              DirStartIndex - AMReX sub-volume directory suffix to consider as time=0 (quoted string)
FAST.Farm                                     38       DT_Low-AMReX         2.0                DT_Low-AMReX  - Time step for low-resolution wind data interpolation; will be used as the global FAST.Farm time step (s) [>0.0]
FAST.Farm                                     39       DT_High-AMReX        1.0                DT_High-AMReX - Time step for high-resolution wind data interpolation (s) [>0.0]
FAST.Farm                                     50       NumDFull             DEFAULT            NumDFull      - Distance of full wake propagation, expressed as a multiple of RotorDiamRef [>0.0] or DEFAULT [DEFAULT=15]
FAST.Farm                                     51       NumDBuff             DEFAULT            NumDBuff      - Length of wake propagation buffer region, expressed as a multiple of RotorDiamRef [>=0.0] or DEFAULT [DEFAULT=5]
SoilDyn                                       all                           New module
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================



============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
Modified in OpenFAST `5.0.0`                             
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================
AeroDyn blade file                            5                             BlSpn      BlCrvAC    BlSwpAC    BlCrvAng    BlTwist    BlChord    BlAFID    t_c      BlCb     BlCenBn     BlCenBt    BlCpn    BlCpt    BlCan    BlCat    BlCam
AeroDyn blade file                            6                             (m)        (m)        (m)        (deg)       (deg)      (m)        (-)       (-)      (-)      (m)         (m)        (-)      (-)      (-)      (-)      (-)
AeroDyn                                       \*                            ======  Hub Properties ============================================================================== [used only when MHK=1 or 2]
AeroDyn                                       \*                            ======  Nacelle Properties ========================================================================== [used only when MHK=1 or 2 or when NacelleDrag=True]
AeroDyn                                       \*                            ======  Tower Influence and Aerodynamics ============================================================ [used only when TwrPotent/=0, TwrShadow/=0, TwrAero=True, or MHK=1 or 2]
AeroDyn                                       \*       NumTwrNds            5     NumTwrNds     - Number of tower nodes used in the analysis  (-) [used only when TwrPotent/=0, TwrShadow/=0, TwrAero=True, or MHK=1 or 2]
AeroDyn                                       \*                            TwrElev        TwrDiam        TwrCd          TwrTI          TwrCb          TwrCp          TwrCa !TwrTI used only with TwrShadow=2, TwrCb/TwrCp/TwrCa used only with MHK=1 or 2
AeroDyn                                       \*                            (m)            (m)            (-)            (-)            (-)            (-)            (-)
ServoDyn StC input file                       6        StC_DOF_mode         1     StC_DOF_mode - DOF mode (switch) {0: No StC or TLCD DOF; 1: StC_X_DOF, StC_Y_DOF, and/or StC_Z_DOF (three independent StC DOFs); 2: StC_XY_DOF (Omni-Directional StC); 3: StC_XYZ_DOF (Omni-Directional StC); 5: TLCD; 6: Prescribed force/moment time series; 7: Force determined by external DLL}
ServoDyn StC input file                       30       StC_Omni_M           100.0 StC_Omni_M   - StC omni mass (kg) [used only when StC_DOF_MODE=2 or 3]
ServoDyn StC input file                       \*       StC_CMODE            0     StC_CMODE    - Control mode (switch) {0:none; 1: Semi-Active Control Mode; 3: Active Control Mode through user subroutine; 4: Active Control Mode through Simulink (not available); 5: Active Control Mode through Bladed interface}
SubDyn                                        15       GuyanDampSize        18    GuyanDampSize (6nTP-by-6nTP if fixed bottom or 6(nTP-1)-by-6(nTP-1) if floating) [only if GuyanDampMod=2]
SubDyn                                        \*                            IJointID   TPID   ItfTDXss    ItfTDYss    ItfTDZss    ItfRDXss    ItfRDYss    ItfRDZss    ![Global Coordinate System]
SubDyn                                        \*                              (-)       (-)    (flag)      (flag)      (flag)      (flag)      (flag)      (flag)
SubDyn                                        \*                               1         1        1           1           1           1           1           1       ! Added TPID
SubDyn                                        \*       NPropSetsCyl         1   NPropSetsCyl - Number of structurally unique circular cross-sections (if 0 the following table is ignored)
SubDyn                                        \*       NPropSetsRec         1   NPropSetsRec - Number of structurally unique rectangular cross-sections (if 0 the following table is ignored)
============================================= ======== ==================== ==========================================================================================================================================================================================================================================================================================================



============================================= ======== ==================== ========================================================================================================================================================================================================
Removed in OpenFAST `5.0.0`                             
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ========================================================================================================================================================================================================
AeroDyn                                       11       Buoyancy             False         Buoyancy           - Include buoyancy effects? (flag)
BeamDyn                                       \*                            ---------------------- PITCH ACTUATOR PARAMETERS -------------------------------
BeamDyn                                       \*       UsePitchAct          False         UsePitchAct - Whether a pitch actuator should be used (flag)
BeamDyn                                       \*       PitchJ               200           PitchJ      - Pitch actuator inertia (kg-m^2) [used only when UsePitchAct is true]
BeamDyn                                       \*       PitchK               20000000      PitchK      - Pitch actuator stiffness (kg-m^2/s^2) [used only when UsePitchAct is true]
BeamDyn                                       \*       PitchC               500000        PitchC      - Pitch actuator damping (kg-m^2/s) [used only when UsePitchAct is true]
ElastoDyn Blade Input File                    \*                            The PitchAxis column has been removed from the DISTRIBUTED BLADE PROPERTIES table. The table should now only have 5 columns: BlFract, StrcTwst, BMassDen, FlpStff, and EdgStff
FAST.Farm                                     50       NumPlanes            140           NumPlanes   - Number of wake planes (-) [>=2]
SubDyn driver input file                      12       TP_RefPoint          0   0   0     TP_RefPoint - Location (x,y,z) of the TP reference point in global coordinates (m)
ExtPtfm                                       8        FileFormat           1             FileFormat      - File Format {0:Guyan; 1:FlexASCII} (switch)
ExtPtfm                                       10       RedCst_FileName      "NA"          RedCst_FileName - Path of the file containing Guyan/Craig-Bampton constant inputs (-) (currently unused)
============================================= ======== ==================== ========================================================================================================================================================================================================

New Modules in v5.0.0
~~~~~~~~~~~~~~~~~~~~~

- SoilDyn -- a soil interaction module specifically designed to work with the RedWin DLL from NGI for soil interaction. Documentation for this module is limited.



OpenFAST v4.2.0 to OpenFAST v4.2.1
----------------------------------

No input file changes were made.



OpenFAST v4.1.x to OpenFAST v4.2.0
----------------------------------


============================================= ==== ================== ================================================================= =====================================================================================================================================================================================================================================================================================
Modified in OpenFAST `v4.2.0`
-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name         Change                                                             Example Value
============================================= ==== ================== ================================================================= =====================================================================================================================================================================================================================================================================================
FAST.Farm.fstf                                72   WAT_ScaleBox       default changed from `false` to `true`                            default            WAT_ScaleBox       - Flag to scale the input turbulence box to zero mean and unit standard deviation at every node [DEFAULT=True] (flag)
HydroDyn                                      na   Members section    Added optional `FDMod` `VnCOffA` `VnCOffB` `FDLoFScA` `FDLoFScB` 
                                                                                                                                        .. code-block::   

                                                                                                                                           -------------------- MEMBERS -------------------------------------------------
                                                                                                                                              2            NMembers       - Number of members (-)
                                                                                                                                           MemberID  MJointID1  MJointID2  MPropSetID1  MPropSetID2  MSecGeom    MSpinOrient   MDivSize   MCoefMod  MHstLMod   PropPot   FDMod    VnCOffA  VnCOffB  FDLoFScA FDLoFScB   [MCoefMod=1: use simple coeff table, 2: use depth-based coeff table, 3: use member-based coeff table]
                                                                                                                                             (-)        (-)        (-)         (-)          (-)      (switch)       (deg)        (m)      (switch)  (switch)   (flag)   (switch)   (Hz)     (Hz)       (-)      (-)
============================================= ==== ================== ================================================================= =====================================================================================================================================================================================================================================================================================


============================================= ==== ================== ====================================================================================================================================================================================================================
Added in OpenFAST `v4.2.0`
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name         Example Value
============================================= ==== ================== ====================================================================================================================================================================================================================
ElastoDyn                                     72   HubIner_Teeter     0   HubIner_Teeter - Hub inertia about teeter axis (2-blades) (kg m^2)
============================================= ==== ================== ====================================================================================================================================================================================================================



OpenFAST v4.1.1 to OpenFAST v4.1.2
----------------------------------

No input file changes were made.


OpenFAST v4.1.0 to OpenFAST v4.1.1
----------------------------------

No input file changes were made.


OpenFAST v4.0.5 to OpenFAST v4.1.0
----------------------------------
Supercontroller module has been removed from FAST.Farm.

============================================= ==== ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================
Removed in OpenFAST `v4.1.0`
-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name         Example Value
============================================= ==== ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================
FAST.Farm                                     7    UseSC              False         UseSC                 - Use a super controller? (flag)
FAST.Farm                                     11   na                 --- SUPER CONTROLLER --- [used only for UseSC=True]
FAST.Farm                                     12   SC_FileName        "SC_DLL.dll"  SC_FileName Name/location of the dynamic library {.dll [Windows] or .so [Linux]} containing the Super Controller algorithms (quoted string)
============================================= ==== ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================

Line numbers are not provided in the table below because the line numbers can change depending on the number of entries in the input files. Please refer to the User Documentation on the input files for examples.

============================================= ========= ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================
Added/Modified in OpenFAST `v4.1.0`
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Change    Flag Name          Example Value
============================================= ========= ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================
HydroDyn                                      Modified  na                 ---------------- CYLINDRICAL MEMBER CROSS-SECTION PROPERTIES -------------------
HydroDyn                                      Modified  NPropSetsCyl       1   NPropSetsCyl    - Number of cylindrical member property sets (-)
HydroDyn                                      Added     na                 ---------------- RECTANGULAR MEMBER CROSS-SECTION PROPERTIES -------------------
HydroDyn                                      Added     NPropSetsRec       1   NPropSetsRec    - Number of rectangular member property sets (-)
HydroDyn                                      Added     na                 PropSetID    PropA      PropB    PropThck
HydroDyn                                      Added     na                    (-)        (m)        (m)       (m)
HydroDyn                                      Modified  na                 -------- SIMPLE CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 1) ---------
HydroDyn                                      Added     na                 -------- SIMPLE RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 1) ---------
HydroDyn                                      Added     na                 SimplCdA SimplCdAMG SimplCdB SimplCdBMG SimplCaA SimplCaAMG SimplCaB SimplCaBMG SimplCp SimplCpMG SimplAxCd SimplAxCdMG SimplAxCa SimplAxCaMG SimplAxCp SimplAxCpMG SimplCb SimplCbMG
HydroDyn                                      Added     na                    (-)      (-)        (-)      (-)        (-)      (-)        (-)      (-)        (-)     (-)       (-)       (-)         (-)       (-)         (-)       (-)         (-)     (-)
HydroDyn                                      Modified  na                 ------ DEPTH-BASED CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 2) -------
HydroDyn                                      Modified  NCoefDpthCyl       0   NCoefDpthCyl    - Number of depth-dependent cylindrical member coefficients (-)
HydroDyn                                      Added     na                 ------ DEPTH-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 2) -------
HydroDyn                                      Added     NCoefDpthRec       0   NCoefDpthRec    - Number of depth-dependent rectangular member coefficients (-)
HydroDyn                                      Added     na                 Dpth DpthCdA DpthCdAMG DpthCdB DpthCdBMG DpthCaA DpthCaAMG DpthCaB DpthCaBMG DpthCp DpthCpMG DpthAxCd DpthAxCdMG DpthAxCa DpthAxCaMG DpthAxCp DpthAxCpMG DpthCb DpthCbMG
HydroDyn                                      Added     na                  `(m)`  (-)     (-)       (-)     (-)       (-)     (-)       (-)     (-)       (-)    (-)      (-)      (-)        (-)      (-)        (-)      (-)        (-)    (-)
HydroDyn                                      Modified  na                 ------ MEMBER-BASED CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 3) ------
HydroDyn                                      Modified  NCoefMembersCyl    0   NCoefMembersCyl - Number of member-based cylindrical member coefficients (-)
HydroDyn                                      Added     na                 ------ MEMBER-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 3) ------
HydroDyn                                      Added     NCoefMembersRec    0   NCoefMembersRec - Number of member-based rectangular member coefficients (-)
HydroDyn                                      Added     na                 MemberID MemberCdA1 MemberCdA2 MemberCdAMG1 MemberCdAMG2 MemberCdB1 MemberCdB2 MemberCdBMG1 MemberCdBMG2 MemberCaA1 MemberCaA2 MemberCaAMG1 MemberCaAMG2 MemberCaB1 MemberCaB2 MemberCaBMG1 MemberCaBMG2 MemberCp1 MemberCp2 MemberCpMG1 MemberCpMG2 MemberAxCd1 MemberAxCd2 MemberAxCdMG1 MemberAxCdMG2 MemberAxCa1 MemberAxCa2 MemberAxCaMG1 MemberAxCaMG2 MemberAxCp1 MemberAxCp2 MemberAxCpMG1 MemberAxCpMG2 MemberCb1 MemberCb2 MemberCbMG1 MemberCbMG2
HydroDyn                                      Added     na                 (-)      (-)        (-)        (-)          (-)          (-)        (-)        (-)          (-)          (-)        (-)        (-)          (-)          (-)        (-)        (-)          (-)          (-)       (-)       (-)         (-)         (-)         (-)         (-)           (-)           (-)         (-)         (-)           (-)           (-)         (-)         (-)           (-)           (-)       (-)       (-)         (-)
HydroDyn                                      Modified  na                 MemberID MJointID1 MJointID2 MPropSetID1 MPropSetID2 MSecGeom MSpinOrient MDivSize MCoefMod MHstLMod PropPot [MCoefMod=1: use simple coeff table, 2: use depth-based coeff table, 3: use member-based coeff table] [PropPot/=0 if member is modeled with potential-flow theory]
HydroDyn                                      Modified  na                 (-)      (-)       (-)       (-)         (-)         (switch) (deg)       (m)      (switch) (switch) (flag)
MoorDyn                                       Optional  na                 <Several new optional sections have been added. See note below>
SubDyn                                        Modified  na                 MemberID MJointID1 MJointID2 MPropSetID1 MPropSetID2 MType MSpin/COSMID ![MType={1c:beam circ., 1r:beam rect., 2:cable, 3:rigid, 4:beam arb., 5:spring}. COMSID={-1:none}]
SubDyn                                        Modified  na                 (-)      (-)       (-)       (-)         (-)         (-)   (deg/-)
SubDyn                                        Added     na                 ----------------- RECTANGULAR BEAM CROSS-SECTION PROPERTIES ---------------------------
SubDyn                                        Added     na                 0   NPropSets   - Number of structurally unique cross-sections (if 0 the following table is ignored)
SubDyn                                        Added     na                 PropSetID YoungE ShearG MatDens XsecSa XsecSb XsecT
SubDyn                                        Added     na                 (-)       (N/m2) (N/m2) (kg/m3) (m)    (m)    (m)
SubDyn                                        Modified  na                 PropSetID YoungE ShearG MatDens XsecA XsecAsx XsecAsy XsecJxx XsecJyy XsecJ0 XsecJt
SubDyn                                        Modified  na                 (-)       (N/m2) (N/m2) (kg/m3) (m2)  (m2)    (m2)    (m4)    (m4)    (m4)   (m4)
============================================= ========= ================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================

MoorDyn changes
~~~~~~~~~~~~~~~

The *MoorDyn* input file now includes additional optional inputs, but is fully
backwards compatible.  For further information on the new inputs:

- coupling with the *SeaState* module for wave information, see example files:

   - `https://github.com/OpenFAST/r-test/tree/main/modules/moordyn/md_waterkin3 <https://github.com/OpenFAST/r-test/tree/main/modules/moordyn/md_waterkin3>`_ - full wave information from *SeaState* module
   - `https://github.com/OpenFAST/r-test/tree/main/modules/moordyn/md_waterkin2  <https://github.com/OpenFAST/r-test/tree/main/modules/moordyn/md_waterkin2>`_ - hybrid wave kinematics coupling with *SeaState* module

- vortex-induced vibration (VIV) - see `https://moordyn.readthedocs.io/en/latest/inputs.html#id2 <https://moordyn.readthedocs.io/en/latest/inputs.html#id2>`_


OpenFAST v4.0.4 to OpenFAST v4.0.5
----------------------------------

No input file changes were made.


OpenFAST v4.0.3 to OpenFAST v4.0.4
----------------------------------

No input file changes were made.


OpenFAST v4.0.2 to OpenFAST v4.0.3
----------------------------------

No input file changes were made.


OpenFAST v4.0.1 to OpenFAST v4.0.2
----------------------------------

No input file changes were made.


OpenFAST v4.0.0 to OpenFAST v4.0.1
----------------------------------

No input file changes are required.  MoorDyn can contain an option section for
`External Loads` (see the MoorDyn documentation for details `here <https://moordyn.readthedocs.io/en/latest/inputs.html#the-v2-input-file>`__).

============================================= ======== ==================== =================================================================================================================================================================================================
Modified in OpenFAST `v4.0.1`                             
-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== =================================================================================================================================================================================================
MoorDyn                                       \*                            New optional sections for `EXTERNAL LOADS` (freeform file).  See MoorDyn documentation for details (`here <https://moordyn.readthedocs.io/en/latest/inputs.html#the-v2-input-file>`__)
============================================= ======== ==================== =================================================================================================================================================================================================

\*Exact line number depends on number and size of preceeding sections.


OpenFAST v3.5.5 to OpenFAST 4.0.0
---------------------------------

The HydroDyn module was split into HydroDyn and SeaState.  This results in a
completely new input file for SeaState, and complete revision of the HydroDyn
input file.  See examples in the regression tests for the new formats.

New modules AeroDisk (see :numref:`ADsk`), Simplified-ElastoDyn (see
:numref:`SED`), and SeaState (see :numref:`SeaSt`) were added.  See
documentation on those modules for exmple input files.

============================================= ======== ==================== ========================================================================================================================================================================================================
Modified in OpenFAST `v4.0.0`                             
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line     Flag Name            Example Value
============================================= ======== ==================== ========================================================================================================================================================================================================
OpenFAST                                      13       CompElast            3   CompElast       - Compute structural dynamics (switch) {1=ElastoDyn; 2=ElastoDyn + BeamDyn for blades; 3=Simplified ElastoDyn}
OpenFAST                                      15       CompAero\**          2   CompAero        - Compute aerodynamic loads (switch) {0=None; 1=AeroDisk; 2=AeroDyn; 3=ExtLoads}
OpenFAST                                      17       CompSeaSt            0   CompSeaSt       - Compute sea state information (switch) {0=None; 1=SeaState}
OpenFAST                                      41       SeaStFile            "unused"      SeaStFile       - Name of file containing sea state input parameters (quoted string)
AeroDyn                                        all                          Complete restructuring of input file (see notes below)
AeroDyn Aeroacoustics                         11\*     TI                   0.1 TI   - Rotor-incident wind turbulence intensity (-) [Only used if TiCalcMeth == 1]
AeroDyn Aeroacoustics                         12\*     avgV                 8 avgV   - Average wind speed used to compute the section-incident turbulence intensity (m/s) [Only used if TiCalcMeth == 1]
HydroDyn                                       all                          Complete restructuring of input file
SeaState                                       all                          New module (split from HydroDyn, so contains some inputs previously found in HydroDyn)
AeroDisk                                       all                          New module
Simplified-ElastoDyn                           all                          New module
ElastoDyn                                     84       PtfmXYIner           0   PtfmXYIner  - Platform xy moment of inertia about the platform CM (=-int(xydm)) (kg m^2)
ElastoDyn                                     84       PtfmYZIner           0   PtfmYZIner  - Platform yz moment of inertia about the platform CM (=-int(yzdm)) (kg m^2)
ElastoDyn                                     84       PtfmXZIner           0   PtfmXZIner  - Platform xz moment of inertia about the platform CM (=-int(xzdm)) (kg m^2)
ElastoDyn                                     101                           ---------------------- YAW-FRICTION --------------------------------------------
ElastoDyn                                     102      YawFrctMod             0   YawFrctMod  - Yaw-friction model {0: none, 1: friction independent of yaw-bearing force and bending moment, 2: friction with Coulomb terms depending on yaw-bearing force and bending moment...
ElastoDyn                                     103      M_CSmax              300   M_CSmax     - Maximum static Coulomb friction torque (N-m) [M_CSmax when YawFrctMod=1; abs(Fz)*M_CSmax when YawFrctMod=2 and Fz<0]
ElastoDyn                                     104      M_FCSmax               0   M_FCSmax    - Maximum static Coulomb friction torque proportional to yaw bearing shear force (N-m) [sqrt(Fx^2+Fy^2)*M_FCSmax; only used when YawFrctMod=2]
ElastoDyn                                     105      M_MCSmax               0   M_MCSmax    - Maximum static Coulomb friction torque proportional to yaw bearing bending moment (N-m) [sqrt(Mx^2+My^2)*M_MCSmax; only used when YawFrctMod=2]
ElastoDyn                                     106      M_CD                  40   M_CD        - Dynamic Coulomb friction moment (N-m) [M_CD when YawFrctMod=1; abs(Fz)*M_CD when YawFrctMod=2 and Fz<0]
ElastoDyn                                     107      M_FCD                  0   M_FCD       - Dynamic Coulomb friction moment proportional to yaw bearing shear force (N-m) [sqrt(Fx^2+Fy^2)*M_FCD; only used when YawFrctMod=2]
ElastoDyn                                     108      M_MCD                  0   M_MCD       - Dynamic Coulomb friction moment proportional to yaw bearing bending moment (N-m) [sqrt(Mx^2+My^2)*M_MCD; only used when YawFrctMod=2]
ElastoDyn                                     109      sig_v                  0   sig_v       - Linear viscous friction coefficient (N-m/(rad/s))
ElastoDyn                                     110      sig_v2                 0   sig_v2      - Quadratic viscous friction coefficient (N-m/(rad/s)^2)
ElastoDyn                                     111      OmgCut                 0   OmgCut      - Yaw angular velocity cutoff below which viscous friction is linearized (rad/s)
ElastoDyn blade file                          15                            Removal of the `PitchAxis` input column
InflowWind driver                             27                            ----  Output VTK slices  ------------------------------------------------------
InflowWind driver                             28       NOutWindXY           0            NOutWindXY    -- Number of XY planes for output <RootName>.XY<loc>.t<n>.vtk (-) [0 to 9]
InflowWind driver                             29       OutWindZ             90           OutWindZ      -- Z coordinates of XY planes for output (m) [1 to NOutWindXY] [unused for NOutWindXY=0]
MoorDyn                                       --                            New optional sections (freeform file).  See MoorDyn documentation for details (`here <https://moordyn.readthedocs.io/en/latest/inputs.html#the-v2-input-file>`__)
SubDyn                                        8         --removed--         removed: GuyanLoadCorrection
SubDyn                                        12        --removed--         removed: CBMod
SubDyn                                        56\*                                              ----------------------- SPRING ELEMENT PROPERTIES -------------------------------------
SubDyn                                        57\*     NSpringPropSets  0                         - Number of spring properties
SubDyn                                        58\*                                              PropSetID   k11     k12     k13     k14     k15     k16     k22     k23     k24     k25     k26     k33     k34     k35     k36     k44      k45      k46      k55      k56      k66
SubDyn                                        59\*                                              (-)      (N/m)   (N/m)   (N/m)  (N/rad) (N/rad) (N/rad)  (N/m)   (N/m)  (N/rad) (N/rad) (N/rad)  (N/m)  (N/rad) (N/rad) (N/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad)  
FAST.Farm                                     16       WrMooringVis         true          WrMooringVis       - Write shared mooring visualization, at DT_Mooring timestep (-) [only used for Mod_SharedMooring=3]
FAST.Farm                                     48\*     RotorDiamRef         125           RotorDiamRef       - Reference turbine rotor diameter for wake calculations (m) [>0.0]
FAST.Farm                                     53\*     k_vAmb               DEFAULT       k_vAmb        - Calibrated parameters for the influence of the ambient turbulence in the eddy viscosity (set of 5 parameters: k, FMin, DMin, DMax, Exp) (-) [>=0.0, >=0.0 and <=1.0, >=0.0, >DMin, >0.0] or DEFAULT [DEFAULT=0.05, 1.0, 0.0, 1.0, 0.01]
FAST.Farm                                     54\*     kvShr                DEFAULT       k_vShr        - Calibrated parameters for the influence of the shear layer in the eddy viscosity (set of 5 parameters: k, FMin, DMin, DMax, Exp) (-) [>=0.0, >=0.0 and <=1.0, >=0.0, >DMin, >0.0] or DEFAULT [DEFAULT=0.016, 0.2, 3.0, 25.0, 0.1]
FAST.Farm                                     55-62\*  --removed--
FAST.Farm                                     69\*                          --- WAKE-ADDED TURBULENCE ---
FAST.Farm                                     70\*      WAT                 2                  WAT                - Switch between wake-added turbulence box options {0: no wake added turbulence, 1: predefined turbulence box, 2: user defined turbulence box} (switch)
FAST.Farm                                     71\*      WAT_BoxFile         "../WAT_MannBoxDB/FFDB_D100_512x512x64.u" WAT_BoxFile  - Filepath to the file containing the u-component of the turbulence box (either predefined or user-defined) (quoted string)
FAST.Farm                                     72\*      WAT_NxNyNz          512, 512, 64       WAT_NxNyNz         - Number of points in the x, y, and z directions of the WAT_BoxFile [used only if WAT=2, derived value if WAT=1] (-)
FAST.Farm                                     73\*      WAT_DxDyDz          5.0, 5.0, 5.0      WAT_DxDyDz         - Distance (in meters) between points in the x, y, and z directions of the WAT_BoxFile [used only if WAT=2, derived value if WAT=1] (m)
FAST.Farm                                     74\*      WAT_ScaleBox        default            WAT_ScaleBox       - Flag to scale the input turbulence box to zero mean and unit standard deviation at every node [DEFAULT=False] (flag)
FAST.Farm                                     75\*      WAT_k_Def           default            WAT_k_Def          - Calibrated parameters for the influence of the maximum wake deficit on wake-added turbulence (set of 5 parameters: k_Def, FMin, DMin, DMax, Exp) (-) [>=0.0, >=0.0 and <=1.0, >=0.0, >DMin, >0.0] or DEFAULT [DEFAULT=[0.6, 0.0, 0.0, 2.0, 1.0 ]]
FAST.Farm                                     76\*      WAT_k_Grad          default            WAT_k_Grad         - Calibrated parameters for the influence of the radial velocity gradient of the wake deficit on wake-added turbulence (set of 5 parameters: k_Grad, FMin, DMin, DMax, Exp) (-) [>=0.0, >=0.0 and <=1.0, >=0.0, >DMin, >0.0] or DEFAULT [DEFAULT=[3.0, 0.0, 0.0, 12.0, 0.65]                   
============================================= ======== ==================== ========================================================================================================================================================================================================

\*Exact line number depends on number of entries in various preceeding tables.

\*\* The AeroDyn 14 module has been removed and replaced with AeroDisk.  AeroDyn15 renamed to AeroDyn

New Modules
~~~~~~~~~~~

- AeroDisk             -- reduced order actuator disk model  (see :numref:`ADsk`)
- Simplified ElastoDyn -- a reduced order structural model with only yaw and rotor speed degrees of freedom (see :numref:`SED`)
- SeaState             -- wave dynamics calculations (previously part of HydroDyn)


.. _api_change_ad4x:

AeroDyn changes starting from v4.x
----------------------------------

The table below shows how to convert from the Old AeroDyn inputs to the new AeroDyn inputs.
Additional ressources:

- The AeroDyn input file description (:numref:`ad_input`) for more details on the new inputs.

- The `discussion <https://github.com/OpenFAST/openfast/discussions/1895>`__ that led to these new inputs.

- An example of AeroDyn input file at it's latest format: :download:`Example <aerodyn/examples/ad_primary_example.dat>`: 

- A directory with a working example: `here <https://github.com/OpenFAST/r-test/blob/dev/modules/aerodyn/ad_BAR_OLAF/OpenFAST_BAR_00_AeroDyn.dat>`__

- An example python converter (v3.5.x to 4.x): `here <https://github.com/OpenFAST/openfast_toolbox/blob/dev/openfast_toolbox/converters/examples/Main_AD30_AD40.py>`__


=========================== ========================================================= 
Old inputs                  Corresponding new inputs                                  
=========================== ========================================================= 
`WakeMod=0`                 `Wake_Mod=0`                                              
`WakeMod=1` ("BEM")         `Wake_Mod=1` and `DBEMT_Mod=0` and `BEM_Mod=1`            
`WakeMod=2` ("DBEMT")       `Wake_Mod=1` and `DBEMT_Mod={1,2,3}`                      
`WakeMod=3` ("OLAF")        `Wake_Mod=3`                                              
`AFAeroMod=1`               `UA_Mod=0` and `AoA34=False`                              
`AFAeroMod=2`               `UA_Mod>0` and `AoA34=True` and `UA_Mod=UAMod`
`FrozenWake=True`           `DBEMT_Mod=-1`                                            
`FrozenWake=False`          `DBEMT_Mod=0` (quasi-steady) or `DBEMT_Mod>0` (dynamic)   
`SkewMod=2` (Glauert)       `Skew_Mod=1` and `SkewRedistr_Mod=1`                      
`SkewMod=0` (Orthogonal)    `Skew_Mod=-1`                                             
`SkewModFactor`             `SkewRedistrFactor`
`UAMod={2-7}`               `UA_Mod={2-7}` and `AoA34=True`                           
=========================== ========================================================= 


OpenFAST v3.5.4 to OpenFAST v3.5.5
----------------------------------

No input file changes were made.


OpenFAST v3.5.3 to OpenFAST v3.5.4 
----------------------------------

No input file changes were made.


OpenFAST v3.5.2 to OpenFAST v3.5.3 
----------------------------------

No input file changes were made.


OpenFAST v3.5.1 to OpenFAST v3.5.2 
----------------------------------

No input file changes were made.


OpenFAST v3.5.0 to OpenFAST v3.5.1 
----------------------------------

No input file changes were made.  Some input files now include additional
output channels:  AeroDyn nodal outputs for another coordinate system, new
MoorDyn output names (Connect changed to Point).



OpenFAST v3.4.0 to OpenFAST v3.5.0 
----------------------------------

Updated the CMake build system.  Now requires CMake v3.12 or higher.

============================================= ==== ==================== ========================================================================================================================================================================================================
Modified in OpenFAST `3.5.0`
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name           Example Value
============================================= ==== ==================== ========================================================================================================================================================================================================
ServoDyn-StructCtrl                            6   StC_DOF_MODE         2   StC_DOF_MODE - DOF mode (switch) {0: No StC or TLCD DOF; 1: StC_X_DOF, StC_Y_DOF, and/or StC_Z_DOF (three independent StC DOFs); 2: StC_XY_DOF (Omni-Directional StC); 3: TLCD; 4: Prescribed force/moment time series; 5: Force determined by external DLL}
InflowWind                                     8   VelInterpCubic              true   VelInterpCubic      - Use cubic interpolation for velocity in time (false=linear, true=cubic) [Used with WindType=2,3,4,5,7]
InflowWind                                     51                       ================== LIDAR Parameters ===========================================================================
InflowWind                                     52  SensorType                     0   SensorType          - Switch for lidar configuration (0 = None, 1 = Single Point Beam(s), 2 = Continuous, 3 = Pulsed)
InflowWind                                     53  NumPulseGate                   0   NumPulseGate        - Number of lidar measurement gates (used when SensorType = 3)
InflowWind                                     54  PulseSpacing                  30   PulseSpacing        - Distance between range gates (m) (used when SensorType = 3)
InflowWind                                     55  NumBeam                        0   NumBeam             - Number of lidar measurement beams (0-5)(used when SensorType = 1)
InflowWind                                     56  FocalDistanceX              -200   FocalDistanceX      - Focal distance co-ordinates of the lidar beam in the x direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)
InflowWind                                     57  FocalDistanceY                 0   FocalDistanceY      - Focal distance co-ordinates of the lidar beam in the y direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)
InflowWind                                     58  FocalDistanceZ                 0   FocalDistanceZ      - Focal distance co-ordinates of the lidar beam in the z direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)
InflowWind                                     59  RotorApexOffsetPos   0.0 0.0 0.0   RotorApexOffsetPos  - Offset of the lidar from hub height (m)
InflowWind                                     60  URefLid                       17   URefLid             - Reference average wind speed for the lidar[m/s]
InflowWind                                     61  MeasurementInterval         0.25   MeasurementInterval - Time between each measurement [s]
InflowWind                                     62  LidRadialVel               False   LidRadialVel        - TRUE => return radial component, FALSE => return 'x' direction estimate
InflowWind                                     63  ConsiderHubMotion              1   ConsiderHubMotion   - Flag whether to consider the hub motion's impact on Lidar measurements
============================================= ==== ==================== ========================================================================================================================================================================================================



OpenFAST v3.4.0 to OpenFAST v3.4.1 
----------------------------------

Restored the AeroDyn channel names with `Aero` in the name.  These had be
changed to `Fld` in v3.4.0 which caused headaches for users.  The `Fld` names
are now aliases to the `Aero` names.


OpenFAST v3.4.0 to OpenFAST dev
----------------------------------

AeroDyn14 has been removed!

============================================= ==== ================= ========================================================================================================================================================================================================
Changed in OpenFAST `dev`
-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== ================= ========================================================================================================================================================================================================
OpenFAST                                      15   CompAero             2   CompAero        - Compute aerodynamic loads (switch) {0=None; 2=AeroDyn v15}
============================================= ==== ================= ========================================================================================================================================================================================================





OpenFAST v3.3.0 to OpenFAST v3.4.0 
----------------------------------

============================================= ==== ================= ========================================================================================================================================================================================================
Added in OpenFAST `3.4.0`
-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== ================= ========================================================================================================================================================================================================
FAST.Farm                                     42\* ModWake           1          Mod_Wake          - Switch between wake formulations {1:Polar, 2:Curl, 3:Cartesian} (-) (switch)
FAST.Farm                                     67   CurlSection       --- CURLED-WAKE PARAMETERS [only used if Mod_Wake=2 or 3] ---
FAST.Farm                                     68   Swirl             DEFAULT    Swirl             - Switch to include swirl velocities in wake (-) (switch) [DEFAULT=True]
FAST.Farm                                     69   k_VortexDecay     DEFAULT    k_VortexDecay     - Vortex decay constant for curl (-) [DEFAULT=0.01] [only used if Mod_Wake=2]
FAST.Farm                                     70   NumVortices       DEFAULT    NumVortices       - The number of vortices in the curled wake model (-) [DEFAULT=100] [only used if Mod_Wake=2]
FAST.Farm                                     71   sigma_D           DEFAULT    sigma_D           - The width of the vortices in the curled wake model non-dimensionalized by rotor diameter (-) [DEFAULT=0.2] [only used if Mod_Wake=2]
FAST.Farm                                     72   FilterInit        DEFAULT    FilterInit        - Switch to filter the initial wake plane deficit and select the number of grid points for the filter {0: no filter, 1: filter of size 1} or DEFAULT [DEFAULT=1] (switch)
FAST.Farm                                     73   k_vCurl           DEFAULT    k_vCurl           - Calibrated parameter for scaling the eddy viscosity in the curled-wake model (-) [>=0] or DEFAULT [DEFAULT=2.0 ]  
FAST.Farm                                     74   Mod_Projection    DEFAULT    Mod_Projection    - Switch to select how the wake plane velocity is projected in AWAE {1: keep all components, 2: project against plane normal} or DEFAULT [DEFAULT=1: if Mod_Wake is 1 or 3, or DEFAULT=2: if Mod_Wake is 2] (switch)
FAST.Farm                                     91   OutAllPlanes      DEFAULT    OutAllPlanes      - Output all wake planes at all time steps. [DEFAULT=False]
AeroDyn 15                                    13   Buoyancy          True       Buoyancy          - Include buoyancy effects? (flag)
AeroDyn 15                                    65   HubPropsSection   ======  Hub Properties ============================================================================== [used only when Buoyancy=True]
AeroDyn 15                                    66   VolHub            7.0        VolHub            - Hub volume (m^3)
AeroDyn 15                                    67   HubCenBx          0.5        HubCenBx          - Hub center of buoyancy x direction offset (m)
AeroDyn 15                                    68   NacPropsSection   ======  Nacelle Properties ========================================================================== [used only when Buoyancy=True]
AeroDyn 15                                    69   VolNac            32.0       VolNac            - Nacelle volume (m^3)
AeroDyn 15                                    70   NacCenB           0.4,0,0    NacCenB           - Position of nacelle center of buoyancy from yaw bearing in nacelle coordinates (m)
AeroDyn 15                                    71   TFinPropsSection  ======  Tail fin Aerodynamics ======================================================================== 
AeroDyn 15                                    72   TFinAero          True      TFinAero            - Calculate tail fin aerodynamics model (flag)
AeroDyn 15                                    73   TFinFile\$        "AD_Fin.dat"  TFinFile        - Input file for tail fin aerodynamics [used only when TFinAero=True]
AeroDyn 15                                         TwrCb             1.0        [additional column in *Tower Influence and Aerodynamics* table]
AeroDyn blade                                      BlCb              0.187      [additional column in *Blade Properties* table]
AeroDyn blade                                      BlCenBn           0.3        [additional column in *Blade Properties* table]
AeroDyn blade                                      BlCenBt           0.1        [additional column in *Blade Properties* table]
OLAF                                          18   nNWPanelFree      180       nNWPanelFree       - Number of free near-wake panels (-) {default: nNWPanels}
OLAF                                          19   nFWPanels         900       nFWPanels          - Number of far-wake panels (-) {default: 0}
OLAF                                          20   nFWPanelsFree     0         nFWPanelsFree      - Number of free far-wake panels (-) {default: nFWPanels}
============================================= ==== ================= ========================================================================================================================================================================================================

\*Exact line number depends on number of entries in various preceeding tables.

\$ The content of the tail fin input file is described in :numref:`TF_tf_input-file`.

**New Default Values**:
The following default value were changed 

- OLAF *VelocityMethod* is now 2 (particle tree), previous value 1 (n^2 BiotSavart law on segments). 
- OLAF *WakeRegMethod* is now 3 (increasing with wake age), previous value was 1 (constant).
- OLAF *nVTKBlades* is now 0 (no wake panels output), previous value was 1 (wake panels output for blade 1)


============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v3.4.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
OLAF                                          18   WakeLength      900     WakeLength         Total wake distance [integer] (number of time steps)
OLAF                                          19   FreeWakeLength  0       FreeWakeLength     Wake length that is free [integer] (number of time steps) {default: WakeLength}
============================================= ==== =============== ========================================================================================================================================================================================================



OpenFAST v3.2.0 to OpenFAST v3.3.0
----------------------------------


============================================= ==== ================= ========================================================================================================================================================================================================
Added in OpenFAST `3.3.0`
-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== ================= ========================================================================================================================================================================================================
FAST.Farm                                     9    ModWaveField      2           Mod_WaveField     - Wave field handling (-) (switch) {1: use individual HydroDyn inputs without adjustment, 2: adjust wave phases based on turbine offsets from farm origin}
FAST.Farm                                     10   Mod_SharedMooring 0           Mod_SharedMooring - Shared mooring system model (switch) {0: None, 3=MoorDyn}}
FAST.Farm                                     13   na                ------ SHARED MOORING SYSTEM ------ [used only for Mod_SharedMoor>0]
FAST.Farm                                     14   SharedMoorFile    ""          SharedMoorFile   -  Name of file containing shared mooring system input parameters (quoted string) [used only when Mod_SharedMooring > 0]
FAST.Farm                                     15   DT_Mooring        0.04        DT_Mooring       -  Time step for farm-level mooring coupling with each turbine (s) [used only when Mod_SharedMooring > 0]
AeroDyn driver                                54\* WrVTK_Type        1           WrVTK_Type       - VTK visualization data type: (switch) {1=surfaces; 2=lines; 3=both}
============================================= ==== ================= ========================================================================================================================================================================================================


============================================= ==== =============== ========================================================================================================================================================================================================
Modified in OpenFAST v3.3.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
MoorDyn\&                                     5    na                Name     Diam      MassDen       EA    BA/-zeta    EI    Cd      Ca     CdAx   CaAx
MoorDyn\&                                     6    na                (-)       (m)      (kg/m)        (N)    (N-s/-)    (-)   (-)     (-)    (-)    (-)
MoorDyn\&                                     7    na                main     0.0766    113.35     7.536E8     -1.0      0    2.0     0.8    0.4   0.25
MoorDyn\&                                     8\*  na                ---------------------- POINTS --------------------------------
MoorDyn\&                                     9\*  na                ID     Attachment   X          Y         Z      M      V       CdA   CA
MoorDyn\&                                     10\* na                (-)    (-)         (m)        (m)       (m)    (kg)   (m^3)   (m^2)  (-)
MoorDyn\&                                     11\* na                1      Fixed     418.8      725.383   -200.0     0      0       0     0
MoorDyn\&                                     17\* na                ---------------------- LINES --------------------------------------
MoorDyn\&                                     18\* na                ID      LineType   AttachA   AttachB  UnstrLen  NumSegs   Outputs
MoorDyn\&                                     19\* na                (-)       (-)       (-)       (-)         (m)      (-)         (-)
MoorDyn\&                                     20\* na                1         main       1         4        835.35      20          -
============================================= ==== =============== ========================================================================================================================================================================================================

\&MoorDyn has undergone an extensive revision that leaves few lines unchanged. We recommend looking at a sample input file for the 5MW_OC4Semi_WSt_WavesWN regression test for reference rather than line by line changes in the above tables.


============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v3.3.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
MoorDyn\&                                     5    NTypes            1        NTypes    - number of LineTypes
MoorDyn\&                                     10\* NConnects         6        NConnects - number of connections including anchors and fairleads
MoorDyn\&                                     20\* NLines            3        NLines    - number of line objects
============================================= ==== =============== ========================================================================================================================================================================================================

\*Exact line number depends on number of entries in various preceeding tables.

\&MoorDyn has undergone an extensive revision that leaves few lines unchanged. We recommend looking at a sample input file for the 5MW_OC4Semi_WSt_WavesWN regression test for reference rather than line by line changes in the above tables.



OpenFAST v3.1.0 to OpenFAST v3.2.0
----------------------------------

============================================= ==== =============== ========================================================================================================================================================================================================
Added in OpenFAST v3.2.0 
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
TurbSim                                       13   WrHAWCFF         False      WrHAWCFF          - Output full-field time-series data in HAWC form?  (Generates RootName-u.bin, RootName-v.bin, RootName-w.bin, RootName.hawc)
============================================= ==== =============== ========================================================================================================================================================================================================

============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v3.2.0 
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
TurbSim                                       14   Clockwise        True           Clockwise       - Clockwise rotation looking downwind? (used only for full-field binary files - not necessary for AeroDyn)
============================================= ==== =============== ========================================================================================================================================================================================================



OpenFAST v3.0.0 to OpenFAST v3.1.0
----------------------------------

============================================= ==== =============== ========================================================================================================================================================================================================
Added in OpenFAST v3.1.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
ServoDyn                                      60   AeroControlSec  ---------------------- AERODYNAMIC FLOW CONTROL --------------------------------
ServoDyn                                      61   AfCmode         0             AfCmode      - Airfoil control mode {0: none, 1: cosine wave cycle, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)
ServoDyn                                      62   AfC_Mean        0             AfC_Mean     - Mean level for cosine cycling or steady value (-) [used only with AfCmode==1]
ServoDyn                                      63   AfC_Amp         0             AfC_Amp      - Amplitude for cosine cycling of flap signal (-) [used only with AfCmode==1]
ServoDyn                                      64   AfC_Phase       0             AfC_Phase    - Phase relative to the blade azimuth (0 is vertical) for cosine cycling of flap signal (deg) [used only with AfCmode==1]
ServoDyn                                      74   CablesSection   ---------------------- CABLE CONTROL -------------------------------------------
ServoDyn                                      75   CCmode          0          CCmode            - Cable control mode {0: none, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)
HydroDyn driver                               6    WtrDens         1025       WtrDens           - Water density (kg/m^3)
HydroDyn driver                               7    WtrDpth         200        WtrDpth           - Water depth (m)
HydroDyn driver                               8    MSL2SWL         0          MSL2SWL           - Offset between still-water level and mean sea level (m) [positive upward]
OpenFAST                                      21   MHK             0          MHK               - MHK turbine type (switch) {0=Not an MHK turbine; 1=Fixed MHK turbine; 2=Floating MHK turbine}
OpenFAST                                      22   EnvCondSection  ---------------------- ENVIRONMENTAL CONDITIONS --------------------------------
OpenFAST                                      23   Gravity         9.80665    Gravity           - Gravitational acceleration (m/s^2)
OpenFAST                                      24   AirDens         1.225      AirDens           - Air density (kg/m^3)
OpenFAST                                      25   WtrDens         1025       WtrDens           - Water density (kg/m^3)
OpenFAST                                      26   KinVisc         1.464E-05  KinVisc           - Kinematic viscosity of working fluid (m^2/s)
OpenFAST                                      27   SpdSound        335        SpdSound          - Speed of sound in air (m/s)
OpenFAST                                      28   Patm            103500     Patm              - Atmospheric pressure (Pa) [used only for an MHK turbine cavitation check]
OpenFAST                                      29   Pvap            1700       Pvap              - Vapour pressure of working fluid (Pa) [used only for an MHK turbine cavitation check]
OpenFAST                                      30   WtrDpth         50         WtrDpth           - Water depth (m)
OpenFAST                                      31   MSL2SWL         0          MSL2SWL           - Offset between still-water level and mean sea level (m) [positive upward]
AeroDyn 15                                    39   UAStartRad      0.25       UAStartRad        - Starting radius for dynamic stall (fraction of rotor radius) [used only when AFAeroMod=2; if line is missing UAStartRad=0]
AeroDyn 15                                    40   UAEndRad        0.95       UAEndRad          - Ending radius for dynamic stall (fraction of rotor radius) [used only when AFAeroMod=2; if line is missing UAEndRad=1]
AeroDyn driver                                34   Twr2Shft        3.09343    Twr2Shft          - Vertical distance from the tower-top to the rotor shaft (m)
AirFoilTables                                 12\* alphaUpper      5.0        alphaUpper        ! Angle of attack at upper boundary of fully-attached region. (deg) [used only when UAMod=5] ! THIS IS AN OPTIONAL LINE; if omitted, it will be calculated from the polar data
AirFoilTables                                 13\* alphaLower      \-3.0      alphaLower        ! Angle of attack at lower boundary of fully-attached region. (deg) [used only when UAMod=5] ! THIS IS AN OPTIONAL LINE; if omitted, it will be calculated from the polar data 		   
AirFoilTables                                 42\* UACutout_delta  "DEFAULT"  UACutout_delta    ! Delta angle of attack below UACutout where unsteady aerodynamics begin to turn off (blend with steady solution) (deg) [Specifying the string "Default" sets UACutout_delta to 5 degrees] ! THIS IS AN OPTIONAL LINE; if omitted, it will be set to its default value
FASTFarm                                      28   Mod_Wake        1          Mod_Wake          -  Switch between wake formulations {1:Polar, 2:Curl, 3:Cartesian} (-) (switch)
FASTFarm                                      62   Swirl           False      Swirl             - Switch to include swirl velocities in wake [only used if Mod_Wake=2 or Mod_Wake=3] (-) (switch)
FASTFarm                                      63   k_VortexDecay   0.         k_VortexDecay     - Vortex decay constant for curl (-)
FASTFarm                                      64   NumVortices     DEFAULT    NumVortices       - The number of vortices in the curled wake model (-) [DEFAULT=100]
FASTFarm                                      65   sigma_D         DEFAULT    sigma_D           - The width of the vortices in the curled wake model non-dimesionalized by rotor diameter (-) [DEFAULT=0.2]
FASTFarm                                      66   FilterInit      DEFAULT    FilterInit        - Switch to filter the initial wake plane deficit and select the number of grid points for the filter {0: no filter, 1: filter of size 1} or DEFAULT [DEFAULT=1] [unused for Mod_Wake=1] (switch)
FASTFarm                                      67   k_vCurl         20         k_vCurl           - Calibrated parameter for scaling the eddy viscosity in the curled-wake model (-) [only used if Mod_Wake=2 or Mod_Wake=3] [>=0] or DEFAULT [DEFAULT=2.0 ]  
FASTFarm                                      68   Mod_Projection  DEFAULT    Mod_Projection    - Switch to select how the wake plane velocity is project
FASTFarm                                      85   OutAllPlanes    True       OutAllPlanes      - Output all wake planes at all time steps. [DEFAULT=False]
============================================= ==== =============== ========================================================================================================================================================================================================



\*non-comment line count, excluding lines contained if NumCoords is not 0, and including all OPTIONAL lines in the UA coefficients table.

============================================= ==== =============== ========================================================================================================================================================================================================
Modified in OpenFAST v3.1.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
AeroDyn                                       16   AirDens         "default"  AirDens           - Air density (kg/m^3)
AeroDyn                                       17   KinVisc         "default"  KinVisc           - Kinematic viscosity of working fluid (m^2/s)
AeroDyn                                       18   SpdSound        "default"  SpdSound          - Speed of sound in air (m/s)
AeroDyn                                       19   Patm            "default"  Patm              - Atmospheric pressure (Pa) [used only when CavitCheck=True]
AeroDyn                                       20   Pvap            "default"  Pvap              - Vapour pressure of working fluid (Pa) [used only when CavitCheck=True]
HydroDyn                                      5    WtrDens         "default"  WtrDens           - Water density (kg/m^3)
HydroDyn                                      6    WtrDpth         "default"  WtrDpth           - Water depth (meters)
HydroDyn                                      7    MSL2SWL         "default"  MSL2SWL           - Offset between still-water level and mean sea level (meters) [positive upward; unused when WaveMod = 6; must be zero if PotMod=1 or 2]
============================================= ==== =============== ========================================================================================================================================================================================================

============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v3.1.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
AeroDyn                                       21   FluidDepth      0.5        FluidDepth        - Water depth above mid-hub height (m) [used only when CavitCheck=True]
ElastoDyn                                     7    EnvCondSection  ---------------------- ENVIRONMENTAL CONDITION ---------------------------------
ElastoDyn                                     8    Gravity         9.80665    Gravity           - Gravitational acceleration (m/s^2)
============================================= ==== =============== ========================================================================================================================================================================================================

- The AeroDyn driver input file was completely rewritten. You may consult the following examples for a :download:`single rotor <./aerodyn/examples/ad_driver_example.dvr>` and :download:`multiple rotors <./aerodyn/examples/ad_driver_multiple.dvr>` in addition to the :ref:`AeroDyn driver documentation<ad_driver>`.


-  SubDyn  

   -  SubDyn Driver, applied loads input:

============== ==== ================== =============================================================================================================================================================================
Added 
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  Flag Name          Example Value
============== ==== ================== =============================================================================================================================================================================
SubDyn driver    21 [separator line]   ---------------------- LOADS --------------------------------------------------------------------
SubDyn driver    22 nAppliedLoads              1    nAppliedLoads  - Number of applied loads at given nodes false   
SubDyn driver    23 ALTableHeader      ALJointID    Fx     Fy    Fz     Mx     My     Mz   UnsteadyFile
SubDyn driver    24 ALTableUnit           (-)       (N)    (N)   (N)   (Nm)   (Nm)   (Nm)     (-)
SubDyn driver    25 ALTableLine1           10       0.0    0.0   0.0    0.0   0.0     0.0     ""
============== ==== ================== =============================================================================================================================================================================

  
   -  SubDyn: the lines at n+1 and n+2 below were inserted after line n.

============== ==== ================== =============================================================================================================================================================================
Added 
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  Flag Name          Example Value
============== ==== ================== =============================================================================================================================================================================
SubDyn           n  OutCOSM            Output cosine matrices with the selected output member forces (flag)
SubDyn         n+1  OutCBModes         Output Guyan and Craig-Bampton modes {0: No output, 1: JSON output}, (flag) 
SubDyn         n+2  OutFEMModes        Output first 30 FEM modes {0: No output, 1: JSON output} (flag)
============== ==== ================== =============================================================================================================================================================================



OpenFAST v2.6.0 to OpenFAST v3.0.0
----------------------------------

**ServoDyn Changes**

-  The input file parser is updated to a keyword/value pair based input.
   Each entry must have a corresponding keyword with the same spelling as
   expected.
-  The TMD submodule of ServoDyn is replaced by an updated Structural Control
   module (StC) with updated capabilities and input file.

============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v3.0.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
ServoDyn                                      60   na              ---------------------- TUNED MASS DAMPER ---------------------------------------
ServoDyn                                      61   CompNTMD        False         CompNTMD     - Compute nacelle tuned mass damper {true/false} (flag)
ServoDyn                                      62   NTMDfile        "NRELOffshrBsline5MW_ServoDyn_TMD.dat"    NTMDfile     - Name of the file for nacelle tuned mass damper (quoted string) [unused when CompNTMD is false]
ServoDyn                                      63   CompTTMD        False         CompTTMD     - Compute tower tuned mass damper {true/false} (flag)
ServoDyn                                      64   TTMDfile        "NRELOffshrBsline5MW_ServoDyn_TMD.dat"    TTMDfile     - Name of the file for tower tuned mass damper (quoted string) [unused when CompTTMD is false]
============================================= ==== =============== ========================================================================================================================================================================================================

============================================= ==== =============== ========================================================================================================================================================================================================
Added in OpenFAST v3.0.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
ServoDyn                                      60   na              ---------------------- STRUCTURAL CONTROL --------------------------------------
ServoDyn                                      61   NumBStC            0             NumBStC      - Number of blade structural controllers (integer)
ServoDyn                                      62   BStCfiles          "unused"      BStCfiles    - Name of the files for blade structural controllers (quoted strings) [unused when NumBStC==0]
ServoDyn                                      63   NumNStC            0             NumNStC      - Number of nacelle structural controllers (integer)
ServoDyn                                      64   NStCfiles          "unused"      NStCfiles    - Name of the files for nacelle structural controllers (quoted strings) [unused when NumNStC==0]
ServoDyn                                      65   NumTStC            0             NumTStC      - Number of tower structural controllers (integer)
ServoDyn                                      66   TStCfiles          "unused"      TStCfiles    - Name of the files for tower structural controllers (quoted strings) [unused when NumTStC==0]
ServoDyn                                      67   NumSStC            0             NumSStC      - Number of substructure structural controllers (integer)
ServoDyn                                      68   SStCfiles          "unused"      SStCfiles    - Name of the files for substructure structural controllers (quoted strings) [unused when NumSStC==0]
============================================= ==== =============== ========================================================================================================================================================================================================



OpenFAST v2.5.0 to OpenFAST v2.6.0
----------------------------------

Many changes were applied to SubDyn input file format. You may consult the following example:
:download:`(SubDyn's Input File) <./subdyn/examples/OC4_Jacket_SD_Input.dat>`: 
and the online SubDyn documentation.

============================================= ==== =============== ========================================================================================================================================================================================================
Added in OpenFAST v2.6.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
AeroDyn 15                                         TwrTi               0.0000000E+00  6.0000000E+00  1.0000000E+00  1.0000000E-01                 [additional column in *Tower Influence and Aerodynamics* table]
SubDyn                                         8   GuyanLoadCorr.      False   GuyanLoadCorection  - Include extra moment from lever arm at interface and rotate FEM for floating
SubDyn                                        15   GuyanDampMod        0       GuyanDampMod - Guyan damping {0=none, 1=Rayleigh Damping, 2=user specified 6x6 matrix}
SubDyn                                        16   RayleighDamp        0.001, 0.003   RayleighDamp - Mass and stiffness proportional damping  coefficients (Rayleigh Damping) [only if GuyanDampMod=1]
SubDyn                                        17   GuyanDampSize       6       GuyanDampSize - Guyan damping matrix size (square, 6x6) [only if GuyanDampMod=2]
SubDyn                                        18   GuyanDampMat        0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00 
SubDyn                                        -23  GuyanDampMat        0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00   0.0000e+00 
SubDyn                                        na   CablesSection       -------------------------- CABLE PROPERTIES  -------------------------------------
SubDyn                                        na   CablesSection       0   NCablePropSets   - Number of cable cable properties
SubDyn                                        na   CablesSection       PropSetID     EA          MatDens       T0 
SubDyn                                        na   CablesSection          (-)        (N)         (kg/m)        (N) 
SubDyn                                        na   RigidSection        ---------------------- RIGID LINK PROPERTIES ------------------------------------
SubDyn                                        na   RigidSection        0   NRigidPropSets - Number of rigid link properties
SubDyn                                        na   RigidSection        PropSetID   MatDens   
SubDyn                                        na   RigidSection          (-)       (kg/m)
HydroDyn                                      52   NBody              1   NBody          - Number of WAMIT bodies to be used (-) [>=1; only used when PotMod=1. If NBodyMod=1, the WAMIT data contains a vector of size 6*NBody x 1 and matrices of size 6*NBody x 6*NBody; if NBodyMod>1, there are NBody sets of WAMIT data each with a vector of size 6 x 1 and matrices of size 6 x 6]
HydroDyn                                      53   NBodyMod           1   NBodyMod       - Body coupling model {1: include coupling terms between each body and NBody in HydroDyn equals NBODY in WAMIT, 2: neglect coupling terms between each body and NBODY=1 with XBODY=0 in WAMIT, 3: Neglect coupling terms between each body and NBODY=1 with XBODY=/0 in WAMIT} (switch) [only used when PotMod=1]
ServoDyn                                      61   NumBStC            0             NumBStC      - Number of blade structural controllers (integer)
ServoDyn                                      62   BStCfiles          "unused"      BStCfiles    - Name of the files for blade structural controllers (quoted strings) [unused when NumBStC==0]
ServoDyn                                      63   NumNStC            0             NumNStC      - Number of nacelle structural controllers (integer)
ServoDyn                                      64   NStCfiles          "unused"      NStCfiles    - Name of the files for nacelle structural controllers (quoted strings) [unused when NumNStC==0]
ServoDyn                                      65   NumTStC            0             NumTStC      - Number of tower structural controllers (integer)
ServoDyn                                      66   TStCfiles          "unused"      TStCfiles    - Name of the files for tower structural controllers (quoted strings) [unused when NumTStC==0]
ServoDyn                                      67   NumSStC            0             NumSStC      - Number of substructure structural controllers (integer)
ServoDyn                                      68   SStCfiles          "unused"      SStCfiles    - Name of the files for substructure structural controllers (quoted strings) [unused when NumSStC==0]
AirFoilTables                                 12\* alphaUpper          5.0   alphaUpper        ! Angle of attack at upper boundary of fully-attached region. (deg) [used only when UAMod=5] ! THIS IS AN OPTIONAL LINE; if omitted, it will be calculated from the polar data
AirFoilTables                                 13\* alphaLower         \-3.0   alphaLower        ! Angle of attack at lower boundary of fully-attached region. (deg) [used only when UAMod=5] ! THIS IS AN OPTIONAL LINE; if omitted, it will be calculated from the polar data 		   
AirFoilTables                                 42\* UACutout_delta     "DEFAULT"  UACutout_delta  ! Delta angle of attack below UACutout where unsteady aerodynamics begin to turn off (blend with steady solution) (deg) [Specifying the string "Default" sets UACutout_delta to 5 degrees] ! THIS IS AN OPTIONAL LINE; if omitted, it will be set to its default value
============================================= ==== =============== ========================================================================================================================================================================================================

\*non-comment line count, excluding lines contained if NumCoords is not 0, and including all OPTIONAL lines in the UA coefficients table.


============================================= ====== =============== ======================================================================================================================================================================================================
Modified in OpenFAST v2.6.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line    Flag Name        Example Value
============================================= ====== =============== ======================================================================================================================================================================================================
AeroDyn 15                                    9      TwrShadow        0   TwrShadow          - Calculate tower influence on wind based on downstream tower shadow (switch) {0=none, 1=Powles model, 2=Eames model}
SubDyn                                        26     Joints           JointID JointXss JointYss JointZss JointType JointDirX  JointDirY JointDirZ JointStiff
SubDyn                                        27     Joints             (-)     (m)      (m)      (m)      (-)        (-)       (-)       (-)      (Nm/rad) 
SubDyn                                        na     Members          MemberID MJointID1 MJointID2 MPropSetID1 MPropSetID2 MType COSMID
SubDyn                                        na     Members            (-)       (-)       (-)        (-)         (-)      (-)   (-)
SubDyn                                        na     ConcentratedM    CMJointID  JMass    JMXX      JMYY      JMZZ       JMXY     JMXZ     JMYZ    MCGX  MCGY MCGZ
SubDyn                                        na     ConcentratedM      (-)      (kg)    (kg*m^2)  (kg*m^2)  (kg*m^2)  (kg*m^2)  (kg*m^2) (kg*m^2)  (m)  (m)   (m)
HydroDyn                                      48     ExtnMod              1   ExctnMod       - Wave-excitation model {0: no wave-excitation calculation, 1: DFT, 2: state-space} (switch) [only used when PotMod=1; STATE-SPACE REQUIRES \*.ssexctn INPUT FILE]
HydroDyn                                      49     RdtnMod              2   RdtnMod        - Radiation memory-effect model {0: no memory-effect calculation, 1: convolution, 2: state-space} (switch) [only used when PotMod=1; STATE-SPACE REQUIRES \*.ss INPUT FILE]
HydroDyn                                      50     RdtnTMax            60   RdtnTMax       - Analysis time for wave radiation kernel calculations (sec) [only used when PotMod=1 and RdtnMod>0; determines RdtnDOmega=Pi/RdtnTMax in the cosine transform; MAKE SURE THIS IS LONG ENOUGH FOR THE RADIATION IMPULSE RESPONSE FUNCTIONS TO DECAY TO NEAR-ZERO FOR THE GIVEN PLATFORM!]
HydroDyn                                      51     RdtnDT          0.0125   RdtnDT         - Time step for wave radiation kernel calculations (sec) [only used when PotMod=1 and ExctnMod>0 or RdtnMod>0; DT<=RdtnDT<=0.1 recommended; determines RdtnOmegaMax=Pi/RdtnDT in the cosine transform]
HydroDyn                                      54     PotFile         "Barge"  PotFile        - Root name of potential-flow model data; WAMIT output files containing the linear, nondimensionalized, hydrostatic restoring matrix (.hst), frequency-dependent hydrodynamic added mass matrix and damping matrix (.1), and frequency- and direction-dependent wave excitation force vector per unit wave amplitude (.3) (quoted string) [1 to NBody if NBodyMod>1] [MAKE SURE THE FREQUENCIES INHERENT IN THESE WAMIT FILES SPAN THE PHYSICALLY-SIGNIFICANT RANGE OF FREQUENCIES FOR THE GIVEN PLATFORM; THEY MUST CONTAIN THE ZERO- AND INFINITE-FREQUENCY LIMITS!]
HydroDyn                                      55     WAMITULEN            1   WAMITULEN      - Characteristic body length scale used to redimensionalize WAMIT output (meters) [1 to NBody if NBodyMod>1] [only used when PotMod=1]
HydroDyn                                      56     PtfmRefxt          0.0   PtfmRefxt      - The xt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1]
HydroDyn                                      57     PtfmRefyt          0.0   PtfmRefyt      - The yt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1]
HydroDyn                                      58     PtfmRefzt          0.0   PtfmRefzt      - The zt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1. If NBodyMod=2,PtfmRefzt=0.0]
HydroDyn                                      59     PtfmRefztRot       0.0   PtfmRefztRot   - The rotation about zt of the body reference frame(s) from xt/yt (degrees) [1 to NBody] [only used when PotMod=1]
HydroDyn                                      60     PtfmVol0          6000   PtfmVol0       - Displaced volume of water when the body is in its undisplaced position (m^3) [1 to NBody] [only used when PotMod=1; USE THE SAME VALUE COMPUTED BY WAMIT AS OUTPUT IN THE .OUT FILE!]
HydroDyn                                      61     PtfmCOBxt          0.0   PtfmCOBxt      - The xt offset of the center of buoyancy (COB) from (0,0) (meters) [1 to NBody] [only used when PotMod=1]
HydroDyn                                      62     PtfmCOByt          0.0   PtfmCOByt      - The yt offset of the center of buoyancy (COB) from (0,0) (meters) [1 to NBody] [only used when PotMod=1]
HydroDyn                                      69-74  AddF0                0   AddF0    - Additional preload (N, N-m) [If NBodyMod=1, one size 6*NBody x 1 vector; if NBodyMod>1, NBody size 6 x 1 vectors]
HydroDyn                                      75-80  AddCLin          0 0 0 0 0 0   AddCLin  - Additional linear stiffness (N/m, N/rad, N-m/m, N-m/rad)                     [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]
HydroDyn                                      81-86  AddBLin          0 0 0 0 0 0   AddBLin  - Additional linear damping(N/(m/s), N/(rad/s), N-m/(m/s), N-m/(rad/s))        [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]
HydroDyn                                      87-92  AddBQuad         0 0 0 0 0 0   AddBQuad - Additional quadratic drag(N/(m/s)^2, N/(rad/s)^2, N-m(m/s)^2, N-m/(rad/s)^2) [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]
HydroDyn                                      na     Simple Coef Tab  SimplCd    SimplCdMG    SimplCa    SimplCaMG    SimplCp    SimplCpMG   SimplAxCa  SimplAxCaMG  SimplAxCa  SimplAxCaMG  SimplAxCp   SimplAxCpMG
HydroDyn                                      na                        (-)         (-)         (-)         (-)         (-)         (-)         (-)         (-)         (-)         (-)         (-)         (-)
HydroDyn                                      na     Depth Coef Tab   Dpth      DpthCd   DpthCdMG   DpthCa   DpthCaMG       DpthCp   DpthCpMG   DpthAxCa   DpthAxCaMG    DpthAxCa   DpthAxCaMG       DpthAxCp   DpthAxCpMG
HydroDyn                                      na                       (m)       (-)      (-)        (-)      (-)            (-)      (-)          (-)        (-)           (-)        (-)              (-)         (-)
HydroDyn                                      na     Member Coef Tab  MemberID    MemberCd1     MemberCd2    MemberCdMG1   MemberCdMG2    MemberCa1     MemberCa2    MemberCaMG1   MemberCaMG2    MemberCp1     MemberCp2    MemberCpMG1   MemberCpMG2   MemberAxCd1   MemberAxCd2  MemberAxCdMG1 MemberAxCdMG2  MemberAxCa1   MemberAxCa2  MemberAxCaMG1 MemberAxCaMG2  MemberAxCp1  MemberAxCp2   MemberAxCpMG1   MemberAxCpMG2
HydroDyn                                      na                        (-)         (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)           (-)
HydroDyn                                      na     OutList names    *see OutlistParameters.xlsx for new and revised output channel names*
============================================= ====== =============== ======================================================================================================================================================================================================

============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v2.6.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
HydroDyn                                      68   na              ---------------------- FLOATING PLATFORM FORCE FLAGS  -------------------------- [unused with WaveMod=6]
HydroDyn                                      69   PtfmSgF           True             PtfmSgF        - Platform horizontal surge translation force (flag) or DEFAULT
HydroDyn                                      70   PtfmSwF           True             PtfmSwF        - Platform horizontal sway translation force (flag) or DEFAULT
HydroDyn                                      71   PtfmHvF           True             PtfmHvF        - Platform vertical heave translation force (flag) or DEFAULT
HydroDyn                                      72   PtfmRF            True             PtfmRF         - Platform roll tilt rotation force (flag) or DEFAULT
HydroDyn                                      73   PtfmPF            True             PtfmPF         - Platform pitch tilt rotation force (flag) or DEFAULT
HydroDyn                                      74   PtfmYF            True             PtfmYF         - Platform yaw rotation force (flag) or DEFAULT
============================================= ==== =============== ========================================================================================================================================================================================================



OpenFAST v2.4.0 to OpenFAST v2.5.0
----------------------------------

-  InflowWind

   -  The input file parser is updated to a keyword/value pair based input.
      Each entry must have a corresponding keyword with the same spelling as
      expected. See :numref:`input_file_overview` for an overview.
   -  Driver code includes ability to convert between wind types

============== ==== ================== =============================================================================================================================================================================
Added in OpenFAST v2.5.0
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  Flag Name          Example Value
============== ==== ================== =============================================================================================================================================================================
IfW driver     6    [separator line]   ===================== File Conversion Options =================================
IfW driver     7    WrHAWC               false    WrHAWC      - Convert all data to HAWC2 format? (flag)
IfW driver     8    WrBladed             false    WrBladed    - Convert all data to Bladed format? (flag)
IfW driver     9    WrVTK                false    WrVTK       - Convert all data to VTK format? (flag)
InflowWind     7    VFlowAng                  0   VFlowAng    - Upflow angle (degrees) (not used for native Bladed format WindType=7)
============== ==== ================== =============================================================================================================================================================================

============================ ====== ================================================ ====================================================================================
Modified in OpenFAST v2.5.0
-------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                       Line    Flag Name / section                              Example Value
============================ ====== ================================================ ====================================================================================
MoorDyn                        na    added CtrlChan column in LINE PROPERTIES table    
============================ ====== ================================================ ====================================================================================

============== ====== =============== ============== =============================================================================================================================================================================
Renamed in OpenFAST v2.5.0
----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module          Line   Previous Name   New Name       Example Value
============== ====== =============== ============== =============================================================================================================================================================================
InflowWind      17    Filename         FileName_Uni   "Shr11_30.wnd"    FileName_Uni   - Filename of time series data for uniform wind field.      (-)
InflowWind      18    RefHt            RefHt_Uni      90                RefHt_Uni      - Reference height for horizontal wind speed                (m)
InflowWind      21    Filename         FileName_BTS   "unused"          FileName_BTS   - Name of the Full field wind file to use (.bts)            (-)
InflowWind      23    Filename         FileNameRoot   "unused"          FileNameRoot   - WindType=4: Rootname of the full-field wind file to use (.wnd, .sum); WindType=7: name of the intermediate file with wind scaling values
InflowWind      35    RefHt            RefHt_Hawc     90                RefHt_Hawc     - reference height; the height (in meters) of the vertical center of the grid  (m)
InflowWind      47    PLExp            PLExp_Hawc     0.2               PLExp_Hawc     - Power law exponent (-) (used for PL wind profile type only)
InflowWind      49    InitPosition(x)  XOffset        0                 XOffset        - Initial offset in +x direction (shift of wind box)
============== ====== =============== ============== =============================================================================================================================================================================



OpenFAST v2.3.0 to OpenFAST v2.4.0
----------------------------------

Additional nodal output channels added for :ref:`AeroDyn<AD-Nodal-Outputs>`, :ref:`BeamDyn<BD-Nodal-Outputs>`, and :ref:`ElastoDyn<ED-Nodal-Outputs>`.

============== ==== ================== =============================================================================================================================================================================
Added in OpenFAST v2.4.0
--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  Flag Name          Example Value
============== ==== ================== =============================================================================================================================================================================
HydroDyn       53   ExctnMod                0   ExctnMod   - Wave Excitation model {0: None, 1: DFT, 2: state-space} (-) 
OpenFAST       44   CalcSteady         true     CalcSteady - Calculate a steady-state periodic operating point before linearization? [unused if Linearize=False] (flag)
OpenFAST       45   TrimCase                3   TrimCase   - Controller parameter to be trimmed {1:yaw; 2:torque; 3:pitch} [used only if CalcSteady=True] (-)
OpenFAST       46   TrimTol            0.0001   TrimTol    - Tolerance for the rotational speed convergence [used only if CalcSteady=True] (-)
OpenFAST       47   TrimGain            0.001   TrimGain   - Proportional gain for the rotational speed error (>0) [used only if CalcSteady=True] (rad/(rad/s) for yaw or pitch; Nm/(rad/s) for torque)
OpenFAST       48   Twr_Kdmp                0   Twr_Kdmp   - Damping factor for the tower [used only if CalcSteady=True] (N/(m/s))
OpenFAST       49   Bld_Kdmp                0   Bld_Kdmp   - Damping factor for the blades [used only if CalcSteady=True] (N/(m/s))
InflowWind     48   InitPosition(x)       0.0   InitPosition(x) - Initial offset in +x direction (shift of wind box) [Only used with WindType = 5] (m)
AeroDyn        13   CompAA             False                   CompAA             - Flag to compute AeroAcoustics calculation [only used when WakeMod=1 or 2]
AeroDyn        14   AA_InputFile       "unused"                AA_InputFile       - Aeroacoustics input file
AeroDyn        35   [separator line]   ======  OLAF cOnvecting LAgrangian Filaments (Free Vortex Wake) Theory Options  ================== [used only when WakeMod=3]
AeroDyn        36   OLAFInputFileName  "Elliptic_OLAF.dat"     OLAFInputFileName - Input file for OLAF [used only when WakeMod=3]
AirFoilTables  4\*  BL_file            "unused"                BL_file           - The file name including the boundary layer characteristics of the profile. Ignored if the aeroacoustic module is not called.
============== ==== ================== =============================================================================================================================================================================

============== ==== ================== ======================================================================================================================================================= =========================
Modified in OpenFAST v2.4.0
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  New Flag Name      Example Value                                                                                                                                           Previous Flag Name/Value
============== ==== ================== ======================================================================================================================================================= =========================
AirFoilTables  40\* filtCutOff         "DEFAULT"  filtCutOff   - Reduced frequency cut-off for low-pass filtering the AoA input to UA, as well as the 1st and 2nd deriv (-) [default = 0.5]     [default = 20]
============== ==== ================== ======================================================================================================================================================= =========================

\*non-comment line count, excluding lines contained if NumCoords is not 0.



OpenFAST v2.2.0 to OpenFAST v2.3.0
----------------------------------

============================================= ==== =============== ========================================================================================================================================================================================================
Removed in OpenFAST v2.3.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
AeroDyn Airfoil Input File - Airfoil Tables   2    Ctrl            0   Ctrl              ! Control setting (must be 0 for current AirfoilInfo)
============================================= ==== =============== ========================================================================================================================================================================================================


============================================= ==== =============== ========================================================================================================================================================================================================
Added in OpenFAST v2.3.0
---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module                                        Line  Flag Name        Example Value
============================================= ==== =============== ========================================================================================================================================================================================================
AeroDyn Airfoil Input File - Airfoil Tables   2    UserProp         0   UserProp          ! User property (control) setting
AeroDyn                                       37   AFTabMod         1   AFTabMod          - Interpolation method for multiple airfoil tables {1=1D interpolation on AoA (first table only); 2=2D interpolation on AoA and Re; 3=2D interpolation on AoA and UserProp} (-)
============================================= ==== =============== ========================================================================================================================================================================================================



OpenFAST v2.1.0 to OpenFAST v2.2.0
----------------------------------

No changes required.



OpenFAST v2.0.0 to OpenFAST v2.1.0
----------------------------------

============== ==== ================== =====================================================================================================================================================================
 Added in OpenFAST v2.1.0
------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
 Module        Line  Flag Name          Example Value
============== ==== ================== =====================================================================================================================================================================
BeamDyn driver 21   GlbRotBladeT0      True   GlbRotBladeT0 - Reference orientation for BeamDyn calculations is aligned with initial blade root?
============== ==== ================== =====================================================================================================================================================================



OpenFAST v1.0.0 to OpenFAST v2.0.0
----------------------------------

========= ==== ================== =====================================================================================================================================================================
Removed in OpenFAST v2.0.0
-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module    Line Flag Name          Example Value
========= ==== ================== =====================================================================================================================================================================
BeamDyn    5   analysis_type      analysis_type  - 1: Static analysis; 2: Dynamic analysis
========= ==== ================== =====================================================================================================================================================================


========= ==== ================== =====================================================================================================================================================================
Added in OpenFAST v2.0.0
-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
Module    Line Flag Name          Example Value
========= ==== ================== =====================================================================================================================================================================
AeroDyn   22   SkewModFactor      "default"     SkewModFactor    - Constant used in Pitt/Peters skewed wake model {or "default" is 15/32*pi} (-) [used only when SkewMod=2; unused when WakeMod=0]
AeroDyn   30   Section header     ======  Dynamic Blade-Element/Momentum Theory Options  ============================================== [used only when WakeMod=2]
AeroDyn   31   DBEMT_Mod          2             DBEMT_Mod        - Type of dynamic BEMT (DBEMT) model {1=constant tau1, 2=time-dependent tau1} (-) [used only when WakeMod=2]
AeroDyn   32   tau1_const         4             tau1_const       - Time constant for DBEMT (s) [used only when WakeMod=2 and DBEMT_Mod=1]
BeamDyn    5   QuasiStaticInit    True          QuasiStaticInit  - Use quasi-static pre-conditioning with centripetal accelerations in initialization (flag) [dynamic solve only]
BeamDyn   11   load_retries       DEFAULT       load_retries     - Number of factored load retries before quitting the simulation
BeamDyn   14   tngt_stf_fd        DEFAULT       tngt_stf_fd      - Flag to use finite differenced tangent stiffness matrix (-)
BeamDyn   15   tngt_stf_comp      DEFAULT       tngt_stf_comp    - Flag to compare analytical finite differenced tangent stiffness matrix  (-)
BeamDyn   16   tngt_stf_pert      DEFAULT       tngt_stf_pert    - perturbation size for finite differencing (-)
BeamDyn   17   tngt_stf_difftol   DEFAULT       tngt_stf_difftol - Maximum allowable relative difference between analytical and fd tangent stiffness (-)
BeamDyn   18   RotStates          True          RotStates        - Orient states in the rotating frame during linearization? (flag) [used only when linearizing]
========= ==== ================== =====================================================================================================================================================================



FAST v8.16 to OpenFAST v1.0.0
-----------------------------

The transition from FAST v8 to OpenFAST is described in detail at :ref:`fast_to_openfast`.

========== ==== =============== ====================================================================================================
Removed in OpenFAST v1.0.0
------------------------------------------------------------------------------------------------------------------------------------
Module     Line  Flag Name       Example Value
========== ==== =============== ====================================================================================================
OpenFAST   18   CompSub         0 CompSub - Compute sub-structural dynamics (switch) {0=None; 1=SubDyn}
========== ==== =============== ====================================================================================================


========== ==== =============== ====================================================================================================
Added in OpenFAST v1.0.0
------------------------------------------------------------------------------------------------------------------------------------
Module     Line  Flag Name       Example Value
========== ==== =============== ====================================================================================================
OpenFAST   18   CompSub         0 CompSub - Compute sub-structural dynamics (switch) {0=None; 1=SubDyn; 2=External Platform MCKF}
AeroDyn    12   CavityCheck     False         CavitCheck         - Perform cavitation check? (flag)
AeroDyn    17   Patm            9999.9   Patm               - Atmospheric pressure (Pa) [used only when CavitCheck=True]
AeroDyn    18   Pvap            9999.9   Pvap               - Vapor pressure of fluid (Pa) [used only when CavitCheck=True]
AeroDyn    19   FluidDepth      9999.9   FluidDepth         - Water depth above mid-hub height (m) [used only when CavitCheck=True]
========== ==== =============== ====================================================================================================
