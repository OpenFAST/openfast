import copy
from pathlib import Path

from openfast_io.FAST_reader import InputReader_OpenFAST
from openfast_io.FAST_writer import InputWriter_OpenFAST
from openfast_io.FAST_vars_out import FstOutput


MINIMAL_SD_BODY = """------- SubDyn MultiMember Support Structure Input File -----------------------
Minimal SubDyn input file for buckling I/O round-trip testing.
-------------------------- SIMULATION CONTROL ---------------------------------
False          Echo            - Echo input data to "<rootname>.SD.ech" (flag)
"DEFAULT"      SDdeltaT        - Local Integration Step (s)
1              IntMethod       - Integration Method (switch)
True           SttcSolve       - Solve dynamics about static equilibrium point
-------------------- FEA and Craig-Bampton Parameters -------------------------
3              FEMMod          - FEM switch
1              NDiv            - Number of sub-elements per member
0              Nmodes          - Number of internal modes to retain
1              JDampings       - Damping Ratios for each retained mode (%)
0              GuyanDampMod    - Guyan damping
0, 0           RayleighDamp    - Mass and stiffness proportional damping
0              GuyanDampSize   - Guyan damping matrix size
------- INITIAL RIGID-BODY POSITION -------------------------------------------
RBSurge        RBSway          RBHeave         RBRoll          RBPitch         RBYaw
(m)            (m)             (m)             (deg)           (deg)           (deg)
0.0            0.0             0.0             0.0             0.0             0.0
---- STRUCTURE SUMMARY: JOINTS (in global coordinates) ------------------------
2              NJoints         - Number of joints (-)
JointID        JointXss        JointYss        JointZss        JointType       JointDirX       JointDirY       JointDirZ       JointStiff
(-)            (m)             (m)             (m)             (-)             (-)             (-)             (-)             (N*m/rad)
1              0.0             0.0             -10.0           1               0.0             0.0             0.0             0.0
2              0.0             0.0             0.0             1               0.0             0.0             0.0             0.0
------------------- BASE REACTION JOINTS --------------------------------------
1              NReact          - Number of Joints with reaction forces
RJointID       RctTDXss        RctTDYss        RctTDZss        RctRDXss        RctRDYss        RctRDZss        SSIfile
(-)            (-)             (-)             (-)             (-)             (-)             (-)             (string)
1              1               1               1               1               1               1
------- INTERFACE JOINTS ------------------------------------------------------
1              NInterf         - Number of interface joints
IJointID       TPID            ItfTDXss        ItfTDYss        ItfTDZss        ItfRDXss        ItfRDYss        ItfRDZss
(-)            (-)             (-)             (-)             (-)             (-)             (-)             (-)
2              1               1               1               1               1               1               1
----------------------------------- MEMBERS -----------------------------------
1              NMembers        - Number of frame members
MemberID       MJointID1       MJointID2       MPropSetID1     MPropSetID2     MType           MSpin/COSMID
(-)            (-)             (-)             (-)             (-)             (-)             (deg/-)
1              1               2               1               1               1c              0
------------------ CIRCULAR BEAM CROSS-SECTION PROPERTIES ---------------------
1              NPropSetsCyl    - Number of property sets
PropSetID      YoungE          ShearG          MatDens         XsecD           XsecT
(-)            (N/m2)          (N/m2)          (kg/m3)         (m)             (m)
1              2.1e11          8.1e10          7850.0          2.0             0.05
----------------- RECTANGULAR BEAM CROSS-SECTION PROPERTIES -------------------
0              NPropSetsRec    - Number of property sets
PropSetID      YoungE          ShearG          MatDens         XsecSa          XsecSb          XsecT
(-)            (N/m2)          (N/m2)          (kg/m3)         (m)             (m)             (m)
----------------- ARBITRARY BEAM CROSS-SECTION PROPERTIES ---------------------
0              NXPropSets      - Number of property sets
PropSetID      YoungE          ShearG          MatDens         XsecA           XsecAsx         XsecAsy         XsecJxx         XsecJyy         XsecJ0          XsecJt
(-)            (N/m2)          (N/m2)          (kg/m3)         (m2)            (m2)            (m2)            (m4)            (m4)            (m4)            (m4)
-------------------------- CABLE PROPERTIES -----------------------------------
0              NCablePropSets  - Number of cable properties
PropSetID      EA              MatDens         T0              CtrlChannel
(-)            (N)             (kg/m)          (N)             (-)
----------------------- RIGID LINK PROPERTIES ---------------------------------
0              NRigidPropSets  - Number of rigid link properties
PropSetID      MatDens
(-)            (kg/m)
----------------------- SPRING ELEMENT PROPERTIES -----------------------------
0              NSpringPropSets - Number of spring properties
PropSetID      k11 k12 k13 k14 k15 k16 k22 k23 k24 k25 k26 k33 k34 k35 k36 k44 k45 k46 k55 k56 k66
(-)            (N/m) (N/m) (N/m) (N/rad) (N/rad) (N/rad) (N/m) (N/m) (N/rad) (N/rad) (N/rad) (N/m) (N/rad) (N/rad) (N/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad)
---------------------- MEMBER COSINE MATRICES COSM(i) -------------------------
0              NCOSMs          - Number of direction cosine matrices
COSMID         COSM11          COSM12          COSM13          COSM21          COSM22          COSM23          COSM31          COSM32          COSM33
(-)            (-)             (-)             (-)             (-)             (-)             (-)             (-)             (-)             (-)
------------------------ JOINT ADDITIONAL CONCENTRATED MASSES -----------------
0              NCmass          - Number of joints with concentrated masses
CMJointID      JMass           JMXX            JMYY            JMZZ            JMXY            JMXZ            JMYZ            MCGX            MCGY            MCGZ
(-)            (kg)            (kg*m^2)        (kg*m^2)        (kg*m^2)        (kg*m^2)        (kg*m^2)        (kg*m^2)        (m)             (m)             (m)
---------------------------- OUTPUT: SUMMARY & OUTFILE ------------------------
True           SumPrint        - Output a Summary File (flag)
0              OutCBModes      - Output Guyan and Craig-Bampton modes
0              OutFEMModes     - Output first 30 FEM modes
{buckl_lines}False          OutCOSM         - Output cosine matrices
False          OutAll          - Output all members' end forces
1              OutSwtch        - Output switch
False          TabDelim        - Tab-delimited output
1              OutDec          - Output decimation
"ES11.4e2"     OutFmt          - Output format for numerical results
"A11"          OutSFmt         - Output format for header strings
------------------------- MEMBER OUTPUT LIST ----------------------------------
0              NMOutputs       - Number of members
MemberID       NOutCnt         NodeCnt
(-)            (-)             (-)
------------------------- SDOutList -------------------------------------------
{outlist_lines}END of output channels and end of file.
"""


def _new_reader(sd_path: Path) -> InputReader_OpenFAST:
    reader = InputReader_OpenFAST()
    reader.fst_vt["SubDyn"] = {}
    reader.fst_vt["outlist"] = copy.deepcopy(FstOutput)
    reader.read_SubDyn(str(sd_path))
    return reader


def _write_sd(fst_vt: dict, out_path: Path) -> Path:
    writer = InputWriter_OpenFAST()
    writer.fst_vt = fst_vt
    writer.FAST_runDirectory = str(out_path.parent)
    writer.FAST_namingOut = out_path.stem
    writer.write_SubDyn()
    return out_path.parent / f"{out_path.stem}_SubDyn.dat"


def test_subdyn_buckling_registry_channels_present():
    for ch in ("BucklU1", "BucklMem1", "BucklShr1"):
        assert ch in FstOutput["SubDyn"]


def test_subdyn_legacy_deck_round_trip(tmp_path: Path):
    src = tmp_path / "legacy.dat"
    src.write_text(MINIMAL_SD_BODY.format(buckl_lines="", outlist_lines='"ReactFZss"\n'))

    r1 = _new_reader(src)
    assert "BucklMod" not in r1.fst_vt["SubDyn"]
    assert "OutBucklModes" not in r1.fst_vt["SubDyn"]

    dst = _write_sd(r1.fst_vt, tmp_path / "legacy_out.fst")
    text = dst.read_text()
    assert "BucklMod" not in text
    assert "OutBucklModes" not in text

    r2 = _new_reader(dst)
    assert "BucklMod" not in r2.fst_vt["SubDyn"]
    assert "OutBucklModes" not in r2.fst_vt["SubDyn"]
    assert r2.fst_vt["SubDyn"]["OutCOSM"] is False
    assert r2.fst_vt["SubDyn"]["OutAll"] is False
    assert r2.fst_vt["SubDyn"]["OutSwtch"] == 1


def test_subdyn_buckling_deck_round_trip(tmp_path: Path):
    buckl_lines = (
        "1              BucklMod        - Global buckling check\n"
        "1              OutBucklModes   - Output worst-case buckling mode shape\n"
    )
    outlist_lines = '"BucklU1"\n"BucklMem1"\n"BucklShr1"\n'
    src = tmp_path / "buckl.dat"
    src.write_text(MINIMAL_SD_BODY.format(buckl_lines=buckl_lines, outlist_lines=outlist_lines))

    r1 = _new_reader(src)
    assert r1.fst_vt["SubDyn"]["BucklMod"] == 1
    assert r1.fst_vt["SubDyn"]["OutBucklModes"] == 1
    assert r1.fst_vt["outlist"]["SubDyn"]["BucklU1"] is True
    assert r1.fst_vt["outlist"]["SubDyn"]["BucklMem1"] is True
    assert r1.fst_vt["outlist"]["SubDyn"]["BucklShr1"] is True

    dst = _write_sd(r1.fst_vt, tmp_path / "buckl_out.fst")
    lines = dst.read_text().splitlines()
    idx_fem = next(i for i, l in enumerate(lines) if "OutFEMModes" in l)
    idx_bmod = next(i for i, l in enumerate(lines) if "BucklMod" in l)
    idx_obm = next(i for i, l in enumerate(lines) if "OutBucklModes" in l)
    idx_cosm = next(i for i, l in enumerate(lines) if "OutCOSM" in l)
    assert idx_fem < idx_bmod < idx_obm < idx_cosm

    r2 = _new_reader(dst)
    assert r2.fst_vt["SubDyn"]["BucklMod"] == 1
    assert r2.fst_vt["SubDyn"]["OutBucklModes"] == 1
    assert r2.fst_vt["outlist"]["SubDyn"]["BucklU1"] is True
    assert r2.fst_vt["outlist"]["SubDyn"]["BucklMem1"] is True
    assert r2.fst_vt["outlist"]["SubDyn"]["BucklShr1"] is True


def test_subdyn_reused_reader_pops_stale_buckling_keys(tmp_path: Path):
    buckl_lines = (
        "1              BucklMod        - Global buckling check\n"
        "1              OutBucklModes   - Output worst-case buckling mode shape\n"
    )
    buckl_file = tmp_path / "buckl.dat"
    buckl_file.write_text(MINIMAL_SD_BODY.format(buckl_lines=buckl_lines, outlist_lines='"BucklU1"\n'))
    legacy_file = tmp_path / "legacy.dat"
    legacy_file.write_text(MINIMAL_SD_BODY.format(buckl_lines="", outlist_lines='"ReactFZss"\n'))

    reader = _new_reader(buckl_file)
    assert reader.fst_vt["SubDyn"]["BucklMod"] == 1
    assert reader.fst_vt["SubDyn"]["OutBucklModes"] == 1

    reader.read_SubDyn(str(legacy_file))
    assert "BucklMod" not in reader.fst_vt["SubDyn"]
    assert "OutBucklModes" not in reader.fst_vt["SubDyn"]
