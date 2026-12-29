#*********************************************************************************************************************************
# LICENSING
# Copyright (C) 2024-2025  National Renewable Energy Laboratory
# Copyright (C) 2025-2026  National Laboratory of the Rockies
#
#    This file is part of openfast_io.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#*********************************************************************************************************************************

from openfast_io.parsing import bool_read, float_read, quoted_read, read_array
from openfast_io.io.outlist import get_outlist, read_outlist
import os


def read_ElastoDyn(fst_vt, ed_file, *, FAST_directory):
    # ElastoDyn v1.03 Input File
    # Currently no differences between FASTv8.16 and OpenFAST.

    f = open(ed_file)

    f.readline()
    f.readline()

    # Simulation Control (ed_sim_ctrl)
    f.readline()
    fst_vt['ElastoDyn']['Echo'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['Method']  = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['DT'] = float_read(f.readline().split()[0])

    # Degrees of Freedom (dof)
    f.readline()
    fst_vt['ElastoDyn']['FlapDOF1'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['FlapDOF2'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['EdgeDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PitchDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['DrTrDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['GenDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['YawDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TwFADOF1'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TwFADOF2'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TwSSDOF1'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TwSSDOF2'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmSgDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmSwDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmHvDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmPDOF'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmYDOF'] = bool_read(f.readline().split()[0])

    # Initial Conditions (init_conds)
    f.readline()
    fst_vt['ElastoDyn']['OoPDefl']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['IPDefl']     = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPitch1']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPitch2']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPitch3']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetDefl']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['Azimuth']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['RotSpeed']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacYaw']     = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TTDspFA']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TTDspSS']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmSurge']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmSway']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmHeave']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRoll']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmPitch']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmYaw']    = float_read(f.readline().split()[0])


    # Turbine Configuration (turb_config)
    f.readline()
    fst_vt['ElastoDyn']['NumBl']      = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['TipRad']     = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['HubRad']     = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PreCone(1)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PreCone(2)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PreCone(3)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['HubCM']      = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['UndSling']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['Delta3']     = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['AzimB1Up']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['OverHang']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['ShftGagL']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['ShftTilt']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacCMxn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacCMyn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacCMzn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NcIMUxn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NcIMUyn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NcIMUzn']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['Twr2Shft']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TowerHt']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TowerBsHt']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmCMxt']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmCMyt']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmCMzt']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRefxt']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRefyt']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRefzt']  = float_read(f.readline().split()[0])

    # Mass and Inertia (mass_inertia)
    f.readline()
    fst_vt['ElastoDyn']['TipMass(1)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TipMass(2)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TipMass(3)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PBrIner(1)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PBrIner(2)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PBrIner(3)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPIner(1)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPIner(2)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BlPIner(3)']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['HubMass']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['HubIner']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['HubIner_Teeter']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['GenIner']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacMass']    = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['NacYIner']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['YawBrMass']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmMass']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmRIner']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmPIner']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmYIner']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmXYIner']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmYZIner']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['PtfmXZIner']  = float_read(f.readline().split()[0])

    # ElastoDyn Blade (blade_struc)
    f.readline()
    fst_vt['ElastoDyn']['BldNodes'] = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['BldFile1'] = quoted_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BldFile2'] = quoted_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['BldFile3'] = quoted_read(f.readline().split()[0])

    # Rotor-Teeter (rotor_teeter)
    f.readline()
    fst_vt['ElastoDyn']['TeetMod']  = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetDmpP'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetDmp']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetCDmp'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetSStP'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetHStP'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetSSSp'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TeetHSSp'] = float_read(f.readline().split()[0])

    # Yaw friction
    f.readline()
    fst_vt['ElastoDyn']['YawFrctMod'] = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_CSmax'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_FCSmax'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_MCSmax'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_CD'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_FCD'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['M_MCD'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['sig_v'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['sig_v2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['OmgCut'] = float_read(f.readline().split()[0])

    # Drivetrain (drivetrain)
    f.readline()
    fst_vt['ElastoDyn']['GBoxEff']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['GBRatio']  = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['DTTorSpr'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['DTTorDmp'] = float_read(f.readline().split()[0])

    # Furling (furling)
    f.readline()
    fst_vt['ElastoDyn']['Furling'] = bool_read(f.readline().split()[0])
    fastdir = '' if FAST_directory is None else FAST_directory
    fst_vt['ElastoDyn']['FurlFile'] = os.path.join(fastdir, quoted_read(f.readline().split()[0])) # TODO: add furl file data to fst_vt, pointing to absolute path for now

    # Tower (tower)
    f.readline()
    fst_vt['ElastoDyn']['TwrNodes'] = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['TwrFile'] = quoted_read(f.readline().split()[0])

    # ED Output Parameters (ed_out_params)
    f.readline()
    fst_vt['ElastoDyn']['SumPrint'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['OutFile']  = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['TabDelim'] = bool_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['TStart']   = float_read(f.readline().split()[0])
    fst_vt['ElastoDyn']['DecFact']  = int(f.readline().split()[0])
    fst_vt['ElastoDyn']['NTwGages'] = int(f.readline().split()[0])
    if fst_vt['ElastoDyn']['NTwGages'] != 0: #loop over elements if there are gauges to be added, otherwise assign directly
        fst_vt['ElastoDyn']['TwrGagNd'] = read_array(f,fst_vt['ElastoDyn']['NTwGages'], array_type=int)
    else:
        fst_vt['ElastoDyn']['TwrGagNd'] = 0
        f.readline()
    fst_vt['ElastoDyn']['NBlGages'] = int(f.readline().split()[0])
    if fst_vt['ElastoDyn']['NBlGages'] != 0:
        fst_vt['ElastoDyn']['BldGagNd'] = read_array(f,fst_vt['ElastoDyn']['NBlGages'], array_type=int)
    else:
        fst_vt['ElastoDyn']['BldGagNd'] = 0
        
        
    f.readline()
    read_outlist(fst_vt, f,'ElastoDyn')

    # ElastoDyn optional outlist
    try:
        f.readline()
        fst_vt['ElastoDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
        fst_vt['ElastoDyn']['BldNd_BlOutNd']    = f.readline().split()[0]

        f.readline()
        read_outlist(fst_vt, f,'ElastoDyn')
    except:
        # The optinal outlist does not exist.
        None

    f.close()


def write_ElastoDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    fst_vt['Fst']['EDFile'] = FAST_namingOut + '_ElastoDyn.dat'
    ed_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['EDFile'])
    f = open(ed_file, 'w')

    f.write('------- ELASTODYN INPUT FILE -------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')

    # ElastoDyn Simulation Control (ed_sim_ctrl)
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Echo'], 'Echo', '- Echo input data to "<RootName>.ech" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Method'], 'Method', '- Integration method: {1: RK4, 2: AB4, or 3: ABM4} (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['DT'], 'DT', '- Integration time step (s)\n'))
    f.write('---------------------- DEGREES OF FREEDOM --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['FlapDOF1'], 'FlapDOF1', '- First flapwise blade mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['FlapDOF2'], 'FlapDOF2', '- Second flapwise blade mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['EdgeDOF'], 'EdgeDOF', '- First edgewise blade mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PitchDOF'], 'PitchDOF', '- Blade pitch DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetDOF'], 'TeetDOF', '- Rotor-teeter DOF (flag) [unused for 3 blades]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['DrTrDOF'], 'DrTrDOF', '- Drivetrain rotational-flexibility DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['GenDOF'], 'GenDOF', '- Generator DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['YawDOF'], 'YawDOF', '- Yaw DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TwFADOF1'], 'TwFADOF1', '- First fore-aft tower bending-mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TwFADOF2'], 'TwFADOF2', '- Second fore-aft tower bending-mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TwSSDOF1'], 'TwSSDOF1', '- First side-to-side tower bending-mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TwSSDOF2'], 'TwSSDOF2', '- Second side-to-side tower bending-mode DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmSgDOF'], 'PtfmSgDOF', '- Platform horizontal surge translation DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmSwDOF'], 'PtfmSwDOF', '- Platform horizontal sway translation DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmHvDOF'], 'PtfmHvDOF', '- Platform vertical heave translation DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRDOF'], 'PtfmRDOF', '- Platform roll tilt rotation DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmPDOF'], 'PtfmPDOF', '- Platform pitch tilt rotation DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmYDOF'], 'PtfmYDOF', '- Platform yaw rotation DOF (flag)\n'))
    f.write('---------------------- INITIAL CONDITIONS --------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['OoPDefl'], 'OoPDefl', '- Initial out-of-plane blade-tip displacement (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['IPDefl'], 'IPDefl', '- Initial in-plane blade-tip deflection (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPitch1'], 'BlPitch(1)', '- Blade 1 initial pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPitch2'], 'BlPitch(2)', '- Blade 2 initial pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPitch3'], 'BlPitch(3)', '- Blade 3 initial pitch (degrees) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetDefl'], 'TeetDefl', '- Initial or fixed teeter angle (degrees) [unused for 3 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Azimuth'], 'Azimuth', '- Initial azimuth angle for blade 1 (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['RotSpeed'], 'RotSpeed', '- Initial or fixed rotor speed (rpm)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacYaw'], 'NacYaw', '- Initial or fixed nacelle-yaw angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TTDspFA'], 'TTDspFA', '- Initial fore-aft tower-top displacement (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TTDspSS'], 'TTDspSS', '- Initial side-to-side tower-top displacement (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmSurge'], 'PtfmSurge', '- Initial or fixed horizontal surge translational displacement of platform (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmSway'], 'PtfmSway', '- Initial or fixed horizontal sway translational displacement of platform (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmHeave'], 'PtfmHeave', '- Initial or fixed vertical heave translational displacement of platform (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRoll'], 'PtfmRoll', '- Initial or fixed roll tilt rotational displacement of platform (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmPitch'], 'PtfmPitch', '- Initial or fixed pitch tilt rotational displacement of platform (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmYaw'], 'PtfmYaw', '- Initial or fixed yaw rotational displacement of platform (degrees)\n'))
    f.write('---------------------- TURBINE CONFIGURATION -----------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NumBl'], 'NumBl', '- Number of blades (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TipRad'], 'TipRad', '- The distance from the rotor apex to the blade tip (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['HubRad'], 'HubRad', '- The distance from the rotor apex to the blade root (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PreCone(1)'], 'PreCone(1)', '- Blade 1 cone angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PreCone(2)'], 'PreCone(2)', '- Blade 2 cone angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PreCone(3)'], 'PreCone(3)', '- Blade 3 cone angle (degrees) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['HubCM'], 'HubCM', '- Distance from rotor apex to hub mass [positive downwind] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['UndSling'], 'UndSling', '- Undersling length [distance from teeter pin to the rotor apex] (meters) [unused for 3 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Delta3'], 'Delta3', '- Delta-3 angle for teetering rotors (degrees) [unused for 3 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['AzimB1Up'], 'AzimB1Up', '- Azimuth value to use for I/O when blade 1 points up (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['OverHang'], 'OverHang', '- Distance from yaw axis to rotor apex [3 blades] or teeter pin [2 blades] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['ShftGagL'], 'ShftGagL', '- Distance from rotor apex [3 blades] or teeter pin [2 blades] to shaft strain gages [positive for upwind rotors] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['ShftTilt'], 'ShftTilt', '- Rotor shaft tilt angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacCMxn'], 'NacCMxn', '- Downwind distance from the tower-top to the nacelle CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacCMyn'], 'NacCMyn', '- Lateral  distance from the tower-top to the nacelle CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacCMzn'], 'NacCMzn', '- Vertical distance from the tower-top to the nacelle CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NcIMUxn'], 'NcIMUxn', '- Downwind distance from the tower-top to the nacelle IMU (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NcIMUyn'], 'NcIMUyn', '- Lateral  distance from the tower-top to the nacelle IMU (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NcIMUzn'], 'NcIMUzn', '- Vertical distance from the tower-top to the nacelle IMU (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Twr2Shft'], 'Twr2Shft', '- Vertical distance from the tower-top to the rotor shaft (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TowerHt'], 'TowerHt', '- Height of tower relative to ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TowerBsHt'], 'TowerBsHt', '- Height of tower base relative to ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmCMxt'], 'PtfmCMxt', '- Downwind distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmCMyt'], 'PtfmCMyt', '- Lateral distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmCMzt'], 'PtfmCMzt', '- Vertical distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform CM (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRefxt'], 'PtfmRefxt', '- Downwind distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRefyt'], 'PtfmRefyt', '- Lateral distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRefzt'], 'PtfmRefzt', '- Vertical distance from the ground level [onshore], MSL [offshore wind or floating MHK], or seabed [fixed MHK] to the platform reference point (meters)\n'))
    f.write('---------------------- MASS AND INERTIA ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TipMass(1)'], 'TipMass(1)', '- Tip-brake mass, blade 1 (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TipMass(2)'], 'TipMass(2)', '- Tip-brake mass, blade 2 (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TipMass(3)'], 'TipMass(3)', '- Tip-brake mass, blade 3 (kg) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PBrIner(1)'], 'PBrIner(1)', '- Pitch bearing inertia, blade 1 (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PBrIner(2)'], 'PBrIner(2)', '- Pitch bearing inertia, blade 2 (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PBrIner(3)'], 'PBrIner(3)', '- Pitch bearing inertia, blade 3 (kg m^2) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPIner(1)'], 'BlPIner(1)', '- Blade pitch inertia, blade 1 (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPIner(2)'], 'BlPIner(2)', '- Blade pitch inertia, blade 2 (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BlPIner(3)'], 'BlPIner(3)', '- Blade pitch inertia, blade 3 (kg m^2) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['HubMass'], 'HubMass', '- Hub mass (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['HubIner'], 'HubIner', 'Hub inertia about rotor axis (2 or 3-blades) (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['HubIner_Teeter'], 'HubIner_Teeter', 'Hub inertia about teeter axis (2-blades) (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['GenIner'], 'GenIner', '- Generator inertia about HSS (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacMass'], 'NacMass', '- Nacelle mass (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NacYIner'], 'NacYIner', '- Nacelle inertia about yaw axis (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['YawBrMass'], 'YawBrMass', '- Yaw bearing mass (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmMass'], 'PtfmMass', '- Platform mass (kg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmRIner'], 'PtfmRIner', '- Platform inertia for roll tilt rotation about the platform CM (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmPIner'], 'PtfmPIner', '- Platform inertia for pitch tilt rotation about the platform CM (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmYIner'], 'PtfmYIner', '- Platform inertia for yaw rotation about the platform CM (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmXYIner'], 'PtfmXYIner', '- Platform xy moment of inertia about the platform CM (=-int(xydm)) (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmYZIner'], 'PtfmYZIner', '- Platform yz moment of inertia about the platform CM (=-int(yzdm)) (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['PtfmXZIner'], 'PtfmXZIner', '- Platform xz moment of inertia about the platform CM (=-int(xzdm)) (kg m^2)\n'))
    f.write('---------------------- BLADE ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BldNodes'], 'BldNodes', '- Number of blade nodes (per blade) used for analysis (-)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['BldFile1']+'"', 'BldFile(1)', '- Name of file containing properties for blade 1 (quoted string)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['BldFile2']+'"', 'BldFile(2)', '- Name of file containing properties for blade 2 (quoted string)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['BldFile3']+'"', 'BldFile(3)', '- Name of file containing properties for blade 3 (quoted string) [unused for 2 blades]\n'))
    f.write('---------------------- ROTOR-TEETER --------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetMod'], 'TeetMod', '- Rotor-teeter spring/damper model {0: none, 1: standard, 2: user-defined from routine UserTeet} (switch) [unused for 3 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetDmpP'], 'TeetDmpP', '- Rotor-teeter damper position (degrees) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetDmp'], 'TeetDmp', '- Rotor-teeter damping constant (N-m/(rad/s)) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetCDmp'], 'TeetCDmp', '- Rotor-teeter rate-independent Coulomb-damping moment (N-m) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetSStP'], 'TeetSStP', '- Rotor-teeter soft-stop position (degrees) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetHStP'], 'TeetHStP', '- Rotor-teeter hard-stop position (degrees) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetSSSp'], 'TeetSSSp', '- Rotor-teeter soft-stop linear-spring constant (N-m/rad) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TeetHSSp'], 'TeetHSSp', '- Rotor-teeter hard-stop linear-spring constant (N-m/rad) [used only for 2 blades and when TeetMod=1]\n'))
    f.write('---------------------- YAW-FRICTION --------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['YawFrctMod'], 'YawFrctMod', '- Yaw-friction model {0: none, 1: friction independent of yaw-bearing force and bending moment, 2: friction with Coulomb terms depending on yaw-bearing force and bending moment, 3: user defined model} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_CSmax'], 'M_CSmax', '- Maximum static Coulomb friction torque (N-m) [M_CSmax when YawFrctMod=1; |Fz|*M_CSmax when YawFrctMod=2 and Fz<0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_FCSmax'], 'M_FCSmax', '- Maximum static Coulomb friction torque proportional to yaw bearing shear force (N-m) [sqrt(Fx^2+Fy^2)*M_FCSmax; only used when YawFrctMod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_MCSmax'], 'M_MCSmax', '- Maximum static Coulomb friction torque proportional to yaw bearing bending moment (N-m) [sqrt(Mx^2+My^2)*M_MCSmax; only used when YawFrctMod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_CD'], 'M_CD', '- Dynamic Coulomb friction moment (N-m) [M_CD when YawFrctMod=1; |Fz|*M_CD when YawFrctMod=2 and Fz<0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_FCD'], 'M_FCD', '- Dynamic Coulomb friction moment proportional to yaw bearing shear force (N-m) [sqrt(Fx^2+Fy^2)*M_FCD; only used when YawFrctMod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['M_MCD'], 'M_MCD', '- Dynamic Coulomb friction moment proportional to yaw bearing bending moment (N-m) [sqrt(Mx^2+My^2)*M_MCD; only used when YawFrctMod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['sig_v'], 'sig_v', '- Linear viscous friction coefficient (N-m/(rad/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['sig_v2'], 'sig_v2', '- Quadratic viscous friction coefficient (N-m/(rad/s)^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['OmgCut'], 'OmgCut', '- Yaw angular velocity cutoff below which viscous friction is linearized (rad/s)\n'))
    f.write('---------------------- DRIVETRAIN ----------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['GBoxEff'], 'GBoxEff', '- Gearbox efficiency (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['GBRatio'], 'GBRatio', '- Gearbox ratio (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['DTTorSpr'], 'DTTorSpr', '- Drivetrain torsional spring (N-m/rad)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['DTTorDmp'], 'DTTorDmp', '- Drivetrain torsional damper (N-m/(rad/s))\n'))
    f.write('---------------------- FURLING -------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['Furling'], 'Furling', '- Read in additional model properties for furling turbine (flag) [must currently be FALSE)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['FurlFile']+'"', 'FurlFile', '- Name of file containing furling properties (quoted string) [unused when Furling=False]\n'))
    f.write('---------------------- TOWER ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TwrNodes'], 'TwrNodes', '- Number of tower nodes used for analysis (-)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['TwrFile']+'"', 'TwrFile', '- Name of file containing tower properties (quoted string)\n'))
    f.write('---------------------- OUTPUT --------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['SumPrint'], 'SumPrint', '- Print summary data to "<RootName>.sum" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['OutFile'], 'OutFile', '- Switch to determine where output will be placed: {1: in module output file only; 2: in glue code output file only; 3: both} (currently unused)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TabDelim'], 'TabDelim', '- Use tab delimiters in text tabular output file? (flag) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ElastoDyn']['OutFmt']+'"', 'OutFmt', '- Format used for text tabular output (except time).  Resulting field should be 10 characters. (quoted string) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['TStart'], 'TStart', '- Time to begin tabular output (s) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['DecFact'], 'DecFact', '- Decimation factor for tabular output {1: output every time step} (-) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NTwGages'], 'NTwGages', '- Number of tower nodes that have strain gages for output [0 to 9] (-)\n'))  
    if fst_vt['ElastoDyn']['TwrGagNd'] != 0:
        f.write('{:<22} {:<11} {:}'.format(', '.join(['%d'%int(i) for i in fst_vt['ElastoDyn']['TwrGagNd']]), 'TwrGagNd', '- List of tower nodes that have strain gages [1 to TwrNodes] (-) [unused if NTwGages=0]\n'))
    else:
        f.write('{:<22} {:<11} {:}'.format('', 'TwrGagNd', '- List of tower nodes that have strain gages [1 to TwrNodes] (-) [unused if NTwGages=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['NBlGages'], 'NBlGages', '- Number of blade nodes that have strain gages for output [0 to 9] (-)\n'))
    if fst_vt['ElastoDyn']['BldGagNd'] != 0:
        f.write('{:<22} {:<11} {:}'.format(', '.join(['%d'%int(i) for i in fst_vt['ElastoDyn']['BldGagNd']]), 'BldGagNd', '- List of blade nodes that have strain gages [1 to BldNodes] (-) [unused if NBlGages=0]\n'))
    else:
        f.write('{:<22} {:<11} {:}'.format('', 'BldGagNd', '- List of blade nodes that have strain gages [1 to BldNodes] (-) [unused if NBlGages=0]\n'))
    f.write('                   OutList             - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')

    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['ElastoDyn'])
        
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
        
    f.write('END of OutList section (the word "END" must appear in the first 3 columns of the last OutList line)\n')
                
    # Optional nodal output section
    if 'BldNd_BladesOut' in fst_vt['ElastoDyn']:
        f.write('====== Outputs for all blade stations (same ending as above for Spn1.... =========================== [optional section]\n')
        f.write('{:<22d} {:<11} {:}'.format(fst_vt['ElastoDyn']['BldNd_BladesOut'], 'BldNd_BladesOut', '- Number of blades to output all node information at.  Up to number of blades on turbine. (-)\n'))
        f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ElastoDyn']['BldNd_BlOutNd'], 'BldNd_BlOutNd', '- Future feature will allow selecting a portion of the nodes to output.  Not implemented yet. (-)\n'))
        f.write('                   OutList     - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx, ElastoDyn_Nodes tab for a listing of available output channels, (-)\n')
            
        opt_outlist = get_outlist(fst_vt, fst_vt['outlist'], ['ElastoDyn_Nodes'])      
        for opt_channel_list in opt_outlist:
            for i in range(len(opt_channel_list)):
                f.write('"' + opt_channel_list[i] + '"\n')
        f.write('END (the word "END" must appear in the first 3 columns of this last OutList line in the optional nodal output section)\n')
        
    f.write('---------------------------------------------------------------------------------------\n')
    f.flush()
    os.fsync(f)
    f.close()


def read_ElastoDynBlade(fst_vt, blade_file, BladeNumber=0):
    # ElastoDyn v1.00 Blade Input File
    # Currently no differences between FASTv8.16 and OpenFAST.

    f = open(blade_file)
    # print blade_file
    f.readline()
    f.readline()
    f.readline()
        
    # Blade Parameters
    fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt'] = int(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['BldFlDmp1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['BldFlDmp2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['BldEdDmp1'] = float_read(f.readline().split()[0])
        
    # Blade Adjustment Factors
    f.readline()
    fst_vt['ElastoDynBlade'][BladeNumber]['FlStTunr1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['FlStTunr2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['AdjBlMs'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['AdjFlSt'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynBlade'][BladeNumber]['AdjEdSt'] = float_read(f.readline().split()[0])
        
    # Distributed Blade Properties
    f.readline()
    f.readline()
    f.readline()
    fst_vt['ElastoDynBlade'][BladeNumber]['BlFract'] = [None] * fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
    fst_vt['ElastoDynBlade'][BladeNumber]['StrcTwst'] = [None] * fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
    fst_vt['ElastoDynBlade'][BladeNumber]['BMassDen'] = [None] * fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
    fst_vt['ElastoDynBlade'][BladeNumber]['FlpStff'] = [None] * fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
    fst_vt['ElastoDynBlade'][BladeNumber]['EdgStff'] = [None] * fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']

    for i in range(fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']):
        data = f.readline().split()          
        fst_vt['ElastoDynBlade'][BladeNumber]['BlFract'][i]  = float_read(data[0])
        fst_vt['ElastoDynBlade'][BladeNumber]['StrcTwst'][i]  = float_read(data[1])
        fst_vt['ElastoDynBlade'][BladeNumber]['BMassDen'][i]  = float_read(data[2])
        fst_vt['ElastoDynBlade'][BladeNumber]['FlpStff'][i]  = float_read(data[3])
        fst_vt['ElastoDynBlade'][BladeNumber]['EdgStff'][i]  = float_read(data[4])

    f.readline()
    fst_vt['ElastoDynBlade'][BladeNumber]['BldFl1Sh'] = [None] * 5
    fst_vt['ElastoDynBlade'][BladeNumber]['BldFl2Sh'] = [None] * 5        
    fst_vt['ElastoDynBlade'][BladeNumber]['BldEdgSh'] = [None] * 5
    for i in range(5):
        fst_vt['ElastoDynBlade'][BladeNumber]['BldFl1Sh'][i]  = float_read(f.readline().split()[0])
    for i in range(5):
        fst_vt['ElastoDynBlade'][BladeNumber]['BldFl2Sh'][i]  = float_read(f.readline().split()[0])            
    for i in range(5):
        fst_vt['ElastoDynBlade'][BladeNumber]['BldEdgSh'][i]  = float_read(f.readline().split()[0])        

    f.close()


def write_ElastoDynBlade(fst_vt, bldInd=None, *, FAST_runDirectory):

    if bldInd is None:
        EDbld_dict = fst_vt['ElastoDynBlade']
        blade_file = os.path.join(FAST_runDirectory,fst_vt['ElastoDyn']['BldFile1'])
    else:
        EDbld_dict = fst_vt['ElastoDynBlade'][bldInd]
        blade_file = os.path.join(FAST_runDirectory,fst_vt['ElastoDyn']['BldFile'+ str(bldInd+1)])

    f = open(blade_file, 'w')

    f.write('------- ELASTODYN INDIVIDUAL BLADE INPUT FILE --------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------- BLADE PARAMETERS ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['NBlInpSt'], 'NBlInpSt', '- Number of blade input stations (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFlDmp1'], 'BldFlDmp(1)', '- Blade flap mode #1 structural damping in percent of critical (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFlDmp2'], 'BldFlDmp(2)', '- Blade flap mode #2 structural damping in percent of critical (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdDmp1'], 'BldEdDmp(1)', '- Blade edge mode #1 structural damping in percent of critical (%)\n'))
    f.write('---------------------- BLADE ADJUSTMENT FACTORS --------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['FlStTunr1'], 'FlStTunr(1)', '- Blade flapwise modal stiffness tuner, 1st mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['FlStTunr2'], 'FlStTunr(2)', '- Blade flapwise modal stiffness tuner, 2nd mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['AdjBlMs'], 'AdjBlMs', '- Factor to adjust blade mass density (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['AdjFlSt'], 'AdjFlSt', '- Factor to adjust blade flap stiffness (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['AdjEdSt'], 'AdjEdSt', '- Factor to adjust blade edge stiffness (-)\n'))
    f.write('---------------------- DISTRIBUTED BLADE PROPERTIES ----------------------------\n')
    f.write('    BlFract      StrcTwst       BMassDen        FlpStff        EdgStff\n')
    f.write('      (-)         (deg)          (kg/m)         (Nm^2)         (Nm^2)\n')
    BlFract   = EDbld_dict['BlFract']
    StrcTwst  = EDbld_dict['StrcTwst']
    BMassDen  = EDbld_dict['BMassDen']
    FlpStff   = EDbld_dict['FlpStff']
    EdgStff   = EDbld_dict['EdgStff']
    for BlFracti, StrcTwsti, BMassDeni, FlpStffi, EdgStffi in zip(BlFract, StrcTwst, BMassDen, FlpStff, EdgStff):
        f.write('{: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e}\n'.format(BlFracti, StrcTwsti, BMassDeni, FlpStffi, EdgStffi))
    f.write('---------------------- BLADE MODE SHAPES ---------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl1Sh'][0], 'BldFl1Sh(2)', '- Flap mode 1, coeff of x^2\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl1Sh'][1], 'BldFl1Sh(3)', '-            , coeff of x^3\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl1Sh'][2], 'BldFl1Sh(4)', '-            , coeff of x^4\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl1Sh'][3], 'BldFl1Sh(5)', '-            , coeff of x^5\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl1Sh'][4], 'BldFl1Sh(6)', '-            , coeff of x^6\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl2Sh'][0], 'BldFl2Sh(2)', '- Flap mode 2, coeff of x^2\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl2Sh'][1], 'BldFl2Sh(3)', '-            , coeff of x^3\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl2Sh'][2], 'BldFl2Sh(4)', '-            , coeff of x^4\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl2Sh'][3], 'BldFl2Sh(5)', '-            , coeff of x^5\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldFl2Sh'][4], 'BldFl2Sh(6)', '-            , coeff of x^6\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdgSh'][0], 'BldEdgSh(2)', '- Edge mode 1, coeff of x^2\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdgSh'][1], 'BldEdgSh(3)', '-            , coeff of x^3\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdgSh'][2], 'BldEdgSh(4)', '-            , coeff of x^4\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdgSh'][3], 'BldEdgSh(5)', '-            , coeff of x^5\n'))
    f.write('{:<22} {:<11} {:}'.format(EDbld_dict['BldEdgSh'][4], 'BldEdgSh(6)', '-            , coeff of x^6\n'))      
         
    f.flush()
    os.fsync(f)
    f.close()


def read_ElastoDynTower(fst_vt, tower_file):
    # ElastoDyn v1.00 Tower Input Files
    # Currently no differences between FASTv8.16 and OpenFAST.
        
    f = open(tower_file)

    f.readline()
    f.readline()

    # General Tower Parameters
    f.readline()
    fst_vt['ElastoDynTower']['NTwInpSt'] = int(f.readline().split()[0])
    fst_vt['ElastoDynTower']['TwrFADmp1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['TwrFADmp2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['TwrSSDmp1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['TwrSSDmp2'] = float_read(f.readline().split()[0])
    
    # Tower Adjustment Factors
    f.readline()
    fst_vt['ElastoDynTower']['FAStTunr1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['FAStTunr2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['SSStTunr1'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['SSStTunr2'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['AdjTwMa'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['AdjFASt'] = float_read(f.readline().split()[0])
    fst_vt['ElastoDynTower']['AdjSSSt'] = float_read(f.readline().split()[0])
     
    # Distributed Tower Properties   
    f.readline()
    f.readline()
    f.readline()
    fst_vt['ElastoDynTower']['HtFract'] = [None] * fst_vt['ElastoDynTower']['NTwInpSt']
    fst_vt['ElastoDynTower']['TMassDen'] = [None] * fst_vt['ElastoDynTower']['NTwInpSt']
    fst_vt['ElastoDynTower']['TwFAStif'] = [None] * fst_vt['ElastoDynTower']['NTwInpSt']
    fst_vt['ElastoDynTower']['TwSSStif'] = [None] * fst_vt['ElastoDynTower']['NTwInpSt']

    for i in range(fst_vt['ElastoDynTower']['NTwInpSt']):
        data = f.readline().split()
        fst_vt['ElastoDynTower']['HtFract'][i]  = float_read(data[0])
        fst_vt['ElastoDynTower']['TMassDen'][i]  = float_read(data[1])
        fst_vt['ElastoDynTower']['TwFAStif'][i]  = float_read(data[2])
        fst_vt['ElastoDynTower']['TwSSStif'][i]  = float_read(data[3])       
        
    # Tower Mode Shapes
    f.readline()
    fst_vt['ElastoDynTower']['TwFAM1Sh'] = [None] * 5
    fst_vt['ElastoDynTower']['TwFAM2Sh'] = [None] * 5
    for i in range(5):
        fst_vt['ElastoDynTower']['TwFAM1Sh'][i]  = float_read(f.readline().split()[0])
    for i in range(5):
        fst_vt['ElastoDynTower']['TwFAM2Sh'][i]  = float_read(f.readline().split()[0])        
    f.readline()
    fst_vt['ElastoDynTower']['TwSSM1Sh'] = [None] * 5
    fst_vt['ElastoDynTower']['TwSSM2Sh'] = [None] * 5          
    for i in range(5):
        fst_vt['ElastoDynTower']['TwSSM1Sh'][i]  = float_read(f.readline().split()[0])
    for i in range(5):
        fst_vt['ElastoDynTower']['TwSSM2Sh'][i]  = float_read(f.readline().split()[0]) 

    f.close()


def write_ElastoDynTower(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    fst_vt['ElastoDyn']['TwrFile'] = FAST_namingOut + '_ElastoDyn_tower.dat'
    tower_file = os.path.join(FAST_runDirectory,fst_vt['ElastoDyn']['TwrFile'])
    f = open(tower_file, 'w')

    f.write('------- ELASTODYN TOWER INPUT FILE -------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------- TOWER PARAMETERS ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['NTwInpSt'],  'NTwInpSt', '- Number of input stations to specify tower geometry\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwrFADmp1'], 'TwrFADmp(1)', '- Tower 1st fore-aft mode structural damping ratio (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwrFADmp2'], 'TwrFADmp(2)', '- Tower 2nd fore-aft mode structural damping ratio (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwrSSDmp1'], 'TwrSSDmp(1)', '- Tower 1st side-to-side mode structural damping ratio (%)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwrSSDmp2'], 'TwrSSDmp(2)', '- Tower 2nd side-to-side mode structural damping ratio (%)\n'))
    f.write('---------------------- TOWER ADJUSTMUNT FACTORS --------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['FAStTunr1'], 'FAStTunr(1)', '- Tower fore-aft modal stiffness tuner, 1st mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['FAStTunr2'], 'FAStTunr(2)', '- Tower fore-aft modal stiffness tuner, 2nd mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['SSStTunr1'], 'SSStTunr(1)', '- Tower side-to-side stiffness tuner, 1st mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['SSStTunr2'], 'SSStTunr(2)', '- Tower side-to-side stiffness tuner, 2nd mode (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['AdjTwMa'], 'AdjTwMa', '- Factor to adjust tower mass density (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['AdjFASt'], 'AdjFASt', '- Factor to adjust tower fore-aft stiffness (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['AdjSSSt'], 'AdjSSSt', '- Factor to adjust tower side-to-side stiffness (-)\n'))
    f.write('---------------------- DISTRIBUTED TOWER PROPERTIES ----------------------------\n')
    f.write('  HtFract       TMassDen         TwFAStif       TwSSStif\n')
    f.write('   (-)           (kg/m)           (Nm^2)         (Nm^2)\n')
    HtFract   = fst_vt['ElastoDynTower']['HtFract']
    TMassDen  = fst_vt['ElastoDynTower']['TMassDen']
    TwFAStif  = fst_vt['ElastoDynTower']['TwFAStif']
    TwSSStif  = fst_vt['ElastoDynTower']['TwSSStif']
    for HtFracti, TMassDeni, TwFAStifi, TwSSStifi in zip(HtFract, TMassDen, TwFAStif, TwSSStif):
        f.write('{: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e}\n'.format(HtFracti, TMassDeni, TwFAStifi, TwSSStifi))
    f.write('---------------------- TOWER FORE-AFT MODE SHAPES ------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM1Sh'][0], 'TwFAM1Sh(2)', '- Mode 1, coefficient of x^2 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM1Sh'][1], 'TwFAM1Sh(3)', '-       , coefficient of x^3 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM1Sh'][2], 'TwFAM1Sh(4)', '-       , coefficient of x^4 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM1Sh'][3], 'TwFAM1Sh(5)', '-       , coefficient of x^5 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM1Sh'][4], 'TwFAM1Sh(6)', '-       , coefficient of x^6 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM2Sh'][0], 'TwFAM2Sh(2)', '- Mode 2, coefficient of x^2 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM2Sh'][1], 'TwFAM2Sh(3)', '-       , coefficient of x^3 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM2Sh'][2], 'TwFAM2Sh(4)', '-       , coefficient of x^4 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM2Sh'][3], 'TwFAM2Sh(5)', '-       , coefficient of x^5 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwFAM2Sh'][4], 'TwFAM2Sh(6)', '-       , coefficient of x^6 term\n'))
    f.write('---------------------- TOWER SIDE-TO-SIDE MODE SHAPES --------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM1Sh'][0], 'TwSSM1Sh(2)', '- Mode 1, coefficient of x^2 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM1Sh'][1], 'TwSSM1Sh(3)', '-       , coefficient of x^3 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM1Sh'][2], 'TwSSM1Sh(4)', '-       , coefficient of x^4 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM1Sh'][3], 'TwSSM1Sh(5)', '-       , coefficient of x^5 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM1Sh'][4], 'TwSSM1Sh(6)', '-       , coefficient of x^6 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM2Sh'][0], 'TwSSM2Sh(2)', '- Mode 2, coefficient of x^2 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM2Sh'][1], 'TwSSM2Sh(3)', '-       , coefficient of x^3 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM2Sh'][2], 'TwSSM2Sh(4)', '-       , coefficient of x^4 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM2Sh'][3], 'TwSSM2Sh(5)', '-       , coefficient of x^5 term\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ElastoDynTower']['TwSSM2Sh'][4], 'TwSSM2Sh(6)', '-       , coefficient of x^6 term\n'))
        
    f.flush()
    os.fsync(f)
    f.close()
