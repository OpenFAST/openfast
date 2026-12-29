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

from openfast_io.parsing import bool_read, float_read, int_read
from openfast_io.io.outlist import get_outlist, read_outlist
import os


def read_SimpleElastoDyn(fst_vt, sed_file):
    # Read the Simplified ElastoDyn input file
    f = open(sed_file)

    f.readline()
    f.readline()
    f.readline()
    fst_vt['SimpleElastoDyn']['Echo'] = bool_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['IntMethod'] = int_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['DT'] = float_read(f.readline().split()[0])

    # Degrees of Freedom
    f.readline()
    fst_vt['SimpleElastoDyn']['GenDOF'] = bool_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['YawDOF'] = bool_read(f.readline().split()[0])

    # Initial Conditions
    f.readline()
    fst_vt['SimpleElastoDyn']['Azimuth'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['BlPitch'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['RotSpeed'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['NacYaw'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['PtfmPitch'] = float_read(f.readline().split()[0])

    # Turbine Configuration
    f.readline()
    fst_vt['SimpleElastoDyn']['NumBl'] = int_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['TipRad'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['HubRad'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['PreCone'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['OverHang'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['ShftTilt'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['Twr2Shft'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['TowerHt'] = float_read(f.readline().split()[0])

    # Mass and Inertia
    f.readline()
    fst_vt['SimpleElastoDyn']['RotIner'] = float_read(f.readline().split()[0])
    fst_vt['SimpleElastoDyn']['GenIner'] = float_read(f.readline().split()[0])

    # Drivetrain
    f.readline()
    fst_vt['SimpleElastoDyn']['GBoxRatio'] = float_read(f.readline().split()[0])

    # Output
    f.readline()
    f.readline()

    read_outlist(fst_vt, f,'SimpleElastoDyn')

    f.close()


def write_SimpleElastoDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Write the simple ElastoDyn file

    fst_vt['Fst']['EDFile'] = FAST_namingOut + '_SimpleElastoDyn.dat'
    sed_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['EDFile'])
    f = open(sed_file, 'w')

    f.write('------- SIMPLIFIED ELASTODYN INPUT FILE ----------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['Echo'], 'Echo', '- Echo input data to "<RootName>.ech" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['IntMethod'], 'IntMethod', '- Integration method: {1: RK4, 2: AB4, or 3: ABM4} (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['DT'], 'DT', '- Integration time step (s)\n'))
    f.write('---------------------- DEGREES OF FREEDOM --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['GenDOF'], 'GenDOF', '- Generator DOF (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['YawDOF'], 'YawDOF', '- Yaw degree of freedom -- controlled by controller (flag)\n'))
    f.write('---------------------- INITIAL CONDITIONS --------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['Azimuth'], 'Azimuth', '- Initial azimuth angle for blades (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['BlPitch'], 'BlPitch', '- Blades initial pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['RotSpeed'], 'RotSpeed', '- Initial or fixed rotor speed (rpm)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['NacYaw'], 'NacYaw', '- Initial or fixed nacelle-yaw angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['PtfmPitch'], 'PtfmPitch', '- Fixed pitch tilt rotational displacement of platform (degrees)\n'))
    f.write('---------------------- TURBINE CONFIGURATION -----------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['NumBl'], 'NumBl', '- Number of blades (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['TipRad'], 'TipRad', '- The distance from the rotor apex to the blade tip (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['HubRad'], 'HubRad', '- The distance from the rotor apex to the blade root (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['PreCone'], 'PreCone', '- Blades cone angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['OverHang'], 'OverHang', '- Distance from yaw axis to rotor apex [3 blades] or teeter pin [2 blades] (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['ShftTilt'], 'ShftTilt', '- Rotor shaft tilt angle (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['Twr2Shft'], 'Twr2Shft', '- Vertical distance from the tower-top to the rotor shaft (meters)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['TowerHt'], 'TowerHt', '- Height of tower above ground level [onshore] or MSL [offshore] (meters)\n'))
    f.write('---------------------- MASS AND INERTIA ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['RotIner'], 'RotIner', '- Rot inertia about rotor axis [blades + hub] (kg m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['GenIner'], 'GenIner', '- Generator inertia about HSS (kg m^2)\n'))
    f.write('---------------------- DRIVETRAIN ----------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SimpleElastoDyn']['GBoxRatio'], 'GBoxRatio', '- Gearbox ratio (-)\n'))
    f.write('---------------------- OUTPUT --------------------------------------------------\n')
    f.write('                   OutList     - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')

    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['SimpleElastoDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')

    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
    f.write('---------------------------------------------------------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()
