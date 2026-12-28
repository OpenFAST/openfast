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

from openfast_io.parsing import bool_read, float_read, quoted_read
from openfast_io.io.outlist import get_outlist, read_outlist
import os
import numpy as np


def read_InflowWind(fst_vt, *, FAST_directory):
    # InflowWind v3.01
    # Currently no differences between FASTv8.16 and OpenFAST.
    fastdir = '' if FAST_directory is None else FAST_directory
    inflow_file = os.path.normpath(os.path.join(fastdir, fst_vt['Fst']['InflowFile']))
    f = open(inflow_file)
        
    f.readline()
    f.readline()
    f.readline()

    # Inflow wind header parameters (inflow_wind)
    fst_vt['InflowWind']['Echo']           = bool_read(f.readline().split()[0])
    fst_vt['InflowWind']['WindType']       = int(f.readline().split()[0])
    fst_vt['InflowWind']['PropagationDir'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['VFlowAng']       = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['VelInterpCubic'] = bool_read(f.readline().split()[0])
    fst_vt['InflowWind']['NWindVel']       = int(f.readline().split()[0])
    fst_vt['InflowWind']['WindVxiList']    = [idx.strip() for idx in f.readline().split('WindVxiList')[0].split(',')]
    fst_vt['InflowWind']['WindVyiList']    = [idx.strip() for idx in f.readline().split('WindVyiList')[0].split(',')]
    fst_vt['InflowWind']['WindVziList']    = [idx.strip() for idx in f.readline().split('WindVziList')[0].split(',')]

    # Parameters for Steady Wind Conditions [used only for WindType = 1] (steady_wind_params)
    f.readline()
    fst_vt['InflowWind']['HWindSpeed'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['RefHt'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['PLExp'] = float_read(f.readline().split()[0])

    # Parameters for Uniform wind file   [used only for WindType = 2] (uniform_wind_params)
    f.readline()
    fst_vt['InflowWind']['FileName_Uni'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
    fst_vt['InflowWind']['RefHt_Uni'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['RefLength'] = float_read(f.readline().split()[0])

    # Parameters for Binary TurbSim Full-Field files   [used only for WindType = 3] (turbsim_wind_params)
    f.readline()
    fst_vt['InflowWind']['FileName_BTS'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
    # Parameters for Binary Bladed-style Full-Field files   [used only for WindType = 4] (bladed_wind_params)
    f.readline()
    fst_vt['InflowWind']['FileNameRoot'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
    fst_vt['InflowWind']['TowerFile'] = bool_read(f.readline().split()[0])

    # Parameters for HAWC-format binary files  [Only used with WindType = 5] (hawc_wind_params)
    f.readline()
    fst_vt['InflowWind']['FileName_u'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
    fst_vt['InflowWind']['FileName_v'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
    fst_vt['InflowWind']['FileName_w'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
    fst_vt['InflowWind']['nx']    = int(f.readline().split()[0])
    fst_vt['InflowWind']['ny']    = int(f.readline().split()[0])
    fst_vt['InflowWind']['nz']    = int(f.readline().split()[0])
    fst_vt['InflowWind']['dx']    = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['dy']    = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['dz']    = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['RefHt_Hawc'] = float_read(f.readline().split()[0])

    # Scaling parameters for turbulence (still hawc_wind_params)
    f.readline()
    fst_vt['InflowWind']['ScaleMethod'] = int(f.readline().split()[0])
    fst_vt['InflowWind']['SFx']         = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['SFy']         = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['SFz']         = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['SigmaFx']     = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['SigmaFy']     = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['SigmaFz']     = float_read(f.readline().split()[0])

    # Mean wind profile parameters (added to HAWC-format files) (still hawc_wind_params)
    f.readline()
    fst_vt['InflowWind']['URef']        = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['WindProfile'] = int(f.readline().split()[0])
    fst_vt['InflowWind']['PLExp_Hawc']  = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['Z0']          = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['XOffset']     = float_read(f.readline().split()[0])

    # LIDAR parameters
    f.readline()
    fst_vt['InflowWind']['SensorType'] = int(f.readline().split()[0])
    fst_vt['InflowWind']['NumPulseGate'] = int(f.readline().split()[0])
    fst_vt['InflowWind']['PulseSpacing'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['NumBeam'] = int(f.readline().split()[0])
    fst_vt['InflowWind']['FocalDistanceX'] = [idx.strip() for idx in f.readline().split('FocalDistanceX')[0].split(',')]
    fst_vt['InflowWind']['FocalDistanceY'] = [idx.strip() for idx in f.readline().split('FocalDistanceY')[0].split(',')]
    fst_vt['InflowWind']['FocalDistanceZ'] = [idx.strip() for idx in f.readline().split('FocalDistanceZ')[0].split(',')]
    fst_vt['InflowWind']['RotorApexOffsetPos'] = [idx.strip() for idx in f.readline().split('RotorApexOffsetPos')[0].split(',')]
    fst_vt['InflowWind']['URefLid'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['MeasurementInterval'] = float_read(f.readline().split()[0])
    fst_vt['InflowWind']['LidRadialVel'] = bool_read(f.readline().split()[0])
    fst_vt['InflowWind']['ConsiderHubMotion'] = int(f.readline().split()[0])

    # Inflow Wind Output Parameters (inflow_out_params)
    f.readline()
    fst_vt['InflowWind']['SumPrint'] = bool_read(f.readline().split()[0])
        
    # InflowWind Outlist
    f.readline()
    read_outlist(fst_vt, f,'InflowWind')

    f.close()


def write_InflowWind(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    fst_vt['Fst']['InflowFile'] = FAST_namingOut + '_InflowWind.dat'
    inflow_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['InflowFile'])
    f = open(inflow_file, 'w')

    f.write('------- InflowWind INPUT FILE -------------------------------------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------------------------------------------------------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['InflowWind']['Echo'], 'Echo', '- Echo input data to <RootName>.ech (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['WindType'], 'WindType', '- switch for wind file type (1=steady; 2=uniform; 3=binary TurbSim FF; 4=binary Bladed-style FF; 5=HAWC format; 6=User defined; 7=native Bladed FF)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['PropagationDir'], 'PropagationDir', '- Direction of wind propagation (meteoroligical rotation from aligned with X (positive rotates towards -Y) -- degrees) (not used for native Bladed format WindType=7)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['VFlowAng'], 'VFlowAng', '- Upflow angle (degrees) (not used for native Bladed format WindType=7)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['InflowWind']['VelInterpCubic'], 'VelInterpCubic', '- Use cubic interpolation for velocity in time (false=linear, true=cubic) [Used with WindType=2,3,4,5,7]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['NWindVel'], 'NWindVel', '- Number of points to output the wind velocity    (0 to 9)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['WindVxiList'], dtype=str)), 'WindVxiList', '- List of coordinates in the inertial X direction (m)\n'))        
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['WindVyiList'], dtype=str)), 'WindVyiList', '- List of coordinates in the inertial Y direction (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['WindVziList'], dtype=str)), 'WindVziList', '- List of coordinates in the inertial Z direction (m)\n'))
    f.write('================== Parameters for Steady Wind Conditions [used only for WindType = 1] =========================\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['HWindSpeed'], 'HWindSpeed', '- Horizontal wind speed                            (m/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['RefHt'], 'RefHt', '- Reference height for horizontal wind speed      (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['PLExp'], 'PLExp', '- Power law exponent                              (-)\n'))
    f.write('================== Parameters for Uniform wind file   [used only for WindType = 2] ============================\n')
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileName_Uni']+'"', 'FileName_Uni', '- Filename of time series data for uniform wind field.      (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['RefHt_Uni'], 'RefHt_Uni', '- Reference height for horizontal wind speed                (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['RefLength'], 'RefLength', '- Reference length for linear horizontal and vertical sheer (-)\n'))
    f.write('================== Parameters for Binary TurbSim Full-Field files   [used only for WindType = 3] ==============\n')
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileName_BTS']+'"', 'FileName_BTS', '- Name of the Full field wind file to use (.bts)\n'))
    f.write('================== Parameters for Binary Bladed-style Full-Field files   [used only for WindType = 4 or WindType = 7] =========\n')
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileNameRoot']+'"', 'FileNameRoot', '- WindType=4: Rootname of the full-field wind file to use (.wnd, .sum); WindType=7: name of the intermediate file with wind scaling values\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['InflowWind']['TowerFile'], 'TowerFile', '- Have tower file (.twr) (flag) ignored when WindType = 7\n'))
    f.write('================== Parameters for HAWC-format binary files  [Only used with WindType = 5] =====================\n')
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileName_u']+'"', 'FileName_u', '- name of the file containing the u-component fluctuating wind (.bin)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileName_v']+'"', 'FileName_v', '- name of the file containing the v-component fluctuating wind (.bin)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['InflowWind']['FileName_w']+'"', 'FileName_w', '- name of the file containing the w-component fluctuating wind (.bin)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['nx'], 'nx', '- number of grids in the x direction (in the 3 files above) (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['ny'], 'ny', '- number of grids in the y direction (in the 3 files above) (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['nz'], 'nz', '- number of grids in the z direction (in the 3 files above) (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['dx'], 'dx', '- distance (in meters) between points in the x direction    (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['dy'], 'dy', '- distance (in meters) between points in the y direction    (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['dz'], 'dz', '- distance (in meters) between points in the z direction    (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['RefHt_Hawc'], 'RefHt_Hawc', '- reference height; the height (in meters) of the vertical center of the grid (m)\n'))
    f.write('-------------   Scaling parameters for turbulence   ---------------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['ScaleMethod'], 'ScaleMethod', '- Turbulence scaling method   [0 = none, 1 = direct scaling, 2 = calculate scaling factor based on a desired standard deviation]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SFx'], 'SFx', '- Turbulence scaling factor for the x direction (-)   [ScaleMethod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SFy'], 'SFy', '- Turbulence scaling factor for the y direction (-)   [ScaleMethod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SFz'], 'SFz', '- Turbulence scaling factor for the z direction (-)   [ScaleMethod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SigmaFx'], 'SigmaFx', '- Turbulence standard deviation to calculate scaling from in x direction (m/s)    [ScaleMethod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SigmaFy'], 'SigmaFy', '- Turbulence standard deviation to calculate scaling from in y direction (m/s)    [ScaleMethod=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SigmaFz'], 'SigmaFz', '- Turbulence standard deviation to calculate scaling from in z direction (m/s)    [ScaleMethod=2]\n'))
    f.write('-------------   Mean wind profile parameters (added to HAWC-format files)   ---------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['URef'], 'URef', '- Mean u-component wind speed at the reference height (m/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['WindProfile'], 'WindProfile', '- Wind profile type (0=constant;1=logarithmic,2=power law)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['PLExp_Hawc'], 'PLExp_Hawc', '- Power law exponent (-) (used for PL wind profile type only)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['Z0'], 'Z0', '- Surface roughness length (m) (used for LG wind profile type only)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['XOffset'], 'XOffset', '- Initial offset in +x direction (shift of wind box) (-)\n'))
    f.write('-------------   LIDAR Parameters   --------------------------------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SensorType'], 'SensorType', '- Switch for lidar configuration (0 = None, 1 = Single Point Beam(s), 2 = Continuous, 3 = Pulsed)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['NumPulseGate'], 'NumPulseGate', '- Number of lidar measurement gates (used when SensorType = 3)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['PulseSpacing'], 'PulseSpacing', '- Distance between range gates (m) (used when SensorType = 3)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['NumBeam'], 'NumBeam', '- Number of lidar measurement beams (0-5)(used when SensorType = 1)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['FocalDistanceX'], dtype=str)), 'FocalDistanceX', '- Focal distance co-ordinates of the lidar beam in the x direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['FocalDistanceY'], dtype=str)), 'FocalDistanceY', '- Focal distance co-ordinates of the lidar beam in the y direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['FocalDistanceZ'], dtype=str)), 'FocalDistanceZ', '- Focal distance co-ordinates of the lidar beam in the z direction (relative to hub height) (only first coordinate used for SensorType 2 and 3) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['InflowWind']['RotorApexOffsetPos'], dtype=str)), 'RotorApexOffsetPos', '- Offset of the lidar from hub height (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['URefLid'], 'URefLid', '- Reference average wind speed for the lidar[m/s]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['MeasurementInterval'], 'MeasurementInterval', '- Time between each measurement [s]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['InflowWind']['LidRadialVel'], 'LidRadialVel', '- TRUE => return radial component, FALSE => return \'x\' direction estimate\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['InflowWind']['ConsiderHubMotion'], 'ConsiderHubMotion', '- Flag whether to consider the hub motion\'s impact on Lidar measurements\n'))
    f.write('====================== OUTPUT ==================================================\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['InflowWind']['SumPrint'], 'SumPrint', '- Print summary data to <RootName>.IfW.sum (flag)\n'))
    f.write('OutList      - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')
        
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['InflowWind'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')

    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
    f.write('---------------------------------------------------------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()
