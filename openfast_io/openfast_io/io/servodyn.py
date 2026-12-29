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

from openfast_io.parsing import bool_read, float_read, int_read, quoted_read, read_array
from openfast_io.io.outlist import get_outlist, read_outlist
import os
try:
    from rosco.toolbox.utilities import read_DISCON, load_from_txt
    from rosco.toolbox import turbine as ROSCO_turbine
    ROSCO_READ = True
except:
    ROSCO_READ = False

try:
    from rosco.toolbox import utilities as ROSCO_utilities
    ROSCO_WRITE = True
except:
    ROSCO_WRITE = False


def read_ServoDyn(fst_vt, *, FAST_directory, path2dll):
    # ServoDyn v1.05 Input File
    # Currently no differences between FASTv8.16 and OpenFAST.


    fastdir = '' if FAST_directory is None else FAST_directory
    sd_file = os.path.normpath(os.path.join(fastdir, fst_vt['Fst']['ServoFile']))
    f = open(sd_file)

    f.readline()
    f.readline()

    # Simulation Control (sd_sim_ctrl)
    f.readline()
    fst_vt['ServoDyn']['Echo'] = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['DT'] = float_read(f.readline().split()[0])

    # Pitch Control (pitch_ctrl)
    f.readline()
    fst_vt['ServoDyn']['PCMode']       = int(f.readline().split()[0])
    fst_vt['ServoDyn']['TPCOn']        = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitNeut(1)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitNeut(2)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitNeut(3)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitSpr(1)']    = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitSpr(2)']    = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitSpr(3)']    = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitDamp(1)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitDamp(2)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitDamp(3)']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TPitManS(1)']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TPitManS(2)']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TPitManS(3)']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitManRat(1)'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitManRat(2)'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PitManRat(3)'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['BlPitchF(1)']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['BlPitchF(2)']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['BlPitchF(3)']  = float_read(f.readline().split()[0])

    # Geneartor and Torque Control (gen_torq_ctrl)
    f.readline()
    fst_vt['ServoDyn']['VSContrl'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['GenModel'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['GenEff']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenTiStr'] = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenTiStp'] = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['SpdGenOn'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TimGenOn'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TimGenOf'] = float_read(f.readline().split()[0])

    # Simple Variable-Speed Torque Control (var_speed_torq_ctrl)
    f.readline()
    fst_vt['ServoDyn']['VS_RtGnSp'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['VS_RtTq']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['VS_Rgn2K']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['VS_SlPc']   = float_read(f.readline().split()[0])

    # Simple Induction Generator (induct_gen)
    f.readline()
    fst_vt['ServoDyn']['SIG_SlPc'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['SIG_SySp'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['SIG_RtTq'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['SIG_PORt'] = float_read(f.readline().split()[0])

    # Thevenin-Equivalent Induction Generator (theveq_induct_gen)
    f.readline()
    fst_vt['ServoDyn']['TEC_Freq'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_NPol'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_SRes'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_RRes'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_VLL']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_SLR']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_RLR']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TEC_MR']   = float_read(f.readline().split()[0])

    # High-Speed Shaft Brake (shaft_brake)
    f.readline()
    fst_vt['ServoDyn']['HSSBrMode'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['THSSBrDp']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['HSSBrDT']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['HSSBrTqF']  = float_read(f.readline().split()[0])

    # Nacelle-Yaw Control (nac_yaw_ctrl)
    f.readline()
    fst_vt['ServoDyn']['YCMode']    = int(f.readline().split()[0])
    fst_vt['ServoDyn']['TYCOn']     = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['YawNeut']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['YawSpr']    = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['YawDamp']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TYawManS']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['YawManRat'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['NacYawF']   = float_read(f.readline().split()[0])

    # Aero flow control
    f.readline()
    fst_vt['ServoDyn']['AfCmode']      = int(f.readline().split()[0])
    fst_vt['ServoDyn']['AfC_Mean']     = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['AfC_Amp']      = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['AfC_Phase']    = float_read(f.readline().split()[0])

    # Structural Control
    f.readline()
    fst_vt['ServoDyn']['NumBStC']  = int(f.readline().split()[0])
    fst_vt['ServoDyn']['BStCfiles'] = read_array(f,fst_vt['ServoDyn']['NumBStC'], array_type=str)
    fst_vt['ServoDyn']['NumNStC']  = int(f.readline().split()[0])
    fst_vt['ServoDyn']['NStCfiles'] = read_array(f,fst_vt['ServoDyn']['NumNStC'], array_type=str)
    fst_vt['ServoDyn']['NumTStC'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['TStCfiles'] = read_array(f,fst_vt['ServoDyn']['NumTStC'], array_type=str)
    fst_vt['ServoDyn']['NumSStC'] = int(f.readline().split()[0])
    fst_vt['ServoDyn']['SStCfiles'] = read_array(f,fst_vt['ServoDyn']['NumSStC'], array_type=str)

    # Initialize Struct Control trees
    fst_vt['BStC'] = [] * fst_vt['ServoDyn']['NumBStC']
    fst_vt['NStC'] = [] * fst_vt['ServoDyn']['NumNStC']
    fst_vt['TStC'] = [] * fst_vt['ServoDyn']['NumTStC']
    fst_vt['SStC'] = [] * fst_vt['ServoDyn']['NumSStC']

    # Cable control
    f.readline()
    fst_vt['ServoDyn']['CCmode']  = int(f.readline().split()[0])

    # Bladed Interface and Torque-Speed Look-Up Table (bladed_interface)
    f.readline()
    if path2dll == '' or path2dll == None:
        fst_vt['ServoDyn']['DLL_FileName'] = os.path.abspath(os.path.normpath(os.path.join(os.path.split(sd_file)[0], quoted_read(f.readline().split()[0]))))
    else:
        f.readline()
        fst_vt['ServoDyn']['DLL_FileName'] = path2dll
    fst_vt['ServoDyn']['DLL_InFile']   = os.path.abspath(os.path.normpath(os.path.join(os.path.split(sd_file)[0], quoted_read(f.readline().split()[0]))))
    fst_vt['ServoDyn']['DLL_ProcName'] = quoted_read(f.readline().split()[0])
    dll_dt_line = f.readline().split()[0]
    try:
        fst_vt['ServoDyn']['DLL_DT'] = float_read(dll_dt_line)
    except:
        fst_vt['ServoDyn']['DLL_DT'] = dll_dt_line[1:-1]
    fst_vt['ServoDyn']['DLL_Ramp']     = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['BPCutoff']     = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['NacYaw_North'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['Ptch_Cntrl']   = int(f.readline().split()[0])
    fst_vt['ServoDyn']['Ptch_SetPnt']  = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['Ptch_Min']     = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['Ptch_Max']     = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PtchRate_Min'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['PtchRate_Max'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['Gain_OM']      = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenSpd_MinOM'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenSpd_MaxOM'] = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenSpd_Dem']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenTrq_Dem']   = float_read(f.readline().split()[0])
    fst_vt['ServoDyn']['GenPwr_Dem']   = float_read(f.readline().split()[0])

    f.readline()

    fst_vt['ServoDyn']['DLL_NumTrq'] = int(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['ServoDyn']['GenSpd_TLU'] = [None] * fst_vt['ServoDyn']['DLL_NumTrq']
    fst_vt['ServoDyn']['GenTrq_TLU'] = [None] * fst_vt['ServoDyn']['DLL_NumTrq']
    for i in range(fst_vt['ServoDyn']['DLL_NumTrq']):
        data = f.readline().split()
        fst_vt['ServoDyn']['GenSpd_TLU'][i]  = float_read(data[0])
        fst_vt['ServoDyn']['GenTrq_TLU'][i]  = float_read(data[1])

    # ServoDyn Output Params (sd_out_params)
    f.readline()
    fst_vt['ServoDyn']['SumPrint'] = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['OutFile']  = int(f.readline().split()[0])
    fst_vt['ServoDyn']['TabDelim'] = bool_read(f.readline().split()[0])
    fst_vt['ServoDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
    fst_vt['ServoDyn']['TStart']   = float_read(f.readline().split()[0])

    # ServoDyn Outlist
    f.readline()
    read_outlist(fst_vt, f,'ServoDyn')

    f.close()


def write_ServoDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # ServoDyn v1.05 Input File

    fst_vt['Fst']['ServoFile'] = FAST_namingOut + '_ServoDyn.dat'
    sd_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['ServoFile'])
    f = open(sd_file,'w')

    f.write('------- SERVODYN INPUT FILE --------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Echo'], 'Echo', '- Echo input data to <RootName>.ech (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['DT'], 'DT', '- Communication interval for controllers (s) (or "default")\n'))
    f.write('---------------------- PITCH CONTROL -------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PCMode'], 'PCMode', '- Pitch control mode {0: none, 3: user-defined from routine PitchCntrl, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TPCOn'], 'TPCOn', '- Time to enable active pitch control (s) [unused when PCMode=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitNeut(1)'], 'PitNeut(1)', '- Blade 1 neutral pitch position--pitch spring moment is zero at this pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitNeut(2)'], 'PitNeut(2)', '- Blade 2 neutral pitch position--pitch spring moment is zero at this pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitNeut(3)'], 'PitNeut(3)', '- Blade 3 neutral pitch position--pitch spring moment is zero at this pitch (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitSpr(1)'], 'PitSpr(1)', '- Blade 1 pitch spring constant (N-m/rad)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitSpr(2)'], 'PitSpr(2)', '- Blade 2 pitch spring constant (N-m/rad)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitSpr(3)'], 'PitSpr(3)', '- Blade 3 pitch spring constant (N-m/rad)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitDamp(1)'], 'PitDamp(1)', '- Blade 1 pitch damping constant (N-m/(rad/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitDamp(2)'], 'PitDamp(2)', '- Blade 2 pitch damping constant (N-m/(rad/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitDamp(3)'], 'PitDamp(3)', '- Blade 3 pitch damping constant (N-m/(rad/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TPitManS(1)'], 'TPitManS(1)', '- Time to start override pitch maneuver for blade 1 and end standard pitch control (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TPitManS(2)'], 'TPitManS(2)', '- Time to start override pitch maneuver for blade 2 and end standard pitch control (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TPitManS(3)'], 'TPitManS(3)', '- Time to start override pitch maneuver for blade 3 and end standard pitch control (s) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitManRat(1)'], 'PitManRat(1)', '- Pitch rate at which override pitch maneuver heads toward final pitch angle for blade 1 (deg/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitManRat(2)'], 'PitManRat(2)', '- Pitch rate at which override pitch maneuver heads toward final pitch angle for blade 2 (deg/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PitManRat(3)'], 'PitManRat(3)', '- Pitch rate at which override pitch maneuver heads toward final pitch angle for blade 3 (deg/s) [unused for 2 blades]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['BlPitchF(1)'], 'BlPitchF(1)', '- Blade 1 final pitch for pitch maneuvers (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['BlPitchF(2)'], 'BlPitchF(2)', '- Blade 2 final pitch for pitch maneuvers (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['BlPitchF(3)'], 'BlPitchF(3)', '- Blade 3 final pitch for pitch maneuvers (degrees) [unused for 2 blades]\n'))
    f.write('---------------------- GENERATOR AND TORQUE CONTROL ----------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['VSContrl'], 'VSContrl', '- Variable-speed control mode {0: none, 1: simple VS, 3: user-defined from routine UserVSCont, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenModel'], 'GenModel', '- Generator model {1: simple, 2: Thevenin, 3: user-defined from routine UserGen} (switch) [used only when VSContrl=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenEff'], 'GenEff', '- Generator efficiency [ignored by the Thevenin and user-defined generator models] (%)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenTiStr'], 'GenTiStr', '- Method to start the generator {T: timed using TimGenOn, F: generator speed using SpdGenOn} (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenTiStp'], 'GenTiStp', '- Method to stop the generator {T: timed using TimGenOf, F: when generator power = 0} (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SpdGenOn'], 'SpdGenOn', '- Generator speed to turn on the generator for a startup (HSS speed) (rpm) [used only when GenTiStr=False]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TimGenOn'], 'TimGenOn', '- Time to turn on the generator for a startup (s) [used only when GenTiStr=True]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TimGenOf'], 'TimGenOf', '- Time to turn off the generator (s) [used only when GenTiStp=True]\n'))
    f.write('---------------------- SIMPLE VARIABLE-SPEED TORQUE CONTROL --------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['VS_RtGnSp'], 'VS_RtGnSp', '- Rated generator speed for simple variable-speed generator control (HSS side) (rpm) [used only when VSContrl=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['VS_RtTq'], 'VS_RtTq', '- Rated generator torque/constant generator torque in Region 3 for simple variable-speed generator control (HSS side) (N-m) [used only when VSContrl=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['VS_Rgn2K'], 'VS_Rgn2K', '- Generator torque constant in Region 2 for simple variable-speed generator control (HSS side) (N-m/rpm^2) [used only when VSContrl=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['VS_SlPc'], 'VS_SlPc', '- Rated generator slip percentage in Region 2 1/2 for simple variable-speed generator control (%) [used only when VSContrl=1]\n'))
    f.write('---------------------- SIMPLE INDUCTION GENERATOR ------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SIG_SlPc'], 'SIG_SlPc', '- Rated generator slip percentage (%) [used only when VSContrl=0 and GenModel=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SIG_SySp'], 'SIG_SySp', '- Synchronous (zero-torque) generator speed (rpm) [used only when VSContrl=0 and GenModel=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SIG_RtTq'], 'SIG_RtTq', '- Rated torque (N-m) [used only when VSContrl=0 and GenModel=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SIG_PORt'], 'SIG_PORt', '- Pull-out ratio (Tpullout/Trated) (-) [used only when VSContrl=0 and GenModel=1]\n'))
    f.write('---------------------- THEVENIN-EQUIVALENT INDUCTION GENERATOR -----------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_Freq'], 'TEC_Freq', '- Line frequency [50 or 60] (Hz) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_NPol'], 'TEC_NPol', '- Number of poles [even integer > 0] (-) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_SRes'], 'TEC_SRes', '- Stator resistance (ohms) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_RRes'], 'TEC_RRes', '- Rotor resistance (ohms) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_VLL'], 'TEC_VLL', '- Line-to-line RMS voltage (volts) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_SLR'], 'TEC_SLR', '- Stator leakage reactance (ohms) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_RLR'], 'TEC_RLR', '- Rotor leakage reactance (ohms) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TEC_MR'], 'TEC_MR', '- Magnetizing reactance (ohms) [used only when VSContrl=0 and GenModel=2]\n'))
    f.write('---------------------- HIGH-SPEED SHAFT BRAKE ----------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['HSSBrMode'], 'HSSBrMode', '- HSS brake model {0: none, 1: simple, 3: user-defined from routine UserHSSBr, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['THSSBrDp'], 'THSSBrDp', '- Time to initiate deployment of the HSS brake (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['HSSBrDT'], 'HSSBrDT', '- Time for HSS-brake to reach full deployment once initiated (sec) [used only when HSSBrMode=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['HSSBrTqF'], 'HSSBrTqF', '- Fully deployed HSS-brake torque (N-m)\n'))
    f.write('---------------------- NACELLE-YAW CONTROL -------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['YCMode'], 'YCMode', '- Yaw control mode {0: none, 3: user-defined from routine UserYawCont, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TYCOn'], 'TYCOn', '- Time to enable active yaw control (s) [unused when YCMode=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['YawNeut'], 'YawNeut', '- Neutral yaw position--yaw spring force is zero at this yaw (degrees)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['YawSpr'], 'YawSpr', '- Nacelle-yaw spring constant (N-m/rad)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['YawDamp'], 'YawDamp', '- Nacelle-yaw damping constant (N-m/(rad/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TYawManS'], 'TYawManS', '- Time to start override yaw maneuver and end standard yaw control (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['YawManRat'], 'YawManRat', '- Yaw maneuver rate (in absolute value) (deg/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NacYawF'], 'NacYawF', '- Final yaw angle for override yaw maneuvers (degrees)\n'))
    f.write('---------------------- Aerodynamic Flow Control -------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['AfCmode'], 'AfCmode', '- Airfoil control mode {0: none, 1: cosine wave cycle, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['AfC_Mean'], 'AfC_Mean', '- Mean level for cosine cycling or steady value (-) [used only with AfCmode==1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['AfC_Amp'], 'AfC_Amp', '- Amplitude for for cosine cycling of flap signal (AfC = AfC_Amp*cos(Azimuth+phase)+AfC_mean) (-) [used only with AfCmode==1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['AfC_Phase'], 'AfC_phase', '- Phase relative to the blade azimuth (0 is vertical) for for cosine cycling of flap signal (deg) [used only with AfCmode==1]\n'))
    f.write('---------------------- STRUCTURAL CONTROL ---------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NumBStC'], 'NumBStC', '- Number of blade structural controllers (integer)\n'))
    f.write('{!s:<22} {:<11} {:}'.format('"' + '" "'.join(fst_vt['ServoDyn']['BStCfiles']) + '"', 'BStCfiles', '- Name of the files for blade structural controllers (quoted strings) [unused when NumBStC==0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NumNStC'], 'NumNStC', '- Number of nacelle structural controllers (integer)\n'))
    f.write('{!s:<22} {:<11} {:}'.format('"' + '" "'.join(fst_vt['ServoDyn']['NStCfiles']) + '"', 'NStCfiles', '- Name of the files for nacelle structural controllers (quoted strings) [unused when NumNStC==0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NumTStC'], 'NumTStC', '- Number of tower structural controllers (integer)\n'))
    f.write('{!s:<22} {:<11} {:}'.format('"' + '" "'.join(fst_vt['ServoDyn']['TStCfiles']) + '"', 'TStCfiles', '- Name of the files for tower structural controllers (quoted strings) [unused when NumTStC==0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NumSStC'], 'NumSStC', '- Number of substructure structural controllers (integer)\n'))
    f.write('{!s:<22} {:<11} {:}'.format('"' + '" "'.join(fst_vt['ServoDyn']['SStCfiles']) + '"', 'SStCfiles', '- Name of the files for substructure structural controllers (quoted strings) [unused when NumSStC==0]\n'))
    f.write('---------------------- CABLE CONTROL ---------------------------------------- \n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['CCmode'], 'CCmode', '- Cable control mode {0: none, 4: user-defined from Simulink/Labview, 5: user-defined from Bladed-style DLL} (switch)\n'))
    f.write('---------------------- BLADED INTERFACE ---------------------------------------- [used only with Bladed Interface]\n')
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ServoDyn']['DLL_FileName']+'"', 'DLL_FileName', '- Name/location of the dynamic library {.dll [Windows] or .so [Linux]} in the Bladed-DLL format (-) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ServoDyn']['DLL_InFile']+'"', 'DLL_InFile', '- Name of input file sent to the DLL (-) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ServoDyn']['DLL_ProcName']+'"', 'DLL_ProcName', '- Name of procedure in DLL to be called (-) [case sensitive; used only with DLL Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['DLL_DT'], 'DLL_DT', '- Communication interval for dynamic library (s) (or "default") [used only with Bladed Interface]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['DLL_Ramp'], 'DLL_Ramp', '- Whether a linear ramp should be used between DLL_DT time steps [introduces time shift when true] (flag) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['BPCutoff'], 'BPCutoff', '- Cutoff frequency for low-pass filter on blade pitch from DLL (Hz) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['NacYaw_North'], 'NacYaw_North', '- Reference yaw angle of the nacelle when the upwind end points due North (deg) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Ptch_Cntrl'], 'Ptch_Cntrl', '- Record 28: Use individual pitch control {0: collective pitch; 1: individual pitch control} (switch) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Ptch_SetPnt'], 'Ptch_SetPnt', '- Record  5: Below-rated pitch angle set-point (deg) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Ptch_Min'], 'Ptch_Min', '- Record  6: Minimum pitch angle (deg) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Ptch_Max'], 'Ptch_Max', '- Record  7: Maximum pitch angle (deg) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PtchRate_Min'], 'PtchRate_Min', '- Record  8: Minimum pitch rate (most negative value allowed) (deg/s) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['PtchRate_Max'], 'PtchRate_Max', '- Record  9: Maximum pitch rate  (deg/s) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['Gain_OM'], 'Gain_OM', '- Record 16: Optimal mode gain (Nm/(rad/s)^2) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenSpd_MinOM'], 'GenSpd_MinOM', '- Record 17: Minimum generator speed (rpm) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenSpd_MaxOM'], 'GenSpd_MaxOM', '- Record 18: Optimal mode maximum speed (rpm) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenSpd_Dem'], 'GenSpd_Dem', '- Record 19: Demanded generator speed above rated (rpm) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenTrq_Dem'], 'GenTrq_Dem', '- Record 22: Demanded generator torque above rated (Nm) [used only with Bladed Interface]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['GenPwr_Dem'], 'GenPwr_Dem', '- Record 13: Demanded power (W) [used only with Bladed Interface]\n'))
    f.write('---------------------- BLADED INTERFACE TORQUE-SPEED LOOK-UP TABLE -------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['DLL_NumTrq'], 'DLL_NumTrq', '- Record 26: No. of points in torque-speed look-up table {0 = none and use the optimal mode parameters; nonzero = ignore the optimal mode PARAMETERs by setting Record 16 to 0.0} (-) [used only with Bladed Interface]\n'))
    f.write('{:<22}\t{:<22}\n'.format("GenSpd_TLU", "GenTrq_TLU"))
    f.write('{:<22}\t{:<22}\n'.format("(rpm)", "(Nm)"))
    for i in range(fst_vt['ServoDyn']['DLL_NumTrq']):
        a1 = fst_vt['ServoDyn']['GenSpd_TLU'][i]
        a2 = fst_vt['ServoDyn']['GenTrq_TLU'][i]
        f.write('{:<22}\t{:<22}\n'.format(a1, a2))
    f.write('---------------------- OUTPUT --------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['SumPrint'], 'SumPrint', '- Print summary data to <RootName>.sum (flag) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['OutFile'], 'OutFile', '- Switch to determine where output will be placed: {1: in module output file only; 2: in glue code output file only; 3: both} (currently unused)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TabDelim'], 'TabDelim', '- Use tab delimiters in text tabular output file? (flag) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['ServoDyn']['OutFmt']+'"', 'OutFmt', '- Format used for text tabular output (except time).  Resulting field should be 10 characters. (quoted string) (currently unused)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['ServoDyn']['TStart'], 'TStart', '- Time to begin tabular output (s) (currently unused)\n'))
    f.write('              OutList      - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')
        
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['ServoDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')

    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
    f.write('---------------------------------------------------------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()


def read_StC(fst_vt, filename, *, FAST_directory):
    '''
    return StC vt so it can be appended to fst_vt['XStC'] list
    '''
    StC_vt = {}

    # Inputs should be relative to ServoDyn, like in OpenFAST
    fastdir = '' if FAST_directory is None else FAST_directory
    SvD_dir = os.path.dirname(fst_vt['Fst']['ServoFile'])

    with open(os.path.join(fastdir, SvD_dir, filename)) as f:

        f.readline()
        f.readline()
        f.readline()
        StC_vt['Echo'] = bool_read(f.readline().split()[0])      #  Echo         - Echo input data to <RootName>.ech (flag)
        f.readline()  # StC DEGREES OF FREEDOM
        StC_vt['StC_DOF_MODE'] = int_read(f.readline().split()[0]) #        4   StC_DOF_MODE - DOF mode (switch) {0: No StC or TLCD DOF; 1: StC_X_DOF, StC_Y_DOF, and/or StC_Z_DOF (three independent StC DOFs); 2: StC_XY_DOF (Omni-Directional StC); 3: StC_XYZ_DOF (Omni-Directional StC); 5: TLCD; 6: Prescribed force/moment time series; 7: Force determined by external DLL}
        StC_vt['StC_X_DOF'] = bool_read(f.readline().split()[0])  # false         StC_X_DOF    - DOF on or off for StC X (flag) [Used only when StC_DOF_MODE=1]
        StC_vt['StC_Y_DOF'] = bool_read(f.readline().split()[0])  # false         StC_Y_DOF    - DOF on or off for StC Y (flag) [Used only when StC_DOF_MODE=1]
        StC_vt['StC_Z_DOF'] = bool_read(f.readline().split()[0])  # false         StC_Z_DOF    - DOF on or off for StC Z (flag) [Used only when StC_DOF_MODE=1]
        f.readline()    # StC LOCATION 
        StC_vt['StC_P_X'] = float_read(f.readline().split()[0])   #    -51.75   StC_P_X      - At rest X position of StC (m)
        StC_vt['StC_P_Y'] = float_read(f.readline().split()[0])   #        0   StC_P_Y      - At rest Y position of StC (m)
        StC_vt['StC_P_Z'] = float_read(f.readline().split()[0])   #        -10   StC_P_Z      - At rest Z position of StC (m)
        f.readline()    # StC INITIAL CONDITIONS 
        StC_vt['StC_X_DSP'] = float_read(f.readline().split()[0])   #        0   StC_X_DSP    - StC X initial displacement (m) [relative to at rest position]
        StC_vt['StC_Y_DSP'] = float_read(f.readline().split()[0])   #        0   StC_Y_DSP    - StC Y initial displacement (m) [relative to at rest position]
        StC_vt['StC_Z_DSP'] = float_read(f.readline().split()[0])   #        0   StC_Z_DSP    - StC Z initial displacement (m) [relative to at rest position; used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_Z_PreLd'] = f.readline().split()[0] # "none"        StC_Z_PreLd  - StC Z prefloat_read(f.readline().split()[0])  #-load (N) {"gravity" to offset for gravity load; "none" or 0 to turn off} [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        f.readline()    # StC CONFIGURATION 
        StC_vt['StC_X_PSP'] = float_read(f.readline().split()[0])   #        0   StC_X_PSP    - Positive stop position (minimum X mass displacement) (m)
        StC_vt['StC_X_NSP'] = float_read(f.readline().split()[0])   #        0   StC_X_NSP    - Negative stop position (maximum X mass displacement) (m)
        StC_vt['StC_Y_PSP'] = float_read(f.readline().split()[0])   #        0   StC_Y_PSP    - Positive stop position (maximum Y mass displacement) (m)
        StC_vt['StC_Y_NSP'] = float_read(f.readline().split()[0])   #        0   StC_Y_NSP    - Negative stop position (minimum Y mass displacement) (m)
        StC_vt['StC_Z_PSP'] = float_read(f.readline().split()[0])   #        0   StC_Z_PSP    - Positive stop position (maximum Z mass displacement) (m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_Z_NSP'] = float_read(f.readline().split()[0])   #        0   StC_Z_NSP    - Negative stop position (minimum Z mass displacement) (m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        f.readline()    # StC MASS, STIFFNESS, & DAMPING
        StC_vt['StC_X_M'] = float_read(f.readline().split()[0])   #        0   StC_X_M      - StC X mass (kg) [must equal StC_Y_M for StC_DOF_MODE = 2]
        StC_vt['StC_Y_M'] = float_read(f.readline().split()[0])   #        50   StC_Y_M      - StC Y mass (kg) [must equal StC_X_M for StC_DOF_MODE = 2]
        StC_vt['StC_Z_M'] = float_read(f.readline().split()[0])   #        0   StC_Z_M      - StC Z mass (kg) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_Omni_M'] = float_read(f.readline().split()[0])   #        0   StC_Omni_M     - StC omni mass (kg) [used only when StC_DOF_MODE=2 or 3]
        StC_vt['StC_X_K'] = float_read(f.readline().split()[0])   #    2300   StC_X_K      - StC X stiffness (N/m)
        StC_vt['StC_Y_K'] = float_read(f.readline().split()[0])   #    2300   StC_Y_K      - StC Y stiffness (N/m)
        StC_vt['StC_Z_K'] = float_read(f.readline().split()[0])   #        0   StC_Z_K      - StC Z stiffness (N/m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_X_C'] = float_read(f.readline().split()[0])   #        35   StC_X_C      - StC X damping (N/(m/s))
        StC_vt['StC_Y_C'] = float_read(f.readline().split()[0])  #float_read(f.readline().split()[0])  #        35   StC_Y_C      - StC Y damping (N/(m/s))
        StC_vt['StC_Z_C'] = float_read(f.readline().split()[0])  #        0   StC_Z_C      - StC Z damping (N/(m/s)) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_X_KS'] = float_read(f.readline().split()[0])  #        0   StC_X_KS     - Stop spring X stiffness (N/m)
        StC_vt['StC_Y_KS'] = float_read(f.readline().split()[0])  #       0   StC_Y_KS     - Stop spring Y stiffness (N/m)
        StC_vt['StC_Z_KS'] = float_read(f.readline().split()[0])  #        0   StC_Z_KS     - Stop spring Z stiffness (N/m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_X_CS'] = float_read(f.readline().split()[0])  #        0   StC_X_CS     - Stop spring X damping (N/(m/s))
        StC_vt['StC_Y_CS'] = float_read(f.readline().split()[0])  #        0   StC_Y_CS     - Stop spring Y damping (N/(m/s))
        StC_vt['StC_Z_CS'] = float_read(f.readline().split()[0])  #        0   StC_Z_CS     - Stop spring Z damping (N/(m/s)) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        f.readline()    # StC USER-DEFINED SPRING FORCES
        StC_vt['Use_F_TBL'] = bool_read(f.readline().split()[0])  # False         Use_F_TBL    - Use spring force from user-defined table (flag)
        StC_vt['NKInpSt'] = int_read(f.readline().split()[0]) #        17   NKInpSt      - Number of spring force input stations

        StC_vt['SpringForceTable'] = {}
        table = StC_vt['SpringForceTable']
        table['X']      = [None] * StC_vt['NKInpSt']
        table['F_X']    = [None] * StC_vt['NKInpSt']
        table['Y']      = [None] * StC_vt['NKInpSt']
        table['F_Y']    = [None] * StC_vt['NKInpSt']
        table['Z']      = [None] * StC_vt['NKInpSt']
        table['F_Z']    = [None] * StC_vt['NKInpSt']

        f.readline()
        # if StC_vt['Use_F_TBL']:
        f.readline()
        f.readline()
        for i in range(StC_vt['NKInpSt']):
            ln = f.readline().split()
            table['X'][i]      = float(ln[0])
            table['F_X'][i]    = float(ln[1])
            table['Y'][i]      = float(ln[2])
            table['F_Y'][i]    = float(ln[3])
            table['Z'][i]      = float(ln[4])
            table['F_Z'][i]    = float(ln[5])
        # else:
        #     # Skip until next section
        #     data_line = f.readline().strip().split()
        #     while data_line[0][:3] != '---': 
        #         data_line = f.readline().strip().split()

        # StructCtrl CONTROL, skip this readline() because it already happened
        f.readline()
        StC_vt['StC_CMODE'] = int_read(f.readline().split()[0]) #        5   StC_CMODE     - Control mode (switch) {0:none; 1: Semi-Active Control Mode; 3: Active Control Mode through user subroutine; 4: Active Control Mode through Simulink (not available); 5: Active Control Mode through Bladed interface}
        StC_vt['StC_CChan'] = int_read(f.readline().split()[0]) #        0   StC_CChan     - Control channel group (1:10) for stiffness and damping (StC_[XYZ]_K, StC_[XYZ]_C, and StC_[XYZ]_Brake) (specify additional channels for blade instances of StC active control -- one channel per blade) [used only when StC_DOF_MODE=1 or 2, and StC_CMODE=4 or 5]
        StC_vt['StC_SA_MODE'] = int_read(f.readline().split()[0]) #        1   StC_SA_MODE   - Semi-Active control mode {1: velocity-based ground hook control; 2: Inverse velocity-based ground hook control; 3: displacement-based ground hook control 4: Phase difference Algorithm with Friction Force 5: Phase difference Algorithm with Damping Force} (-)
        StC_vt['StC_X_C_LOW'] = float_read(f.readline().split()[0])  #        0   StC_X_C_LOW   - StC X low damping for ground hook control
        StC_vt['StC_X_C_HIGH'] = float_read(f.readline().split()[0])  #        0   StC_X_C_HIGH  - StC X high damping for ground hook control
        StC_vt['StC_Y_C_HIGH'] = float_read(f.readline().split()[0])  #        0   StC_Y_C_HIGH  - StC Y high damping for ground hook control
        StC_vt['StC_Y_C_LOW'] = float_read(f.readline().split()[0])  #        0   StC_Y_C_LOW   - StC Y low damping for ground hook control
        StC_vt['StC_Z_C_HIGH'] = float_read(f.readline().split()[0])  #        0   StC_Z_C_HIGH  - StC Z high damping for ground hook control [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_Z_C_LOW'] = float_read(f.readline().split()[0])  #        0   StC_Z_C_LOW   - StC Z low damping for ground hook control  [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        StC_vt['StC_X_C_BRAKE'] = float_read(f.readline().split()[0])  #        0   StC_X_C_BRAKE - StC X high damping for braking the StC (Don't use it now. should be zero)
        StC_vt['StC_Y_C_BRAKE'] = float_read(f.readline().split()[0])  #        0   StC_Y_C_BRAKE - StC Y high damping for braking the StC (Don't use it now. should be zero)
        StC_vt['StC_Z_C_BRAKE'] = float_read(f.readline().split()[0])  #        0   StC_Z_C_BRAKE - StC Z high damping for braking the StC (Don't use it now. should be zero) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]
        f.readline()    # TLCD
        StC_vt['L_X'] = float_read(f.readline().split()[0])  #   7.9325     L_X             - X TLCD total length (m)
        StC_vt['B_X'] = float_read(f.readline().split()[0])  #   6.5929     B_X             - X TLCD horizontal length (m)
        StC_vt['area_X'] = float_read(f.readline().split()[0])  #   2.0217     area_X          - X TLCD cross-sectional area of vertical column (m^2)
        StC_vt['area_ratio_X'] = float_read(f.readline().split()[0])  #   0.913      area_ratio_X    - X TLCD cross-sectional area ratio (vertical column area divided by horizontal column area) (-)
        StC_vt['headLossCoeff_X'] = float_read(f.readline().split()[0])  #   2.5265     headLossCoeff_X - X TLCD head loss coeff (-)
        StC_vt['rho_X'] = float_read(f.readline().split()[0])  #       1000     rho_X           - X TLCD liquid density (kg/m^3)
        StC_vt['L_Y'] = float_read(f.readline().split()[0])  #   3.5767     L_Y             - Y TLCD total length (m)
        StC_vt['B_Y'] = float_read(f.readline().split()[0])  #   2.1788     B_Y             - Y TLCD horizontal length (m)
        StC_vt['area_Y'] = float_read(f.readline().split()[0])  #   1.2252     area_Y          - Y TLCD cross-sectional area of vertical column (m^2)
        StC_vt['area_ratio_Y'] = float_read(f.readline().split()[0])  #   2.7232     area_ratio_Y    - Y TLCD cross-sectional area ratio (vertical column area divided by horizontal column area) (-)
        StC_vt['headLossCoeff_Y'] = float_read(f.readline().split()[0])  #   0.6433     headLossCoeff_Y - Y TLCD head loss coeff (-)
        StC_vt['rho_Y'] = float_read(f.readline().split()[0])  #       1000     rho_Y           - Y TLCD liquid density (kg/m^3)
        f.readline()    # PRESCRIBED TIME SERIES 
        StC_vt['PrescribedForcesCoord'] = int_read(f.readline().split()[0]) #        2   PrescribedForcesCoord- Prescribed forces are in global or local coordinates (switch) {1: global; 2: local}
        # TODO: read in prescribed force time series, for now we just point to absolute path of input file
        StC_vt['PrescribedForcesFile'] = os.path.join(fastdir, quoted_read(f.readline().split()[0])) # "Bld-TimeForceSeries.dat"  PrescribedForcesFile   - Time series force and moment (7 columns of time, FX, FY, FZ, MX, MY, MZ)
        f.readline()

    return StC_vt


def write_StC(fst_vt, StC_vt, StC_filename, *, FAST_runDirectory):

    sd_file = os.path.normpath(os.path.join(FAST_runDirectory, fst_vt['Fst']['ServoFile']))
    stc_file = os.path.join(os.path.dirname(sd_file), StC_filename)
    f = open(stc_file, 'w')
        
    f.write('------- STRUCTURAL CONTROL (StC) INPUT FILE ----------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
        
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['Echo'], 'Echo', '- Echo input data to "<rootname>.SD.ech" (flag)\n'))
        
    f.write('---------------------- StC DEGREES OF FREEDOM ----------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_DOF_MODE'], 'StC_DOF_MODE', '- DOF mode (switch) {0: No StC or TLCD DOF; 1: StC_X_DOF, StC_Y_DOF, and/or StC_Z_DOF (three independent StC DOFs); 2: StC_XY_DOF (Omni-Directional StC); 3: StC_XYZ_DOF (Omni-Directional StC); 5: TLCD; 6: Prescribed force/moment time series; 7: Force determined by external DLL}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['StC_X_DOF'], 'StC_X_DOF', '- DOF on or off for StC X (flag) [Used only when StC_DOF_MODE=1]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['StC_Y_DOF'], 'StC_Y_DOF', '- DOF on or off for StC Y (flag) [Used only when StC_DOF_MODE=1]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['StC_Z_DOF'], 'StC_Z_DOF', '- DOF on or off for StC Z (flag) [Used only when StC_DOF_MODE=1]\n'))
        
    f.write('---------------------- StC LOCATION ------------------------------------------- [relative to the reference origin of component attached to]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_P_X'], 'StC_P_X', '- At rest X position of StC (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_P_Y'], 'StC_P_Y', '- At rest Y position of StC (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_P_Z'], 'StC_P_Z', '- At rest Z position of StC (m)\n'))
        
    f.write('---------------------- StC INITIAL CONDITIONS --------------------------------- [used only when StC_DOF_MODE=1, 2, or 3]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_DSP'], 'StC_X_DSP', '- StC X initial displacement (m) [relative to at rest position]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_DSP'], 'StC_Y_DSP', '- StC Y initial displacement (m) [relative to at rest position]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_DSP'], 'StC_Z_DSP', '- StC Z initial displacement (m) [relative to at rest position; used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['StC_Z_PreLd'], 'StC_Z_PreLd', '- StC Z pre-load (N) {"gravity" to offset for gravity load; "none" or 0 to turn off} [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
        
    f.write('---------------------- StC CONFIGURATION -------------------------------------- [used only when StC_DOF_MODE=1, 2, or 3]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_PSP'], 'StC_X_PSP', '- Positive stop position (maximum X mass displacement) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_NSP'], 'StC_X_NSP', '- Negative stop position (minimum X mass displacement) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_PSP'], 'StC_Y_PSP', '- Positive stop position (maximum Y mass displacement) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_NSP'], 'StC_Y_NSP', '- Negative stop position (minimum Y mass displacement) (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_PSP'], 'StC_Z_PSP', '- Positive stop position (maximum Z mass displacement) (m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_NSP'], 'StC_Z_NSP', '- Negative stop position (minimum Z mass displacement) (m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
        
    f.write('---------------------- StC MASS, STIFFNESS, & DAMPING ------------------------- [used only when StC_DOF_MODE=1, 2, or 3]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_M'], 'StC_X_M', '- StC X mass (kg) [used only when StC_DOF_MODE=1 and StC_X_DOF=TRUE]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_M'], 'StC_Y_M', '- StC Y mass (kg) [used only when StC_DOF_MODE=1 and StC_Y_DOF=TRUE]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_M'], 'StC_Z_M', '- StC Z mass (kg) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Omni_M'], 'StC_Omni_M', '- StC omni mass (kg) [used only when StC_DOF_MODE=2 or 3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_K'], 'StC_X_K', '- StC X stiffness (N/m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_K'], 'StC_Y_K', '- StC Y stiffness (N/m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_K'], 'StC_Z_K', '- StC Z stiffness (N/m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_C'], 'StC_X_C', '- StC X damping (N/(m/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_C'], 'StC_Y_C', '- StC Y damping (N/(m/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_C'], 'StC_Z_C', '- StC Z damping (N/(m/s)) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_KS'], 'StC_X_KS', '- Stop spring X stiffness (N/m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_KS'], 'StC_Y_KS', '- Stop spring Y stiffness (N/m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_KS'], 'StC_Z_KS', '- Stop spring Z stiffness (N/m) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_CS'], 'StC_X_CS', '- Stop spring X damping (N/(m/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_CS'], 'StC_Y_CS', '- Stop spring Y damping (N/(m/s))\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_CS'], 'StC_Z_CS', '- Stop spring Z damping (N/(m/s)) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
        
    f.write('---------------------- StC USER-DEFINED SPRING FORCES ------------------------- [used only when StC_DOF_MODE=1, 2, or 3]\n')
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['Use_F_TBL'], 'Use_F_TBL', '- Use spring force from user-defined table (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['NKInpSt'], 'NKInpSt', '- Number of spring force input stations\n'))
        
    f.write('---------------------- StC SPRING FORCES TABLE -------------------------------- [used only when StC_DOF_MODE=1, 2, or 3]\n')
    f.write('X                F_X               Y              F_Y              Z              F_Z\n')
    f.write('(m)               (N)              (m)             (N)             (m)             (N)\n')
    table = StC_vt['SpringForceTable']
    for x, f_x, y, f_y, z, f_z in zip(table['X'],table['F_X'],table['Y'],table['F_Y'],table['Z'],table['F_Z']):
        row = [x, f_x, y, f_y, z, f_z]
        f.write(' '.join(['{: 2.8e}'.format(val) for val in row])+'\n')
        
    f.write('---------------------- StructUserProp CONTROL -------------------------------------------- [used only when StC_DOF_MODE=1, 2, 3, or 7]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_CMODE'],     'StC_CMODE',        '- Control mode (switch) {0:none; 1: Semi-Active Control Mode; 3: Active Control Mode through user subroutine; 4: Active Control Mode through Simulink (not available); 5: Active Control Mode through Bladed interface}\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_CChan'],     'StC_CChan',        '- Control channel group (1:10) for stiffness and damping (StC_[XYZ]_K, StC_[XYZ]_C, and StC_[XYZ]_Brake) (specify additional channels for blade instances of StC active control -- one channel per blade) [used only when StC_DOF_MODE=1, 2, 3, or 7, and StC_CMODE=4 or 5]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_SA_MODE'],   'StC_SA_MODE',      '- Semi-Active control mode {1: velocity-based ground hook control; 2: Inverse velocity-based ground hook control; 3: displacement-based ground hook control 4: Phase difference Algorithm with Friction Force 5: Phase difference Algorithm with Damping Force} (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_C_HIGH'],  'StC_X_C_HIGH',     '- StC X high damping for ground hook control\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_C_LOW'],   'StC_X_C_LOW',      '- StC X low damping for ground hook control\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_C_HIGH'],  'StC_Y_C_HIGH',     '- StC Y high damping for ground hook control\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_C_LOW'],   'StC_Y_C_LOW',      '- StC Y low damping for ground hook control\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_C_HIGH'],  'StC_Z_C_HIGH',     '- StC Z high damping for ground hook control [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_C_LOW'],   'StC_Z_C_LOW',      '- StC Z low damping for ground hook control  [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_X_C_BRAKE'], 'StC_X_C_BRAKE',    '- StC X high damping for braking the StC (Don''t use it now. should be zero)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Y_C_BRAKE'], 'StC_Y_C_BRAKE',    '- StC Y high damping for braking the StC (Don''t use it now. should be zero)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['StC_Z_C_BRAKE'], 'StC_Z_C_BRAKE',    '- StC Z high damping for braking the StC (Don''t use it now. should be zero) [used only when StC_DOF_MODE=1 and StC_Z_DOF=TRUE or when StC_DOF_MODE=3]\n'))

    f.write('---------------------- TLCD --------------------------------------------------- [used only when StC_DOF_MODE=5]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['L_X'], 'L_X', '- X TLCD total length (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['B_X'], 'B_X', '- X TLCD horizontal length (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['area_X'], 'area_X', '- X TLCD cross-sectional area of vertical column (m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['area_ratio_X'], 'area_ratio_X', '- X TLCD cross-sectional area ratio (vertical column area divided by horizontal column area) (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['headLossCoeff_X'], 'headLossCoeff_X', '- X TLCD head loss coeff (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['rho_X'], 'rho_X', '- X TLCD liquid density (kg/m^3)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['L_Y'], 'L_Y', '- Y TLCD total length (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['B_Y'], 'B_Y', '- Y TLCD horizontal length (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['area_Y'], 'area_Y', '- Y TLCD cross-sectional area of vertical column (m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['area_ratio_Y'], 'area_ratio_Y', '- Y TLCD cross-sectional area ratio (vertical column area divided by horizontal column area) (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['headLossCoeff_Y'], 'headLossCoeff_Y', '- Y TLCD head loss coeff (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(StC_vt['rho_Y'], 'rho_Y', '- Y TLCD liquid density (kg/m^3)\n'))
        
    f.write('---------------------- PRESCRIBED TIME SERIES --------------------------------- [used only when StC_DOF_MODE=6]\n')
    f.write('{:<22} {:<11} {:}'.format(StC_vt['PrescribedForcesCoord'], 'PrescribedForcesCoord',    '- Prescribed forces are in global or local coordinates (switch) {1: global; 2: local}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(StC_vt['PrescribedForcesFile'], 'PrescribedForcesFile', '- Time series force and moment (7 columns of time, FX, FY, FZ, MX, MY, MZ)\n'))
    f.write('-------------------------------------------------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()


def read_DISCON_in(fst_vt, *, FAST_directory):
    # Read the Bladed style Interface controller input file, intended for ROSCO https://github.com/NREL/ROSCO_toolbox

    fastdir = '' if FAST_directory is None else FAST_directory
    discon_in_file = os.path.normpath(os.path.join(fastdir, fst_vt['ServoDyn']['DLL_InFile']))

    if os.path.exists(discon_in_file):

        # Read DISCON infiles
        fst_vt['DISCON_in'] = read_DISCON(discon_in_file)

        # Some additional filename parsing
        discon_dir = os.path.dirname(discon_in_file)
        fst_vt['DISCON_in']['PerfFileName'] = os.path.abspath(os.path.join(discon_dir, fst_vt['DISCON_in']['PerfFileName']))

        # Try to read rotor performance data if it is available
        try:
            pitch_vector, tsr_vector, Cp_table, Ct_table, Cq_table = load_from_txt(fst_vt['DISCON_in']['PerfFileName'])

            RotorPerformance = ROSCO_turbine.RotorPerformance
            Cp = RotorPerformance(Cp_table, pitch_vector, tsr_vector)
            Ct = RotorPerformance(Ct_table, pitch_vector, tsr_vector)
            Cq = RotorPerformance(Cq_table, pitch_vector, tsr_vector)

            fst_vt['DISCON_in']['Cp'] = Cp
            fst_vt['DISCON_in']['Ct'] = Ct
            fst_vt['DISCON_in']['Cq'] = Cq
            fst_vt['DISCON_in']['Cp_pitch_initial_rad'] = pitch_vector
            fst_vt['DISCON_in']['Cp_TSR_initial'] = tsr_vector
            fst_vt['DISCON_in']['Cp_table'] = Cp_table
            fst_vt['DISCON_in']['Ct_table'] = Ct_table
            fst_vt['DISCON_in']['Cq_table'] = Cq_table
        except:
            print('WARNING: Cp table not loaded!')
            
        # Add some DISCON entries that might be needed within WISDEM        
        fst_vt['DISCON_in']['v_rated'] = 1.
        
    else:
        del fst_vt['DISCON_in']


def write_DISCON_in(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Generate Bladed style Interface controller input file, intended for ROSCO https://github.com/NREL/ROSCO_toolbox

    # Fill controller and turbine objects for ROSCO 
    # - controller
    controller = type('', (), {})()
        
    turbine = type('', (), {})()
    turbine.Cp = type('', (), {})()
    turbine.Ct = type('', (), {})()
    turbine.Cq = type('', (), {})()
    turbine.v_rated                 = fst_vt['DISCON_in']['v_rated']
    turbine.Cp                      = fst_vt['DISCON_in']['Cp']
    turbine.Ct                      = fst_vt['DISCON_in']['Ct']
    turbine.Cq                      = fst_vt['DISCON_in']['Cq']
    turbine.Cp_table                = fst_vt['DISCON_in']['Cp_table']
    turbine.Ct_table                = fst_vt['DISCON_in']['Ct_table']
    turbine.Cq_table                = fst_vt['DISCON_in']['Cq_table']
    turbine.pitch_initial_rad       = fst_vt['DISCON_in']['Cp_pitch_initial_rad']
    turbine.TSR_initial             = fst_vt['DISCON_in']['Cp_TSR_initial']
    turbine.TurbineName             = 'OpenFAST_IO Turbine'

    # Define DISCON infile paths
    fst_vt['ServoDyn']['DLL_InFile'] = FAST_namingOut + '_DISCON.IN'
    discon_in_file = os.path.join(FAST_runDirectory, fst_vt['ServoDyn']['DLL_InFile'])
    fst_vt['DISCON_in']['PerfFileName'] = FAST_namingOut + '_Cp_Ct_Cq.txt'
        
    # Write DISCON input files
    ROSCO_utilities.write_rotor_performance(
        turbine, 
        txt_filename=os.path.join(FAST_runDirectory, fst_vt['DISCON_in']['PerfFileName'])
        )
        
    ROSCO_utilities.write_DISCON(
        turbine,
        controller,
        param_file=discon_in_file, 
        txt_filename=fst_vt['DISCON_in']['PerfFileName'],
        rosco_vt=fst_vt['DISCON_in']
        )


def read_spd_trq(fst_vt, file, *, FAST_directory):
    '''
    read the speed-torque curve data to the fst_vt
    '''
    spd_trq = {}

    fastdir = '' if FAST_directory is None else FAST_directory
    f = open(os.path.normpath(os.path.join(fastdir, file)))

    spd_trq['header'] = f.readline()

    # handle arbritraty number of rows and two columns: RPM and Torque
    data = f.readlines()
    spd_trq['RPM'] = [float(line.split()[0]) for line in data]
    spd_trq['Torque'] = [float(line.split()[1]) for line in data]
    f.close()

    fst_vt['spd_trq'] = spd_trq


def write_spd_trq(fst_vt, *, FAST_runDirectory):
    # generate the spd_trq.dat file when VSContrl == 3
    spd_trq_file = os.path.join(FAST_runDirectory, 'spd_trq.dat')
    f = open(spd_trq_file, 'w')

    f.write('{:}'.format(fst_vt['spd_trq']['header'], '\n'))
    for i in range(len(fst_vt['spd_trq']['RPM'])):
        f.write('{:<22f} {:<22f} {:}'.format(fst_vt['spd_trq']['RPM'][i], fst_vt['spd_trq']['Torque'][i], '\n'))
