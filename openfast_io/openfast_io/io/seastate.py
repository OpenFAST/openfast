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

from openfast_io.parsing import bool_read, float_read, int_read, quoted_read
from openfast_io.io.outlist import get_outlist, read_outlist_freeForm
import os


def read_SeaState(fst_vt, ss_file):

    f = open(ss_file)

    f.readline()
    f.readline()

    fst_vt['SeaState']['Echo'] = bool_read(f.readline().split()[0])
    # ENVIRONMENTAL CONDITIONS
    f.readline()
    fst_vt['SeaState']['WtrDens'] = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WtrDpth'] = float_read(f.readline().split()[0])
    fst_vt['SeaState']['MSL2SWL'] = float_read(f.readline().split()[0])

    # SPATIAL DISCRETIZATION
    f.readline()
    fst_vt['SeaState']['X_HalfWidth']  = float_read(f.readline().split()[0])
    fst_vt['SeaState']['Y_HalfWidth']  = float_read(f.readline().split()[0])
    fst_vt['SeaState']['Z_Depth']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['NX']           = int_read(f.readline().split()[0])
    fst_vt['SeaState']['NY']           = int_read(f.readline().split()[0])
    fst_vt['SeaState']['NZ']           = int_read(f.readline().split()[0])

    # WAVES
    f.readline()
    fst_vt['SeaState']['WaveMod']       = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveStMod']     = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WvCrntMod']     = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveTMax']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveDT']        = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveHs']        = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveTp']        = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WavePkShp']     = float_read(f.readline().split()[0]) # default
    fst_vt['SeaState']['WvLowCOff']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WvHiCOff']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveDir']       = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveDirMod']    = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveDirSpread'] = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveNDir']      = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveDirRange']  = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveSeed1']     = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveSeed2']     = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveNDAmp']     = bool_read(f.readline().split()[0])
    fst_vt['SeaState']['WvKinFile']     = quoted_read(f.readline().split()[0])

    # 2ND-ORDER WAVES
    f.readline()
    fst_vt['SeaState']['WvDiffQTF']     = bool_read(f.readline().split()[0])
    fst_vt['SeaState']['WvSumQTF']      = bool_read(f.readline().split()[0])
    fst_vt['SeaState']['WvLowCOffD']    = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WvHiCOffD']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WvLowCOffS']    = float_read(f.readline().split()[0])
    fst_vt['SeaState']['WvHiCOffS']     = float_read(f.readline().split()[0])
        
    # CONSTRAINED WAVE
    f.readline()
    fst_vt['SeaState']['ConstWaveMod'] = int_read(f.readline().split()[0])
    fst_vt['SeaState']['CrestHmax']    = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CrestTime']    = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CrestXi']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CrestYi']      = float_read(f.readline().split()[0])

    # CURRENT
    f.readline()
    fst_vt['SeaState']['CurrMod']       = int_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrSSV0']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrSSDir']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrNSRef']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrNSV0']      = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrNSDir']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrDIV']       = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrDIDir']     = float_read(f.readline().split()[0])
    fst_vt['SeaState']['CurrFile']      = quoted_read(f.readline().split()[0])

    # MacCamy-Fuchs Diffraction Model
    f.readline()
    fst_vt['SeaState']['MCFD']     = float_read(f.readline().split()[0])

    # OUTPUT
    f.readline()
    fst_vt['SeaState']['SeaStSum']     = bool_read(f.readline().split()[0])
    fst_vt['SeaState']['OutSwtch']     = int_read(f.readline().split()[0])
    fst_vt['SeaState']['OutFmt']       = quoted_read(f.readline().split()[0])
    fst_vt['SeaState']['OutSFmt']      = quoted_read(f.readline().split()[0])
    fst_vt['SeaState']['NWaveElev']    = int_read(f.readline().split()[0])
    fst_vt['SeaState']['WaveElevxi']   = [float_read(idx.strip()) for idx in f.readline().split('WaveElevxi')[0].replace(',',' ').split()]
    fst_vt['SeaState']['WaveElevyi']   = [float_read(idx.strip()) for idx in f.readline().split('WaveElevyi')[0].replace(',',' ').split()]
    fst_vt['SeaState']['NWaveKin']     = int_read(f.readline().split()[0])
    NWaveKin = fst_vt['SeaState']['NWaveKin']
    if NWaveKin:
        fst_vt['SeaState']['WaveKinxi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinxi')[0].replace(',',' ').split()]
        fst_vt['SeaState']['WaveKinyi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinyi')[0].replace(',',' ').split()]
        fst_vt['SeaState']['WaveKinzi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinzi')[0].replace(',',' ').split()]
    else:
        [f.readline() for i in range(3)]
        # Unused, filled with dummy location
        fst_vt['SeaState']['WaveKinxi'] = [0]
        fst_vt['SeaState']['WaveKinyi'] = [0]
        fst_vt['SeaState']['WaveKinzi'] = [0]


    # SeaState Outlist
    f.readline()
    read_outlist_freeForm(fst_vt, f,'SeaState')

    f.close()


def write_SeaState(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    # Generate SeaState input file
    fst_vt['Fst']['SeaStFile'] = FAST_namingOut + '_SeaState.dat'
    hd_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['SeaStFile'])
    f = open(hd_file, 'w')

    f.write('------- SeaState Input File --------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['Echo'], 'Echo', '- Echo the input file data (flag)\n'))

    f.write('---------------------- ENVIRONMENTAL CONDITIONS --------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WtrDens'],'WtrDens', '- Water density (kg/m^3)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WtrDpth'],'WtrDpth', '- Water depth (meters) relative to MSL\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['MSL2SWL'],'MSL2SWL', '- Offset between still-water level and mean sea level (meters) [positive upward; unused when WaveMod = 6; must be zero if PotMod=1 or 2]\n'))


    f.write('---------------------- SPATIAL DISCRETIZATION ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['X_HalfWidth'], 'X_HalfWidth', '– Half-width of the domain in the X direction (m) [>0, NOTE: X[nX] = nX*dX, where nX = {-NX+1,-NX+2,…,NX-1} and dX = X_HalfWidth/(NX-1)]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['Y_HalfWidth'], 'Y_HalfWidth', '– Half-width of the domain in the Y direction (m) [>0, NOTE: Y[nY] = nY*dY, where nY = {-NY+1,-NY+2,…,NY-1} and dY = Y_HalfWidth/(NY-1)]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['Z_Depth'], 'Z_Depth', '– Depth of the domain the Z direction (m) relative to SWL [0 < Z_Depth <= WtrDpth+MSL2SWL; "default": Z_Depth = WtrDpth+MSL2SWL; Z[nZ] = ( COS( nZ*dthetaZ ) – 1 )*Z_Depth, where nZ = {0,1,…NZ-1} and dthetaZ = pi/( 2*(NZ-1) )]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['NX'], 'NX', '– Number of nodes in half of the X-direction domain (-) [>=2]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['NY'], 'NY', '– Number of nodes in half of the Y-direction domain (-) [>=2]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['NZ'], 'NZ', '– Number of nodes in the Z direction (-) [>=2]\n'))

    f.write('---------------------- WAVES ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveMod'], 'WaveMod', '- Incident wave kinematics model {0: none=still water, 1: regular (periodic), 1P#: regular with user-specified phase, 2: JONSWAP/Pierson-Moskowitz spectrum (irregular), 3: White noise spectrum (irregular), 4: user-defined spectrum from routine UserWaveSpctrm (irregular), 5: Externally generated wave-elevation time series, 6: Externally generated full wave-kinematics time series [option 6 is invalid for PotMod/=0]} (switch)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WaveStMod'], 'WaveStMod', '- Model for stretching incident wave kinematics to instantaneous free surface {0: none=no stretching, 1: vertical stretching, 2: extrapolation stretching, 3: Wheeler stretching} (switch)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WvCrntMod'], 'WvCrntMod', '- Combined wave-current modeling option {0: simple superposition, 1: include Doppler effect, 2: include both Doppler effect and wave amplitude/spectrum scaling} (switch) [unused when WaveMod=0 or WaveMod=6. Also unused when there is no current from SeaState (CurrMod=0) or from InflowWind if MHK.]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveTMax'], 'WaveTMax', '- Analysis time for incident wave calculations (sec) [unused when WaveMod=0; determines WaveDOmega=2Pi/WaveTMax in the IFFT]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveDT'], 'WaveDT', '- Time step for incident wave calculations     (sec) [unused when WaveMod=0 or 7; 0.1<=WaveDT<=1.0 recommended; determines WaveOmegaMax=Pi/WaveDT in the IFFT]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveHs'], 'WaveHs', '- Significant wave height of incident waves (meters) [used only when WaveMod=1, 2, or 3]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveTp'], 'WaveTp', '- Peak-spectral period of incident waves       (sec) [used only when WaveMod=1 or 2]\n'))
    if isinstance(fst_vt['SeaState']['WavePkShp'], float):
        if fst_vt['SeaState']['WavePkShp'] == 0.:
            WavePkShp = 'Default'
        else: 
            WavePkShp = fst_vt['SeaState']['WavePkShp']
    else:
        WavePkShp = fst_vt['SeaState']['WavePkShp']
    f.write('{:<22} {:<11} {:}'.format(WavePkShp, 'WavePkShp', '- Peak-shape parameter of incident wave spectrum (-) or DEFAULT (string) [used only when WaveMod=2; use 1.0 for Pierson-Moskowitz]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvLowCOff'], 'WvLowCOff', '- Low  cut-off frequency or lower frequency limit of the wave spectrum beyond which the wave spectrum is zeroed (rad/s) [unused when WaveMod=0, 1, or 6]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvHiCOff'], 'WvHiCOff', '- High cut-off frequency or upper frequency limit of the wave spectrum beyond which the wave spectrum is zeroed (rad/s) [unused when WaveMod=0, 1, or 6]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveDir'], 'WaveDir', '- Incident wave propagation heading direction                         (degrees) [unused when WaveMod=0, 6 or 7]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WaveDirMod'], 'WaveDirMod', '- Directional spreading function {0: none, 1: COS2S}                  (-)       [only used when WaveMod=2,3, or 4; must be 0 if WvCrntMod/=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveDirSpread'], 'WaveDirSpread', '- Wave direction spreading coefficient ( > 0 )                        (-)       [only used when WaveMod=2,3, or 4 and WaveDirMod=1]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WaveNDir'], 'WaveNDir', '- Number of wave directions                                           (-)       [only used when WaveMod=2,3, or 4 and WaveDirMod=1; odd number only]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveDirRange'], 'WaveDirRange', '- Range of wave directions (full range: WaveDir +/- 1/2*WaveDirRange) (degrees) [only used when WaveMod=2,3,or 4 and WaveDirMod=1]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WaveSeed1'], 'WaveSeed(1)', '- First  random seed of incident waves [-2147483648 to 2147483647]    (-)       [unused when WaveMod=0, 5, or 6]\n'))
        
    try:
        seed2 = int(fst_vt['SeaState']['WaveSeed2'])
        f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['WaveSeed2'], 'WaveSeed(2)', '- Second random seed of incident waves [-2147483648 to 2147483647]    (-)       [unused when WaveMod=0, 5, or 6]\n'))
    except ValueError:
        f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveSeed2'], 'WaveSeed(2)', '- Second random seed of incident waves [-2147483648 to 2147483647]    (-) for intrinsic pRNG, or an alternative pRNG: "RanLux" (-) [unused when WaveMod=0, 5, or 6]\n'))
            
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['WaveNDAmp'], 'WaveNDAmp', '- Flag for normally distributed amplitudes                            (flag)    [only used when WaveMod=2, 3, or 4]\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['SeaState']['WvKinFile']+'"', 'WvKinFile', '- Root name of externally generated wave data file(s)        (quoted string)    [used only when WaveMod=5, 6 or 7]\n'))
    f.write('---------------------- 2ND-ORDER WAVES ----------------------------------------- [unused with WaveMod=0 or 6]\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvDiffQTF'], 'WvDiffQTF', '- Full difference-frequency 2nd-order wave kinematics (flag) [Must be false if WvCrntMod/=0]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvSumQTF'], 'WvSumQTF', '- Full summation-frequency  2nd-order wave kinematics (flag) [Must be false if WvCrntMod/=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvLowCOffD'], 'WvLowCOffD', '- Low  frequency cutoff used in the difference-frequencies (rad/s) [Only used with a difference-frequency method]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvHiCOffD'], 'WvHiCOffD', '- High frequency cutoff used in the difference-frequencies (rad/s) [Only used with a difference-frequency method]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvLowCOffS'], 'WvLowCOffS', '- Low  frequency cutoff used in the summation-frequencies  (rad/s) [Only used with a summation-frequency  method]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['WvHiCOffS'], 'WvHiCOffS', '- High frequency cutoff used in the summation-frequencies  (rad/s) [Only used with a summation-frequency  method]\n'))
    f.write('---------------------- CONSTRAINED WAVES ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['ConstWaveMod'], 'ConstWaveMod', '- Constrained wave model: 0=none; 1=Constrained wave with specified crest elevation, alpha; 2=Constrained wave with guaranteed peak-to-trough crest height, HCrest (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CrestHmax'], 'CrestHmax', '- Crest height (2*alpha for ConstWaveMod=1 or HCrest for ConstWaveMod=2), must be larger than WaveHs (m) [unused when ConstWaveMod=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CrestTime'], 'CrestTime', '- Time at which the crest appears (s) [unused when ConstWaveMod=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CrestXi'], 'CrestXi', '- X-position of the crest.   (m)     [unused when ConstWaveMod=0]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CrestYi'], 'CrestYi', '- Y-position of the crest.   (m)     [unused when ConstWaveMod=0]\n'))
    f.write('---------------------- CURRENT ------------------------------------------------- [unused with WaveMod=6]\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['CurrMod'], 'CurrMod', '- Current profile model {0: none=no current, 1: standard, 2: user-defined from routine UserCurrent, 3: user-defined from ASCII profile file} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrSSV0'], 'CurrSSV0', '- Sub-surface current velocity at still water level  (m/s) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrSSDir'], 'CurrSSDir', '- Sub-surface current heading direction (degrees) or DEFAULT (string) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrNSRef'], 'CurrNSRef', '- Near-surface current reference depth            (meters) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrNSV0'], 'CurrNSV0', '- Near-surface current velocity at still water level (m/s) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrNSDir'], 'CurrNSDir', '- Near-surface current heading direction         (degrees) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrDIV'], 'CurrDIV', '- Depth-independent current velocity                 (m/s) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['CurrDIDir'], 'CurrDIDir', '- Depth-independent current heading direction    (degrees) [used only when CurrMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['SeaState']['CurrFile']+'"', 'CurrFile', '- User-defined current profile file (ASCII depth, x-velocity, y-velocity table) [used only when CurrMod=3]\n'))
    f.write('---------------------- MacCamy-Fuchs Diffraction Model -------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SeaState']['MCFD'],'MCFD', '- MacCamy-Fuchs member radius (ignored if radius <= 0) [must be 0 when WaveMod 0 or 6] \n'))
    f.write('---------------------- OUTPUT --------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['SeaStSum'], 'SeaStSum', '- Output a summary file [flag]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['OutSwtch'], 'OutSwtch','- Output requested channels to: [1=SeaState.out, 2=GlueCode.out, 3=both files]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['OutFmt'], 'OutFmt','- Output format for numerical results (quoted string) [not checked for validity!]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SeaState']['OutSFmt'], 'OutSFmt','- Output format for header strings (quoted string) [not checked for validity!]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['NWaveElev'], 'NWaveElev','- Number of points where the incident wave elevations can be computed (-)       [maximum of 9 output locations]\n'))
    f.write('{:<22} {:<11} {:}'.format(", ".join([f'{float(val):f}' for val in fst_vt['SeaState']['WaveElevxi']]), 'WaveElevxi', '- List of xi-coordinates for points where the incident wave elevations can be output (meters) [NWaveElev points, separated by commas or white space; usused if NWaveElev = 0]\n'))
    f.write('{:<22} {:<11} {:}'.format(", ".join([f'{float(val):f}' for val in fst_vt['SeaState']['WaveElevyi']]), 'WaveElevyi', '- List of yi-coordinates for points where the incident wave elevations can be output (meters) [NWaveElev points, separated by commas or white space; usused if NWaveElev = 0]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SeaState']['NWaveKin'], 'NWaveKin','- Number of points where the wave kinematics can be output (-)       [maximum of 9 output locations]\n'))
        
    if fst_vt['SeaState']['NWaveKin'] > 0 :
        f.write('{:<22} {:<11} {:}'.format(", ".join([f'{val:f}' for val in fst_vt['SeaState']['WaveKinxi']]), 'WaveKinxi', '- List of xi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))
        f.write('{:<22} {:<11} {:}'.format(", ".join([f'{val:f}' for val in fst_vt['SeaState']['WaveKinyi']]), 'WaveKinyi', '- List of yi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))
        f.write('{:<22} {:<11} {:}'.format(", ".join([f'{val:f}' for val in fst_vt['SeaState']['WaveKinzi']]), 'WaveKinzi', '- List of zi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))
    else:
        f.write('{:<11} {:}'.format('WaveKinxi', '- List of xi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))
        f.write('{:<11} {:}'.format('WaveKinyi', '- List of yi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))
        f.write('{:<11} {:}'.format('WaveKinzi', '- List of zi-coordinates for points where the wave kinematics can be output (meters) [NWaveKin points, separated by commas or white space; usused if NWaveKin = 0]\n'))

    f.write('---------------------- OUTPUT CHANNELS -----------------------------------------\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['SeaState'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
            
    f.write('END of output channels and end of file. (the word "END" must appear in the first 3 columns of this line)\n')
        
    f.close()
