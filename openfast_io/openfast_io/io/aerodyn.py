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

from openfast_io.parsing import bool_read, fix_path, float_default_out, float_read, int_read, quoted_read, readline_filterComments
from openfast_io.io.outlist import get_outlist, read_outlist
import os
import copy
import numpy as np
import random
import time


def read_AeroDyn(fst_vt, *, FAST_directory):
    # AeroDyn v15.03

    fastdir = '' if FAST_directory is None else FAST_directory
    ad_file = os.path.join(fastdir, fst_vt['Fst']['AeroFile'])
    f = open(ad_file)

    # General Option
    f.readline()
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['Echo']          = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['DTAero']        = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['Wake_Mod']       = int(f.readline().split()[0])
    fst_vt['AeroDyn']['TwrPotent']     = int(f.readline().split()[0])
    fst_vt['AeroDyn']['TwrShadow']     = int(f.readline().split()[0])
    fst_vt['AeroDyn']['TwrAero']       = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['GSPotent']      = int(f.readline().split()[0])
    fst_vt['AeroDyn']['GSShadow']      = int(f.readline().split()[0])
    fst_vt['AeroDyn']['GSAero']        = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['CavitCheck']    = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['NacelleDrag']      = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['CompAA']        = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['AA_InputFile']  = f.readline().split()[0]

    # Environmental Conditions
    f.readline()
    fst_vt['AeroDyn']['AirDens']        = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['KinVisc']        = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SpdSound']       = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['Patm']           = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['Pvap']           = float_read(f.readline().split()[0])
    #fst_vt['AeroDyn']['FluidDepth']           = float_read(f.readline().split()[0])

    f.readline()
    fst_vt['AeroDyn']['BEM_Mod']           = int(f.readline().split()[0])

    # Blade-Element/Momentum Theory Options
    f.readline()
    fst_vt['AeroDyn']['Skew_Mod']             = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SkewMomCorr']         = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SkewRedistr_Mod']     = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SkewRedistrFactor']   = float_read(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['TipLoss']               = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['HubLoss']               = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['TanInd']                = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['AIDrag']                = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['TIDrag']                = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['IndToler']              = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['MaxIter']               = int(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['SectAvg']               = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SectAvgWeighting']      = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SectAvgNPoints']        = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SectAvgPsiBwd']         = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['SectAvgPsiFwd']         = float_read(f.readline().split()[0])


    # Dynamic Blade-Element/Momentum Theory Options 
    f.readline()
    fst_vt['AeroDyn']['DBEMT_Mod']          = int(f.readline().split()[0])
    fst_vt['AeroDyn']['tau1_const']         = float_read(f.readline().split()[0])

    # Olaf -- cOnvecting LAgrangian Filaments (Free Vortex Wake) Theory Options
    f.readline()
    fst_vt['AeroDyn']['OLAFInputFileName']  = quoted_read(f.readline().split()[0])
        
    # Unsteady Airfoil Aerodynamics Options
    f.readline()
    fst_vt['AeroDyn']['AoA34']                  = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['UA_Mod']                  = int(f.readline().split()[0])
    fst_vt['AeroDyn']['FLookup']                = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['IntegrationMethod']      = int(f.readline().split()[0])
        
    file_pos = f.tell()
    line = f.readline()
    if 'UAStartRad' in line:
        fst_vt['AeroDyn']['UAStartRad']             = float_read(line.split()[0])
    else:
        f.seek(file_pos)
        
    file_pos = f.tell()
    line = f.readline()
    if 'UAEndRad' in line:
        fst_vt['AeroDyn']['UAEndRad']             = float_read(line.split()[0])
    else:
        f.seek(file_pos)


    # Airfoil Information
    f.readline()
    fst_vt['AeroDyn']['AFTabMod']         = int(f.readline().split()[0])
    fst_vt['AeroDyn']['InCol_Alfa']       = int(f.readline().split()[0])
    fst_vt['AeroDyn']['InCol_Cl']         = int(f.readline().split()[0])
    fst_vt['AeroDyn']['InCol_Cd']         = int(f.readline().split()[0])
    fst_vt['AeroDyn']['InCol_Cm']         = int(f.readline().split()[0])
    fst_vt['AeroDyn']['InCol_Cpmin']      = int(f.readline().split()[0])
    fst_vt['AeroDyn']['NumAFfiles']       = int(f.readline().split()[0])
    fst_vt['AeroDyn']['AFNames']          = [None] * fst_vt['AeroDyn']['NumAFfiles']
    fastdir = '' if FAST_directory is None else FAST_directory
    for i in range(fst_vt['AeroDyn']['NumAFfiles']):
        af_filename = fix_path(f.readline().split()[0])[1:-1]
        fst_vt['AeroDyn']['AFNames'][i]   = os.path.abspath(os.path.join(fastdir, fst_vt['Fst']['AeroFile_path'], af_filename))

    # Rotor/Blade Properties
    f.readline()
    fst_vt['AeroDyn']['UseBlCm']        = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['ADBlFile1']      = quoted_read(f.readline().split()[0])
    fst_vt['AeroDyn']['ADBlFile2']      = quoted_read(f.readline().split()[0])
    fst_vt['AeroDyn']['ADBlFile3']      = quoted_read(f.readline().split()[0])

    # Hub, nacelle, and tail fin aerodynamics
    f.readline()
    fst_vt['AeroDyn']['VolHub'] = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['HubCenBx'] = float_read(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['VolNac'] = float_read(f.readline().split()[0])
    # data = [float(val) for val in f.readline().split(',')]
    fst_vt['AeroDyn']['NacCenB'] = [idx.strip() for idx in f.readline().split('NacCenB')[0].split(',')]

    fst_vt['AeroDyn']['NacArea'] = [idx.strip() for idx in f.readline().split('NacArea')[0].split(',')]
    fst_vt['AeroDyn']['NacCd'] = [idx.strip() for idx in f.readline().split('NacCd')[0].split(',')]
    fst_vt['AeroDyn']['NacDragAC'] = [idx.strip() for idx in f.readline().split('NacDragAC')[0].split(',')]
    f.readline()
    fst_vt['AeroDyn']['TFinAero'] = bool_read(f.readline().split()[0])
    tfa_filename = fix_path(f.readline().split()[0])[1:-1]
    fst_vt['AeroDyn']['TFinFile'] = os.path.abspath(os.path.join(fastdir, tfa_filename))

    # Tower Influence and Aerodynamics
    f.readline()
    fst_vt['AeroDyn']['NumTwrNds']      = int(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['TwrElev'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrDiam'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrCd'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrTI'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrCb'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrCp'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    fst_vt['AeroDyn']['TwrCa'] = [None]*fst_vt['AeroDyn']['NumTwrNds']
    for i in range(fst_vt['AeroDyn']['NumTwrNds']):
        data = [float(val) for val in f.readline().split()]
        fst_vt['AeroDyn']['TwrElev'][i] = data[0] 
        fst_vt['AeroDyn']['TwrDiam'][i] = data[1] 
        fst_vt['AeroDyn']['TwrCd'][i]   = data[2]
        fst_vt['AeroDyn']['TwrTI'][i]   = data[3]
        fst_vt['AeroDyn']['TwrCb'][i]   = data[4]
        fst_vt['AeroDyn']['TwrCp'][i]   = data[5]
        fst_vt['AeroDyn']['TwrCa'][i]   = data[6]

    # Generalized support structure joints
    f.readline()
    fst_vt['AeroDyn']['NumGSJoints']    = int(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['GSJointID'] = [None]*fst_vt['AeroDyn']['NumGSJoints']
    fst_vt['AeroDyn']['GSJointXi'] = [None]*fst_vt['AeroDyn']['NumGSJoints']
    fst_vt['AeroDyn']['GSJointYi'] = [None]*fst_vt['AeroDyn']['NumGSJoints']
    fst_vt['AeroDyn']['GSJointZi'] = [None]*fst_vt['AeroDyn']['NumGSJoints']
    for i in range(fst_vt['AeroDyn']['NumGSJoints']):
        data = [float(val) for val in f.readline().split()]
        fst_vt['AeroDyn']['GSJointID'][i] = int(data[0])
        fst_vt['AeroDyn']['GSJointXi'][i] = data[1]
        fst_vt['AeroDyn']['GSJointYi'][i] = data[2]
        fst_vt['AeroDyn']['GSJointZi'][i] = data[3]

    # Generalized support structure members
    f.readline()
    fst_vt['AeroDyn']['NumGSMembers']   = int(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['GSMemberID']  = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMJointID1'] = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMJointID2'] = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMDia1']     = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMDia2']     = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMCd1']      = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMCd2']      = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMTI1']      = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMTI2']      = [None]*fst_vt['AeroDyn']['NumGSMembers']
    fst_vt['AeroDyn']['GSMDiv']      = [None]*fst_vt['AeroDyn']['NumGSMembers']
    for i in range(fst_vt['AeroDyn']['NumGSMembers']):
        data = [float(val) for val in f.readline().split()]
        fst_vt['AeroDyn']['GSMemberID'][i]  = int(data[0])
        fst_vt['AeroDyn']['GSMJointID1'][i] = int(data[1])
        fst_vt['AeroDyn']['GSMJointID2'][i] = int(data[2])
        fst_vt['AeroDyn']['GSMDia1'][i]     = data[3]
        fst_vt['AeroDyn']['GSMDia2'][i]     = data[4]
        fst_vt['AeroDyn']['GSMCd1'][i]      = data[5]
        fst_vt['AeroDyn']['GSMCd2'][i]      = data[6]
        fst_vt['AeroDyn']['GSMTI1'][i]      = data[7]
        fst_vt['AeroDyn']['GSMTI2'][i]      = data[8]
        fst_vt['AeroDyn']['GSMDiv'][i]      = data[9]

    # Outputs
    f.readline()
    fst_vt['AeroDyn']['SumPrint']    = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['NBlOuts']     = int(f.readline().split()[0])
    fst_vt['AeroDyn']['BlOutNd']     = [idx.strip() for idx in f.readline().split('BlOutNd')[0].split(',')]
    fst_vt['AeroDyn']['NTwOuts']     = int(f.readline().split()[0])
    fst_vt['AeroDyn']['TwOutNd']     = [idx.strip() for idx in f.readline().split('TwOutNd')[0].split(',')]

    # AeroDyn Outlist
    f.readline()

    read_outlist(fst_vt, f,'AeroDyn')


    # AeroDyn optional outlist
    try:
        f.readline()
        fst_vt['AeroDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
        fst_vt['AeroDyn']['BldNd_BlOutNd']    = f.readline().split()[0]

        f.readline()
        read_outlist(fst_vt, f,'AeroDyn_Nodes')
    except:
        # The optinal outlist does not exist.
        None

    f.close()

    # Improved handling for multiple AeroDyn blade files
    ad_bld_file1 = os.path.join(fastdir, fst_vt['Fst']['AeroFile_path'], fst_vt['AeroDyn']['ADBlFile1'])
    ad_bld_file2 = os.path.join(fastdir, fst_vt['Fst']['AeroFile_path'], fst_vt['AeroDyn']['ADBlFile2'])
    ad_bld_file3 = os.path.join(fastdir, fst_vt['Fst']['AeroFile_path'], fst_vt['AeroDyn']['ADBlFile3'])

    if ad_bld_file1 == ad_bld_file2 and ad_bld_file1 == ad_bld_file3:
        # all blades are identical
        read_AeroDynBlade(fst_vt, ad_bld_file1, BladeNumber=0, FAST_directory=FAST_directory)
        # Copy data into the generic AeroDynBlade
        fst_vt['AeroDynBlade'] = fst_vt['AeroDynBlade'][0]
    elif fst_vt['ElastoDyn']['NumBl'] == 2 and ad_bld_file1 == ad_bld_file2:
        # 2 blades are identical
        read_AeroDynBlade(fst_vt, ad_bld_file1, BladeNumber=0, FAST_directory=FAST_directory)
        fst_vt['AeroDynBlade'] = fst_vt['AeroDynBlade'][0]
    else:
        # all blades are different
        read_AeroDynBlade(fst_vt, ad_bld_file1, BladeNumber=0, FAST_directory=FAST_directory)
        if fst_vt['ElastoDyn']['NumBl'] > 1:
            read_AeroDynBlade(fst_vt, ad_bld_file2, BladeNumber=1, FAST_directory=FAST_directory)
        if fst_vt['ElastoDyn']['NumBl'] > 2:
            read_AeroDynBlade(fst_vt, ad_bld_file3, BladeNumber=2, FAST_directory=FAST_directory)
        else:
            # we have a single blade
            fst_vt['AeroDynBlade'] = fst_vt['AeroDynBlade'][0]

    read_AeroDynPolar(fst_vt)
    read_AeroDynCoord(fst_vt)
    olaf_filename = os.path.join(fastdir, fst_vt['AeroDyn']['OLAFInputFileName'])
    if os.path.isfile(olaf_filename):
        read_AeroDynOLAF(fst_vt, olaf_filename, FAST_directory=FAST_directory)


def write_AeroDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # AeroDyn v15.03

    # Generate AeroDyn v15 blade input file
    if isinstance(fst_vt['AeroDynBlade'], list):
        for i_adBld, adBld in enumerate(fst_vt['AeroDynBlade']):
            fst_vt['AeroDyn']['ADBlFile%d'%(i_adBld+1)] = FAST_namingOut + '_AeroDyn_blade_%d.dat'%(i_adBld+1)
            write_AeroDynBlade(fst_vt, bldInd = i_adBld, FAST_runDirectory=FAST_runDirectory)

    elif isinstance(fst_vt['AeroDynBlade'], dict):
        fst_vt['AeroDyn']['ADBlFile1'] = FAST_namingOut + '_AeroDyn_blade.dat'
        fst_vt['AeroDyn']['ADBlFile2'] = fst_vt['AeroDyn']['ADBlFile1']
        fst_vt['AeroDyn']['ADBlFile3'] = fst_vt['AeroDyn']['ADBlFile1']
        write_AeroDynBlade(fst_vt, FAST_runDirectory=FAST_runDirectory)


    # self.write_AeroDynBlade()

    # Generate AeroDyn v15 polars
    write_AeroDynPolar(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)
        
    # Generate AeroDyn v15 airfoil coordinates
    # some polars may have airfoil coordinates, need to account for all possible scenarios
    if any([fst_vt['AeroDyn']['af_data'][i][0]['NumCoords'] != '0' for i in range(len(fst_vt['AeroDyn']['af_data']))]):
        af_coords = [i for i in range(len(fst_vt['AeroDyn']['af_data'])) if fst_vt['AeroDyn']['af_data'][i][0]['NumCoords'] != '0']
        write_AeroDynCoord(fst_vt, af_coords, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)
        
    if fst_vt['AeroDyn']['Wake_Mod'] == 3:
        if fst_vt['AeroDyn']['UA_Mod'] > 0:
            raise Exception('OLAF is called with unsteady airfoil aerodynamics, but OLAF currently only supports UA_Mod == 0') #TODO: need to check if this holds true now
        write_OLAF(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)

    # Generate AeroDyn v15.03 input file
    fst_vt['Fst']['AeroFile'] = FAST_namingOut + '_AeroDyn.dat'
    ad_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['AeroFile'])
    f = open(ad_file, 'w')

    f.write('------- AERODYN15 INPUT FILE ------------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('======  General Options  ============================================================================\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['Echo'], 'Echo', '- Echo the input to "<rootname>.AD.ech"?  (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['DTAero'], 'DTAero', '- Time interval for aerodynamic calculations {or "default"} (s)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['Wake_Mod'], 'Wake_Mod', '- Wake/induction model (switch) {0=none, 1=BEMT, 3=OLAF} [Wake_Mod cannot be 2 or 3 when linearizing]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['TwrPotent'], 'TwrPotent', '- Type tower influence on wind based on potential flow around the tower (switch) {0=none, 1=baseline potential flow, 2=potential flow with Bak correction}\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['TwrShadow'], 'TwrShadow', '- Calculate tower influence on wind based on downstream tower shadow (switch) {0=none, 1=Powles model, 2=Eames model}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['TwrAero'], 'TwrAero', '- Calculate tower aerodynamic loads? (flag)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['GSPotent'], 'GSPotent', '- Type of general support structure influence on wind based on potential flow around the member (switch) {0=none, 1=baseline potential flow, 2=potential flow with Bak correction}\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['GSShadow'], 'GSShadow', '- Calculate general support structure influence on wind based on downstream shadow (switch) {0=none, 1=Powles model, 2=Eames model}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['GSAero'], 'GSAero', '- Calculate general support structure aerodynamic loads? (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['CavitCheck'], 'CavitCheck', '- Perform cavitation check? (flag) [UA_Mod must be 0 when CavitCheck=true]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['NacelleDrag'], 'NacelleDrag', '- Include Nacelle Drag effects? (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['CompAA'], 'CompAA', '- Flag to compute AeroAcoustics calculation [used only when Wake_Mod = 1 or 2]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['AA_InputFile'], 'AA_InputFile', '- AeroAcoustics input file [used only when CompAA=true]\n'))
    f.write('======  Environmental Conditions  ===================================================================\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['AirDens'], 'AirDens', '- Air density (kg/m^3)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['KinVisc'], 'KinVisc', '- Kinematic viscosity of working fluid (m^2/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SpdSound'], 'SpdSound', '- Speed of sound in working fluid (m/s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['Patm'], 'Patm', '- Atmospheric pressure (Pa) [used only when CavitCheck=True]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['Pvap'], 'Pvap', '- Vapour pressure of working fluid (Pa) [used only when CavitCheck=True]\n'))
    f.write('======  Blade-Element/Momentum Theory Options  ====================================================== [unused when Wake_Mod=0 or 3, except for BEM_Mod]\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['BEM_Mod'], 'BEM_Mod', '- BEM model {1=legacy NoSweepPitchTwist, 2=polar} (switch) [used for all Wake_Mod to determine output coordinate system]\n'))
    f.write('--- Skew correction\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['Skew_Mod'], 'Skew_Mod', '- Skew model {0=No skew model, -1=Remove non-normal component for linearization, 1=skew model active}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SkewMomCorr'], 'SkewMomCorr', '- Turn the skew momentum correction on or off [used only when Skew_Mod=1]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SkewRedistr_Mod'], 'SkewRedistr_Mod', '- Type of skewed-wake correction model (switch) {0=no redistribution, 1=Glauert/Pitt/Peters, default=1} [used only when Skew_Mod=1]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SkewRedistrFactor'], 'SkewRedistrFactor', '- Constant used in Pitt/Peters skewed wake model {or "default" is 15/32*pi} (-) [used only when Skew_Mod=1 and SkewRedistr_Mod=1]\n'))
    f.write('--- BEM algorithm\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['TipLoss'], 'TipLoss', '- Use the Prandtl tip-loss model? (flag) [unused when Wake_Mod=0 or 3]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['HubLoss'], 'HubLoss', '- Use the Prandtl hub-loss model? (flag) [unused when Wake_Mod=0 or 3]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['TanInd'], 'TanInd', '- Include tangential induction in BEMT calculations? (flag) [unused when Wake_Mod=0 or 3]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['AIDrag'], 'AIDrag', '- Include the drag term in the axial-induction calculation? (flag) [unused when Wake_Mod=0 or 3]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['TIDrag'], 'TIDrag', '- Include the drag term in the tangential-induction calculation? (flag) [unused when Wake_Mod=0,3 or TanInd=FALSE]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['IndToler'], 'IndToler', '- Convergence tolerance for BEMT nonlinear solve residual equation {or "default"} (-) [unused when Wake_Mod=0 or 3]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['MaxIter'], 'MaxIter', '- Maximum number of iteration steps (-) [unused when Wake_Mod=0]\n'))
    f.write('--- Shear correction\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SectAvg'], 'SectAvg', '- Use sector averaging (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SectAvgWeighting'], 'SectAvgWeighting', '- Weighting function for sector average {1=Uniform, default=1} within a sector centered on the blade (switch) [used only when SectAvg=True]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SectAvgNPoints'], 'SectAvgNPoints', '- Number of points per sectors (-) {default=5} [used only when SectAvg=True]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SectAvgPsiBwd'], 'SectAvgPsiBwd', '- Backward azimuth relative to blade where the sector starts (<=0) {default=-60} (deg) [used only when SectAvg=True]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SectAvgPsiFwd'], 'SectAvgPsiFwd', '- Forward azimuth relative to blade where the sector ends (>=0) {default=60} (deg) [used only when SectAvg=True]\n'))

    f.write('--- Dynamic wake/inflow\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['DBEMT_Mod'], 'DBEMT_Mod', '- Type of dynamic BEMT (DBEMT) model {0=No Dynamic Wake, -1=Frozen Wake for linearization, 1:constant tau1, 2=time-dependent tau1, 3=constant tau1 with continuous formulation} (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['tau1_const'], 'tau1_const', '- Time constant for DBEMT (s) [used only when DBEMT_Mod=1 or 3]\n'))
    f.write('======  OLAF -- cOnvecting LAgrangian Filaments (Free Vortex Wake) Theory Options  ================== [used only when Wake_Mod=3]\n')
    olaf_file = FAST_namingOut + '_OLAF.dat'
    f.write('{!s:<22} {:<11} {:}'.format(olaf_file, 'OLAFInputFileName', '- Input file for OLAF [used only when Wake_Mod=3]\n'))  
    f.write('======  Unsteady Airfoil Aerodynamics Options  ===================================== \n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['AoA34'], 'AoA34', "- Sample the angle of attack (AoA) at the 3/4 chord or the AC point {default=True} [always used]\n"))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['UA_Mod'], 'UA_Mod', "- Unsteady Aero Model Switch (switch) {0=Quasi-steady (no UA), 2=B-L Gonzalez, 3=B-L Minnema/Pierce, 4=B-L HGM 4-states, 5=B-L HGM+vortex 5 states, 6=Oye, 7=Boeing-Vertol}\n"))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['FLookup'], 'FLookup', "- Flag to indicate whether a lookup for f' will be calculated (TRUE) or whether best-fit exponential equations will be used (FALSE); if FALSE S1-S4 must be provided in airfoil input files (flag) [used only when UA_Mod>0]\n"))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['IntegrationMethod'], 'IntegrationMethod', "- Switch to indicate which integration method UA uses (1=RK4, 2=AB4, 3=ABM4, 4=BDF2)\n"))
    if 'UAStartRad' in fst_vt['AeroDyn'] and 'UAEndRad' in fst_vt['AeroDyn']:
        f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['UAStartRad'], 'UAStartRad', '- Starting radius for dynamic stall (fraction of rotor radius [0.0,1.0]) [used only when UA_Mod>0; if line is missing UAStartRad=0]\n'))
        f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['UAEndRad'], 'UAEndRad', '- Ending radius for dynamic stall (fraction of rotor radius [0.0,1.0]) [used only when UA_Mod>0; if line is missing UAEndRad=1]\n'))
    f.write('======  Airfoil Information =========================================================================\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['AFTabMod'], 'AFTabMod', '- Interpolation method for multiple airfoil tables {1=1D interpolation on AoA (first table only); 2=2D interpolation on AoA and Re; 3=2D interpolation on AoA and UserProp} (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['InCol_Alfa'], 'InCol_Alfa', '- The column in the airfoil tables that contains the angle of attack (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['InCol_Cl'], 'InCol_Cl', '- The column in the airfoil tables that contains the lift coefficient (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['InCol_Cd'], 'InCol_Cd', '- The column in the airfoil tables that contains the drag coefficient (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['InCol_Cm'], 'InCol_Cm', '- The column in the airfoil tables that contains the pitching-moment coefficient; use zero if there is no Cm column (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['InCol_Cpmin'], 'InCol_Cpmin', '- The column in the airfoil tables that contains the Cpmin coefficient; use zero if there is no Cpmin column (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NumAFfiles'], 'NumAFfiles', '- Number of airfoil files used (-)\n'))
    for i in range(fst_vt['AeroDyn']['NumAFfiles']):
        if i == 0:
            f.write('"' + fst_vt['AeroDyn']['AFNames'][i] + '"    AFNames            - Airfoil file names (NumAFfiles lines) (quoted strings)\n')
        else:
            f.write('"' + fst_vt['AeroDyn']['AFNames'][i] + '"\n')
    f.write('======  Rotor/Blade Properties  =====================================================================\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['UseBlCm'], 'UseBlCm', '- Include aerodynamic pitching moment in calculations?  (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['AeroDyn']['ADBlFile1']+'"', 'ADBlFile(1)', '- Name of file containing distributed aerodynamic properties for Blade #1 (-)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['AeroDyn']['ADBlFile2']+'"', 'ADBlFile(2)', '- Name of file containing distributed aerodynamic properties for Blade #2 (-) [unused if NumBl < 2]\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['AeroDyn']['ADBlFile3']+'"', 'ADBlFile(3)', '- Name of file containing distributed aerodynamic properties for Blade #3 (-) [unused if NumBl < 3]\n'))
    f.write('======  Hub Properties ============================================================================== [used only when MHK=1 or 2]\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['VolHub'], 'VolHub', '- Hub volume (m^3)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['HubCenBx'], 'HubCenBx', '- Hub center of buoyancy x direction offset (m)\n'))
    f.write('======  Nacelle Properties ========================================================================== [used only when MHK=1 or 2 or when NacelleDrag=True]\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['VolNac'], 'VolNac', '- Nacelle volume (m^3)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['AeroDyn']['NacCenB'], dtype=str)), 'NacCenB', '- Position of nacelle center of buoyancy from yaw bearing in nacelle coordinates (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['AeroDyn']['NacArea'], dtype=str)), 'NacArea', '- Projected area of the nacelle in X, Y, Z in the nacelle coordinate system (m^2)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['AeroDyn']['NacCd'], dtype=str)), 'NacCd', '- Drag coefficient for the nacelle areas defined above (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['AeroDyn']['NacDragAC'], dtype=str)), 'NacDragAC', '- Position of aerodynamic center of nacelle drag in nacelle coordinates (m)\n'))
    f.write('======  Tail Fin Aerodynamics ========================================================================\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['TFinAero'], 'TFinAero', '- Calculate tail fin aerodynamics model (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['AeroDyn']['TFinFile']+'"', 'TFinFile', '- Input file for tail fin aerodynamics [used only when TFinAero=True]\n'))
    f.write('======  Tower Influence and Aerodynamics ============================================================ [used only when TwrPotent/=0, TwrShadow/=0, TwrAero=True, or MHK=1 or 2]\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NumTwrNds'], 'NumTwrNds', '- Number of tower nodes used in the analysis  (-) [used only when TwrPotent/=0, TwrShadow/=0, TwrAero=True, or MHK=1 or 2]\n'))
    f.write('TwrElev        TwrDiam        TwrCd          TwrTI          TwrCb          TwrCp          TwrCa !TwrTI used only with TwrShadow=2, TwrCb/TwrCp/TwrCa used only with MHK=1 or 2\n')
    f.write('(m)            (m)            (-)            (-)            (-)            (-)            (-)\n')
    for TwrElev, TwrDiam, TwrCd, TwrTI, TwrCb, TwrCp, TwrCa in zip(fst_vt['AeroDyn']['TwrElev'], fst_vt['AeroDyn']['TwrDiam'], fst_vt['AeroDyn']['TwrCd'], fst_vt['AeroDyn']['TwrTI'], fst_vt['AeroDyn']['TwrCb'], fst_vt['AeroDyn']['TwrCp'], fst_vt['AeroDyn']['TwrCa']):
        f.write('{: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} \n'.format(TwrElev, TwrDiam, TwrCd, TwrTI, TwrCb, TwrCp, TwrCa))
    f.write('======  Generalized Support Structure Joints ========================================================\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NumGSJoints'], 'NumGSJoints', '- Number of general support structure joints used in the analysis  (-)\n'))
    f.write('GSJointID      GSJointXi       GSJointYi       GSJointZi\n')
    f.write('(-)            (m)             (m)             (m)\n')
    for GSJointID, GSJointXi, GSJointYi, GSJointZi in zip(fst_vt['AeroDyn']['GSJointID'], fst_vt['AeroDyn']['GSJointXi'], fst_vt['AeroDyn']['GSJointYi'], fst_vt['AeroDyn']['GSJointZi']):
        f.write('{:<14d} {: 2.15e} {: 2.15e} {: 2.15e}\n'.format(int(GSJointID), GSJointXi, GSJointYi, GSJointZi))
    f.write('======  Generalized Support Structure Members =======================================================\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NumGSMembers'], 'NumGSMembers', '- Number of general support structure members used in the analysis  (-)\n'))
    f.write('GSMemberID     GSMJointID1     GSMJointID2     GSMDia1         GSMDia2         GSMCd1          GSMCd2          GSMTI1          GSMTI2          GSMDiv\n')
    f.write('(-)            (-)             (-)             (m)             (m)             (-)             (-)             (-)             (-)             (m)\n')
    for GSMemberID, GSMJointID1, GSMJointID2, GSMDia1, GSMDia2, GSMCd1, GSMCd2, GSMTI1, GSMTI2, GSMDiv in zip(fst_vt['AeroDyn']['GSMemberID'], fst_vt['AeroDyn']['GSMJointID1'], fst_vt['AeroDyn']['GSMJointID2'], fst_vt['AeroDyn']['GSMDia1'], fst_vt['AeroDyn']['GSMDia2'], fst_vt['AeroDyn']['GSMCd1'], fst_vt['AeroDyn']['GSMCd2'], fst_vt['AeroDyn']['GSMTI1'], fst_vt['AeroDyn']['GSMTI2'], fst_vt['AeroDyn']['GSMDiv']):
        f.write('{:<14d} {:<15d} {:<15d} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e}\n'.format(int(GSMemberID), int(GSMJointID1), int(GSMJointID2), GSMDia1, GSMDia2, GSMCd1, GSMCd2, GSMTI1, GSMTI2, GSMDiv))
    f.write('======  Outputs  ====================================================================================\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['SumPrint'], 'SumPrint', '- Generate a summary file listing input options and interpolated properties to "<rootname>.AD.sum"?  (flag)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NBlOuts'], 'NBlOuts', '- Number of blade node outputs [0 - 9] (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(fst_vt['AeroDyn']['BlOutNd']), 'BlOutNd', '- Blade nodes whose values will be output  (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['NTwOuts'], 'NTwOuts', '- Number of tower node outputs [0 - 9]  (-)\n'))
    # if fst_vt['AeroDyn']['NTwOuts'] != 0: # TODO its weird that tower nodes is treated differently than blade nodes
    #     f.write('{:<22} {:<11} {:}'.format(', '.join(fst_vt['AeroDyn']['TwOutNd']), 'TwOutNd', '- Tower nodes whose values will be output  (-)\n'))
    # else:
    #     f.write('{:<22} {:<11} {:}'.format(0, 'TwOutNd', '- Tower nodes whose values will be output  (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(np.array(fst_vt['AeroDyn']['TwOutNd'], dtype=str)), 'TwOutNd', '- Tower nodes whose values will be output  (-)\n'))
    f.write('                   OutList             - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')

    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['AeroDyn'])      
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
        
    # Optional nodal output section
    if 'BldNd_BladesOut' in fst_vt['AeroDyn']:
        f.write('====== Outputs for all blade stations (same ending as above for B1N1.... =========================== [optional section]\n')
        f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['BldNd_BladesOut'], 'BldNd_BladesOut', '- Number of blades to output all node information at.  Up to number of blades on turbine. (-)\n'))
        f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['BldNd_BlOutNd'], 'BldNd_BlOutNd', '- Future feature will allow selecting a portion of the nodes to output.  Not implemented yet. (-)\n'))
        f.write('                   OutList_Nodal     - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx, AeroDyn_Nodes tab for a listing of available output channels, (-)\n')
            
        opt_outlist = get_outlist(fst_vt, fst_vt['outlist'], ['AeroDyn_Nodes'])      
        for opt_channel_list in opt_outlist:
            for i in range(len(opt_channel_list)):
                f.write('"' + opt_channel_list[i] + '"\n')
        f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
        
    f.write('---------------------------------------------------------------------------------------\n')
    f.flush()
    os.fsync(f)
    f.close()


def read_AeroDynBlade(fst_vt, ad_blade_file, BladeNumber=0, *, FAST_directory):
    # AeroDyn v5.00 Blade Definition File

    # ad_blade_file = os.path.join(FAST_directory, fst_vt['Fst']['AeroFile_path'], fst_vt['AeroDyn']['ADBlFile1'])
    f = open(ad_blade_file)

    f.readline()
    f.readline()
    f.readline()
    # Blade Properties
    fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']       = int(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['AeroDynBlade'][BladeNumber]['BlSpn']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['t_c']            = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAC']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlSwpAC']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAng']       = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlTwist']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlChord']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlAFID']         = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCb']           = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt']        = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCpn']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCpt']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCan']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCat']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    fst_vt['AeroDynBlade'][BladeNumber]['BlCam']          = [None]*fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
    for i in range(fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']):
        data = [float(val) for val in f.readline().split()]
        fst_vt['AeroDynBlade'][BladeNumber]['BlSpn'][i]   = data[0] 
        fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAC'][i] = data[1] 
        fst_vt['AeroDynBlade'][BladeNumber]['BlSwpAC'][i] = data[2]
        fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAng'][i]= data[3]
        fst_vt['AeroDynBlade'][BladeNumber]['BlTwist'][i] = data[4]
        fst_vt['AeroDynBlade'][BladeNumber]['BlChord'][i] = data[5]
        fst_vt['AeroDynBlade'][BladeNumber]['BlAFID'][i]  = data[6]
        if len(data) == 16:
            fst_vt['AeroDynBlade'][BladeNumber]['t_c'][i]     = data[7]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCb'][i]    = data[8]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn'][i] = data[9]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt'][i] = data[10]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCpn'][i]   = data[11]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCpt'][i]   = data[12]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCan'][i]   = data[13]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCat'][i]   = data[14]
            fst_vt['AeroDynBlade'][BladeNumber]['BlCam'][i]   = data[15]
        else:
            fst_vt['AeroDynBlade'][BladeNumber]['t_c'][i]     = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCb'][i]    = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn'][i] = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt'][i] = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCpn'][i]   = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCpt'][i]   = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCan'][i]   = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCat'][i]   = 0.0
            fst_vt['AeroDynBlade'][BladeNumber]['BlCam'][i]   = 0.0
        
    f.close()


def write_AeroDynBlade(fst_vt, bldInd=None, *, FAST_runDirectory):

    if bldInd is None:
        filename = os.path.join(FAST_runDirectory, fst_vt['AeroDyn']['ADBlFile1'])
        adBld_dict = fst_vt['AeroDynBlade']
    else:
        filename = os.path.join(FAST_runDirectory, fst_vt['AeroDyn']['ADBlFile%d'%(bldInd+1)])
        adBld_dict = fst_vt['AeroDynBlade'][bldInd]
        
    f = open(filename, 'w')

    f.write('------- AERODYN15 BLADE DEFINITION INPUT FILE -------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('======  Blade Properties =================================================================\n')
    f.write('{:<11d} {:<11} {:}'.format(adBld_dict['NumBlNds'], 'NumBlNds', '- Number of blade nodes used in the analysis (-)\n'))
    f.write('    BlSpn        BlCrvAC        BlSwpAC        BlCrvAng       BlTwist        BlChord          BlAFID       t_c       BlCb        BlCenBn      BlCenBt       BlCpn     BlCpt     BlCan     BlCat     BlCam\n')
    f.write('     (m)           (m)            (m)            (deg)         (deg)           (m)              (-)        (-)       (-)         (m)             (m)         (-)       (-)       (-)       (-)       (-)\n')
    BlSpn    = adBld_dict['BlSpn']
    BlCrvAC  = adBld_dict['BlCrvAC']
    BlSwpAC  = adBld_dict['BlSwpAC']
    BlCrvAng = adBld_dict['BlCrvAng']
    BlTwist  = adBld_dict['BlTwist']
    BlChord  = adBld_dict['BlChord']
    BlAFID   = adBld_dict['BlAFID']
    t_c      = adBld_dict['t_c']
    BlCb     = adBld_dict['BlCb']
    BlCenBn  = adBld_dict['BlCenBn']
    BlCenBt  = adBld_dict['BlCenBt']
    BlCpn    = adBld_dict['BlCpn']
    BlCpt    = adBld_dict['BlCpt']
    BlCan    = adBld_dict['BlCan']
    BlCat    = adBld_dict['BlCat']
    BlCam    = adBld_dict['BlCam']
    for Spn, CrvAC, SwpAC, CrvAng, Twist, Chord, AFID, t_c, BlCb, BlCenBn, BlCenBt, BlCpn, BlCpt, BlCan, BlCat, BlCam in zip(BlSpn, BlCrvAC, BlSwpAC, BlCrvAng, BlTwist, BlChord, BlAFID, t_c, BlCb, BlCenBn, BlCenBt, BlCpn, BlCpt, BlCan, BlCat, BlCam):
        f.write('{: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 8d} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e} {: 2.15e}\n'.format(Spn, CrvAC, SwpAC, CrvAng, Twist, Chord, int(AFID), t_c, BlCb, BlCenBn, BlCenBt, BlCpn, BlCpt, BlCan, BlCat, BlCam))
        
    f.flush()
    os.fsync(f)
    f.close()


def read_AeroDynPolar(fst_vt):
    # AirfoilInfo v1.01

        
    fst_vt['AeroDyn']['af_data'] = [None]*fst_vt['AeroDyn']['NumAFfiles']

    for afi, af_filename in enumerate(fst_vt['AeroDyn']['AFNames']):
        f = open(af_filename)
        # print af_filename

        polar = {}

        polar['InterpOrd']      = int_read(readline_filterComments(f).split()[0])
        temp = readline_filterComments(f).split()
        if temp[1] == "RelThickness":
            polar['RelThickness'] = float_read(temp[0])
            polar['NonDimArea']     = float_read(readline_filterComments(f).split()[0])
        else:
            polar['NonDimArea']    = float_read(temp[0])
        # polar['NonDimArea']     = float_read(readline_filterComments(f).split()[0])
        polar['NumCoords']      = readline_filterComments(f).split()[0]
        polar['BL_file']        = readline_filterComments(f).split()[0]
        polar['NumTabs']        = int_read(readline_filterComments(f).split()[0])
        fst_vt['AeroDyn']['af_data'][afi] = [None]*polar['NumTabs']

        for tab in range(polar['NumTabs']): # For multiple tables
            polar['Re']             = float_read(readline_filterComments(f).split()[0]) * 1.e+6
            polar['UserProp']           = int_read(readline_filterComments(f).split()[0])
            polar['InclUAdata']     = bool_read(readline_filterComments(f).split()[0])

            # Unsteady Aero Data
            if polar['InclUAdata']:
                polar['alpha0']     = float_read(readline_filterComments(f).split()[0])
                polar['alpha1']     = float_read(readline_filterComments(f).split()[0])
                polar['alpha2']     = float_read(readline_filterComments(f).split()[0])
                # polar['alphaUpper']     = float_read(readline_filterComments(f).split()[0])
                # polar['alphaLower']     = float_read(readline_filterComments(f).split()[0])
                polar['eta_e']      = float_read(readline_filterComments(f).split()[0])
                polar['C_nalpha']   = float_read(readline_filterComments(f).split()[0])
                polar['T_f0']       = float_read(readline_filterComments(f).split()[0])
                polar['T_V0']       = float_read(readline_filterComments(f).split()[0])
                polar['T_p']        = float_read(readline_filterComments(f).split()[0])
                polar['T_VL']       = float_read(readline_filterComments(f).split()[0])
                polar['b1']         = float_read(readline_filterComments(f).split()[0])
                polar['b2']         = float_read(readline_filterComments(f).split()[0])
                polar['b5']         = float_read(readline_filterComments(f).split()[0])
                polar['A1']         = float_read(readline_filterComments(f).split()[0])
                polar['A2']         = float_read(readline_filterComments(f).split()[0])
                polar['A5']         = float_read(readline_filterComments(f).split()[0])
                polar['S1']         = float_read(readline_filterComments(f).split()[0])
                polar['S2']         = float_read(readline_filterComments(f).split()[0])
                polar['S3']         = float_read(readline_filterComments(f).split()[0])
                polar['S4']         = float_read(readline_filterComments(f).split()[0])
                polar['Cn1']        = float_read(readline_filterComments(f).split()[0])
                polar['Cn2']        = float_read(readline_filterComments(f).split()[0])
                polar['St_sh']      = float_read(readline_filterComments(f).split()[0])
                polar['Cd0']        = float_read(readline_filterComments(f).split()[0])
                polar['Cm0']        = float_read(readline_filterComments(f).split()[0])
                polar['k0']         = float_read(readline_filterComments(f).split()[0])
                polar['k1']         = float_read(readline_filterComments(f).split()[0])
                polar['k2']         = float_read(readline_filterComments(f).split()[0])
                polar['k3']         = float_read(readline_filterComments(f).split()[0])
                polar['k1_hat']     = float_read(readline_filterComments(f).split()[0])
                polar['x_cp_bar']   = float_read(readline_filterComments(f).split()[0])
                polar['UACutout']   = float_read(readline_filterComments(f).split()[0])
                polar['filtCutOff'] = float_read(readline_filterComments(f).split()[0])

            # Polar Data
            polar['NumAlf']         = int_read(readline_filterComments(f).split()[0])
            polar['Alpha']          = [None]*polar['NumAlf']
            polar['Cl']             = [None]*polar['NumAlf']
            polar['Cd']             = [None]*polar['NumAlf']
            polar['Cm']             = [None]*polar['NumAlf']
            polar['Cpmin']          = [None]*polar['NumAlf']
            for i in range(polar['NumAlf']):
                data = [float(val) for val in readline_filterComments(f).split()]
                if fst_vt['AeroDyn']['InCol_Alfa'] > 0:
                    polar['Alpha'][i] = data[fst_vt['AeroDyn']['InCol_Alfa']-1]
                if fst_vt['AeroDyn']['InCol_Cl'] > 0:
                    polar['Cl'][i]    = data[fst_vt['AeroDyn']['InCol_Cl']-1]
                if fst_vt['AeroDyn']['InCol_Cd'] > 0:
                    polar['Cd'][i]    = data[fst_vt['AeroDyn']['InCol_Cd']-1]
                if fst_vt['AeroDyn']['InCol_Cm'] > 0:
                    polar['Cm'][i]    = data[fst_vt['AeroDyn']['InCol_Cm']-1]
                if fst_vt['AeroDyn']['InCol_Cpmin'] > 0:
                    polar['Cpmin'][i] = data[fst_vt['AeroDyn']['InCol_Cpmin']-1]

            fst_vt['AeroDyn']['af_data'][afi][tab] = copy.copy(polar) # For multiple tables
            
        f.close()


def write_AeroDynPolar(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Airfoil Info v1.01

    if not os.path.isdir(os.path.join(FAST_runDirectory,'Airfoils')):
        try:
            os.makedirs(os.path.join(FAST_runDirectory,'Airfoils'))
        except:
            try:
                time.sleep(random.random())
                if not os.path.isdir(os.path.join(FAST_runDirectory,'Airfoils')):
                    os.makedirs(os.path.join(FAST_runDirectory,'Airfoils'))
            except:
                print("Error tring to make '%s'!"%os.path.join(FAST_runDirectory,'Airfoils'))


    fst_vt['AeroDyn']['NumAFfiles'] = len(fst_vt['AeroDyn']['af_data'])
    fst_vt['AeroDyn']['AFNames'] = ['']*fst_vt['AeroDyn']['NumAFfiles']

    for afi in range(int(fst_vt['AeroDyn']['NumAFfiles'])):

        fst_vt['AeroDyn']['AFNames'][afi] = os.path.join('Airfoils', FAST_namingOut + '_AeroDyn_Polar_%02d.dat'%afi)
        af_file = os.path.join(FAST_runDirectory, fst_vt['AeroDyn']['AFNames'][afi])
        f = open(af_file, 'w')

        f.write('! ------------ AirfoilInfo Input File ----------------------------------\n')
        f.write('! Generated with OpenFAST_IO\n')
        f.write('! line\n')
        f.write('! line\n')
        f.write('! ------------------------------------------------------------------------------\n')
        f.write('{:<22}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][0]['InterpOrd'], 'InterpOrd', '! Interpolation order to use for quasi-steady table lookup {1=linear; 3=cubic spline; "default"} [default=3]\n'))
        if 'RelThickness' in fst_vt['AeroDyn']['af_data'][afi][0]:
            f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][0]['RelThickness'], 'RelThickness', '! The non-dimensional thickness of the airfoil (thickness/chord) [only used if UAMod=7] [default=0.2] (-)\n'))
            
        f.write('{:<22}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][0]['NonDimArea'], 'NonDimArea', '! The non-dimensional area of the airfoil (area/chord^2) (set to 1.0 if unsure or unneeded)\n'))
        if fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'] != '0':
            f.write('@"{:}_AF{:02d}_Coords.txt"       {:<11} {:}'.format(FAST_namingOut, afi, 'NumCoords', '! The number of coordinates in the airfoil shape file. Set to zero if coordinates not included.\n'))
        else:
            f.write('{:<22d}       {:<11} {:}'.format(0, 'NumCoords', '! The number of coordinates in the airfoil shape file. Set to zero if coordinates not included.\n'))
        f.write('AF{:02d}_BL.txt              {:<11} {:}'.format(afi, 'BL_file', '! The file name including the boundary layer characteristics of the profile. Ignored if the aeroacoustic module is not called.\n'))
        # f.write('{:<22d}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][0]['NumTabs'], 'NumTabs', '! Number of airfoil tables in this file.  Each table must have lines for Re and UserProp.\n'))


        # Check if we have multiple tables per airfoil
        # if yes, allocate the number of airfoils to the respective radial stations
        if fst_vt['AeroDyn']['AFTabMod'] == 2:
            num_tab = len(fst_vt['AeroDyn']['af_data'][afi])
        elif fst_vt['AeroDyn']['AFTabMod'] == 3:
            # for tab_orig in range(fst_vt['AeroDyn']['af_data'][afi][0]['NumTabs'] - 1):
            if len( fst_vt['AeroDyn']['af_data'][afi]) == 1 or \
                fst_vt['AeroDyn']['af_data'][afi][0]['UserProp'] == fst_vt['AeroDyn']['af_data'][afi][1]['UserProp']:
                num_tab = 1  # assume that all UserProp angles of the flaps are identical if the first two are -> no flaps!
            else:
                num_tab = fst_vt['AeroDyn']['af_data'][afi][0]['NumTabs']
        else:
            num_tab = 1
        # f.write('{:<22d}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][0]['NumTabs'], 'NumTabs','! Number of airfoil tables in this file.  Each table must have lines for Re and UserProp.\n'))
        f.write('{:<22d}   {:<11} {:}'.format(num_tab, 'NumTabs','! Number of airfoil tables in this file.  Each table must have lines for Re and UserProp.\n'))

        # for tab in range(fst_vt['AeroDyn']['af_data'][afi][0]['NumTabs']): # For writing multiple tables (different Re or UserProp values)
        for tab in range(num_tab): # For writing multiple tables (different Re or UserProp values)
            f.write('! ------------------------------------------------------------------------------\n')
            f.write("! data for table %i \n" % (tab + 1))
            f.write('! ------------------------------------------------------------------------------\n')
            f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['Re']*1.e-6, 'Re', '! Reynolds number in millions\n'))
            f.write('{:<22d}   {:<11} {:}'.format(int(fst_vt['AeroDyn']['af_data'][afi][tab]['UserProp']), 'UserProp', '! User property (control) setting\n'))
            f.write('{!s:<22}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['InclUAdata'], 'InclUAdata', '! Is unsteady aerodynamics data included in this table? If TRUE, then include 30 UA coefficients below this line\n'))
            f.write('!........................................\n')
            if fst_vt['AeroDyn']['af_data'][afi][tab]['InclUAdata']:
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['alpha0'], 'alpha0', '! 0-lift angle of attack, depends on airfoil.\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['alpha1'], 'alpha1', '! Angle of attack at f=0.7, (approximately the stall angle) for AOA>alpha0. (deg)\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['alpha2'], 'alpha2', '! Angle of attack at f=0.7, (approximately the stall angle) for AOA<alpha0. (deg)\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['eta_e'], 'eta_e', '! Recovery factor in the range [0.85 - 0.95] used only for UA_Mod=1, it is set to 1 in the code when flookup=True. (-)\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['C_nalpha'], 'C_nalpha', '! Slope of the 2D normal force coefficient curve. (1/rad)\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['T_f0']) + '   {:<11} {:}'.format('T_f0', '! Initial value of the time constant associated with Df in the expression of Df and f''. [default = 3]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['T_V0']) + '   {:<11} {:}'.format('T_V0', '! Initial value of the time constant associated with the vortex lift decay process; it is used in the expression of Cvn. It depends on Re,M, and airfoil class. [default = 6]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['T_p']) + '   {:<11} {:}'.format('T_p', '! Boundary-layer,leading edge pressure gradient time constant in the expression of Dp. It should be tuned based on airfoil experimental data. [default = 1.7]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['T_VL']) + '   {:<11} {:}'.format('T_VL', '! Initial value of the time constant associated with the vortex advection process; it represents the non-dimensional time in semi-chords, needed for a vortex to travel from LE to trailing edge (TE); it is used in the expression of Cvn. It depends on Re, M (weakly), and airfoil. [valid range = 6 - 13, default = 11]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['b1']) + '   {:<11} {:}'.format('b1', '! Constant in the expression of phi_alpha^c and phi_q^c.  This value is relatively insensitive for thin airfoils, but may be different for turbine airfoils. [from experimental results, defaults to 0.14]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['b2']) + '   {:<11} {:}'.format('b2', '! Constant in the expression of phi_alpha^c and phi_q^c.  This value is relatively insensitive for thin airfoils, but may be different for turbine airfoils. [from experimental results, defaults to 0.53]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['b5']) + '   {:<11} {:}'.format('b5', "! Constant in the expression of K'''_q,Cm_q^nc, and k_m,q.  [from  experimental results, defaults to 5]\n"))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['A1']) + '   {:<11} {:}'.format('A1', '! Constant in the expression of phi_alpha^c and phi_q^c.  This value is relatively insensitive for thin airfoils, but may be different for turbine airfoils. [from experimental results, defaults to 0.3]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['A2']) + '   {:<11} {:}'.format('A2', '! Constant in the expression of phi_alpha^c and phi_q^c.  This value is relatively insensitive for thin airfoils, but may be different for turbine airfoils. [from experimental results, defaults to 0.7]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['A5']) + '   {:<11} {:}'.format('A5', "! Constant in the expression of K'''_q,Cm_q^nc, and k_m,q. [from experimental results, defaults to 1]\n"))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['S1'], 'S1', '! Constant in the f curve best-fit for alpha0<=AOA<=alpha1; by definition it depends on the airfoil. [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['S2'], 'S2', '! Constant in the f curve best-fit for         AOA> alpha1; by definition it depends on the airfoil. [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['S3'], 'S3', '! Constant in the f curve best-fit for alpha2<=AOA< alpha0; by definition it depends on the airfoil. [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['S4'], 'S4', '! Constant in the f curve best-fit for         AOA< alpha2; by definition it depends on the airfoil. [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['Cn1'], 'Cn1', '! Critical value of C0n at leading edge separation. It should be extracted from airfoil data at a given Mach and Reynolds number. It can be calculated from the static value of Cn at either the break in the pitching moment or the loss of chord force at the onset of stall. It is close to the condition of maximum lift of the airfoil at low Mach numbers.\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['Cn2'], 'Cn2', '! As Cn1 for negative AOAs.\n'))
                # f.write('{: 22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi]['St_sh'], 'St_sh', "! Strouhal's shedding frequency constant.  [default = 0.19]\n"))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['St_sh']) + '   {:<11} {:}'.format('St_sh', "! Strouhal's shedding frequency constant.  [default = 0.19]\n"))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['Cd0'], 'Cd0', '! 2D drag coefficient value at 0-lift.\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['Cm0'], 'Cm0', '! 2D pitching moment coefficient about 1/4-chord location, at 0-lift, positive if nose up. [If the aerodynamics coefficients table does not include a column for Cm, this needs to be set to 0.0]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['k0'], 'k0', '! Constant in the \\hat(x)_cp curve best-fit; = (\\hat(x)_AC-0.25).  [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['k1'], 'k1', '! Constant in the \\hat(x)_cp curve best-fit.  [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['k2'], 'k2', '! Constant in the \\hat(x)_cp curve best-fit.  [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['k3'], 'k3', '! Constant in the \\hat(x)_cp curve best-fit.  [ignored if UA_Mod<>1]\n'))
                f.write('{:<22f}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['k1_hat'], 'k1_hat', '! Constant in the expression of Cc due to leading edge vortex effects.  [ignored if UA_Mod<>1]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['x_cp_bar']) + '   {:<11} {:}'.format('x_cp_bar', '! Constant in the expression of \\hat(x)_cp^v. [ignored if UA_Mod<>1, default = 0.2]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['UACutout']) + '   {:<11} {:}'.format('UACutout', '! Angle of attack above which unsteady aerodynamics are disabled (deg). [Specifying the string "Default" sets UACutout to 45 degrees]\n'))
                f.write(float_default_out(fst_vt['AeroDyn']['af_data'][afi][tab]['filtCutOff']) + '   {:<11} {:}'.format('filtCutOff', '! Reduced frequency cut-off for low-pass filtering the AoA input to UA, as well as the 1st and 2nd derivatives (-) [default = 0.5]\n'))

            f.write('!........................................\n')
            f.write('! Table of aerodynamics coefficients\n')
            f.write('{:<22d}   {:<11} {:}'.format(fst_vt['AeroDyn']['af_data'][afi][tab]['NumAlf'], 'NumAlf', '! Number of data lines in the following table\n'))
            f.write('!    Alpha      Cl      Cd        Cm\n')
            f.write('!    (deg)      (-)     (-)       (-)\n')

            polar_map = [fst_vt['AeroDyn']['InCol_Alfa'], fst_vt['AeroDyn']['InCol_Cl'], fst_vt['AeroDyn']['InCol_Cd'], fst_vt['AeroDyn']['InCol_Cm'], fst_vt['AeroDyn']['InCol_Cpmin']]
            polar_map.remove(0)
            polar_map = [i-1 for i in polar_map]

            alpha = np.asarray(fst_vt['AeroDyn']['af_data'][afi][tab]['Alpha'])
            cl = np.asarray(fst_vt['AeroDyn']['af_data'][afi][tab]['Cl'])
            cd = np.asarray(fst_vt['AeroDyn']['af_data'][afi][tab]['Cd'])
            cm = np.asarray(fst_vt['AeroDyn']['af_data'][afi][tab]['Cm'])
            cpmin = np.asarray(fst_vt['AeroDyn']['af_data'][afi][tab]['Cpmin'])

            if alpha[0] != -180.:
                print('Airfoil number ' + str(afi) + ' tab number ' + str(tab) + ' has the min angle of attack different than -180 deg, and equal to ' + str(alpha[0]) + ' deg. This is changed to -180 deg now.')
                alpha[0] = -180.
            if alpha[-1] != 180.:
                print('Airfoil number ' + str(afi) + ' tab number ' + str(tab) + ' has the max angle of attack different than 180 deg, and equal to ' + str(alpha[0]) + ' deg. This is changed to 180 deg now.')
                alpha[-1] = 180.
            if cl[0] != cl[-1]:
                print('Airfoil number ' + str(afi) + ' tab number ' + str(tab) + ' has the lift coefficient different between +-180 deg. This is changed to be the same now.')
                cl[0] = cl[-1]
            if cd[0] != cd[-1]:
                print('Airfoil number ' + str(afi) + ' tab number ' + str(tab) + ' has the drag coefficient different between +-180 deg. This is changed to be the same now.')
                cd[0] = cd[-1]
            if cm[0] != cm[-1]:
                print('Airfoil number ' + str(afi) + ' tab number ' + str(tab) + ' has the moment coefficient different between +-180 deg. This is changed to be the same now.')
                cm[0] = cm[-1]

            if fst_vt['AeroDyn']['InCol_Cm'] == 0:
                cm = np.zeros_like(cl)
            if fst_vt['AeroDyn']['InCol_Cpmin'] == 0:
                cpmin = np.zeros_like(cl)
            polar = np.column_stack((alpha, cl, cd, cm, cpmin))
            polar = polar[:,polar_map]


            for row in polar:
                f.write(' '.join(['{: 2.14e}'.format(val) for val in row])+'\n')
            
        f.flush()
        os.fsync(f)
        f.close()


def read_AeroDynCoord(fst_vt):
        
    fst_vt['AeroDyn']['af_coord'] = []
    fst_vt['AeroDyn']['ac']   = np.zeros(len(fst_vt['AeroDyn']['AFNames']))

    for afi, af_filename in enumerate(fst_vt['AeroDyn']['AFNames']):
        fst_vt['AeroDyn']['af_coord'].append({})
        if not (fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'] == 0 or fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'] == '0'):
            coord_filename = af_filename[0:af_filename.rfind(os.sep)] + os.sep + fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'][2:-1]

            f = open(coord_filename)
            lines = f.readlines()
            f.close()
            lines = [line for line in lines if not line.strip().startswith('!')]
            n_coords = int(lines[0].split()[0])

            x = np.zeros(n_coords-1)
            y = np.zeros(n_coords-1)

            fst_vt['AeroDyn']['ac'][afi] = float(lines[1].split()[0])

            for j in range(2, n_coords+1):
                x[j - 2], y[j - 2] = map(float, lines[j].split())

            fst_vt['AeroDyn']['af_coord'][afi]['x'] = x
            fst_vt['AeroDyn']['af_coord'][afi]['y'] = y


def write_AeroDynCoord(fst_vt, af_coord, *, FAST_runDirectory, FAST_namingOut):

    fst_vt['AeroDyn']['AFNames_coord'] = ['']*fst_vt['AeroDyn']['NumAFfiles']
        
    for afi in af_coord: 
        fst_vt['AeroDyn']['AFNames_coord'][afi] = os.path.join('Airfoils', FAST_namingOut + '_AF%02d_Coords.txt'%afi)
            
        x     = fst_vt['AeroDyn']['af_coord'][afi]['x']
        y     = fst_vt['AeroDyn']['af_coord'][afi]['y']
        coord = np.vstack((x, y)).T

        af_file = os.path.join(FAST_runDirectory, fst_vt['AeroDyn']['AFNames_coord'][afi])
        f = open(af_file, 'w')
            
        f.write('{: 22d}   {:<11} {:}'.format(len(x)+1, 'NumCoords', '! The number of coordinates in the airfoil shape file (including an extra coordinate for airfoil reference).  Set to zero if coordinates not included.\n'))
        f.write('! ......... x-y coordinates are next if NumCoords > 0 .............\n')
        f.write('! x-y coordinate of airfoil reference\n')
        f.write('!  x/c        y/c\n')
        f.write('{: 5f}       0\n'.format(fst_vt['AeroDyn']['ac'][afi]))
        f.write('! coordinates of airfoil shape\n')
        f.write('! interpolation to 200 points\n')
        f.write('!  x/c        y/c\n')
        for row in coord:
            f.write(' '.join(['{: 2.14e}'.format(val) for val in row])+'\n')
            
        f.flush()
        os.fsync(f)
        f.close()


def read_AeroDynOLAF(fst_vt, olaf_filename, *, FAST_directory):
        
    fastdir = '' if FAST_directory is None else FAST_directory
    fst_vt['AeroDyn']['OLAF'] = {}
    f = open(olaf_filename)
    f.readline()
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['OLAF']['IntMethod']       = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['DTfvw']           = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['FreeWakeStart']   = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['FullCircStart']   = float_read(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['OLAF']['CircSolvMethod']   = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['CircSolvConvCrit']    = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['CircSolvRelaxation']  = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['CircSolvMaxIter']     = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['PrescribedCircFile']  = os.path.join(fastdir, quoted_read(f.readline().split()[0])) # unmodified by this script, hence pointing to absolute location
    f.readline()
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['OLAF']['nNWPanels']   = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['nNWPanelsFree'] = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['nFWPanels']  = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['nFWPanelsFree']  = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['FWShedVorticity'] = bool_read(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['OLAF']['DiffusionMethod'] = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['RegDeterMethod']  = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['RegFunction']     = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['RegFunctionPart'] = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['WakeRegMethod']   = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['WakeRegFactor']   = float(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['WingRegFactor']   = float(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['CoreSpreadEddyVisc'] = int(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['OLAF']['TwrShadowOnWake'] = bool_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['ShearModel']      = int_read(f.readline().split()[0])
    f.readline()
    fst_vt['AeroDyn']['OLAF']['VelocityMethod']  = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['TreeBranchFactor']= float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['PartPerSegment']  = int_read(f.readline().split()[0])
    f.readline()
    f.readline()
    fst_vt['AeroDyn']['OLAF']['WrVTk']       = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['nVTKBlades']  = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['VTKCoord']    = int_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['VTK_fps']     = float_read(f.readline().split()[0])
    fst_vt['AeroDyn']['OLAF']['nGridOut']    = int_read(f.readline().split()[0])
    f.readline()
    f.close()


def write_OLAF(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    olaf_file = os.path.join(FAST_runDirectory, FAST_namingOut + '_OLAF.dat')
    f = open(olaf_file, 'w')
        
    f.write('--------------------------- OLAF (cOnvecting LAgrangian Filaments) INPUT FILE -----------------\n')
    f.write('Generated by OpenFAST_IO\n')
    f.write('--------------------------- GENERAL OPTIONS ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['IntMethod'], 'IntMethod', '- Integration method {1: RK4, 5: Forward Euler 1st order, default: 5} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['DTfvw'], 'DTfvw', '- Time interval for wake propagation. {default: dtaero} (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['FreeWakeStart'], 'FreeWakeStart', '- Time when wake is free. (-) value = always free. {default: 0.0} (s)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['FullCircStart'], 'FullCircStart', '- Time at which full circulation is reached. {default: 0.0} (s)\n'))
    f.write('--------------------------- CIRCULATION SPECIFICATIONS ----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['CircSolvMethod'], 'CircSolvingMethod', '- Circulation solving method {1: Cl-Based, 2: No-Flow Through, 3: Prescribed, default: 1 }(switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['CircSolvConvCrit'], 'CircSolvConvCrit', ' - Convergence criteria {default: 0.001} [only if CircSolvMethod=1] (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['CircSolvRelaxation'], 'CircSolvRelaxation', '- Relaxation factor {default: 0.1} [only if CircSolvMethod=1] (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['CircSolvMaxIter'], 'CircSolvMaxIter', ' - Maximum number of iterations for circulation solving {default: 30} (-)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['AeroDyn']['OLAF']['PrescribedCircFile']+'"', 'PrescribedCircFile','- File containing prescribed circulation [only if CircSolvMethod=3] (quoted string)\n'))
    f.write('===============================================================================================\n')
    f.write('--------------------------- WAKE OPTIONS ------------------------------------------------------\n')
    f.write('------------------- WAKE EXTENT AND DISCRETIZATION --------------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nNWPanels'], 'nNWPanels','- Number of near-wake panels (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nNWPanelsFree'], 'nNWPanelsFree','- Number of free near-wake panels (-) {default: nNWPanels}\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nFWPanels'], 'nFWPanels','- Number of far-wake panels (-) {default: 0}\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nFWPanelsFree'], 'nFWPanelsFree','- Number of free far-wake panels (-) {default: nFWPanels}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['FWShedVorticity'], 'FWShedVorticity','- Include shed vorticity in the far wake {default: False}\n'))
    f.write('------------------- WAKE REGULARIZATIONS AND DIFFUSION -----------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['DiffusionMethod'], 'DiffusionMethod','- Diffusion method to account for viscous effects {0: None, 1: Core Spreading, "default": 0}\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['RegDeterMethod'], 'RegDeterMethod','- Method to determine the regularization parameters {0:  Manual, 1: Optimized, 2: Chord, 3: Span, default: 0 }\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['RegFunction'], 'RegFunction','- Segment regularization function {0: None, 1: Rankine, 2: LambOseen, 3: Vatistas, 4: Denominator, "default": 3} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['RegFunctionPart'], 'RegFunctionPart','- Particle regularization function {0: None, 1: Exponential, 2: Compact, "default": 2} [only if VelocityMethod=2,3] (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['WakeRegMethod'], 'WakeRegMethod','- Wake regularization method {1: Constant, 2: Stretching, 3: Age, default: 3} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['WakeRegFactor'], 'WakeRegFactor','- Wake regularization factor (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['WingRegFactor'], 'WingRegFactor','- Wing regularization factor (m)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['CoreSpreadEddyVisc'], 'CoreSpreadEddyVisc','- Eddy viscosity in core spreading methods, typical values 1-1000\n'))
    f.write('------------------- WAKE TREATMENT OPTIONS ---------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['TwrShadowOnWake'], 'TwrShadowOnWake','- Include tower flow disturbance effects on wake convection {default:false} [only if TwrPotent or TwrShadow]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['ShearModel'], 'ShearModel','- Shear Model {0: No treatment, 1: Mirrored vorticity, default: 0}\n'))
    f.write('------------------- SPEEDUP OPTIONS -----------------------------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['VelocityMethod'], 'VelocityMethod','- Method to determine the velocity {1:Segment N^2, 2:Particle tree, 3:Particle N^2, 4:Segment tree, default: 2}\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['TreeBranchFactor'], 'TreeBranchFactor','- Branch radius fraction above which a multipole calculation is used {default: 1.5} [only if VelocityMethod=2,4]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['PartPerSegment'], 'PartPerSegment','- Number of particles per segment {default: 1} [only if VelocityMethod=2,3]\n'))
    f.write('===============================================================================================\n')
    f.write('--------------------------- OUTPUT OPTIONS  ---------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['WrVTk'], 'WrVTk','- Outputs Visualization Toolkit (VTK) (independent of .fst option) {0: NoVTK, 1: Write VTK at VTK_fps, 2: Write VTK at init and final, default: 0} (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nVTKBlades'], 'nVTKBlades','- Number of blades for which VTK files are exported {0: No VTK per blade, n: VTK for blade 1 to n, default: 0} (-) \n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['VTKCoord'], 'VTKCoord','- Coordinate system used for VTK export. {1: Global, 2: Hub, 3: Both, default: 1} \n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['VTK_fps'], 'VTK_fps','- Frame rate for VTK output (frames per second) {"all" for all glue code timesteps, "default" for all OLAF timesteps} [only if WrVTK=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDyn']['OLAF']['nGridOut'], 'nGridOut','- Number of grid outputs\n'))
    f.write('GridName  GridType  TStart   TEnd    DTGrid   XStart  XEnd   nX   YStart   YEnd   nY   ZStart   ZEnd   nZ\n')
    f.write('(-)         (-)      (s)     (s)      (s)       (m)    (m)   (-)   (m)     (m)    (-)   (m)     (m)    (-)\n')
    f.write('===============================================================================================\n')
    f.write('--------------------------- ADVANCED OPTIONS --------------------------------------------------\n')
    f.write('===============================================================================================\n')

    f.flush()
    os.fsync(f)
    f.close()
