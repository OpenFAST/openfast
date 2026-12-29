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
from numbers import Number
import os, re, copy
import numpy as np
from functools import reduce
import operator
from openfast_io.FAST_vars_out import FstOutput
from openfast_io.FAST_output_reader import load_ascii_output

from openfast_io.parsing import readline_filterComments, readline_ignoreComments, read_array, fix_path, bool_read, float_read, int_read, quoted_read
try:
    from openfast_io.io.servodyn import read_DISCON, load_from_txt
except ImportError:
    pass
try:
    from openfast_io.io.servodyn import ROSCO_turbine
except ImportError:
    pass
from openfast_io.io.servodyn import ROSCO_READ as ROSCO
import openfast_io.io.aerodisk
import openfast_io.io.aerodyn
import openfast_io.io.beamdyn
import openfast_io.io.elastodyn
import openfast_io.io.extptfm
import openfast_io.io.fst
import openfast_io.io.hydrodyn
import openfast_io.io.inflowwind
import openfast_io.io.map
import openfast_io.io.moordyn
import openfast_io.io.outlist
import openfast_io.io.seastate
import openfast_io.io.servodyn
import openfast_io.io.simple_elastodyn
import openfast_io.io.subdyn

class InputReader_OpenFAST(object):
    """ OpenFAST input file reader """

    def __init__(self):

        self.FAST_InputFile = None   # FAST input file (ext=.fst)
        self.FAST_directory = None   # Path to fst directory files
        self.path2dll       = None   # Path to dll file
        self.fst_vt         = {}
        self.fst_vt['Fst']  = {}
        self.fst_vt['outlist']  = copy.deepcopy(FstOutput)
        self.fst_vt['ElastoDyn'] = {}
        self.fst_vt['SimpleElastoDyn'] = {}
        self.fst_vt['ElastoDynBlade'] = [{}, {}, {}] # One dict per blade, We will reduce this down to one, if all the files are the same
        self.fst_vt['ElastoDynTower'] = {}
        self.fst_vt['InflowWind'] = {}
        self.fst_vt['AeroDyn'] = {}
        self.fst_vt['AeroDisk'] = {}
        self.fst_vt['AeroDynBlade'] = [{}, {}, {}]  # One dict per blade, We will reduce this down to one, if all the files are the same
        self.fst_vt['ServoDyn'] = {}
        self.fst_vt['DISCON_in'] = {}
        self.fst_vt['HydroDyn'] = {}
        self.fst_vt['SeaState'] = {}
        self.fst_vt['MoorDyn'] = {}
        self.fst_vt['SubDyn'] = {}
        self.fst_vt['ExtPtfm'] = {}
        self.fst_vt['MAP'] = {}
        self.fst_vt['BeamDyn'] = [{}, {}, {}]  # One dict per blade, We will reduce this down to one, if all the files are the same
        self.fst_vt['BeamDynBlade'] = [{}, {}, {}]  # One dict per blade, We will reduce this down to one, if all the files are the same
        self.fst_vt['WaterKin'] = {}

    def set_outlist(self, vartree_head, channel_list):
        return openfast_io.io.outlist.set_outlist(self.fst_vt, vartree_head, channel_list)

    def read_outlist_freeForm(self, f, module):
        return openfast_io.io.outlist.read_outlist_freeForm(self.fst_vt, f, module)
    
    def read_outlist(self, f, module):
        return openfast_io.io.outlist.read_outlist(self.fst_vt, f, module)

    def read_MainInput(self):
<<<<<<< HEAD
        # Main FAST v8.16-v8.17 Input File
        # Currently no differences between FASTv8.16 and OpenFAST.
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        fst_file = os.path.join(fastdir, self.FAST_InputFile)
        f = open(fst_file)

        # Header of .fst file
        f.readline()
        self.fst_vt['description'] = f.readline().rstrip()

        # Simulation Control (fst_sim_ctrl)
        f.readline()
        self.fst_vt['Fst']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['Fst']['AbortLevel'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['TMax'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['DT']  = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['ModCoupling'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['InterpOrder']  = int(f.readline().split()[0])
        self.fst_vt['Fst']['NumCrctn']  = int(f.readline().split()[0])
        self.fst_vt['Fst']['RhoInf']  = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['ConvTol']  = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['MaxConvIter']  = int(f.readline().split()[0])
        self.fst_vt['Fst']['AutoRelax'] = bool_read(f.readline().split()[0])
        self.fst_vt['Fst']['RelaxFactor'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['DT_UJac']  = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['UJacSclFact']  = float_read(f.readline().split()[0])

        # Feature Switches and Flags (ftr_swtchs_flgs)
        f.readline()
        self.fst_vt['Fst']['NRotors'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompElast'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompInflow'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompAero'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompServo'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompSeaSt'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompHydro'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompSub'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompMooring'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompIce'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['CompSoil'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['MHK'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['MirrorRotor'] = read_array(f, self.fst_vt['Fst']['NRotors'], array_type=bool)

        if self.fst_vt['Fst']['NRotors'] > 1:
            raise ValueError('openfast_io does not currently support multi-rotor turbines (NRotors > 1),' + 
                             'this feature will be added in a future release')

        # Environmental conditions
        f.readline()
        self.fst_vt['Fst']['Gravity']   = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['AirDens']   = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['WtrDens']   = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['KinVisc']   = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['SpdSound']  = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['Patm']      = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['Pvap']      = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['WtrDpth']   = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['MSL2SWL']   = float_read(f.readline().split()[0])

        # Input Files (input_files)
        f.readline()
        self.fst_vt['Fst']['EDFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['BDBldFile(1)'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['BDBldFile(2)'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['BDBldFile(3)'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['InflowFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['AeroFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['ServoFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['SeaStFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['HydroFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['SubFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['MooringFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['IceFile'] = quoted_read(f.readline().split()[0])
        self.fst_vt['Fst']['SoilFile'] = quoted_read(f.readline().split()[0])
        # self.fst_vt['Fst']['EDFiles'] = [self.fst_vt['Fst']['EDFile']]
        # self.fst_vt['Fst']['BDBldFiles(1)'] = [self.fst_vt['Fst']['BDBldFile(1)']]
        # self.fst_vt['Fst']['BDBldFiles(2)'] = [self.fst_vt['Fst']['BDBldFile(2)']]
        # self.fst_vt['Fst']['BDBldFiles(3)'] = [self.fst_vt['Fst']['BDBldFile(3)']]
        # self.fst_vt['Fst']['ServoFiles'] = [self.fst_vt['Fst']['ServoFile']]
        # for i in range(1, self.fst_vt['Fst']['NRotors']):
        #     f.readline()
        #     self.fst_vt['Fst']['EDFiles'].append(quoted_read(f.readline().split()[0]))
        #     self.fst_vt['Fst']['BDBldFiles(1)'].append(quoted_read(f.readline().split()[0]))
        #     self.fst_vt['Fst']['BDBldFiles(2)'].append(quoted_read(f.readline().split()[0]))
        #     self.fst_vt['Fst']['BDBldFiles(3)'].append(quoted_read(f.readline().split()[0]))
        #     self.fst_vt['Fst']['ServoFiles'].append(quoted_read(f.readline().split()[0]))

        # FAST Output Parameters (fst_output_params)
        f.readline()
        self.fst_vt['Fst']['SumPrint'] = bool_read(f.readline().split()[0])
        self.fst_vt['Fst']['SttsTime'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['ChkptTime'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['DT_Out'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['TStart'] = float_read(f.readline().split()[0])
        self.fst_vt['Fst']['OutFileFmt'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['TabDelim'] = bool_read(f.readline().split()[0])
        self.fst_vt['Fst']['OutFmt'] = quoted_read(f.readline().split()[0])

        # Fst
        f.readline()
        self.fst_vt['Fst']['Linearize']  = f.readline().split()[0]
        self.fst_vt['Fst']['CalcSteady'] = f.readline().split()[0]
        self.fst_vt['Fst']['TrimCase']   = f.readline().split()[0]
        self.fst_vt['Fst']['TrimTol']    = f.readline().split()[0]
        self.fst_vt['Fst']['TrimGain']   = f.readline().split()[0]
        self.fst_vt['Fst']['Twr_Kdmp']   = f.readline().split()[0]
        self.fst_vt['Fst']['Bld_Kdmp']   = f.readline().split()[0]
        self.fst_vt['Fst']['NLinTimes']  = int(f.readline().split()[0])
        self.fst_vt['Fst']['LinTimes']   = read_array(f, self.fst_vt['Fst']['NLinTimes'], array_type=float) 
        self.fst_vt['Fst']['LinInputs']  = f.readline().split()[0]
        self.fst_vt['Fst']['LinOutputs'] = f.readline().split()[0]
        self.fst_vt['Fst']['LinOutJac']  = f.readline().split()[0]
        self.fst_vt['Fst']['LinOutMod']  = f.readline().split()[0]

        # Visualization ()
        f.readline()
        self.fst_vt['Fst']['WrVTK'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['VTK_type'] = int(f.readline().split()[0])
        self.fst_vt['Fst']['VTK_fields'] = bool_read(f.readline().split()[0])
        self.fst_vt['Fst']['VTK_fps'] = float_read(f.readline().split()[0])
        
        f.close()
        
        # File paths
        self.fst_vt['Fst']['EDFile_path']       = os.path.split(self.fst_vt['Fst']['EDFile'])[0]
        self.fst_vt['Fst']['BDBldFile(1_path)'] = os.path.split(self.fst_vt['Fst']['BDBldFile(1)'])[0]
        self.fst_vt['Fst']['BDBldFile(2_path)'] = os.path.split(self.fst_vt['Fst']['BDBldFile(2)'])[0]
        self.fst_vt['Fst']['BDBldFile(3_path)'] = os.path.split(self.fst_vt['Fst']['BDBldFile(3)'])[0]
        self.fst_vt['Fst']['InflowFile_path']   = os.path.split(self.fst_vt['Fst']['InflowFile'])[0]
        self.fst_vt['Fst']['AeroFile_path']     = os.path.split(self.fst_vt['Fst']['AeroFile'])[0]
        self.fst_vt['Fst']['ServoFile_path']    = os.path.split(self.fst_vt['Fst']['ServoFile'])[0]
        self.fst_vt['Fst']['HydroFile_path']    = os.path.split(self.fst_vt['Fst']['HydroFile'])[0]
        self.fst_vt['Fst']['SubFile_path']      = os.path.split(self.fst_vt['Fst']['SubFile'])[0]
        self.fst_vt['Fst']['MooringFile_path']  = os.path.split(self.fst_vt['Fst']['MooringFile'])[0]
        self.fst_vt['Fst']['IceFile_path']      = os.path.split(self.fst_vt['Fst']['IceFile'])[0]
=======
        return openfast_io.io.fst.read_MainInput(self.fst_vt, FAST_directory=self.FAST_directory, FAST_InputFile=self.FAST_InputFile)
>>>>>>> OpenFAST/main

    def read_ElastoDyn(self, ed_file):
        return openfast_io.io.elastodyn.read_ElastoDyn(self.fst_vt, ed_file, FAST_directory=self.FAST_directory)

    def read_SimpleElastoDyn(self, sed_file):
        return openfast_io.io.simple_elastodyn.read_SimpleElastoDyn(self.fst_vt, sed_file)



    def read_ElastoDynBlade(self, blade_file, BladeNumber=0):
        return openfast_io.io.elastodyn.read_ElastoDynBlade(self.fst_vt, blade_file, BladeNumber)

    def read_ElastoDynTower(self, tower_file):
        return openfast_io.io.elastodyn.read_ElastoDynTower(self.fst_vt, tower_file)

    def read_BeamDyn(self, bd_file, BladeNumber=0):
        return openfast_io.io.beamdyn.read_BeamDyn(self.fst_vt, bd_file, BladeNumber)

    def read_BeamDynBlade(self, beamdyn_blade_file, BladeNumber=0):
        return openfast_io.io.beamdyn.read_BeamDynBlade(self.fst_vt, beamdyn_blade_file, BladeNumber)

    def read_InflowWind(self):
        return openfast_io.io.inflowwind.read_InflowWind(self.fst_vt, FAST_directory=self.FAST_directory)
                
    def read_AeroDyn(self):
        return openfast_io.io.aerodyn.read_AeroDyn(self.fst_vt, FAST_directory=self.FAST_directory)

<<<<<<< HEAD
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        ad_file = os.path.join(fastdir, self.fst_vt['Fst']['AeroFile'])
        f = open(ad_file)

        # General Option
        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['Echo']          = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['DTAero']        = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['Wake_Mod']       = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TwrPotent']     = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TwrShadow']     = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TwrAero']       = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['GSPotent']      = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['GSShadow']      = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['GSAero']        = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['CavitCheck']    = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['NacelleDrag']      = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['CompAA']        = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['AA_InputFile']  = f.readline().split()[0]

        # Environmental Conditions
        f.readline()
        self.fst_vt['AeroDyn']['AirDens']        = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['KinVisc']        = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SpdSound']       = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['Patm']           = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['Pvap']           = float_read(f.readline().split()[0])
        #self.fst_vt['AeroDyn']['FluidDepth']           = float_read(f.readline().split()[0])

        f.readline()
        self.fst_vt['AeroDyn']['BEM_Mod']           = int(f.readline().split()[0])

        # Blade-Element/Momentum Theory Options
        f.readline()
        self.fst_vt['AeroDyn']['Skew_Mod']             = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SkewMomCorr']         = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SkewRedistr_Mod']     = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SkewRedistrFactor']   = float_read(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['TipLoss']               = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['HubLoss']               = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TanInd']                = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['AIDrag']                = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TIDrag']                = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['IndToler']              = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['MaxIter']               = int(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['SectAvg']               = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SectAvgWeighting']      = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SectAvgNPoints']        = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SectAvgPsiBwd']         = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['SectAvgPsiFwd']         = float_read(f.readline().split()[0])


        # Dynamic Blade-Element/Momentum Theory Options 
        f.readline()
        self.fst_vt['AeroDyn']['DBEMT_Mod']          = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['tau1_const']         = float_read(f.readline().split()[0])

        # Olaf -- cOnvecting LAgrangian Filaments (Free Vortex Wake) Theory Options
        f.readline()
        self.fst_vt['AeroDyn']['OLAFInputFileName']  = quoted_read(f.readline().split()[0])
        
        # Unsteady Airfoil Aerodynamics Options
        f.readline()
        self.fst_vt['AeroDyn']['AoA34']                  = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['UA_Mod']                  = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['FLookup']                = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['IntegrationMethod']      = int(f.readline().split()[0])
        
        file_pos = f.tell()
        line = f.readline()
        if 'UAStartRad' in line:
            self.fst_vt['AeroDyn']['UAStartRad']             = float_read(line.split()[0])
        else:
            f.seek(file_pos)
        
        file_pos = f.tell()
        line = f.readline()
        if 'UAEndRad' in line:
            self.fst_vt['AeroDyn']['UAEndRad']             = float_read(line.split()[0])
        else:
            f.seek(file_pos)


        # Airfoil Information
        f.readline()
        self.fst_vt['AeroDyn']['AFTabMod']         = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['InCol_Alfa']       = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['InCol_Cl']         = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['InCol_Cd']         = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['InCol_Cm']         = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['InCol_Cpmin']      = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['NumAFfiles']       = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['AFNames']          = [None] * self.fst_vt['AeroDyn']['NumAFfiles']
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        for i in range(self.fst_vt['AeroDyn']['NumAFfiles']):
            af_filename = fix_path(f.readline().split()[0])[1:-1]
            self.fst_vt['AeroDyn']['AFNames'][i]   = os.path.abspath(os.path.join(fastdir, self.fst_vt['Fst']['AeroFile_path'], af_filename))

        # Rotor/Blade Properties
        f.readline()
        self.fst_vt['AeroDyn']['UseBlCm']        = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['ADBlFile1']      = quoted_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['ADBlFile2']      = quoted_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['ADBlFile3']      = quoted_read(f.readline().split()[0])

        # Hub, nacelle, and tail fin aerodynamics
        f.readline()
        self.fst_vt['AeroDyn']['VolHub'] = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['HubCenBx'] = float_read(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['VolNac'] = float_read(f.readline().split()[0])
        # data = [float(val) for val in f.readline().split(',')]
        self.fst_vt['AeroDyn']['NacCenB'] = [idx.strip() for idx in f.readline().split('NacCenB')[0].split(',')]

        self.fst_vt['AeroDyn']['NacArea'] = [idx.strip() for idx in f.readline().split('NacArea')[0].split(',')]
        self.fst_vt['AeroDyn']['NacCd'] = [idx.strip() for idx in f.readline().split('NacCd')[0].split(',')]
        self.fst_vt['AeroDyn']['NacDragAC'] = [idx.strip() for idx in f.readline().split('NacDragAC')[0].split(',')]
        f.readline()
        self.fst_vt['AeroDyn']['TFinAero'] = bool_read(f.readline().split()[0])
        tfa_filename = fix_path(f.readline().split()[0])[1:-1]
        self.fst_vt['AeroDyn']['TFinFile'] = os.path.abspath(os.path.join(fastdir, tfa_filename))

        # Tower Influence and Aerodynamics
        f.readline()
        self.fst_vt['AeroDyn']['NumTwrNds']      = int(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['TwrElev'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrDiam'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrCd'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrTI'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrCb'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrCp'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        self.fst_vt['AeroDyn']['TwrCa'] = [None]*self.fst_vt['AeroDyn']['NumTwrNds']
        for i in range(self.fst_vt['AeroDyn']['NumTwrNds']):
            data = [float(val) for val in f.readline().split()]
            self.fst_vt['AeroDyn']['TwrElev'][i] = data[0] 
            self.fst_vt['AeroDyn']['TwrDiam'][i] = data[1] 
            self.fst_vt['AeroDyn']['TwrCd'][i]   = data[2]
            self.fst_vt['AeroDyn']['TwrTI'][i]   = data[3]
            self.fst_vt['AeroDyn']['TwrCb'][i]   = data[4]
            self.fst_vt['AeroDyn']['TwrCp'][i]   = data[5]
            self.fst_vt['AeroDyn']['TwrCa'][i]   = data[6]

        # Generalized support structure joints
        f.readline()
        self.fst_vt['AeroDyn']['NumGSJoints']    = int(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['GSJointID'] = [None]*self.fst_vt['AeroDyn']['NumGSJoints']
        self.fst_vt['AeroDyn']['GSJointXi'] = [None]*self.fst_vt['AeroDyn']['NumGSJoints']
        self.fst_vt['AeroDyn']['GSJointYi'] = [None]*self.fst_vt['AeroDyn']['NumGSJoints']
        self.fst_vt['AeroDyn']['GSJointZi'] = [None]*self.fst_vt['AeroDyn']['NumGSJoints']
        for i in range(self.fst_vt['AeroDyn']['NumGSJoints']):
            data = [float(val) for val in f.readline().split()]
            self.fst_vt['AeroDyn']['GSJointID'][i] = int(data[0])
            self.fst_vt['AeroDyn']['GSJointXi'][i] = data[1]
            self.fst_vt['AeroDyn']['GSJointYi'][i] = data[2]
            self.fst_vt['AeroDyn']['GSJointZi'][i] = data[3]

        # Generalized support structure members
        f.readline()
        self.fst_vt['AeroDyn']['NumGSMembers']   = int(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['GSMemberID']  = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMJointID1'] = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMJointID2'] = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMDia1']     = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMDia2']     = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMCd1']      = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMCd2']      = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMTI1']      = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMTI2']      = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        self.fst_vt['AeroDyn']['GSMDiv']      = [None]*self.fst_vt['AeroDyn']['NumGSMembers']
        for i in range(self.fst_vt['AeroDyn']['NumGSMembers']):
            data = [float(val) for val in f.readline().split()]
            self.fst_vt['AeroDyn']['GSMemberID'][i]  = int(data[0])
            self.fst_vt['AeroDyn']['GSMJointID1'][i] = int(data[1])
            self.fst_vt['AeroDyn']['GSMJointID2'][i] = int(data[2])
            self.fst_vt['AeroDyn']['GSMDia1'][i]     = data[3]
            self.fst_vt['AeroDyn']['GSMDia2'][i]     = data[4]
            self.fst_vt['AeroDyn']['GSMCd1'][i]      = data[5]
            self.fst_vt['AeroDyn']['GSMCd2'][i]      = data[6]
            self.fst_vt['AeroDyn']['GSMTI1'][i]      = data[7]
            self.fst_vt['AeroDyn']['GSMTI2'][i]      = data[8]
            self.fst_vt['AeroDyn']['GSMDiv'][i]      = data[9]

        # Outputs
        f.readline()
        self.fst_vt['AeroDyn']['SumPrint']    = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['NBlOuts']     = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['BlOutNd']     = [idx.strip() for idx in f.readline().split('BlOutNd')[0].split(',')]
        self.fst_vt['AeroDyn']['NTwOuts']     = int(f.readline().split()[0])
        self.fst_vt['AeroDyn']['TwOutNd']     = [idx.strip() for idx in f.readline().split('TwOutNd')[0].split(',')]

        # AeroDyn Outlist
        f.readline()

        self.read_outlist(f,'AeroDyn')


        # AeroDyn optional outlist
        try:
            f.readline()
            self.fst_vt['AeroDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
            self.fst_vt['AeroDyn']['BldNd_BlOutNd']    = f.readline().split()[0]

            f.readline()
            self.read_outlist(f,'AeroDyn_Nodes')
        except:
            # The optinal outlist does not exist.
            None

        f.close()

        # Improved handling for multiple AeroDyn blade files
        ad_bld_file1 = os.path.join(fastdir, self.fst_vt['Fst']['AeroFile_path'], self.fst_vt['AeroDyn']['ADBlFile1'])
        ad_bld_file2 = os.path.join(fastdir, self.fst_vt['Fst']['AeroFile_path'], self.fst_vt['AeroDyn']['ADBlFile2'])
        ad_bld_file3 = os.path.join(fastdir, self.fst_vt['Fst']['AeroFile_path'], self.fst_vt['AeroDyn']['ADBlFile3'])

        if ad_bld_file1 == ad_bld_file2 and ad_bld_file1 == ad_bld_file3:
            # all blades are identical
            self.read_AeroDynBlade(ad_bld_file1, BladeNumber=0)
            # Copy data into the generic AeroDynBlade
            self.fst_vt['AeroDynBlade'] = self.fst_vt['AeroDynBlade'][0]
        elif self.fst_vt['ElastoDyn']['NumBl'] == 2 and ad_bld_file1 == ad_bld_file2:
            # 2 blades are identical
            self.read_AeroDynBlade(ad_bld_file1, BladeNumber=0)
            self.fst_vt['AeroDynBlade'] = self.fst_vt['AeroDynBlade'][0]
        else:
            # all blades are different
            self.read_AeroDynBlade(ad_bld_file1, BladeNumber=0)
            if self.fst_vt['ElastoDyn']['NumBl'] > 1:
                self.read_AeroDynBlade(ad_bld_file2, BladeNumber=1)
            if self.fst_vt['ElastoDyn']['NumBl'] > 2:
                self.read_AeroDynBlade(ad_bld_file3, BladeNumber=2)
            else:
                # we have a single blade
                self.fst_vt['AeroDynBlade'] = self.fst_vt['AeroDynBlade'][0]

        self.read_AeroDynPolar()
        self.read_AeroDynCoord()
        olaf_filename = os.path.join(fastdir, self.fst_vt['AeroDyn']['OLAFInputFileName'])
        if os.path.isfile(olaf_filename):
            self.read_AeroDynOLAF(olaf_filename)

    def read_AeroDynBlade(self, ad_blade_file, BladeNumber = 0):
        # AeroDyn v5.00 Blade Definition File

        # ad_blade_file = os.path.join(self.FAST_directory, self.fst_vt['Fst']['AeroFile_path'], self.fst_vt['AeroDyn']['ADBlFile1'])
        f = open(ad_blade_file)

        f.readline()
        f.readline()
        f.readline()
        # Blade Properties
        self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']       = int(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlSpn']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['t_c']            = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAC']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlSwpAC']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAng']       = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlTwist']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlChord']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlAFID']         = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCb']           = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt']        = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpn']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpt']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCan']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCat']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        self.fst_vt['AeroDynBlade'][BladeNumber]['BlCam']          = [None]*self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']
        for i in range(self.fst_vt['AeroDynBlade'][BladeNumber]['NumBlNds']):
            data = [float(val) for val in f.readline().split()]
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlSpn'][i]   = data[0] 
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAC'][i] = data[1] 
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlSwpAC'][i] = data[2]
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlCrvAng'][i]= data[3]
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlTwist'][i] = data[4]
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlChord'][i] = data[5]
            self.fst_vt['AeroDynBlade'][BladeNumber]['BlAFID'][i]  = data[6]
            if len(data) == 16:
                self.fst_vt['AeroDynBlade'][BladeNumber]['t_c'][i]     = data[7]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCb'][i]    = data[8]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn'][i] = data[9]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt'][i] = data[10]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpn'][i]   = data[11]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpt'][i]   = data[12]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCan'][i]   = data[13]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCat'][i]   = data[14]
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCam'][i]   = data[15]
            else:
                self.fst_vt['AeroDynBlade'][BladeNumber]['t_c'][i]     = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCb'][i]    = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBn'][i] = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCenBt'][i] = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpn'][i]   = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCpt'][i]   = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCan'][i]   = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCat'][i]   = 0.0
                self.fst_vt['AeroDynBlade'][BladeNumber]['BlCam'][i]   = 0.0
        
        f.close()
=======
    def read_AeroDynBlade(self, ad_blade_file, BladeNumber=0):
        return openfast_io.io.aerodyn.read_AeroDynBlade(self.fst_vt, ad_blade_file, BladeNumber, FAST_directory=self.FAST_directory)
>>>>>>> OpenFAST/main

    def read_AeroDynPolar(self):
        return openfast_io.io.aerodyn.read_AeroDynPolar(self.fst_vt)

    def read_AeroDynCoord(self):
        return openfast_io.io.aerodyn.read_AeroDynCoord(self.fst_vt)


    def read_AeroDynOLAF(self, olaf_filename):
<<<<<<< HEAD
        
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        self.fst_vt['AeroDyn']['OLAF'] = {}
        f = open(olaf_filename)
        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['IntMethod']       = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['DTfvw']           = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['FreeWakeStart']   = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['FullCircStart']   = float_read(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['CircSolvMethod']   = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['CircSolvConvCrit']    = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['CircSolvRelaxation']  = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['CircSolvMaxIter']     = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['PrescribedCircFile']  = os.path.join(fastdir, quoted_read(f.readline().split()[0])) # unmodified by this script, hence pointing to absolute location
        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['nNWPanels']   = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['nNWPanelsFree'] = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['nFWPanels']  = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['nFWPanelsFree']  = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['FWShedVorticity'] = bool_read(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['DiffusionMethod'] = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['RegDeterMethod']  = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['RegFunction']     = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['RegFunctionPart'] = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['WakeRegMethod']   = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['WakeRegFactor']   = float(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['WingRegFactor']   = float(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['CoreSpreadEddyVisc'] = int(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['TwrShadowOnWake'] = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['ShearModel']      = int_read(f.readline().split()[0])
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['VelocityMethod']  = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['TreeBranchFactor']= float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['PartPerSegment']  = int_read(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['AeroDyn']['OLAF']['WrVTk']       = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['nVTKBlades']  = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['VTKCoord']    = int_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['VTK_fps']     = float_read(f.readline().split()[0])
        self.fst_vt['AeroDyn']['OLAF']['nGridOut']    = int_read(f.readline().split()[0])
        f.readline()
        f.close()
=======
        return openfast_io.io.aerodyn.read_AeroDynOLAF(self.fst_vt, olaf_filename, FAST_directory=self.FAST_directory)
>>>>>>> OpenFAST/main

    def read_AeroDisk(self):
        return openfast_io.io.aerodisk.read_AeroDisk(self.fst_vt, FAST_directory=self.FAST_directory)


    def read_ServoDyn(self):
        return openfast_io.io.servodyn.read_ServoDyn(self.fst_vt, FAST_directory=self.FAST_directory, path2dll=self.path2dll)

    def read_StC(self, filename):
        return openfast_io.io.servodyn.read_StC(self.fst_vt, filename, FAST_directory=self.FAST_directory)
    
    def read_DISCON_in(self):
        return openfast_io.io.servodyn.read_DISCON_in(self.fst_vt, FAST_directory=self.FAST_directory)

    def read_spd_trq(self, file):
        return openfast_io.io.servodyn.read_spd_trq(self.fst_vt, file, FAST_directory=self.FAST_directory)




    def read_HydroDyn(self, hd_file):
<<<<<<< HEAD

        f = open(hd_file)

        f.readline()
        f.readline()

        self.fst_vt['HydroDyn']['Echo'] = bool_read(f.readline().split()[0])

        # FLOATING PLATFORM
        f.readline()
        self.fst_vt['HydroDyn']['PotMod']        = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['ExctnMod']      = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['ExctnDisp']     = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['ExctnCutOff']   = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['PtfmYMod']      = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['PtfmRefY']      = float_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['PtfmYCutOff']   = float_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['NExctnHdg']     = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['RdtnMod']       = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['RdtnTMax']      = float_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['RdtnDT']        = float_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['NBody']         = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['NBodyMod']      = int_read(f.readline().split()[0])
        
        # Get multiple potential files
        if self.fst_vt['HydroDyn']['NBodyMod'] == 1:
            self.fst_vt['HydroDyn']['PotFile']   = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],quoted_read(f.readline().split()[0])))]
            self.fst_vt['HydroDyn']['WAMITULEN'] = [float_read(f.readline().split()[0])]
        else:
            pot_strings = read_array(f,self.fst_vt['HydroDyn']['NBody'],str) #re.split(',| ',f.readline().strip())
            pot_strings = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],ps)) for ps in pot_strings]  # make relative to hd_file
            self.fst_vt['HydroDyn']['PotFile']   = pot_strings
            self.fst_vt['HydroDyn']['WAMITULEN'] = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmRefxt']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmRefyt']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmRefzt']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmRefztRot']  = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmVol0']      = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmCOBxt']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['PtfmCOByt']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=float)
        self.fst_vt['HydroDyn']['NAddDOF']       = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=int)
        if self.fst_vt['HydroDyn']['NBodyMod'] == 1:
            self.fst_vt['HydroDyn']['FKMod']     = int_read(f.readline().split()[0])
        else:
            self.fst_vt['HydroDyn']['FKMod']     = read_array(f,self.fst_vt['HydroDyn']['NBody'], array_type=int)
        geo_strings = read_array(f,self.fst_vt['HydroDyn']['NBody'],str) #re.split(',| ',f.readline().strip())
        geo_strings = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],gs)) for gs in geo_strings]  # make relative to hd_file
        self.fst_vt['HydroDyn']['GeoFile']       = geo_strings

        # 2ND-ORDER FLOATING PLATFORM FORCES
        f.readline()
        self.fst_vt['HydroDyn']['MnDrift']       = int_read(f.readline().split()[0]) # ?
        self.fst_vt['HydroDyn']['NewmanApp']     = int_read(f.readline().split()[0]) # ?
        self.fst_vt['HydroDyn']['DiffQTF']       = int_read(f.readline().split()[0]) # ?
        self.fst_vt['HydroDyn']['SumQTF']        = int_read(f.readline().split()[0]) # ?

        # PLATFORM ADDITIONAL STIFFNESS AND DAMPING
        f.readline()
        # Get number of F0 terms [If NBodyMod=1, one size 6*NBody x 1 vector; if NBodyMod>1, NBody size 6 x 1 vectors]
        NBody = self.fst_vt['HydroDyn']['NBody']
        if self.fst_vt['HydroDyn']['NBodyMod'] == 1:
            self.fst_vt['HydroDyn']['AddF0']         = [float(f.readline().strip().split()[0]) for i in range(6*NBody)]
        elif self.fst_vt['HydroDyn']['NBodyMod'] > 1:
            self.fst_vt['HydroDyn']['AddF0']         = [[float(idx) for idx in f.readline().strip().split()[:NBody]] for i in range(6)]
        else:
            raise Exception("Invalid value for fst_vt['HydroDyn']['NBodyMod']")

        self.fst_vt['HydroDyn']['AddCLin']       = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])
        self.fst_vt['HydroDyn']['AddBLin']       = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])
        self.fst_vt['HydroDyn']['AddBQuad']      = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])

        #STRIP THEORY OPTIONS
        f.readline()
        self.fst_vt['HydroDyn']['WaveDisp']     = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['HstMod']       = int_read(f.readline().split()[0])

        #AXIAL COEFFICIENTS
        f.readline()
        self.fst_vt['HydroDyn']['NAxCoef']       = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['AxCoefID']      = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxCd']          = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxCa']          = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxCp']          = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxFDMod']       = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxVnCOff']      = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        self.fst_vt['HydroDyn']['AxFDLoFSc']     = [None]*self.fst_vt['HydroDyn']['NAxCoef']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NAxCoef']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['AxCoefID'][i]  = int(ln[0])
            self.fst_vt['HydroDyn']['AxCd'][i]      = float_read(ln[1])
            self.fst_vt['HydroDyn']['AxCa'][i]      = float_read(ln[2])
            self.fst_vt['HydroDyn']['AxCp'][i]      = float_read(ln[3])
            self.fst_vt['HydroDyn']['AxFDMod'][i]   = float_read(ln[4])
            self.fst_vt['HydroDyn']['AxVnCOff'][i]  = float_read(ln[5])
            self.fst_vt['HydroDyn']['AxFDLoFSc'][i] = float_read(ln[6])

        #MEMBER JOINTS
        f.readline()
        self.fst_vt['HydroDyn']['NJoints']    = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['JointID']    = [None]*self.fst_vt['HydroDyn']['NJoints']
        self.fst_vt['HydroDyn']['Jointxi']    = [None]*self.fst_vt['HydroDyn']['NJoints']
        self.fst_vt['HydroDyn']['Jointyi']    = [None]*self.fst_vt['HydroDyn']['NJoints']
        self.fst_vt['HydroDyn']['Jointzi']    = [None]*self.fst_vt['HydroDyn']['NJoints']
        self.fst_vt['HydroDyn']['JointAxID']  = [None]*self.fst_vt['HydroDyn']['NJoints']
        self.fst_vt['HydroDyn']['JointOvrlp'] = [None]*self.fst_vt['HydroDyn']['NJoints']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NJoints']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['JointID'][i]    = int(ln[0])
            self.fst_vt['HydroDyn']['Jointxi'][i]    = float(ln[1])
            self.fst_vt['HydroDyn']['Jointyi'][i]    = float(ln[2])
            self.fst_vt['HydroDyn']['Jointzi'][i]    = float(ln[3])
            self.fst_vt['HydroDyn']['JointAxID'][i]  = int(ln[4])
            self.fst_vt['HydroDyn']['JointOvrlp'][i] = int(ln[5])

        #CIRCULAR MEMBER CROSS-SECTION PROPERTIES
        f.readline()
        self.fst_vt['HydroDyn']['NPropSetsCyl'] = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['CylPropSetID'] = [None]*self.fst_vt['HydroDyn']['NPropSetsCyl']
        self.fst_vt['HydroDyn']['CylPropD']     = [None]*self.fst_vt['HydroDyn']['NPropSetsCyl']
        self.fst_vt['HydroDyn']['CylPropThck']  = [None]*self.fst_vt['HydroDyn']['NPropSetsCyl']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NPropSetsCyl']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['CylPropSetID'][i] = int(ln[0])
            self.fst_vt['HydroDyn']['CylPropD'][i]     = float(ln[1])
            self.fst_vt['HydroDyn']['CylPropThck'][i]  = float(ln[2])

        #RECTANGULAR MEMBER CROSS-SECTION PROPERTIES
        f.readline()
        self.fst_vt['HydroDyn']['NPropSetsRec'] = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['RecPropSetID'] = [None]*self.fst_vt['HydroDyn']['NPropSetsRec']
        self.fst_vt['HydroDyn']['RecPropA']     = [None]*self.fst_vt['HydroDyn']['NPropSetsRec']
        self.fst_vt['HydroDyn']['RecPropB']     = [None]*self.fst_vt['HydroDyn']['NPropSetsRec']
        self.fst_vt['HydroDyn']['RecPropThck']  = [None]*self.fst_vt['HydroDyn']['NPropSetsRec']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NPropSetsRec']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['RecPropSetID'][i] = int(ln[0])
            self.fst_vt['HydroDyn']['RecPropA'][i]     = float(ln[1])
            self.fst_vt['HydroDyn']['RecPropB'][i]     = float(ln[2])
            self.fst_vt['HydroDyn']['RecPropThck'][i]  = float(ln[3])

        #SIMPLE CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        f.readline()
        f.readline()
        ln = f.readline().split()
        self.fst_vt['HydroDyn']['CylSimplCd']      = float_read(ln[0])
        self.fst_vt['HydroDyn']['CylSimplCdMG']    = float_read(ln[1])
        self.fst_vt['HydroDyn']['CylSimplCa']      = float_read(ln[2])
        self.fst_vt['HydroDyn']['CylSimplCaMG']    = float_read(ln[3])
        self.fst_vt['HydroDyn']['CylSimplCp']      = float_read(ln[4])
        self.fst_vt['HydroDyn']['CylSimplCpMG']    = float_read(ln[5])
        self.fst_vt['HydroDyn']['CylSimplAxCd']    = float_read(ln[6])
        self.fst_vt['HydroDyn']['CylSimplAxCdMG']  = float_read(ln[7])
        self.fst_vt['HydroDyn']['CylSimplAxCa']    = float_read(ln[8])
        self.fst_vt['HydroDyn']['CylSimplAxCaMG']  = float_read(ln[9])
        self.fst_vt['HydroDyn']['CylSimplAxCp']    = float_read(ln[10])
        self.fst_vt['HydroDyn']['CylSimplAxCpMG']  = float_read(ln[11])
        self.fst_vt['HydroDyn']['CylSimplCb']      = float_read(ln[12])
        self.fst_vt['HydroDyn']['CylSimplCbMG']    = float_read(ln[13])

        #SIMPLE RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        f.readline()
        f.readline()
        ln = f.readline().split()
        self.fst_vt['HydroDyn']['RecSimplCdA']     = float_read(ln[0])
        self.fst_vt['HydroDyn']['RecSimplCdAMG']   = float_read(ln[1])
        self.fst_vt['HydroDyn']['RecSimplCdB']     = float_read(ln[2])
        self.fst_vt['HydroDyn']['RecSimplCdBMG']   = float_read(ln[3])
        self.fst_vt['HydroDyn']['RecSimplCaA']     = float_read(ln[4])
        self.fst_vt['HydroDyn']['RecSimplCaAMG']   = float_read(ln[5])
        self.fst_vt['HydroDyn']['RecSimplCaB']     = float_read(ln[6])
        self.fst_vt['HydroDyn']['RecSimplCaBMG']   = float_read(ln[7])
        self.fst_vt['HydroDyn']['RecSimplCp']      = float_read(ln[8])
        self.fst_vt['HydroDyn']['RecSimplCpMG']    = float_read(ln[9])
        self.fst_vt['HydroDyn']['RecSimplAxCd']    = float_read(ln[10])
        self.fst_vt['HydroDyn']['RecSimplAxCdMG']  = float_read(ln[11])
        self.fst_vt['HydroDyn']['RecSimplAxCa']    = float_read(ln[12])
        self.fst_vt['HydroDyn']['RecSimplAxCaMG']  = float_read(ln[13])
        self.fst_vt['HydroDyn']['RecSimplAxCp']    = float_read(ln[14])
        self.fst_vt['HydroDyn']['RecSimplAxCpMG']  = float_read(ln[15])
        self.fst_vt['HydroDyn']['RecSimplCb']      = float_read(ln[16])
        self.fst_vt['HydroDyn']['RecSimplCbMG']    = float_read(ln[17])

        #DEPTH-BASED CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        self.fst_vt['HydroDyn']['NCoefDpthCyl']  = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['CylDpth']       = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCd']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCdMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCa']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCaMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCp']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCpMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCd']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCdMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCa']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCaMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCp']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthAxCpMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCb']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        self.fst_vt['HydroDyn']['CylDpthCbMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthCyl']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NCoefDpthCyl']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['CylDpth'][i]       = float_read(ln[0])
            self.fst_vt['HydroDyn']['CylDpthCd'][i]     = float_read(ln[1])
            self.fst_vt['HydroDyn']['CylDpthCdMG'][i]   = float_read(ln[2])
            self.fst_vt['HydroDyn']['CylDpthCa'][i]     = float_read(ln[3])
            self.fst_vt['HydroDyn']['CylDpthCaMG'][i]   = float_read(ln[4])
            self.fst_vt['HydroDyn']['CylDpthCp'][i]     = float_read(ln[5])
            self.fst_vt['HydroDyn']['CylDpthCpMG'][i]   = float_read(ln[6])
            self.fst_vt['HydroDyn']['CylDpthAxCd'][i]   = float_read(ln[7])
            self.fst_vt['HydroDyn']['CylDpthAxCdMG'][i] = float_read(ln[8])
            self.fst_vt['HydroDyn']['CylDpthAxCa'][i]   = float_read(ln[9])
            self.fst_vt['HydroDyn']['CylDpthAxCaMG'][i] = float_read(ln[10])
            self.fst_vt['HydroDyn']['CylDpthAxCp'][i]   = float_read(ln[11])
            self.fst_vt['HydroDyn']['CylDpthAxCpMG'][i] = float_read(ln[12])
            self.fst_vt['HydroDyn']['CylDpthCb'][i]     = float_read(ln[13])
            self.fst_vt['HydroDyn']['CylDpthCbMG'][i]   = float_read(ln[14])

        #DEPTH-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        self.fst_vt['HydroDyn']['NCoefDpthRec']  = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['RecDpth']       = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCdA']    = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCdAMG']  = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCdB']    = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCdBMG']  = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCaA']    = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCaAMG']  = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCaB']    = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCaBMG']  = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCp']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCpMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCd']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCdMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCa']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCaMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCp']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthAxCpMG'] = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCb']     = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        self.fst_vt['HydroDyn']['RecDpthCbMG']   = [None]*self.fst_vt['HydroDyn']['NCoefDpthRec']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NCoefDpthRec']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['RecDpth'][i]       = float_read(ln[0])
            self.fst_vt['HydroDyn']['RecDpthCdA'][i]    = float_read(ln[1])
            self.fst_vt['HydroDyn']['RecDpthCdAMG'][i]  = float_read(ln[2])
            self.fst_vt['HydroDyn']['RecDpthCdB'][i]    = float_read(ln[3])
            self.fst_vt['HydroDyn']['RecDpthCdBMG'][i]  = float_read(ln[4])
            self.fst_vt['HydroDyn']['RecDpthCaA'][i]    = float_read(ln[5])
            self.fst_vt['HydroDyn']['RecDpthCaAMG'][i]  = float_read(ln[6])
            self.fst_vt['HydroDyn']['RecDpthCaB'][i]    = float_read(ln[7])
            self.fst_vt['HydroDyn']['RecDpthCaBMG'][i]  = float_read(ln[8])
            self.fst_vt['HydroDyn']['RecDpthCp'][i]     = float_read(ln[9])
            self.fst_vt['HydroDyn']['RecDpthCpMG'][i]   = float_read(ln[10])
            self.fst_vt['HydroDyn']['RecDpthAxCd'][i]   = float_read(ln[11])
            self.fst_vt['HydroDyn']['RecDpthAxCdMG'][i] = float_read(ln[12])
            self.fst_vt['HydroDyn']['RecDpthAxCa'][i]   = float_read(ln[13])
            self.fst_vt['HydroDyn']['RecDpthAxCaMG'][i] = float_read(ln[14])
            self.fst_vt['HydroDyn']['RecDpthAxCp'][i]   = float_read(ln[15])
            self.fst_vt['HydroDyn']['RecDpthAxCpMG'][i] = float_read(ln[16])
            self.fst_vt['HydroDyn']['RecDpthCb'][i]     = float_read(ln[17])
            self.fst_vt['HydroDyn']['RecDpthCbMG'][i]   = float_read(ln[18])

        #MEMBER-BASED CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        self.fst_vt['HydroDyn']['NCoefMembersCyl']  = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['MemberID_HydCCyl'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCd1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCd2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCdMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCdMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCa1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCa2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCaMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCaMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCp1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCp2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCpMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCpMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCd1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCd2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCdMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCdMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCa1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCa2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCaMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCaMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCp1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCp2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCpMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberAxCpMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCb1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCb2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCbMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']
        self.fst_vt['HydroDyn']['CylMemberCbMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersCyl']

        f.readline()
        f.readline()
        for i in range(self.fst_vt['HydroDyn']['NCoefMembersCyl']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['MemberID_HydCCyl'][i] = int(ln[0])
            self.fst_vt['HydroDyn']['CylMemberCd1'][i]     = float_read(ln[1])
            self.fst_vt['HydroDyn']['CylMemberCd2'][i]     = float_read(ln[2])
            self.fst_vt['HydroDyn']['CylMemberCdMG1'][i]   = float_read(ln[3])
            self.fst_vt['HydroDyn']['CylMemberCdMG2'][i]   = float_read(ln[4])
            self.fst_vt['HydroDyn']['CylMemberCa1'][i]     = float_read(ln[5])
            self.fst_vt['HydroDyn']['CylMemberCa2'][i]     = float_read(ln[6])
            self.fst_vt['HydroDyn']['CylMemberCaMG1'][i]   = float_read(ln[7])
            self.fst_vt['HydroDyn']['CylMemberCaMG2'][i]   = float_read(ln[8])
            self.fst_vt['HydroDyn']['CylMemberCp1'][i]     = float_read(ln[9])
            self.fst_vt['HydroDyn']['CylMemberCp2'][i]     = float_read(ln[10])
            self.fst_vt['HydroDyn']['CylMemberCpMG1'][i]   = float_read(ln[11])
            self.fst_vt['HydroDyn']['CylMemberCpMG2'][i]   = float_read(ln[12])
            self.fst_vt['HydroDyn']['CylMemberAxCd1'][i]   = float_read(ln[13])
            self.fst_vt['HydroDyn']['CylMemberAxCd2'][i]   = float_read(ln[14])
            self.fst_vt['HydroDyn']['CylMemberAxCdMG1'][i] = float_read(ln[15])
            self.fst_vt['HydroDyn']['CylMemberAxCdMG2'][i] = float_read(ln[16])
            self.fst_vt['HydroDyn']['CylMemberAxCa1'][i]   = float_read(ln[17])
            self.fst_vt['HydroDyn']['CylMemberAxCa2'][i]   = float_read(ln[18])
            self.fst_vt['HydroDyn']['CylMemberAxCaMG1'][i] = float_read(ln[19])
            self.fst_vt['HydroDyn']['CylMemberAxCaMG2'][i] = float_read(ln[20])
            self.fst_vt['HydroDyn']['CylMemberAxCp1'][i]   = float_read(ln[21])
            self.fst_vt['HydroDyn']['CylMemberAxCp2'][i]   = float_read(ln[22])
            self.fst_vt['HydroDyn']['CylMemberAxCpMG1'][i] = float_read(ln[23])
            self.fst_vt['HydroDyn']['CylMemberAxCpMG2'][i] = float_read(ln[24])
            self.fst_vt['HydroDyn']['CylMemberCb1'][i]     = float_read(ln[25])
            self.fst_vt['HydroDyn']['CylMemberCb2'][i]     = float_read(ln[26])
            self.fst_vt['HydroDyn']['CylMemberCbMG1'][i]   = float_read(ln[27])
            self.fst_vt['HydroDyn']['CylMemberCbMG2'][i]   = float_read(ln[28])

        #MEMBER-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
        f.readline()
        self.fst_vt['HydroDyn']['NCoefMembersRec']  = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['MemberID_HydCRec'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdA1']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdA2']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdAMG1']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdAMG2']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdB1']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdB2']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdBMG1']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCdBMG2']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaA1']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaA2']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaAMG1']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaAMG2']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaB1']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaB2']    = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaBMG1']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCaBMG2']  = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCp1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCp2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCpMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCpMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCd1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCd2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCdMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCdMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCa1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCa2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCaMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCaMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCp1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCp2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCpMG1'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberAxCpMG2'] = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCb1']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCb2']     = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCbMG1']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']
        self.fst_vt['HydroDyn']['RecMemberCbMG2']   = [None]*self.fst_vt['HydroDyn']['NCoefMembersRec']

        f.readline()
        f.readline()
        for i in range(self.fst_vt['HydroDyn']['NCoefMembersRec']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['MemberID_HydCRec'][i] = int(ln[0])
            self.fst_vt['HydroDyn']['RecMemberCdA1'][i]    = float_read(ln[1])
            self.fst_vt['HydroDyn']['RecMemberCdA2'][i]    = float_read(ln[2])
            self.fst_vt['HydroDyn']['RecMemberCdAMG1'][i]  = float_read(ln[3])
            self.fst_vt['HydroDyn']['RecMemberCdAMG2'][i]  = float_read(ln[4])
            self.fst_vt['HydroDyn']['RecMemberCdB1'][i]    = float_read(ln[5])
            self.fst_vt['HydroDyn']['RecMemberCdB2'][i]    = float_read(ln[6])
            self.fst_vt['HydroDyn']['RecMemberCdBMG1'][i]  = float_read(ln[7])
            self.fst_vt['HydroDyn']['RecMemberCdBMG2'][i]  = float_read(ln[8])
            self.fst_vt['HydroDyn']['RecMemberCaA1'][i]    = float_read(ln[9])
            self.fst_vt['HydroDyn']['RecMemberCaA2'][i]    = float_read(ln[10])
            self.fst_vt['HydroDyn']['RecMemberCaAMG1'][i]  = float_read(ln[11])
            self.fst_vt['HydroDyn']['RecMemberCaAMG2'][i]  = float_read(ln[12])
            self.fst_vt['HydroDyn']['RecMemberCaB1'][i]    = float_read(ln[13])
            self.fst_vt['HydroDyn']['RecMemberCaB2'][i]    = float_read(ln[14])
            self.fst_vt['HydroDyn']['RecMemberCaBMG1'][i]  = float_read(ln[15])
            self.fst_vt['HydroDyn']['RecMemberCaBMG2'][i]  = float_read(ln[16])
            self.fst_vt['HydroDyn']['RecMemberCp1'][i]     = float_read(ln[17])
            self.fst_vt['HydroDyn']['RecMemberCp2'][i]     = float_read(ln[18])
            self.fst_vt['HydroDyn']['RecMemberCpMG1'][i]   = float_read(ln[19])
            self.fst_vt['HydroDyn']['RecMemberCpMG2'][i]   = float_read(ln[20])
            self.fst_vt['HydroDyn']['RecMemberAxCd1'][i]   = float_read(ln[21])
            self.fst_vt['HydroDyn']['RecMemberAxCd2'][i]   = float_read(ln[22])
            self.fst_vt['HydroDyn']['RecMemberAxCdMG1'][i] = float_read(ln[23])
            self.fst_vt['HydroDyn']['RecMemberAxCdMG2'][i] = float_read(ln[24])
            self.fst_vt['HydroDyn']['RecMemberAxCa1'][i]   = float_read(ln[25])
            self.fst_vt['HydroDyn']['RecMemberAxCa2'][i]   = float_read(ln[26])
            self.fst_vt['HydroDyn']['RecMemberAxCaMG1'][i] = float_read(ln[27])
            self.fst_vt['HydroDyn']['RecMemberAxCaMG2'][i] = float_read(ln[28])
            self.fst_vt['HydroDyn']['RecMemberAxCp1'][i]   = float_read(ln[29])
            self.fst_vt['HydroDyn']['RecMemberAxCp2'][i]   = float_read(ln[30])
            self.fst_vt['HydroDyn']['RecMemberAxCpMG1'][i] = float_read(ln[31])
            self.fst_vt['HydroDyn']['RecMemberAxCpMG2'][i] = float_read(ln[32])
            self.fst_vt['HydroDyn']['RecMemberCb1'][i]     = float_read(ln[33])
            self.fst_vt['HydroDyn']['RecMemberCb2'][i]     = float_read(ln[34])
            self.fst_vt['HydroDyn']['RecMemberCbMG1'][i]   = float_read(ln[35])
            self.fst_vt['HydroDyn']['RecMemberCbMG2'][i]   = float_read(ln[36])

        #MEMBERS
        f.readline()
        self.fst_vt['HydroDyn']['NMembers']    = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['MemberID']    = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MJointID1']   = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MJointID2']   = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MPropSetID1'] = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MPropSetID2'] = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MSecGeom']    = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MSpinOrient'] = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MDivSize']    = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MCoefMod']    = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['MHstLMod']    = [None]*self.fst_vt['HydroDyn']['NMembers']
        self.fst_vt['HydroDyn']['PropPot']     = [None]*self.fst_vt['HydroDyn']['NMembers']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NMembers']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['MemberID'][i]    = int(ln[0])
            self.fst_vt['HydroDyn']['MJointID1'][i]   = int(ln[1])
            self.fst_vt['HydroDyn']['MJointID2'][i]   = int(ln[2])
            self.fst_vt['HydroDyn']['MPropSetID1'][i] = int(ln[3])
            self.fst_vt['HydroDyn']['MPropSetID2'][i] = int(ln[4])
            self.fst_vt['HydroDyn']['MSecGeom'][i]    = int(ln[5])
            self.fst_vt['HydroDyn']['MSpinOrient'][i] = float(ln[6])
            self.fst_vt['HydroDyn']['MDivSize'][i]    = float(ln[7])
            self.fst_vt['HydroDyn']['MCoefMod'][i]    = int(ln[8])
            self.fst_vt['HydroDyn']['MHstLMod'][i]    = int(ln[9])
            self.fst_vt['HydroDyn']['PropPot'][i]     = bool_read(ln[10])

        #FILLED MEMBERS
        f.readline()
        self.fst_vt['HydroDyn']['NFillGroups'] = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['FillNumM']    = [None]*self.fst_vt['HydroDyn']['NFillGroups']
        self.fst_vt['HydroDyn']['FillMList']   = [None]*self.fst_vt['HydroDyn']['NFillGroups']
        self.fst_vt['HydroDyn']['FillFSLoc']   = [None]*self.fst_vt['HydroDyn']['NFillGroups']
        self.fst_vt['HydroDyn']['FillDens']    = [None]*self.fst_vt['HydroDyn']['NFillGroups']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NFillGroups']):
            ln = f.readline().split()
            n_fill =  int(ln[0])
            self.fst_vt['HydroDyn']['FillNumM'][i]  = n_fill
            self.fst_vt['HydroDyn']['FillMList'][i] = [int(j) for j in ln[1:1+n_fill]]
            self.fst_vt['HydroDyn']['FillFSLoc'][i] = float(ln[n_fill+1])
            if ln[n_fill+2] == 'DEFAULT':
                self.fst_vt['HydroDyn']['FillDens'][i]  = 'DEFAULT'
            else:
                self.fst_vt['HydroDyn']['FillDens'][i]  = float(ln[n_fill+2])

        #MARINE GROWTH
        f.readline()
        self.fst_vt['HydroDyn']['NMGDepths'] = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['MGDpth']    = [None]*self.fst_vt['HydroDyn']['NMGDepths']
        self.fst_vt['HydroDyn']['MGThck']    = [None]*self.fst_vt['HydroDyn']['NMGDepths']
        self.fst_vt['HydroDyn']['MGDens']    = [None]*self.fst_vt['HydroDyn']['NMGDepths']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NMGDepths']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['MGDpth'][i] = float(ln[0])
            self.fst_vt['HydroDyn']['MGThck'][i] = float(ln[1])
            self.fst_vt['HydroDyn']['MGDens'][i] = float(ln[2])

        #MEMBER OUTPUT LIST
        f.readline()
        self.fst_vt['HydroDyn']['NMOutputs'] = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['MemberID_out']  = [None]*self.fst_vt['HydroDyn']['NMOutputs']
        self.fst_vt['HydroDyn']['NOutLoc']   = [None]*self.fst_vt['HydroDyn']['NMOutputs']
        self.fst_vt['HydroDyn']['NodeLocs']  = [None]*self.fst_vt['HydroDyn']['NMOutputs']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['HydroDyn']['NMOutputs']):
            ln = f.readline().split()
            self.fst_vt['HydroDyn']['MemberID_out'][i] = int(ln[0])
            self.fst_vt['HydroDyn']['NOutLoc'][i]  = int(ln[1])
            self.fst_vt['HydroDyn']['NodeLocs'][i] = float(ln[2])

        #JOINT OUTPUT LIST
        f.readline()
        self.fst_vt['HydroDyn']['NJOutputs'] = int_read(f.readline().split()[0])
        if int(self.fst_vt['HydroDyn']['NJOutputs']) > 0:
            self.fst_vt['HydroDyn']['JOutLst']   = [int(idx.strip()) for idx in f.readline().split('JOutLst')[0].split(',')]
        else:
            f.readline()
            self.fst_vt['HydroDyn']['JOutLst']   = [0]

        #OUTPUT
        f.readline()
        self.fst_vt['HydroDyn']['HDSum']     = bool_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['OutAll']    = bool_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['OutSwtch']  = int_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['OutFmt']    = quoted_read(f.readline().split()[0])
        self.fst_vt['HydroDyn']['OutSFmt']   = quoted_read(f.readline().split()[0])

        # HydroDyn Outlist
        f.readline()
        self.read_outlist(f, 'HydroDyn')

        f.close()

    def read_SeaState(self, ss_file):

        f = open(ss_file)

        f.readline()
        f.readline()

        self.fst_vt['SeaState']['Echo'] = bool_read(f.readline().split()[0])
        # ENVIRONMENTAL CONDITIONS
        f.readline()
        self.fst_vt['SeaState']['WtrDens'] = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WtrDpth'] = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['MSL2SWL'] = float_read(f.readline().split()[0])

        # SPATIAL DISCRETIZATION
        f.readline()
        self.fst_vt['SeaState']['X_HalfWidth']  = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['Y_HalfWidth']  = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['Z_Depth']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['NX']           = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['NY']           = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['NZ']           = int_read(f.readline().split()[0])

        # WAVES
        f.readline()
        self.fst_vt['SeaState']['WaveMod']       = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveStMod']     = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvCrntMod']     = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveTMax']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveDT']        = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveHs']        = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveTp']        = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WavePkShp']     = float_read(f.readline().split()[0]) # default
        self.fst_vt['SeaState']['WvLowCOff']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvHiCOff']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveDir']       = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveDirMod']    = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveDirSpread'] = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveNDir']      = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveDirRange']  = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveSeed1']     = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveSeed2']     = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveNDAmp']     = bool_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvKinFile']     = quoted_read(f.readline().split()[0])

        # 2ND-ORDER WAVES
        f.readline()
        self.fst_vt['SeaState']['WvDiffQTF']     = bool_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvSumQTF']      = bool_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvLowCOffD']    = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvHiCOffD']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvLowCOffS']    = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WvHiCOffS']     = float_read(f.readline().split()[0])
        
        # CONSTRAINED WAVE
        f.readline()
        self.fst_vt['SeaState']['ConstWaveMod'] = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CrestHmax']    = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CrestTime']    = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CrestXi']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CrestYi']      = float_read(f.readline().split()[0])

        # CURRENT
        f.readline()
        self.fst_vt['SeaState']['CurrMod']       = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrSSV0']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrSSDir']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrNSRef']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrNSV0']      = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrNSDir']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrDIV']       = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrDIDir']     = float_read(f.readline().split()[0])
        self.fst_vt['SeaState']['CurrFile']      = quoted_read(f.readline().split()[0])

        # MacCamy-Fuchs Diffraction Model
        f.readline()
        self.fst_vt['SeaState']['MCFD']     = float_read(f.readline().split()[0])

        # OUTPUT
        f.readline()
        self.fst_vt['SeaState']['SeaStSum']     = bool_read(f.readline().split()[0])
        self.fst_vt['SeaState']['OutSwtch']     = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['OutFmt']       = quoted_read(f.readline().split()[0])
        self.fst_vt['SeaState']['OutSFmt']      = quoted_read(f.readline().split()[0])
        self.fst_vt['SeaState']['NWaveElev']    = int_read(f.readline().split()[0])
        self.fst_vt['SeaState']['WaveElevxi']   = [float_read(idx.strip()) for idx in f.readline().split('WaveElevxi')[0].replace(',',' ').split()]
        self.fst_vt['SeaState']['WaveElevyi']   = [float_read(idx.strip()) for idx in f.readline().split('WaveElevyi')[0].replace(',',' ').split()]
        self.fst_vt['SeaState']['NWaveKin']     = int_read(f.readline().split()[0])
        NWaveKin = self.fst_vt['SeaState']['NWaveKin']
        if NWaveKin:
            self.fst_vt['SeaState']['WaveKinxi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinxi')[0].replace(',',' ').split()]
            self.fst_vt['SeaState']['WaveKinyi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinyi')[0].replace(',',' ').split()]
            self.fst_vt['SeaState']['WaveKinzi'] = [float_read(idx.strip()) for idx in f.readline().split('WaveKinzi')[0].replace(',',' ').split()]
        else:
            [f.readline() for i in range(3)]
            # Unused, filled with dummy location
            self.fst_vt['SeaState']['WaveKinxi'] = [0]
            self.fst_vt['SeaState']['WaveKinyi'] = [0]
            self.fst_vt['SeaState']['WaveKinzi'] = [0]


        # SeaState Outlist
        f.readline()
        self.read_outlist_freeForm(f,'SeaState')

        f.close()
=======
        return openfast_io.io.hydrodyn.read_HydroDyn(self.fst_vt, hd_file)

    def read_SeaState(self, ss_file):
        return openfast_io.io.seastate.read_SeaState(self.fst_vt, ss_file)
>>>>>>> OpenFAST/main
    
    
    def read_SubDyn(self, sd_file):
        return openfast_io.io.subdyn.read_SubDyn(self.fst_vt, sd_file)


    def read_ExtPtfm(self, ep_file):
        return openfast_io.io.extptfm.read_ExtPtfm(self.fst_vt, ep_file)


    def read_Superelement(self, superelement_file):
        return openfast_io.io.extptfm.read_Superelement(self.fst_vt, superelement_file)


    def read_Connections(self, connection_file, nDOF):
        return openfast_io.io.extptfm.read_Connections(self.fst_vt, connection_file, nDOF)


    def read_UserForcing(self, userforcing_file, nDOF):
        return openfast_io.io.extptfm.read_UserForcing(self.fst_vt, userforcing_file, nDOF)


    def read_ConnForcing(self, connforcing_file, nConn):
        return openfast_io.io.extptfm.read_ConnForcing(self.fst_vt, connforcing_file, nConn)


    def read_MAP(self, map_file):
        return openfast_io.io.map.read_MAP(self.fst_vt, map_file)

    def read_MoorDyn(self, moordyn_file):
        return openfast_io.io.moordyn.read_MoorDyn(self.fst_vt, moordyn_file)

    def read_WaterKin(self, WaterKin_file):
        return openfast_io.io.moordyn.read_WaterKin(self.fst_vt, WaterKin_file)

<<<<<<< HEAD
        # Init optional headers so they exist for writer, even if not read
        self.fst_vt['MoorDyn']['Rod_Name'] = []
        self.fst_vt['MoorDyn']['Body_ID'] = []
        self.fst_vt['MoorDyn']['Rod_ID'] = []

        # MoorDyn
        data_line = f.readline()
        while data_line:

            # Split and join so all headers are same when detecting next section
            data_line = data_line.strip().split()
            data_line = ''.join(data_line).lower()

            # Line Types
            if 'linetypes' in data_line or 'linedictionary' in data_line:
                f.readline()
                f.readline()

                # Line types
                self.fst_vt['MoorDyn']['Name'] = []
                self.fst_vt['MoorDyn']['Diam']     = []
                self.fst_vt['MoorDyn']['MassDen']  = []
                self.fst_vt['MoorDyn']['EA']       = []
                self.fst_vt['MoorDyn']['NonLinearEA']       = []
                self.fst_vt['MoorDyn']['BA_zeta']  = []
                self.fst_vt['MoorDyn']['EI']  = []
                self.fst_vt['MoorDyn']['Cd']      = []
                self.fst_vt['MoorDyn']['Ca']      = []
                self.fst_vt['MoorDyn']['CdAx']      = []
                self.fst_vt['MoorDyn']['CaAx']      = []
                self.fst_vt['MoorDyn']['Cl']      = []
                self.fst_vt['MoorDyn']['dF']      = []
                self.fst_vt['MoorDyn']['cF']      = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same.
                    self.fst_vt['MoorDyn']['Name'].append(str(data_line[0]))
                    self.fst_vt['MoorDyn']['Diam'].append(float(data_line[1]))
                    self.fst_vt['MoorDyn']['MassDen'].append(float(data_line[2]))
                    self.fst_vt['MoorDyn']['EA'].append([float_read(dl) for dl in data_line[3].split('|')])
                    self.fst_vt['MoorDyn']['BA_zeta'].append([float(dl) for dl in data_line[4].split('|')])
                    self.fst_vt['MoorDyn']['EI'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['Cd'].append(float(data_line[6]))
                    self.fst_vt['MoorDyn']['Ca'].append(float(data_line[7]))
                    self.fst_vt['MoorDyn']['CdAx'].append(float(data_line[8]))
                    self.fst_vt['MoorDyn']['CaAx'].append(float(data_line[9]))
                    if len(data_line) == 10:
                        self.fst_vt['MoorDyn']['Cl'].append(None)
                        self.fst_vt['MoorDyn']['dF'].append(None)
                        self.fst_vt['MoorDyn']['cF'].append(None)
                    elif (len(data_line) == 11):
                        self.fst_vt['MoorDyn']['Cl'].append(float(data_line[10]))
                        self.fst_vt['MoorDyn']['dF'].append(None)
                        self.fst_vt['MoorDyn']['cF'].append(None)
                    elif (len(data_line) == 13):
                        self.fst_vt['MoorDyn']['Cl'].append(float(data_line[10]))
                        self.fst_vt['MoorDyn']['dF'].append(float(data_line[11]))
                        self.fst_vt['MoorDyn']['cF'].append(float(data_line[12]))

                    if type(self.fst_vt['MoorDyn']['EA'][0]) is str:
                        EA_file = os.path.normpath(os.path.join(os.path.dirname(moordyn_file), self.fst_vt['MoorDyn']['EA'][0]))
                        self.fst_vt['MoorDyn']['NonLinearEA'].append(self.read_NonLinearEA(EA_file))
                    else:
                        self.fst_vt['MoorDyn']['NonLinearEA'].append(None) # Empty to keep track of which non-linear EA files go with what line

                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join

            elif 'rodtypes' in data_line or 'roddictionary' in data_line: 
                data_line = f.readline()
                data_line = f.readline()

                self.fst_vt['MoorDyn']['Rod_Diam'] = []
                self.fst_vt['MoorDyn']['Rod_MassDen'] = []
                self.fst_vt['MoorDyn']['Rod_Cd'] = []
                self.fst_vt['MoorDyn']['Rod_Ca'] = []
                self.fst_vt['MoorDyn']['Rod_CdEnd'] = []
                self.fst_vt['MoorDyn']['Rod_CaEnd'] = []

                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Rod_Name'].append(data_line[0]) 
                    self.fst_vt['MoorDyn']['Rod_Diam'].append(float(data_line[1]))
                    self.fst_vt['MoorDyn']['Rod_MassDen'].append(float(data_line[2]))
                    self.fst_vt['MoorDyn']['Rod_Cd'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['Rod_Ca'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['Rod_CdEnd'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['Rod_CaEnd'].append(float(data_line[6]))
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly        

            
            elif 'bodies' in data_line or 'bodylist' in data_line or 'bodyproperties' in data_line:
                        
                f.readline()
                f.readline()
                self.fst_vt['MoorDyn']['Body_ID'] = []
                self.fst_vt['MoorDyn']['Body_Attachment'] = []
                self.fst_vt['MoorDyn']['X0']    = []
                self.fst_vt['MoorDyn']['Y0']    = []
                self.fst_vt['MoorDyn']['Z0']    = []
                self.fst_vt['MoorDyn']['r0']    = []
                self.fst_vt['MoorDyn']['p0']    = []
                self.fst_vt['MoorDyn']['y0']    = []
                self.fst_vt['MoorDyn']['Body_Mass']    = []
                self.fst_vt['MoorDyn']['Body_CG']    = []
                self.fst_vt['MoorDyn']['Body_I']  = []
                self.fst_vt['MoorDyn']['Body_Volume']   = []
                self.fst_vt['MoorDyn']['Body_CdA']   = []
                self.fst_vt['MoorDyn']['Body_Ca']   = []

                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Body_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['Body_Attachment'].append(data_line[1])
                    self.fst_vt['MoorDyn']['X0'].append(float(data_line[2]))
                    self.fst_vt['MoorDyn']['Y0'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['Z0'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['r0'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['p0'].append(float(data_line[6]))
                    self.fst_vt['MoorDyn']['y0'].append(float(data_line[7]))
                    self.fst_vt['MoorDyn']['Body_Mass'].append(float(data_line[8]))
                    self.fst_vt['MoorDyn']['Body_CG'].append([float(dl) for dl in data_line[9].split('|')])
                    self.fst_vt['MoorDyn']['Body_I'].append([float(dl) for dl in data_line[10].split('|')])
                    self.fst_vt['MoorDyn']['Body_Volume'].append(float(data_line[11]))
                    self.fst_vt['MoorDyn']['Body_CdA'].append([float(dl) for dl in data_line[12].split('|')])
                    self.fst_vt['MoorDyn']['Body_Ca'].append([float(dl) for dl in data_line[13].split('|')])
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly        


            elif 'rods' in data_line or 'rodlist' in data_line or 'rodproperties' in data_line: 
                f.readline()
                f.readline()
                self.fst_vt['MoorDyn']['Rod_ID'] = []
                self.fst_vt['MoorDyn']['Rod_Type'] = []
                self.fst_vt['MoorDyn']['Rod_Attachment'] = []
                self.fst_vt['MoorDyn']['Xa']    = []
                self.fst_vt['MoorDyn']['Ya']    = []
                self.fst_vt['MoorDyn']['Za']    = []
                self.fst_vt['MoorDyn']['Xb']    = []
                self.fst_vt['MoorDyn']['Yb']    = []
                self.fst_vt['MoorDyn']['Zb']    = []
                self.fst_vt['MoorDyn']['Rod_NumSegs']    = []
                self.fst_vt['MoorDyn']['RodOutputs']    = []

                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Rod_ID'].append(data_line[0])
                    self.fst_vt['MoorDyn']['Rod_Type'].append(data_line[1])
                    self.fst_vt['MoorDyn']['Rod_Attachment'].append(data_line[2])
                    self.fst_vt['MoorDyn']['Xa'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['Ya'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['Za'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['Xb'].append(float(data_line[6]))
                    self.fst_vt['MoorDyn']['Yb'].append(float(data_line[7]))
                    self.fst_vt['MoorDyn']['Zb'].append(float(data_line[8]))
                    self.fst_vt['MoorDyn']['Rod_NumSegs'].append(int(data_line[9]))
                    self.fst_vt['MoorDyn']['RodOutputs'].append(data_line[10])
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly     

            elif 'points' in data_line or 'connectionproperties' in data_line or \
                'nodeproperties' in data_line or 'pointproperties' in data_line or \
                    'pointlist' in data_line:

                f.readline()
                f.readline()
                self.fst_vt['MoorDyn']['Point_ID'] = []
                self.fst_vt['MoorDyn']['Attachment'] = []
                self.fst_vt['MoorDyn']['X']    = []
                self.fst_vt['MoorDyn']['Y']    = []
                self.fst_vt['MoorDyn']['Z']    = []
                self.fst_vt['MoorDyn']['M']    = []
                self.fst_vt['MoorDyn']['V']    = []
                self.fst_vt['MoorDyn']['CdA']  = []
                self.fst_vt['MoorDyn']['CA']   = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Point_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['Attachment'].append(str(data_line[1]))
                    self.fst_vt['MoorDyn']['X'].append(float(data_line[2]))
                    self.fst_vt['MoorDyn']['Y'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['Z'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['M'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['V'].append(float(data_line[6]))
                    self.fst_vt['MoorDyn']['CdA'].append(float(data_line[7]))
                    self.fst_vt['MoorDyn']['CA'].append(float(data_line[8]))
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly     

            elif 'lines' in data_line or 'lineproperties' in data_line or 'linelist' in data_line: 
                f.readline()
                f.readline()

                # Lines
                self.fst_vt['MoorDyn']['Line_ID']     = []
                self.fst_vt['MoorDyn']['LineType']    = []
                self.fst_vt['MoorDyn']['AttachA']     = []
                self.fst_vt['MoorDyn']['AttachB']     = []
                self.fst_vt['MoorDyn']['UnstrLen']    = []
                self.fst_vt['MoorDyn']['NumSegs']     = []
                self.fst_vt['MoorDyn']['Outputs']     = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Line_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['LineType'].append(str(data_line[1]))
                    self.fst_vt['MoorDyn']['AttachA'].append(str(data_line[2]))
                    self.fst_vt['MoorDyn']['AttachB'].append(str(data_line[3]))
                    self.fst_vt['MoorDyn']['UnstrLen'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['NumSegs'].append(int(data_line[5]))
                    self.fst_vt['MoorDyn']['Outputs'].append(str(data_line[6]))
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly

            elif '---' in data_line and 'slipsupport' in data_line: 
                f.readline()
                f.readline()

                # Lines
                self.fst_vt['MoorDyn']['SlipSupport_ID']        = []
                self.fst_vt['MoorDyn']['SlipSupport_Point']     = []
                self.fst_vt['MoorDyn']['SlipSupport_Line']      = []
                self.fst_vt['MoorDyn']['SlipSupport_Width']     = []
                self.fst_vt['MoorDyn']['SlipSupport_K']         = []
                self.fst_vt['MoorDyn']['SlipSupport_Zeta']      = []
                self.fst_vt['MoorDyn']['SlipSupport_MuS']       = []
                self.fst_vt['MoorDyn']['SlipSupport_MuK']       = []
                self.fst_vt['MoorDyn']['SlipSupport_VTol']      = []
                self.fst_vt['MoorDyn']['SlipSupport_VS']        = []
                self.fst_vt['MoorDyn']['SlipSupport_StickDisp'] = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['SlipSupport_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['SlipSupport_Point'].append(int(data_line[1]))
                    self.fst_vt['MoorDyn']['SlipSupport_Line'].append(int(data_line[2]))
                    self.fst_vt['MoorDyn']['SlipSupport_Width'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['SlipSupport_K'].append(float(data_line[4]))
                    self.fst_vt['MoorDyn']['SlipSupport_Zeta'].append(float(data_line[5]))
                    self.fst_vt['MoorDyn']['SlipSupport_MuS'].append(float(data_line[6]))
                    self.fst_vt['MoorDyn']['SlipSupport_MuK'].append(float(data_line[7]))
                    self.fst_vt['MoorDyn']['SlipSupport_VTol'].append(float(data_line[8]))
                    self.fst_vt['MoorDyn']['SlipSupport_VS'].append(float(data_line[9]))
                    self.fst_vt['MoorDyn']['SlipSupport_StickDisp'].append(float(data_line[10]))
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly

            elif 'failure' in data_line.lower(): 
                f.readline()
                f.readline()

                self.fst_vt['MoorDyn']['Failure_ID'] = []
                self.fst_vt['MoorDyn']['Failure_Point'] = []
                self.fst_vt['MoorDyn']['Failure_Line(s)'] = []
                self.fst_vt['MoorDyn']['FailTime'] = []
                self.fst_vt['MoorDyn']['FailTen'] = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['Failure_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['Failure_Point'].append(data_line[1])
                    self.fst_vt['MoorDyn']['Failure_Line(s)'].append([int(dl) for dl in data_line[2].split(',')])
                    self.fst_vt['MoorDyn']['FailTime'].append(float(data_line[3]))
                    self.fst_vt['MoorDyn']['FailTen'].append(float(data_line[4]))
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly 

            elif 'control' in data_line.lower():
                f.readline()
                f.readline()
        
                # read optional control inputs, there are other optional MoorDyn sections/inputs
                self.fst_vt['MoorDyn']['ChannelID'] = []
                self.fst_vt['MoorDyn']['Lines_Control'] = []

                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['ChannelID'].append(int(data_line[0]))
                    # Line(s) is a list of mooring lines, spaces are allowed between commas
                    control_lines = []
                    for lines in data_line[1:]:
                        for line in lines.split(','):
                            control_lines.append(line.strip(','))

                    # Spaces show up in control_lines as '', remove them all
                    while '' in control_lines:
                        control_lines.remove('')

                    self.fst_vt['MoorDyn']['Lines_Control'].append(control_lines)
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly     

            elif 'external' in data_line.lower(): 
                f.readline()
                f.readline()

                self.fst_vt['MoorDyn']['External_ID'] = []
                self.fst_vt['MoorDyn']['Object'] = []
                self.fst_vt['MoorDyn']['Fext'] = []
                self.fst_vt['MoorDyn']['Blin'] = []
                self.fst_vt['MoorDyn']['Bquad'] = []
                self.fst_vt['MoorDyn']['CSys'] = []
                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                    self.fst_vt['MoorDyn']['External_ID'].append(int(data_line[0]))
                    self.fst_vt['MoorDyn']['Object'].append(data_line[1])
                    self.fst_vt['MoorDyn']['Fext'].append([float(dl) for dl in data_line[2].split('|')])
                    self.fst_vt['MoorDyn']['Blin'].append([float(dl) for dl in data_line[3].split('|')])
                    self.fst_vt['MoorDyn']['Bquad'].append([float(dl) for dl in data_line[4].split('|')])
                    self.fst_vt['MoorDyn']['CSys'].append(data_line[5])
                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly     

            elif 'options' in data_line:

                # MoorDyn lets options be written in any order
                # Solver options
                self.fst_vt['MoorDyn']['option_values'] = [] 
                self.fst_vt['MoorDyn']['option_names'] = []  # keep list of MoorDyn options
                self.fst_vt['MoorDyn']['option_descriptions'] = []  

                data_line = readline_filterComments(f).split()
                while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same

                    option_value = data_line[0].upper() # MD is case insensitive
                    option_name = data_line[1].upper() # MD is case insensitive
                    if len(data_line) > 2:
                        option_description = ' '.join(data_line[2:])
                    else:
                        option_description = '-'

                    if option_name.upper() == 'WATERKIN':
                        self.fst_vt['MoorDyn']['WaterKin'] = option_value.strip('"')
                        WaterKin_file = os.path.normpath(os.path.join(os.path.dirname(moordyn_file), self.fst_vt['MoorDyn']['WaterKin']))
                        if self.fst_vt['MoorDyn']['WaterKin'].upper() not in ['0','UNUSED']:
                            self.read_WaterKin(WaterKin_file)

                    self.fst_vt['MoorDyn']['option_values'].append(float_read(option_value.strip('"'))) # some options values can be strings or floats
                    self.fst_vt['MoorDyn']['option_names'].append(option_name)
                    self.fst_vt['MoorDyn']['option_descriptions'].append(option_description)

                    data_line = readline_filterComments(f).split()
                data_line = ''.join(data_line)  # re-join for reading next section uniformly   

            elif 'outputs' in data_line:

                data_line = readline_filterComments(f)

                while (data_line[0] and data_line[0][:3] != '---') and not ('END' in data_line): # OpenFAST searches for --- and END, so we'll do the same

                    if '"' in data_line:
                        pattern = r'"?(.*?)"?'    # grab only the text between quotes
                        data_line = re.findall(pattern, data_line)[0]

                    channels = data_line.split(',')  # split on commas
                    channels = [c.strip() for c in channels]  # strip whitespace
                    for c in channels:
                        self.fst_vt['outlist']['MoorDyn'][c] = True
                    data_line = readline_filterComments(f)

                f.close()
                break

            else: # we must be in the header section, unlimited lines of text allowed here so skip until we hit the first line w/ keywords 'Line Types' or 'Line Dictionary'
                data_line = f.readline()

    def read_WaterKin(self,WaterKin_file):

        self.fst_vt['WaterKin']['z-depth'] = []
        self.fst_vt['WaterKin']['x-current'] = []
        self.fst_vt['WaterKin']['y-current'] = []

        f = open(WaterKin_file)
        f.readline()
        f.readline()
        f.readline()

        self.fst_vt['WaterKin']['WaveKinMod']  = int_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['WaveKinFile']  = f.readline().split()[0]  # Will want to update this somehow with wave elevation
        self.fst_vt['WaterKin']['dtWave']  = float_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['WaveDir']  = float_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['X_Type']  = int_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['X_Grid']  = read_array(f,None,split_val='-',array_type=float)
        # re.split(',| ',f.readline().strip())
        self.fst_vt['WaterKin']['Y_Type']  = int_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['Y_Grid']  = read_array(f,None,split_val='-',array_type=float)
        self.fst_vt['WaterKin']['Z_Type']  = int_read(f.readline().split()[0])
        self.fst_vt['WaterKin']['Z_Grid']  = read_array(f,None,split_val='-',array_type=float)
        f.readline()
        self.fst_vt['WaterKin']['CurrentMod']  = int_read(f.readline().split()[0])
        # depending on CurrentMod, the rest of the WaterKin input file changes
        if self.fst_vt['WaterKin']['CurrentMod'] == 2: # user provided depths 
            self.fst_vt['WaterKin']['current_Z_type'] = int_read(f.readline().split()[0])
            self.fst_vt['WaterKin']['current_Z_Grid']  = read_array(f,None,split_val='-',array_type=float)
        elif self.fst_vt['WaterKin']['CurrentMod'] == 1: # user provided depths and current speeds
            f.readline()
            f.readline()
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                self.fst_vt['WaterKin']['z-depth'].append(float(data_line[0]))     
                self.fst_vt['WaterKin']['x-current'].append(float(data_line[1]))      
                self.fst_vt['WaterKin']['y-current'].append(float(data_line[2]))
                data_line = readline_filterComments(f).split() 
        f.close()

    def read_NonLinearEA(self,Stiffness_file): # read and return the nonlinear line stiffness lookup table for a given line
        
        f = open(Stiffness_file)
        f.readline()
        f.readline()
        f.readline()
        NonLinearEA = {"Strain" : [], "Tension" : []}
        data_line = readline_filterComments(f).split()
        while data_line:
            NonLinearEA['Strain'].append([float(data_line[0])])
            NonLinearEA['Tension'].append([float(data_line[1])])
            data_line = readline_filterComments(f).split()
        f.close()
        return NonLinearEA
=======
    def read_NonLinearEA(self, Stiffness_file):
        return openfast_io.io.moordyn.read_NonLinearEA(self.fst_vt, Stiffness_file)
>>>>>>> OpenFAST/main

    def execute(self):
          
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        self.read_MainInput()
        ed_file = os.path.join(fastdir, self.fst_vt['Fst']['EDFile'])

        if self.fst_vt['Fst']['CompElast'] == 3: # SimpleElastoDyn
            self.read_SimpleElastoDyn(ed_file)
        else:
            self.read_ElastoDyn(ed_file)
            # keeping the previous logic to read in the files if self.fst_vt['Fst']['CompElast'] == 1 OR
            # if the blade file exists, but include the possibility of having three unique blade files
            
            # Making sure the blade files pointing to the correct location
            bldFile1 = self.fst_vt['ElastoDyn']['BldFile1'] if os.path.isabs(self.fst_vt['ElastoDyn']['BldFile1']) else os.path.join(os.path.dirname(ed_file), self.fst_vt['ElastoDyn']['BldFile1'])
            bldFile2 = self.fst_vt['ElastoDyn']['BldFile2'] if os.path.isabs(self.fst_vt['ElastoDyn']['BldFile2']) else os.path.join(os.path.dirname(ed_file), self.fst_vt['ElastoDyn']['BldFile2'])
            bldFile3 = self.fst_vt['ElastoDyn']['BldFile3'] if os.path.isabs(self.fst_vt['ElastoDyn']['BldFile3']) else os.path.join(os.path.dirname(ed_file), self.fst_vt['ElastoDyn']['BldFile3'])

            if bldFile1 == bldFile2 and bldFile1 == bldFile3:
                # All blades are identical - verify if the file exists and self.fst_vt['Fst']['CompElast'] == 1
                if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(bldFile1):
                    self.read_ElastoDynBlade(bldFile1, BladeNumber=0)
                    # Copy data to other blade slots
                    self.fst_vt['ElastoDynBlade'] = self.fst_vt['ElastoDynBlade'][0]

            elif self.fst_vt['ElastoDyn']['NumBl'] == 2 and bldFile1 == bldFile2:
                # two bladed with identical blades
                if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(bldFile1):
                    self.read_ElastoDynBlade(bldFile1, BladeNumber=0)
                    self.fst_vt['ElastoDynBlade'] = self.fst_vt['ElastoDynBlade'][0]

            elif self.fst_vt['ElastoDyn']['NumBl'] == 1 and os.path.isfile(bldFile1):
                # one bladed rotor
                if self.fst_vt['Fst']['CompElast'] == 1: # we rarely have this case
                    self.read_ElastoDynBlade(bldFile1, BladeNumber=0)
                    self.fst_vt['ElastoDynBlade'] = self.fst_vt['ElastoDynBlade'][0]
            else:
                # we have three unique blades
                if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(bldFile1):
                    self.read_ElastoDynBlade(bldFile1, BladeNumber=0)
                if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(bldFile2):
                    self.read_ElastoDynBlade(bldFile2, BladeNumber=1)
                if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(bldFile3):
                    self.read_ElastoDynBlade(bldFile3, BladeNumber=2)

            # if not os.path.isabs(self.fst_vt['ElastoDyn']['BldFile1']):
            #     ed_blade_file = os.path.join(os.path.dirname(ed_file), self.fst_vt['ElastoDyn']['BldFile1'])
            # if self.fst_vt['Fst']['CompElast'] == 1 or  os.path.isfile(ed_blade_file): # If elastodyn blade is being used OR if the blade file exists
            #     self.read_ElastoDynBlade(ed_blade_file)

            if not os.path.isabs(self.fst_vt['ElastoDyn']['TwrFile']):
                ed_tower_file = os.path.join(os.path.dirname(ed_file), self.fst_vt['ElastoDyn']['TwrFile'])
            else:
                ed_tower_file = self.fst_vt['ElastoDyn']['TwrFile']
            self.read_ElastoDynTower(ed_tower_file)
        
        if self.fst_vt['Fst']['CompInflow'] == 1:
            self.read_InflowWind()
        # AeroDyn version selection
        if self.fst_vt['Fst']['CompAero'] == 1:
            self.read_AeroDisk()
        elif self.fst_vt['Fst']['CompAero'] == 2:
            self.read_AeroDyn()
            
        if self.fst_vt['Fst']['CompServo'] == 1:
            self.read_ServoDyn()
            # Read StC Files
            for StC_file in self.fst_vt['ServoDyn']['BStCfiles']:
                self.fst_vt['BStC'].append(self.read_StC(StC_file))
            for StC_file in self.fst_vt['ServoDyn']['NStCfiles']:
                self.fst_vt['NStC'].append(self.read_StC(StC_file))
            for StC_file in self.fst_vt['ServoDyn']['TStCfiles']:
                self.fst_vt['TStC'].append(self.read_StC(StC_file))
            for StC_file in self.fst_vt['ServoDyn']['SStCfiles']:
                self.fst_vt['SStC'].append(self.read_StC(StC_file))
            if ROSCO:
                self.read_DISCON_in()
            if self.fst_vt['ServoDyn']['VSContrl'] == 3: # user-defined from routine UserVSCont refered
                self.read_spd_trq('spd_trq.dat')
        hd_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['HydroFile']))
        if self.fst_vt['Fst']['CompHydro'] == 1: 
            self.read_HydroDyn(hd_file)
        ss_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['SeaStFile']))
        if self.fst_vt['Fst']['CompSeaSt'] == 1:
            self.read_SeaState(ss_file)
        sd_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['SubFile']))
        # if os.path.isfile(sd_file): 
        if self.fst_vt['Fst']['CompSub'] == 1:
            self.read_SubDyn(sd_file)
        elif self.fst_vt['Fst']['CompSub'] == 2:
            self.read_ExtPtfm(sd_file)
        if self.fst_vt['Fst']['CompMooring'] == 1: # only MAP++ implemented for mooring models
            map_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['MooringFile']))
            if os.path.isfile(map_file):
                self.read_MAP(map_file)
        if self.fst_vt['Fst']['CompMooring'] == 3: # MoorDyn implimented
            moordyn_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['MooringFile']))
            if os.path.isfile(moordyn_file):
                self.read_MoorDyn(moordyn_file)

        bd_file1 = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['BDBldFile(1)']))
        bd_file2 = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['BDBldFile(2)']))
        bd_file3 = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['BDBldFile(3)']))
        if os.path.isfile(bd_file1):
            # if the files are the same then we only need to read it once, need to handle the cases where we have a 2 or 1 bladed rotor
            # Check unique BeamDyn blade files and read only once if identical
            if bd_file1 == bd_file2 and bd_file1 == bd_file3:
                # All blades are identical - read once
                self.read_BeamDyn(bd_file1, BladeNumber=0)
                # Copy data to other blade slots
                self.fst_vt['BeamDyn'] = self.fst_vt['BeamDyn'][0] 
                self.fst_vt['BeamDynBlade'] = self.fst_vt['BeamDynBlade'][0]
            elif self.fst_vt['ElastoDyn']['NumBl'] == 2 and bd_file1 == bd_file2:
                # Two-bladed rotor with identical blades
                self.read_BeamDyn(bd_file1, BladeNumber=0)
                # Copy data to second blade slot
                self.fst_vt['BeamDyn'] = self.fst_vt['BeamDyn'][0]
                self.fst_vt['BeamDynBlade'] = self.fst_vt['BeamDynBlade'][0]
            else:
                # All blades unique or single blade
                self.read_BeamDyn(bd_file1, BladeNumber=0)
                if self.fst_vt['ElastoDyn']['NumBl'] > 1:
                    self.read_BeamDyn(bd_file2, BladeNumber=1)
                if self.fst_vt['ElastoDyn']['NumBl'] > 2:
                    self.read_BeamDyn(bd_file3, BladeNumber=2)
                else:
                    # We habve a single blade and need to copy it to the other slots
                    self.fst_vt['BeamDyn'] = self.fst_vt['BeamDyn'][0]
                    self.fst_vt['BeamDynBlade'] = self.fst_vt['BeamDynBlade'][0]



if __name__=="__main__":
    from openfast_io.FileTools import check_rtest_cloned
    
    parent_dir = os.path.dirname( os.path.dirname( os.path.dirname( os.path.realpath(__file__) ) ) ) + os.sep

    # Read the model
    fast = InputReader_OpenFAST()
    fast.FAST_InputFile = '5MW_Land_BD_DLL_WTurb.fst'   # FAST input file (ext=.fst)
    fast.FAST_directory = os.path.join(parent_dir, 'reg_tests', 'r-test', 
                                       'glue-codes', 'openfast', 
                                       '5MW_Land_BD_DLL_WTurb')   # Path to fst directory files

    check_rtest_cloned(os.path.join(fast.FAST_directory))

    fast.execute()
