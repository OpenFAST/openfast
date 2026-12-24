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
        return openfast_io.io.fst.read_MainInput(self.fst_vt, FAST_directory=self.FAST_directory, FAST_InputFile=self.FAST_InputFile)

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

    def read_AeroDynBlade(self, ad_blade_file, BladeNumber=0):
        return openfast_io.io.aerodyn.read_AeroDynBlade(self.fst_vt, ad_blade_file, BladeNumber, FAST_directory=self.FAST_directory)

    def read_AeroDynPolar(self):
        return openfast_io.io.aerodyn.read_AeroDynPolar(self.fst_vt)

    def read_AeroDynCoord(self):
        return openfast_io.io.aerodyn.read_AeroDynCoord(self.fst_vt)


    def read_AeroDynOLAF(self, olaf_filename):
        return openfast_io.io.aerodyn.read_AeroDynOLAF(self.fst_vt, olaf_filename, FAST_directory=self.FAST_directory)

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
        return openfast_io.io.hydrodyn.read_HydroDyn(self.fst_vt, hd_file)

    def read_SeaState(self, ss_file):
        return openfast_io.io.seastate.read_SeaState(self.fst_vt, ss_file)
    
    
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

    def read_NonLinearEA(self, Stiffness_file):
        return openfast_io.io.moordyn.read_NonLinearEA(self.fst_vt, Stiffness_file)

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
