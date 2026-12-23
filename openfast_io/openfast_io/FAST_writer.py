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
import os
import copy
import random
import time
import operator
import numpy as np
from functools import reduce

from openfast_io.parsing import auto_format, float_default_out, int_default_out, get_dict
try:
    from openfast_io.io.servodyn import ROSCO_utilities
except ImportError:
    pass
from openfast_io.io.servodyn import ROSCO_WRITE as ROSCO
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

class InputWriter_OpenFAST(object):
    """ Methods to write OpenFAST input files."""

    def __init__(self):

        self.FAST_namingOut = None    #Master FAST file
        self.FAST_runDirectory = None #Output directory
        self.fst_vt = {}
        self.fst_update = {}

    def update(self, fst_update={}):
        """ Change fast variables based on the user supplied values """
        if fst_update:
            self.fst_update = fst_update

        # recursively loop through fast variable levels and set them to their update values
        def loop_dict(vartree, branch):
            for var in vartree.keys():
                branch_i = copy.copy(branch)
                branch_i.append(var)
                if type(vartree[var]) is dict:
                    loop_dict(vartree[var], branch_i)
                else:
                    # try:
                    get_dict(self.fst_vt, branch_i[:-1])[branch_i[-1]] = get_dict(self.fst_update, branch_i[:-1])[branch_i[-1]]
                    # except:
                        # pass

        # make sure update dictionary is not empty
        if self.fst_update:
            # if update dictionary uses list keys, convert to nested dictionaries
            if type(list(self.fst_update.keys())) in [list, tuple]:
                fst_update = copy.copy(self.fst_update)
                self.fst_update = {}
                for var_list in fst_update.keys():
                    branch = []
                    for i, var in enumerate(var_list[0:-1]):
                        if var not in get_dict(self.fst_update, branch).keys():
                            get_dict(self.fst_update, branch)[var] = {}
                        branch.append(var)

                    get_dict(self.fst_update, branch)[var_list[-1]] = fst_update[var_list]
            else:
                print('WARNING: OpenFAST user settings not correctly applied. Please check the modeling_options.yaml')

            # set fast variables to update values
            loop_dict(self.fst_update, [])

    def get_outlist(self, vartree_head, channel_list=[]):
        return openfast_io.io.outlist.get_outlist(self.fst_vt, vartree_head, channel_list)

    def update_outlist(self, channels):
        """ Loop through a list of output channel names, recursively search the nested outlist dict and set to specified value"""
        # 'channels' is a dict of channel names as keys with the boolean value they should be set to

        # given a list of nested dictionary keys, return the dict at that point
        def get_dict(vartree, branch):
            return reduce(operator.getitem, branch, self.fst_vt['outlist'])
        # given a list of nested dictionary keys, set the value of the dict at that point
        def set_dict(vartree, branch, val):
            get_dict(vartree, branch[:-1])[branch[-1]] = val
        # recursively loop through outlist dictionaries to set output channels
        def loop_dict(vartree, search_var, val, branch):
            for var in vartree.keys():
                branch_i = copy.copy(branch)
                branch_i.append(var)
                if type(vartree[var]) is dict:
                    loop_dict(vartree[var], search_var, val, branch_i)
                else:
                    if var == search_var:
                        set_dict(self.fst_vt['outlist'], branch_i, val)

        # loop through outchannels on this line, loop through outlist dicts to set to True
        channel_list = channels.keys()
        for var in channel_list:
            val = channels[var]
            var = var.replace(' ', '')
            loop_dict(self.fst_vt['outlist'], var, val, [])

    def execute(self):
        
        if not os.path.exists(self.FAST_runDirectory):
            os.makedirs(self.FAST_runDirectory)

        if self.fst_vt['Fst']['CompElast'] == 3: # Simplified ElastoDyn
            self.write_SimpleElastoDyn()
        else:
            # If elastodyn blade is being used OR if the blade file exists
            if self.fst_vt['Fst']['CompElast'] == 1 or os.path.isfile(self.fst_vt['ElastoDyn']['BldFile1']):
                
                if isinstance(self.fst_vt['ElastoDynBlade'], list):
                    for i_EDbld, EDbld in enumerate(self.fst_vt['ElastoDynBlade']):
                        self.fst_vt['ElastoDyn']['BldFile%d'%(i_EDbld+1)] = self.FAST_namingOut + '_ElastoDynBlade_%d.dat'%(i_EDbld+1)
                        self.write_ElastoDynBlade(bldInd = i_EDbld)

                elif isinstance(self.fst_vt['ElastoDynBlade'], dict):
                    self.fst_vt['ElastoDyn']['BldFile1'] = self.FAST_namingOut + '_ElastoDynBlade.dat'
                    self.fst_vt['ElastoDyn']['BldFile2'] = self.fst_vt['ElastoDyn']['BldFile1']
                    self.fst_vt['ElastoDyn']['BldFile3'] = self.fst_vt['ElastoDyn']['BldFile1']
                    self.write_ElastoDynBlade()

            self.write_ElastoDynTower()
            self.write_ElastoDyn()
        # self.write_WindWnd()
        if self.fst_vt['Fst']['CompInflow'] == 1:
            self.write_InflowWind()
        if self.fst_vt['Fst']['CompAero'] == 1:
            self.write_AeroDisk()
        elif self.fst_vt['Fst']['CompAero'] == 2:
            self.write_AeroDyn()
        
        if self.fst_vt['Fst']['CompServo'] == 1:
            if 'DISCON_in' in self.fst_vt and ROSCO:
                self.write_DISCON_in()
            self.write_ServoDyn()
            for i_NStC, NStC in enumerate(self.fst_vt['NStC']):
                self.write_StC(NStC,self.fst_vt['ServoDyn']['NStCfiles'][i_NStC])
            for i_BStC, BStC in enumerate(self.fst_vt['BStC']):
                self.write_StC(BStC,self.fst_vt['ServoDyn']['BStCfiles'][i_BStC])
            for i_TStC, TStC in enumerate(self.fst_vt['TStC']):
                self.write_StC(TStC,self.fst_vt['ServoDyn']['TStCfiles'][i_TStC])
            for i_SStC, SStC in enumerate(self.fst_vt['SStC']):
                self.write_StC(SStC,self.fst_vt['ServoDyn']['SStCfiles'][i_SStC])
            if self.fst_vt['ServoDyn']['VSContrl'] == 3: # user-defined from routine UserVSCont refered
                self.write_spd_trq()
        
        if self.fst_vt['Fst']['CompHydro'] == 1:
            self.write_HydroDyn()
        if self.fst_vt['Fst']['CompSeaSt'] == 1:
            self.write_SeaState()
        if self.fst_vt['Fst']['CompSub'] == 1:
            self.write_SubDyn()
        elif self.fst_vt['Fst']['CompSub'] == 2:
            self.write_ExtPtfm()
        if self.fst_vt['Fst']['CompMooring'] == 1:
            self.write_MAP()
        elif self.fst_vt['Fst']['CompMooring'] == 3:
            self.write_MoorDyn()
            if self.fst_vt['WaterKin']:  # will be empty if not read
                self.write_WaterKin(os.path.join(self.FAST_runDirectory,self.fst_vt['MoorDyn']['WaterKin_file']))

        #     # look at if the self.fst_vt['BeamDyn'] is an array, if so, loop through the array
        #     # if its a dictionary, just write the same BeamDyn file 

        if isinstance(self.fst_vt['BeamDyn'], list):
            for i_BD, BD in enumerate(self.fst_vt['BeamDyn']):
                if not BD == {}:
                    self.fst_vt['Fst']['BDBldFile(%d)'%(i_BD+1)] = self.FAST_namingOut + '_BeamDyn_%d.dat'%(i_BD+1)
                    self.write_BeamDyn(bldInd = i_BD)

        elif isinstance(self.fst_vt['BeamDyn'], dict):
            if not self.fst_vt['BeamDyn'] == {}:
                self.fst_vt['Fst']['BDBldFile(1)'] = self.FAST_namingOut + '_BeamDyn.dat'
                self.fst_vt['Fst']['BDBldFile(2)'] = self.fst_vt['Fst']['BDBldFile(1)']
                self.fst_vt['Fst']['BDBldFile(3)'] = self.fst_vt['Fst']['BDBldFile(1)']
                self.write_BeamDyn() 

        self.write_MainInput()

    def write_MainInput(self):
        self.FAST_InputFileOut = openfast_io.io.fst.write_MainInput(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)
        return self.FAST_InputFileOut

    def write_ElastoDyn(self):
        return openfast_io.io.elastodyn.write_ElastoDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_SimpleElastoDyn(self):
        return openfast_io.io.simple_elastodyn.write_SimpleElastoDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_ElastoDynBlade(self, bldInd=None):
        return openfast_io.io.elastodyn.write_ElastoDynBlade(self.fst_vt, bldInd, FAST_runDirectory=self.FAST_runDirectory)

    def write_ElastoDynTower(self):
        return openfast_io.io.elastodyn.write_ElastoDynTower(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_BeamDyn(self, bldInd=None):
        return openfast_io.io.beamdyn.write_BeamDyn(self.fst_vt, bldInd, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_BeamDynBlade(self, bldInd=None):
        return openfast_io.io.beamdyn.write_BeamDynBlade(self.fst_vt, bldInd, FAST_runDirectory=self.FAST_runDirectory)

    def write_InflowWind(self):
        return openfast_io.io.inflowwind.write_InflowWind(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)
  
    def write_AeroDyn(self):
        return openfast_io.io.aerodyn.write_AeroDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_AeroDynBlade(self, bldInd=None):
        return openfast_io.io.aerodyn.write_AeroDynBlade(self.fst_vt, bldInd, FAST_runDirectory=self.FAST_runDirectory)
        
    def write_AeroDynPolar(self):
        return openfast_io.io.aerodyn.write_AeroDynPolar(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)
            
    def write_AeroDynCoord(self, af_coord):
        return openfast_io.io.aerodyn.write_AeroDynCoord(self.fst_vt, af_coord, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_OLAF(self):
        return openfast_io.io.aerodyn.write_OLAF(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)
    
    def write_AeroDisk(self):
        return openfast_io.io.aerodisk.write_AeroDisk(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_AeroDiskProp(self):
        return openfast_io.io.aerodisk.write_AeroDiskProp(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)



    def write_ServoDyn(self):
        return openfast_io.io.servodyn.write_ServoDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_DISCON_in(self):
        return openfast_io.io.servodyn.write_DISCON_in(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_spd_trq(self):
        return openfast_io.io.servodyn.write_spd_trq(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory)

    def write_HydroDyn(self):
        return openfast_io.io.hydrodyn.write_HydroDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_SeaState(self):
        return openfast_io.io.seastate.write_SeaState(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_SubDyn(self):
        return openfast_io.io.subdyn.write_SubDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_ExtPtfm(self):
        return openfast_io.io.extptfm.write_ExtPtfm(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)


    def write_Superelement(self):
        return openfast_io.io.extptfm.write_Superelement(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)


    def write_Connections(self):
        return openfast_io.io.extptfm.write_Connections(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)


    def write_UserForcing(self):
        return openfast_io.io.extptfm.write_UserForcing(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)


    def write_ConnForcing(self):
        return openfast_io.io.extptfm.write_ConnForcing(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)


    def write_MAP(self):
        return openfast_io.io.map.write_MAP(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_MoorDyn(self):
        return openfast_io.io.moordyn.write_MoorDyn(self.fst_vt, FAST_runDirectory=self.FAST_runDirectory, FAST_namingOut=self.FAST_namingOut)

    def write_WaterKin(self, WaterKin_file):
        return openfast_io.io.moordyn.write_WaterKin(self.fst_vt, WaterKin_file)

    def write_NonLinearEA(self, Stiffness_file, Linetype, NonLinearEA):
        return openfast_io.io.moordyn.write_NonLinearEA(self.fst_vt, Stiffness_file, Linetype, NonLinearEA)
        
        
    def write_StC(self, StC_vt, StC_filename):
        return openfast_io.io.servodyn.write_StC(self.fst_vt, StC_vt, StC_filename, FAST_runDirectory=self.FAST_runDirectory)


if __name__=="__main__":

    from openfast_io.FAST_reader import InputReader_OpenFAST
    from openfast_io.FileTools import check_rtest_cloned
    from pathlib import Path

    fst_update = {}
    fst_update['Fst', 'TMax'] = 20.
    fst_update['AeroDyn', 'TwrAero'] = False

    parent_dir = os.path.dirname( os.path.dirname( os.path.dirname( os.path.realpath(__file__) ) ) ) + os.sep
    build_of_io_dir = os.path.join(parent_dir, 'build_ofio')
    Path(build_of_io_dir).mkdir(parents=True, exist_ok=True)

    # Read the model
    fast = InputReader_OpenFAST()
    fast.FAST_InputFile = '5MW_Land_BD_DLL_WTurb.fst'   # FAST input file (ext=.fst)
    fast.FAST_directory = os.path.join(parent_dir, 'reg_tests', 'r-test', 
                                       'glue-codes', 'openfast', 
                                       '5MW_Land_BD_DLL_WTurb')   # Path to fst directory files
    
    check_rtest_cloned(os.path.join(fast.FAST_directory))
    
    fast.execute()
    
    # Write out the model
    fastout = InputWriter_OpenFAST()
    fastout.fst_vt = fast.fst_vt
    fastout.FAST_runDirectory = os.path.join(build_of_io_dir,'fast_write_main_test')
    fastout.FAST_namingOut = '5MW_Land_BD_DLL_WTurb_write'
    fastout.update(fst_update=fst_update)
    fastout.execute()
