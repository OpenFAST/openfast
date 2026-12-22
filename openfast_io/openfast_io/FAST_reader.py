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

try:
    from rosco.toolbox.utilities import read_DISCON, load_from_txt
    from rosco.toolbox import turbine as ROSCO_turbine
    ROSCO = True
except:
    ROSCO = False


def readline_filterComments(f):
    """
    Filter out comments and empty lines from a file

    Args:
    f: file handle

    Returns:
    line: next line in the file that is not a comment or empty
    """
    read = True
    while read:
        line = f.readline().strip()
        if len(line)>0:
            if line[0] != '!':
                read = False
    return line

def readline_ignoreComments(f, char = '#'): # see line 64 in NWTC_IO.f90
    """
    returns line before comment character

    Args:
    f: file handle
    char: comment character

    Returns:
    line: content of next line in the file before comment character
    """

    line = f.readline().strip().split(char)

    return line[0]

def read_array(f,len,split_val=None,array_type=str):
    """
    Read an array of values from a line in a file

    Args:
    f: file handle
    len: number of values to read
    split_val: value to stop reading at
    array_type: type of values to return

    Returns:
    arr: list of values read from the file line with the specified type
    """


    strings = re.split(',| ',f.readline().strip())
    while '' in strings:    # remove empties
        strings.remove('')

    if len is None and split_val is None:
        raise Exception('Must have len or split_val to use read_array')
    
    if len is not None:
        arr = strings[:len]    # select len strings
    else:
        arr =  []
        for s in strings:
            if s != split_val:
                arr.append(s)
            else:
                break

    if array_type==str:
        arr = [ar.replace('"','') for ar in arr]  # remove quotes and commas
    elif array_type==float:
        arr = [float_read(ar) for ar in arr]
    elif array_type==int:
        arr = [int_read(ar) for ar in arr]
    elif array_type==bool:
        arr = [bool_read(ar) for ar in arr]
    else:
        raise Exception(f"read_array with type {str(array_type)} not currently supported")

    return arr

def fix_path(name):
    """ 
    split a path, then reconstruct it using os.path.join 
    
    Args:
    name: path to fix

    Returns:
    new: reconstructed path
    """
    name = re.split("\\|/", name)
    new = name[0]
    for i in range(1,len(name)):
        new = os.path.join(new, name[i])
    return new

def bool_read(text):
    """
    Read a boolean value from a string
    
    Args:
    text: string to read

    Returns:
    True if the string is 'true', False otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        text = text.lower()
        if text == 'true' or text == 't':
            return True
        else:
            return False

def float_read(text):
    """
    Read a float value from a string, with error handling for 'default' values

    Args:
    text: string to read

    Returns:
    float value if the string can be converted, string otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        try:
            return float(text)
        except:
            return str(text)

def int_read(text):
    """
    Read an integer value from a string, with error handling for 'default' values

    Args:
    text: string to read

    Returns:
    int value if the string can be converted, string otherwise
    """
    if 'default' in text.lower():
        return str(text)
    else:
        try:
            return int(text)
        except:
            return str(text)

def quoted_read(text):
    """
    Read a quoted value from a string (i.e. a value between quotes)

    Args:
    text: string to read

    Returns:
    quoted value if the string is quoted, unquoted value otherwise

    """
    if '"' in text:
        return text.split('"')[1]
    elif "'" in text:
        return text.split("'")[1]
    else:
        return text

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
        """ Loop through a list of output channel names, recursively set them to True in the nested outlist dict """

        # given a list of nested dictionary keys, return the dict at that point
        def get_dict(vartree, branch):
            return reduce(operator.getitem, branch, vartree_head)
        # given a list of nested dictionary keys, set the value of the dict at that point
        def set_dict(vartree, branch, val):
            get_dict(vartree, branch[:-1])[branch[-1]] = val
        # recursively loop through outlist dictionaries to set output channels
        def loop_dict(vartree, search_var, branch):
            for var in vartree.keys():
                branch_i = copy.copy(branch)
                branch_i.append(var)
                if type(vartree[var]) is dict:
                    loop_dict(vartree[var], search_var, branch_i)
                else:
                    if var == search_var:
                        set_dict(vartree_head, branch_i, True)

        # loop through outchannels on this line, loop through outlist dicts to set to True
        for var in channel_list:
            var = var.replace(' ', '')
            loop_dict(vartree_head, var, [])

    def read_outlist_freeForm(self, f, module):
        '''
        Replacement for set_outlist that doesn't care about whether the channel is in the outlist vartree
        Easier, but riskier because OpenFAST can crash

        Inputs: f - file handle
                module - of OpenFAST, e.g. SubDyn, SeaState (these modules use this)
        '''
        all_channels = []
        data = f.readline()
        
        # Handle the case if there are blank lines before actual data
        while data.strip() == '':
            data = f.readline()
        
        while not data.strip().startswith('END'):
            # Get part before the dash (comment)
            line = data.split('-')[0]
            
            # Replace all delimiters with spaces
            for delim in ['"', "'", ',', ';', '\t']:
                line = line.replace(delim, ' ')
            
            # Split into words and add non-empty ones to the channel list
            line_channels = [word.strip() for word in line.split() if word.strip()]
            if line_channels:
                all_channels.extend(line_channels)
            
            # Read next line
            data = f.readline()
            
            # Handle the case if there are blank lines
            while data.strip() == '':
                data = f.readline()
        
        # Store all channels in the outlist
        for channel in all_channels:
            self.fst_vt['outlist'][module][channel] = True
    
    def read_outlist(self, f, module):
        '''
        Read the outlist section of the FAST input file, generalized for most modules

        Inputs: f - file handle
                module - of OpenFAST, e.g. ElastoDyn, ServoDyn, AeroDyn, AeroDisk, etc.

        Returns: List of channel names
        '''
        all_channels = []
        data = f.readline()
        
        # Handle the case if there are blank lines before actual data
        while data.strip() == '':
            data = f.readline()
        
        while not data.strip().startswith('END'):
            # Get part before the dash (comment)
            line = data.split('-')[0]
            
            # Replace all delimiters with spaces
            for delim in ['"', "'", ',', ';', '\t']:
                line = line.replace(delim, ' ')
            
            # Split into words and add non-empty ones to the channel list
            line_channels = [word.strip() for word in line.split() if word.strip()]
            if line_channels:
                all_channels.extend(line_channels)
            
            # Read next line
            data = f.readline()
            
            # Handle the case if there are blank lines
            while data.strip() == '':
                data = f.readline()
        
        # Store all channels in the outlist
        if all_channels:
            self.set_outlist(self.fst_vt['outlist'][module], all_channels)
        
        return all_channels

    def read_MainInput(self):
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

    def read_ElastoDyn(self, ed_file):
        # ElastoDyn v1.03 Input File
        # Currently no differences between FASTv8.16 and OpenFAST.

        f = open(ed_file)

        f.readline()
        f.readline()

        # Simulation Control (ed_sim_ctrl)
        f.readline()
        self.fst_vt['ElastoDyn']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['Method']  = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['DT'] = float_read(f.readline().split()[0])

        # Degrees of Freedom (dof)
        f.readline()
        self.fst_vt['ElastoDyn']['FlapDOF1'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['FlapDOF2'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['EdgeDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PitchDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['DrTrDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['GenDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['YawDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TwFADOF1'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TwFADOF2'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TwSSDOF1'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TwSSDOF2'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmSgDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmSwDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmHvDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmPDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmYDOF'] = bool_read(f.readline().split()[0])

        # Initial Conditions (init_conds)
        f.readline()
        self.fst_vt['ElastoDyn']['OoPDefl']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['IPDefl']     = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPitch1']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPitch2']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPitch3']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetDefl']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['Azimuth']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['RotSpeed']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacYaw']     = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TTDspFA']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TTDspSS']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmSurge']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmSway']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmHeave']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRoll']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmPitch']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmYaw']    = float_read(f.readline().split()[0])


        # Turbine Configuration (turb_config)
        f.readline()
        self.fst_vt['ElastoDyn']['NumBl']      = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TipRad']     = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['HubRad']     = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PreCone(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PreCone(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PreCone(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['HubCM']      = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['UndSling']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['Delta3']     = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['AzimB1Up']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['OverHang']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['ShftGagL']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['ShftTilt']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacCMxn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacCMyn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacCMzn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NcIMUxn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NcIMUyn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NcIMUzn']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['Twr2Shft']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TowerHt']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TowerBsHt']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmCMxt']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmCMyt']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmCMzt']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRefxt']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRefyt']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRefzt']  = float_read(f.readline().split()[0])

        # Mass and Inertia (mass_inertia)
        f.readline()
        self.fst_vt['ElastoDyn']['TipMass(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TipMass(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TipMass(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PBrIner(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PBrIner(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PBrIner(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPIner(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPIner(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BlPIner(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['HubMass']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['HubIner']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['HubIner_Teeter']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['GenIner']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacMass']    = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NacYIner']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['YawBrMass']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmMass']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmRIner']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmPIner']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmYIner']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmXYIner']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmYZIner']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['PtfmXZIner']  = float_read(f.readline().split()[0])

        # ElastoDyn Blade (blade_struc)
        f.readline()
        self.fst_vt['ElastoDyn']['BldNodes'] = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BldFile1'] = quoted_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BldFile2'] = quoted_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['BldFile3'] = quoted_read(f.readline().split()[0])

        # Rotor-Teeter (rotor_teeter)
        f.readline()
        self.fst_vt['ElastoDyn']['TeetMod']  = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetDmpP'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetDmp']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetCDmp'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetSStP'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetHStP'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetSSSp'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TeetHSSp'] = float_read(f.readline().split()[0])

        # Yaw friction
        f.readline()
        self.fst_vt['ElastoDyn']['YawFrctMod'] = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_CSmax'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_FCSmax'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_MCSmax'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_CD'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_FCD'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['M_MCD'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['sig_v'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['sig_v2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['OmgCut'] = float_read(f.readline().split()[0])

        # Drivetrain (drivetrain)
        f.readline()
        self.fst_vt['ElastoDyn']['GBoxEff']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['GBRatio']  = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['DTTorSpr'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['DTTorDmp'] = float_read(f.readline().split()[0])

        # Furling (furling)
        f.readline()
        self.fst_vt['ElastoDyn']['Furling'] = bool_read(f.readline().split()[0])
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        self.fst_vt['ElastoDyn']['FurlFile'] = os.path.join(fastdir, quoted_read(f.readline().split()[0])) # TODO: add furl file data to fst_vt, pointing to absolute path for now

        # Tower (tower)
        f.readline()
        self.fst_vt['ElastoDyn']['TwrNodes'] = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TwrFile'] = quoted_read(f.readline().split()[0])

        # ED Output Parameters (ed_out_params)
        f.readline()
        self.fst_vt['ElastoDyn']['SumPrint'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['OutFile']  = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TabDelim'] = bool_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['TStart']   = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['DecFact']  = int(f.readline().split()[0])
        self.fst_vt['ElastoDyn']['NTwGages'] = int(f.readline().split()[0])
        if self.fst_vt['ElastoDyn']['NTwGages'] != 0: #loop over elements if there are gauges to be added, otherwise assign directly
            self.fst_vt['ElastoDyn']['TwrGagNd'] = read_array(f,self.fst_vt['ElastoDyn']['NTwGages'], array_type=int)
        else:
            self.fst_vt['ElastoDyn']['TwrGagNd'] = 0
            f.readline()
        self.fst_vt['ElastoDyn']['NBlGages'] = int(f.readline().split()[0])
        if self.fst_vt['ElastoDyn']['NBlGages'] != 0:
            self.fst_vt['ElastoDyn']['BldGagNd'] = read_array(f,self.fst_vt['ElastoDyn']['NBlGages'], array_type=int)
        else:
            self.fst_vt['ElastoDyn']['BldGagNd'] = 0
        
        
        f.readline()
        self.read_outlist(f,'ElastoDyn')

        # ElastoDyn optional outlist
        try:
            f.readline()
            self.fst_vt['ElastoDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
            self.fst_vt['ElastoDyn']['BldNd_BlOutNd']    = f.readline().split()[0]

            f.readline()
            self.read_outlist(f,'ElastoDyn')
        except:
            # The optinal outlist does not exist.
            None

        f.close()

    def read_SimpleElastoDyn(self, sed_file):
        # Read the Simplified ElastoDyn input file
        f = open(sed_file)

        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['SimpleElastoDyn']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['IntMethod'] = int_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['DT'] = float_read(f.readline().split()[0])

        # Degrees of Freedom
        f.readline()
        self.fst_vt['SimpleElastoDyn']['GenDOF'] = bool_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['YawDOF'] = bool_read(f.readline().split()[0])

        # Initial Conditions
        f.readline()
        self.fst_vt['SimpleElastoDyn']['Azimuth'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['BlPitch'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['RotSpeed'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['NacYaw'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['PtfmPitch'] = float_read(f.readline().split()[0])

        # Turbine Configuration
        f.readline()
        self.fst_vt['SimpleElastoDyn']['NumBl'] = int_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['TipRad'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['HubRad'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['PreCone'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['OverHang'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['ShftTilt'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['Twr2Shft'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['TowerHt'] = float_read(f.readline().split()[0])

        # Mass and Inertia
        f.readline()
        self.fst_vt['SimpleElastoDyn']['RotIner'] = float_read(f.readline().split()[0])
        self.fst_vt['SimpleElastoDyn']['GenIner'] = float_read(f.readline().split()[0])

        # Drivetrain
        f.readline()
        self.fst_vt['SimpleElastoDyn']['GBoxRatio'] = float_read(f.readline().split()[0])

        # Output
        f.readline()
        f.readline()

        self.read_outlist(f,'SimpleElastoDyn')

        f.close()



    def read_ElastoDynBlade(self, blade_file, BladeNumber = 0):
        # ElastoDyn v1.00 Blade Input File
        # Currently no differences between FASTv8.16 and OpenFAST.

        f = open(blade_file)
        # print blade_file
        f.readline()
        f.readline()
        f.readline()
        
        # Blade Parameters
        self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt'] = int(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFlDmp1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFlDmp2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldEdDmp1'] = float_read(f.readline().split()[0])
        
        # Blade Adjustment Factors
        f.readline()
        self.fst_vt['ElastoDynBlade'][BladeNumber]['FlStTunr1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['FlStTunr2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['AdjBlMs'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['AdjFlSt'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynBlade'][BladeNumber]['AdjEdSt'] = float_read(f.readline().split()[0])
        
        # Distributed Blade Properties
        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BlFract'] = [None] * self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
        self.fst_vt['ElastoDynBlade'][BladeNumber]['StrcTwst'] = [None] * self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BMassDen'] = [None] * self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
        self.fst_vt['ElastoDynBlade'][BladeNumber]['FlpStff'] = [None] * self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']
        self.fst_vt['ElastoDynBlade'][BladeNumber]['EdgStff'] = [None] * self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']

        for i in range(self.fst_vt['ElastoDynBlade'][BladeNumber]['NBlInpSt']):
            data = f.readline().split()          
            self.fst_vt['ElastoDynBlade'][BladeNumber]['BlFract'][i]  = float_read(data[0])
            self.fst_vt['ElastoDynBlade'][BladeNumber]['StrcTwst'][i]  = float_read(data[1])
            self.fst_vt['ElastoDynBlade'][BladeNumber]['BMassDen'][i]  = float_read(data[2])
            self.fst_vt['ElastoDynBlade'][BladeNumber]['FlpStff'][i]  = float_read(data[3])
            self.fst_vt['ElastoDynBlade'][BladeNumber]['EdgStff'][i]  = float_read(data[4])

        f.readline()
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFl1Sh'] = [None] * 5
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFl2Sh'] = [None] * 5        
        self.fst_vt['ElastoDynBlade'][BladeNumber]['BldEdgSh'] = [None] * 5
        for i in range(5):
            self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFl1Sh'][i]  = float_read(f.readline().split()[0])
        for i in range(5):
            self.fst_vt['ElastoDynBlade'][BladeNumber]['BldFl2Sh'][i]  = float_read(f.readline().split()[0])            
        for i in range(5):
            self.fst_vt['ElastoDynBlade'][BladeNumber]['BldEdgSh'][i]  = float_read(f.readline().split()[0])        

        f.close()

    def read_ElastoDynTower(self, tower_file):
        # ElastoDyn v1.00 Tower Input Files
        # Currently no differences between FASTv8.16 and OpenFAST.
        
        f = open(tower_file)

        f.readline()
        f.readline()

        # General Tower Parameters
        f.readline()
        self.fst_vt['ElastoDynTower']['NTwInpSt'] = int(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['TwrFADmp1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['TwrFADmp2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['TwrSSDmp1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['TwrSSDmp2'] = float_read(f.readline().split()[0])
    
        # Tower Adjustment Factors
        f.readline()
        self.fst_vt['ElastoDynTower']['FAStTunr1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['FAStTunr2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['SSStTunr1'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['SSStTunr2'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['AdjTwMa'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['AdjFASt'] = float_read(f.readline().split()[0])
        self.fst_vt['ElastoDynTower']['AdjSSSt'] = float_read(f.readline().split()[0])
     
        # Distributed Tower Properties   
        f.readline()
        f.readline()
        f.readline()
        self.fst_vt['ElastoDynTower']['HtFract'] = [None] * self.fst_vt['ElastoDynTower']['NTwInpSt']
        self.fst_vt['ElastoDynTower']['TMassDen'] = [None] * self.fst_vt['ElastoDynTower']['NTwInpSt']
        self.fst_vt['ElastoDynTower']['TwFAStif'] = [None] * self.fst_vt['ElastoDynTower']['NTwInpSt']
        self.fst_vt['ElastoDynTower']['TwSSStif'] = [None] * self.fst_vt['ElastoDynTower']['NTwInpSt']

        for i in range(self.fst_vt['ElastoDynTower']['NTwInpSt']):
            data = f.readline().split()
            self.fst_vt['ElastoDynTower']['HtFract'][i]  = float_read(data[0])
            self.fst_vt['ElastoDynTower']['TMassDen'][i]  = float_read(data[1])
            self.fst_vt['ElastoDynTower']['TwFAStif'][i]  = float_read(data[2])
            self.fst_vt['ElastoDynTower']['TwSSStif'][i]  = float_read(data[3])       
        
        # Tower Mode Shapes
        f.readline()
        self.fst_vt['ElastoDynTower']['TwFAM1Sh'] = [None] * 5
        self.fst_vt['ElastoDynTower']['TwFAM2Sh'] = [None] * 5
        for i in range(5):
            self.fst_vt['ElastoDynTower']['TwFAM1Sh'][i]  = float_read(f.readline().split()[0])
        for i in range(5):
            self.fst_vt['ElastoDynTower']['TwFAM2Sh'][i]  = float_read(f.readline().split()[0])        
        f.readline()
        self.fst_vt['ElastoDynTower']['TwSSM1Sh'] = [None] * 5
        self.fst_vt['ElastoDynTower']['TwSSM2Sh'] = [None] * 5          
        for i in range(5):
            self.fst_vt['ElastoDynTower']['TwSSM1Sh'][i]  = float_read(f.readline().split()[0])
        for i in range(5):
            self.fst_vt['ElastoDynTower']['TwSSM2Sh'][i]  = float_read(f.readline().split()[0]) 

        f.close()

    def read_BeamDyn(self, bd_file, BladeNumber = 0):

        # If BladeNumber is 0 or not specified, assuming all the blades are the same

        # BeamDyn Input File
        f = open(bd_file)
        f.readline()
        f.readline()
        f.readline()
        # ---------------------- SIMULATION CONTROL --------------------------------------
        self.fst_vt['BeamDyn'][BladeNumber]['Echo']             = bool_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['QuasiStaticInit']  = bool_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['rhoinf']           = float_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['quadrature']       = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['refine']           = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['n_fact']           = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['DTBeam']           = float_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['load_retries']     = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['NRMax']            = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['stop_tol']         = float_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['tngt_stf_fd']      = bool_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['tngt_stf_comp']    = bool_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['tngt_stf_pert']    = float_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['tngt_stf_difftol'] = float_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['RotStates']        = bool_read(f.readline().split()[0])
        f.readline()
        #---------------------- GEOMETRY PARAMETER --------------------------------------
        self.fst_vt['BeamDyn'][BladeNumber]['member_total']     = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['kp_total']         = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['members']          = []
        for i in range(self.fst_vt['BeamDyn'][BladeNumber]['member_total']):
            ln = f.readline().split()
            n_pts_i                   = int(ln[1])
            member_i                  = {}
            member_i['kp_xr']         = [None]*n_pts_i
            member_i['kp_yr']         = [None]*n_pts_i
            member_i['kp_zr']         = [None]*n_pts_i
            member_i['initial_twist'] = [None]*n_pts_i
            f.readline()
            f.readline()
            for j in range(n_pts_i):
                ln = f.readline().split()
                member_i['kp_xr'][j]          = float(ln[0])
                member_i['kp_yr'][j]          = float(ln[1])
                member_i['kp_zr'][j]          = float(ln[2])
                member_i['initial_twist'][j]  = float(ln[3])

            self.fst_vt['BeamDyn'][BladeNumber]['members'].append(member_i)
        #---------------------- MESH PARAMETER ------------------------------------------
        f.readline()
        self.fst_vt['BeamDyn'][BladeNumber]['order_elem']  = int_read(f.readline().split()[0])
        #---------------------- MATERIAL PARAMETER --------------------------------------
        f.readline()
        self.fst_vt['BeamDyn'][BladeNumber]['BldFile']     = f.readline().split()[0].replace('"','').replace("'",'')
        #---------------------- OUTPUTS -------------------------------------------------
        f.readline()
        self.fst_vt['BeamDyn'][BladeNumber]['SumPrint']    = bool_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['OutFmt']      = quoted_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['NNodeOuts']   = int_read(f.readline().split()[0])
        self.fst_vt['BeamDyn'][BladeNumber]['OutNd']       = [idx.strip() for idx in f.readline().split('OutNd')[0].split(',')]
        # BeamDyn Outlist
        f.readline()
        
        self.read_outlist(f,'BeamDyn')

        # BeamDyn optional outlist
        try:
            f.readline()
            # self.fst_vt['BeamDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
            self.fst_vt['BeamDyn'][BladeNumber]['BldNd_BlOutNd']    = f.readline().split()[0]

            f.readline()

            self.read_outlist(f,'BeamDyn_Nodes')
        except:
            # The optinal outlist does not exist.
            None

        f.close()

        beamdyn_blade_file = os.path.join(os.path.dirname(bd_file), self.fst_vt['BeamDyn'][BladeNumber]['BldFile'])
        self.read_BeamDynBlade(beamdyn_blade_file, BladeNumber)

    def read_BeamDynBlade(self, beamdyn_blade_file, BladeNumber = 0):
        # if BladeNumber is 0 or not specified, assuming all the blades are the same
        # BeamDyn Blade

        f = open(beamdyn_blade_file)
        
        f.readline()
        f.readline()
        f.readline()
        #---------------------- BLADE PARAMETERS --------------------------------------
        self.fst_vt['BeamDynBlade'][BladeNumber]['station_total'] = int_read(f.readline().split()[0])
        self.fst_vt['BeamDynBlade'][BladeNumber]['damp_type']     = int_read(f.readline().split()[0])
        f.readline()
        f.readline()
        f.readline()
        #------ Stiffness-Proportional Damping [used only if damp_type=1] ---------------
        ln = f.readline().split()
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu1']           = float(ln[0])
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu2']           = float(ln[1])
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu3']           = float(ln[2])
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu4']           = float(ln[3])
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu5']           = float(ln[4])
        self.fst_vt['BeamDynBlade'][BladeNumber]['mu6']           = float(ln[5])
        f.readline()
        # ------ Modal Damping [used only if damp_type=2] --------------------------------
        n_modes = int(f.readline().split()[0])
        self.fst_vt['BeamDynBlade'][BladeNumber]['n_modes']       = n_modes
        self.fst_vt['BeamDynBlade'][BladeNumber]['zeta']          = np.array(f.readline().strip().replace(',', ' ').split()[:n_modes], dtype=float).tolist()
        f.readline()
        #------ Distributed Properties --------------------------------------------------
        
        self.fst_vt['BeamDynBlade'][BladeNumber]['radial_stations'] = np.zeros((self.fst_vt['BeamDynBlade'][BladeNumber]['station_total']))
        self.fst_vt['BeamDynBlade'][BladeNumber]['beam_stiff']      = np.zeros((self.fst_vt['BeamDynBlade'][BladeNumber]['station_total'], 6, 6))
        self.fst_vt['BeamDynBlade'][BladeNumber]['beam_inertia']    = np.zeros((self.fst_vt['BeamDynBlade'][BladeNumber]['station_total'], 6, 6))
        for i in range(self.fst_vt['BeamDynBlade'][BladeNumber]['station_total']):
            self.fst_vt['BeamDynBlade'][BladeNumber]['radial_stations'][i]  = float_read(f.readline().split()[0])
            for j in range(6):
                self.fst_vt['BeamDynBlade'][BladeNumber]['beam_stiff'][i,j,:] = np.array([float(val) for val in f.readline().strip().split()])
            f.readline()
            for j in range(6):
                self.fst_vt['BeamDynBlade'][BladeNumber]['beam_inertia'][i,j,:] = np.array([float(val) for val in f.readline().strip().split()])
            f.readline()

        f.close()

    def read_InflowWind(self):
        # InflowWind v3.01
        # Currently no differences between FASTv8.16 and OpenFAST.
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        inflow_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['InflowFile']))
        f = open(inflow_file)
        
        f.readline()
        f.readline()
        f.readline()

        # Inflow wind header parameters (inflow_wind)
        self.fst_vt['InflowWind']['Echo']           = bool_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['WindType']       = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['PropagationDir'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['VFlowAng']       = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['VelInterpCubic'] = bool_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['NWindVel']       = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['WindVxiList']    = [idx.strip() for idx in f.readline().split('WindVxiList')[0].split(',')]
        self.fst_vt['InflowWind']['WindVyiList']    = [idx.strip() for idx in f.readline().split('WindVyiList')[0].split(',')]
        self.fst_vt['InflowWind']['WindVziList']    = [idx.strip() for idx in f.readline().split('WindVziList')[0].split(',')]

        # Parameters for Steady Wind Conditions [used only for WindType = 1] (steady_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['HWindSpeed'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['RefHt'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['PLExp'] = float_read(f.readline().split()[0])

        # Parameters for Uniform wind file   [used only for WindType = 2] (uniform_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['FileName_Uni'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
        self.fst_vt['InflowWind']['RefHt_Uni'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['RefLength'] = float_read(f.readline().split()[0])

        # Parameters for Binary TurbSim Full-Field files   [used only for WindType = 3] (turbsim_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['FileName_BTS'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
        # Parameters for Binary Bladed-style Full-Field files   [used only for WindType = 4] (bladed_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['FileNameRoot'] = os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0]))
        self.fst_vt['InflowWind']['TowerFile'] = bool_read(f.readline().split()[0])

        # Parameters for HAWC-format binary files  [Only used with WindType = 5] (hawc_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['FileName_u'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
        self.fst_vt['InflowWind']['FileName_v'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
        self.fst_vt['InflowWind']['FileName_w'] = os.path.normpath(os.path.join(os.path.split(inflow_file)[0], quoted_read(f.readline().split()[0])))
        self.fst_vt['InflowWind']['nx']    = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['ny']    = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['nz']    = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['dx']    = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['dy']    = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['dz']    = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['RefHt_Hawc'] = float_read(f.readline().split()[0])

        # Scaling parameters for turbulence (still hawc_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['ScaleMethod'] = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['SFx']         = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['SFy']         = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['SFz']         = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['SigmaFx']     = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['SigmaFy']     = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['SigmaFz']     = float_read(f.readline().split()[0])

        # Mean wind profile parameters (added to HAWC-format files) (still hawc_wind_params)
        f.readline()
        self.fst_vt['InflowWind']['URef']        = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['WindProfile'] = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['PLExp_Hawc']  = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['Z0']          = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['XOffset']     = float_read(f.readline().split()[0])

        # LIDAR parameters
        f.readline()
        self.fst_vt['InflowWind']['SensorType'] = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['NumPulseGate'] = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['PulseSpacing'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['NumBeam'] = int(f.readline().split()[0])
        self.fst_vt['InflowWind']['FocalDistanceX'] = [idx.strip() for idx in f.readline().split('FocalDistanceX')[0].split(',')]
        self.fst_vt['InflowWind']['FocalDistanceY'] = [idx.strip() for idx in f.readline().split('FocalDistanceY')[0].split(',')]
        self.fst_vt['InflowWind']['FocalDistanceZ'] = [idx.strip() for idx in f.readline().split('FocalDistanceZ')[0].split(',')]
        self.fst_vt['InflowWind']['RotorApexOffsetPos'] = [idx.strip() for idx in f.readline().split('RotorApexOffsetPos')[0].split(',')]
        self.fst_vt['InflowWind']['URefLid'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['MeasurementInterval'] = float_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['LidRadialVel'] = bool_read(f.readline().split()[0])
        self.fst_vt['InflowWind']['ConsiderHubMotion'] = int(f.readline().split()[0])

        # Inflow Wind Output Parameters (inflow_out_params)
        f.readline()
        self.fst_vt['InflowWind']['SumPrint'] = bool_read(f.readline().split()[0])
        
        # InflowWind Outlist
        f.readline()
        self.read_outlist(f,'InflowWind')

        f.close()
                
    def read_AeroDyn(self):
        # AeroDyn v15.03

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

    def read_AeroDynPolar(self):
        # AirfoilInfo v1.01

        
        self.fst_vt['AeroDyn']['af_data'] = [None]*self.fst_vt['AeroDyn']['NumAFfiles']

        for afi, af_filename in enumerate(self.fst_vt['AeroDyn']['AFNames']):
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
            self.fst_vt['AeroDyn']['af_data'][afi] = [None]*polar['NumTabs']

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
                    if self.fst_vt['AeroDyn']['InCol_Alfa'] > 0:
                        polar['Alpha'][i] = data[self.fst_vt['AeroDyn']['InCol_Alfa']-1]
                    if self.fst_vt['AeroDyn']['InCol_Cl'] > 0:
                        polar['Cl'][i]    = data[self.fst_vt['AeroDyn']['InCol_Cl']-1]
                    if self.fst_vt['AeroDyn']['InCol_Cd'] > 0:
                        polar['Cd'][i]    = data[self.fst_vt['AeroDyn']['InCol_Cd']-1]
                    if self.fst_vt['AeroDyn']['InCol_Cm'] > 0:
                        polar['Cm'][i]    = data[self.fst_vt['AeroDyn']['InCol_Cm']-1]
                    if self.fst_vt['AeroDyn']['InCol_Cpmin'] > 0:
                        polar['Cpmin'][i] = data[self.fst_vt['AeroDyn']['InCol_Cpmin']-1]

                self.fst_vt['AeroDyn']['af_data'][afi][tab] = copy.copy(polar) # For multiple tables
            
            f.close()

    def read_AeroDynCoord(self):
        
        self.fst_vt['AeroDyn']['af_coord'] = []
        self.fst_vt['AeroDyn']['ac']   = np.zeros(len(self.fst_vt['AeroDyn']['AFNames']))

        for afi, af_filename in enumerate(self.fst_vt['AeroDyn']['AFNames']):
            self.fst_vt['AeroDyn']['af_coord'].append({})
            if not (self.fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'] == 0 or self.fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'] == '0'):
                coord_filename = af_filename[0:af_filename.rfind(os.sep)] + os.sep + self.fst_vt['AeroDyn']['af_data'][afi][0]['NumCoords'][2:-1]

                f = open(coord_filename)
                lines = f.readlines()
                f.close()
                lines = [line for line in lines if not line.strip().startswith('!')]
                n_coords = int(lines[0].split()[0])

                x = np.zeros(n_coords-1)
                y = np.zeros(n_coords-1)

                self.fst_vt['AeroDyn']['ac'][afi] = float(lines[1].split()[0])

                for j in range(2, n_coords+1):
                    x[j - 2], y[j - 2] = map(float, lines[j].split())

                self.fst_vt['AeroDyn']['af_coord'][afi]['x'] = x
                self.fst_vt['AeroDyn']['af_coord'][afi]['y'] = y


    def read_AeroDynOLAF(self, olaf_filename):
        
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

    def read_AeroDisk(self):
        ''''
        Reading the AeroDisk input file.
        '''

        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        aDisk_file = os.path.join(fastdir, self.fst_vt['Fst']['AeroFile'])
        f = open(aDisk_file)
        f.readline()
        f.readline()
        f.readline()

        # Simulation Control
        self.fst_vt['AeroDisk']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['AeroDisk']['DT'] = float_read(f.readline().split()[0])

        # Environmental Conditions
        f.readline()
        self.fst_vt['AeroDisk']['AirDens'] = float_read(f.readline().split()[0])

        # Actuator Disk Properties
        f.readline()
        self.fst_vt['AeroDisk']['RotorRad'] = float_read(f.readline().split()[0])
        
        # read InColNames      - Input column headers (string) {may include a combination of "TSR, RtSpd, VRel, Pitch, Skew"} (up to 4 columns) 
        # Read between the quotes
        self.fst_vt['AeroDisk']['InColNames'] = [x.strip() for x in quoted_read(f.readline().split('InColNames')[0]).split(',')]

        # read InColDims       - Number of unique values in each column (-) (must have same number of columns as InColName) [each >=2]
        self.fst_vt['AeroDisk']['InColDims'] = [int(x) for x in f.readline().split('InColDims')[0].split(',')]

        # read the contents table of the CSV file referenced next
        # if the next line starts with an @, then it is a file reference
        line = f.readline()
        if line[0] == '@':
            self.fst_vt['AeroDisk']['actuatorDiskFile'] = os.path.join(fastdir, line[1:].strip())

            # using the load_ascii_output function to read the CSV file, ;)
            data, info = load_ascii_output(self.fst_vt['AeroDisk']['actuatorDiskFile'], headerLines=3,
                                           descriptionLine=0, attributeLine=1, unitLine=2, delimiter = ',')
            self.fst_vt['AeroDisk']['actuatorDiskTable'] = {'dsc': info['description'], 
                                                            'attr': info['attribute_names'], 
                                                            'units': info['attribute_units'], 
                                                            'data': data} 
        else:
            raise Exception('Expecting a file reference to the actuator disk CSV file')

        # read the output list
        f.readline()
        f.readline()

        self.read_outlist(f,'AeroDisk')

        f.close()


    def read_ServoDyn(self):
        # ServoDyn v1.05 Input File
        # Currently no differences between FASTv8.16 and OpenFAST.


        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        sd_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['Fst']['ServoFile']))
        f = open(sd_file)

        f.readline()
        f.readline()

        # Simulation Control (sd_sim_ctrl)
        f.readline()
        self.fst_vt['ServoDyn']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['DT'] = float_read(f.readline().split()[0])

        # Pitch Control (pitch_ctrl)
        f.readline()
        self.fst_vt['ServoDyn']['PCMode']       = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TPCOn']        = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitNeut(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitNeut(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitNeut(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitSpr(1)']    = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitSpr(2)']    = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitSpr(3)']    = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitDamp(1)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitDamp(2)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitDamp(3)']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TPitManS(1)']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TPitManS(2)']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TPitManS(3)']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitManRat(1)'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitManRat(2)'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PitManRat(3)'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['BlPitchF(1)']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['BlPitchF(2)']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['BlPitchF(3)']  = float_read(f.readline().split()[0])

        # Geneartor and Torque Control (gen_torq_ctrl)
        f.readline()
        self.fst_vt['ServoDyn']['VSContrl'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenModel'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenEff']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenTiStr'] = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenTiStp'] = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['SpdGenOn'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TimGenOn'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TimGenOf'] = float_read(f.readline().split()[0])

        # Simple Variable-Speed Torque Control (var_speed_torq_ctrl)
        f.readline()
        self.fst_vt['ServoDyn']['VS_RtGnSp'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['VS_RtTq']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['VS_Rgn2K']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['VS_SlPc']   = float_read(f.readline().split()[0])

        # Simple Induction Generator (induct_gen)
        f.readline()
        self.fst_vt['ServoDyn']['SIG_SlPc'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['SIG_SySp'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['SIG_RtTq'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['SIG_PORt'] = float_read(f.readline().split()[0])

        # Thevenin-Equivalent Induction Generator (theveq_induct_gen)
        f.readline()
        self.fst_vt['ServoDyn']['TEC_Freq'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_NPol'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_SRes'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_RRes'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_VLL']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_SLR']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_RLR']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TEC_MR']   = float_read(f.readline().split()[0])

        # High-Speed Shaft Brake (shaft_brake)
        f.readline()
        self.fst_vt['ServoDyn']['HSSBrMode'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['THSSBrDp']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['HSSBrDT']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['HSSBrTqF']  = float_read(f.readline().split()[0])

        # Nacelle-Yaw Control (nac_yaw_ctrl)
        f.readline()
        self.fst_vt['ServoDyn']['YCMode']    = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TYCOn']     = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['YawNeut']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['YawSpr']    = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['YawDamp']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TYawManS']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['YawManRat'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['NacYawF']   = float_read(f.readline().split()[0])

        # Aero flow control
        f.readline()
        self.fst_vt['ServoDyn']['AfCmode']      = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['AfC_Mean']     = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['AfC_Amp']      = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['AfC_Phase']    = float_read(f.readline().split()[0])

        # Structural Control
        f.readline()
        self.fst_vt['ServoDyn']['NumBStC']  = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['BStCfiles'] = read_array(f,self.fst_vt['ServoDyn']['NumBStC'], array_type=str)
        self.fst_vt['ServoDyn']['NumNStC']  = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['NStCfiles'] = read_array(f,self.fst_vt['ServoDyn']['NumNStC'], array_type=str)
        self.fst_vt['ServoDyn']['NumTStC'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TStCfiles'] = read_array(f,self.fst_vt['ServoDyn']['NumTStC'], array_type=str)
        self.fst_vt['ServoDyn']['NumSStC'] = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['SStCfiles'] = read_array(f,self.fst_vt['ServoDyn']['NumSStC'], array_type=str)

        # Initialize Struct Control trees
        self.fst_vt['BStC'] = [] * self.fst_vt['ServoDyn']['NumBStC']
        self.fst_vt['NStC'] = [] * self.fst_vt['ServoDyn']['NumNStC']
        self.fst_vt['TStC'] = [] * self.fst_vt['ServoDyn']['NumTStC']
        self.fst_vt['SStC'] = [] * self.fst_vt['ServoDyn']['NumSStC']

        # Cable control
        f.readline()
        self.fst_vt['ServoDyn']['CCmode']  = int(f.readline().split()[0])

        # Bladed Interface and Torque-Speed Look-Up Table (bladed_interface)
        f.readline()
        if self.path2dll == '' or self.path2dll == None:
            self.fst_vt['ServoDyn']['DLL_FileName'] = os.path.abspath(os.path.normpath(os.path.join(os.path.split(sd_file)[0], quoted_read(f.readline().split()[0]))))
        else:
            f.readline()
            self.fst_vt['ServoDyn']['DLL_FileName'] = self.path2dll
        self.fst_vt['ServoDyn']['DLL_InFile']   = os.path.abspath(os.path.normpath(os.path.join(os.path.split(sd_file)[0], quoted_read(f.readline().split()[0]))))
        self.fst_vt['ServoDyn']['DLL_ProcName'] = quoted_read(f.readline().split()[0])
        dll_dt_line = f.readline().split()[0]
        try:
            self.fst_vt['ServoDyn']['DLL_DT'] = float_read(dll_dt_line)
        except:
            self.fst_vt['ServoDyn']['DLL_DT'] = dll_dt_line[1:-1]
        self.fst_vt['ServoDyn']['DLL_Ramp']     = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['BPCutoff']     = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['NacYaw_North'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['Ptch_Cntrl']   = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['Ptch_SetPnt']  = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['Ptch_Min']     = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['Ptch_Max']     = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PtchRate_Min'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['PtchRate_Max'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['Gain_OM']      = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenSpd_MinOM'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenSpd_MaxOM'] = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenSpd_Dem']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenTrq_Dem']   = float_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['GenPwr_Dem']   = float_read(f.readline().split()[0])

        f.readline()

        self.fst_vt['ServoDyn']['DLL_NumTrq'] = int(f.readline().split()[0])
        f.readline()
        f.readline()
        self.fst_vt['ServoDyn']['GenSpd_TLU'] = [None] * self.fst_vt['ServoDyn']['DLL_NumTrq']
        self.fst_vt['ServoDyn']['GenTrq_TLU'] = [None] * self.fst_vt['ServoDyn']['DLL_NumTrq']
        for i in range(self.fst_vt['ServoDyn']['DLL_NumTrq']):
            data = f.readline().split()
            self.fst_vt['ServoDyn']['GenSpd_TLU'][i]  = float_read(data[0])
            self.fst_vt['ServoDyn']['GenTrq_TLU'][i]  = float_read(data[1])

        # ServoDyn Output Params (sd_out_params)
        f.readline()
        self.fst_vt['ServoDyn']['SumPrint'] = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['OutFile']  = int(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TabDelim'] = bool_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
        self.fst_vt['ServoDyn']['TStart']   = float_read(f.readline().split()[0])

        # ServoDyn Outlist
        f.readline()
        self.read_outlist(f,'ServoDyn')

        f.close()

    def read_StC(self,filename):
        '''
        return StC vt so it can be appended to fst_vt['XStC'] list
        '''
        StC_vt = {}

        # Inputs should be relative to ServoDyn, like in OpenFAST
        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        SvD_dir = os.path.dirname(self.fst_vt['Fst']['ServoFile'])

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
    
    def read_DISCON_in(self):
        # Read the Bladed style Interface controller input file, intended for ROSCO https://github.com/NREL/ROSCO_toolbox

        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        discon_in_file = os.path.normpath(os.path.join(fastdir, self.fst_vt['ServoDyn']['DLL_InFile']))

        if os.path.exists(discon_in_file):

            # Read DISCON infiles
            self.fst_vt['DISCON_in'] = read_DISCON(discon_in_file)

            # Some additional filename parsing
            discon_dir = os.path.dirname(discon_in_file)
            self.fst_vt['DISCON_in']['PerfFileName'] = os.path.abspath(os.path.join(discon_dir, self.fst_vt['DISCON_in']['PerfFileName']))

            # Try to read rotor performance data if it is available
            try:
                pitch_vector, tsr_vector, Cp_table, Ct_table, Cq_table = load_from_txt(self.fst_vt['DISCON_in']['PerfFileName'])

                RotorPerformance = ROSCO_turbine.RotorPerformance
                Cp = RotorPerformance(Cp_table, pitch_vector, tsr_vector)
                Ct = RotorPerformance(Ct_table, pitch_vector, tsr_vector)
                Cq = RotorPerformance(Cq_table, pitch_vector, tsr_vector)

                self.fst_vt['DISCON_in']['Cp'] = Cp
                self.fst_vt['DISCON_in']['Ct'] = Ct
                self.fst_vt['DISCON_in']['Cq'] = Cq
                self.fst_vt['DISCON_in']['Cp_pitch_initial_rad'] = pitch_vector
                self.fst_vt['DISCON_in']['Cp_TSR_initial'] = tsr_vector
                self.fst_vt['DISCON_in']['Cp_table'] = Cp_table
                self.fst_vt['DISCON_in']['Ct_table'] = Ct_table
                self.fst_vt['DISCON_in']['Cq_table'] = Cq_table
            except:
                print('WARNING: Cp table not loaded!')
            
            # Add some DISCON entries that might be needed within WISDEM        
            self.fst_vt['DISCON_in']['v_rated'] = 1.
        
        else:
            del self.fst_vt['DISCON_in']

    def read_spd_trq(self, file):
        '''
        read the speed-torque curve data to the fst_vt
        '''
        spd_trq = {}

        fastdir = '' if self.FAST_directory is None else self.FAST_directory
        f = open(os.path.normpath(os.path.join(fastdir, file)))

        spd_trq['header'] = f.readline()

        # handle arbritraty number of rows and two columns: RPM and Torque
        data = f.readlines()
        spd_trq['RPM'] = [float(line.split()[0]) for line in data]
        spd_trq['Torque'] = [float(line.split()[1]) for line in data]
        f.close()

        self.fst_vt['spd_trq'] = spd_trq




    def read_HydroDyn(self, hd_file):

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
    
    
    def read_SubDyn(self, sd_file):

        f = open(sd_file)
        f.readline()
        f.readline()
        f.readline()
        # SIMULATION CONTROL
        self.fst_vt['SubDyn']['Echo']      = bool_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['SDdeltaT']  = float_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['IntMethod'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['SttcSolve'] = bool_read(f.readline().split()[0])
        # self.fst_vt['SubDyn']['GuyanLoadCorrection'] = bool_read(f.readline().split()[0])
        f.readline()
        # FEA and CRAIG-BAMPTON PARAMETERS
        self.fst_vt['SubDyn']['FEMMod']    = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['NDiv']      = int_read(f.readline().split()[0])
        # self.fst_vt['SubDyn']['CBMod']     = bool_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['Nmodes']    = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['JDampings'] = float_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['GuyanDampMod'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['RayleighDamp'] = read_array(f,2,array_type=float)
        self.fst_vt['SubDyn']['GuyanDampSize'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['GuyanDamp'] = np.array([[float(idx) for idx in f.readline().strip().split()[:self.fst_vt['SubDyn']['GuyanDampSize']]] for i in range(self.fst_vt['SubDyn']['GuyanDampSize'])])

        f.readline()
        f.readline()
        f.readline()
        # INITIAL RIGID-BODY POSITION
        ln = f.readline().split()
        self.fst_vt['SubDyn']['RBSurge'] = float(ln[0])
        self.fst_vt['SubDyn']['RBSway']  = float(ln[1])
        self.fst_vt['SubDyn']['RBHeave'] = float(ln[2])
        self.fst_vt['SubDyn']['RBRoll']  = float(ln[3])
        self.fst_vt['SubDyn']['RBPitch'] = float(ln[4])
        self.fst_vt['SubDyn']['RBYaw']   = float(ln[5])

        f.readline()
        # STRUCTURE JOINTS
        self.fst_vt['SubDyn']['NJoints']   = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['JointID']   = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointXss']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointYss']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointZss']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointType']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointDirX']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointDirY']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointDirZ']  = [None]*self.fst_vt['SubDyn']['NJoints']
        self.fst_vt['SubDyn']['JointStiff']  = [None]*self.fst_vt['SubDyn']['NJoints']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NJoints']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['JointID'][i]    = int(ln[0])
            self.fst_vt['SubDyn']['JointXss'][i]   = float(ln[1])
            self.fst_vt['SubDyn']['JointYss'][i]   = float(ln[2])
            self.fst_vt['SubDyn']['JointZss'][i]   = float(ln[3])
            self.fst_vt['SubDyn']['JointType'][i]   = int(ln[4])
            self.fst_vt['SubDyn']['JointDirX'][i]   = float(ln[5])
            self.fst_vt['SubDyn']['JointDirY'][i]   = float(ln[6])
            self.fst_vt['SubDyn']['JointDirZ'][i]   = float(ln[7])
            self.fst_vt['SubDyn']['JointStiff'][i]   = float(ln[8])
        f.readline()
        # BASE REACTION JOINTS
        self.fst_vt['SubDyn']['NReact']   = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['RJointID'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctTDXss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctTDYss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctTDZss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctRDXss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctRDYss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['RctRDZss'] = [None]*self.fst_vt['SubDyn']['NReact']
        self.fst_vt['SubDyn']['Rct_SoilFile'] = [None]*self.fst_vt['SubDyn']['NReact']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NReact']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['RJointID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['RctTDXss'][i] = int(ln[1])
            self.fst_vt['SubDyn']['RctTDYss'][i] = int(ln[2])
            self.fst_vt['SubDyn']['RctTDZss'][i] = int(ln[3])
            self.fst_vt['SubDyn']['RctRDXss'][i] = int(ln[4])
            self.fst_vt['SubDyn']['RctRDYss'][i] = int(ln[5])
            self.fst_vt['SubDyn']['RctRDZss'][i] = int(ln[6])
            if len(ln) == 8:
                self.fst_vt['SubDyn']['Rct_SoilFile'][i] = ln[7]
            else:
                self.fst_vt['SubDyn']['Rct_SoilFile'][i] = 'None'
        f.readline()
        # INTERFACE JOINTS
        self.fst_vt['SubDyn']['NInterf']  = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['IJointID'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['TPID']     = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfTDXss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfTDYss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfTDZss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfRDXss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfRDYss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        self.fst_vt['SubDyn']['ItfRDZss'] = [None]*self.fst_vt['SubDyn']['NInterf']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NInterf']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['IJointID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['TPID'][i]     = int(ln[1])
            self.fst_vt['SubDyn']['ItfTDXss'][i] = int(ln[2])
            self.fst_vt['SubDyn']['ItfTDYss'][i] = int(ln[3])
            self.fst_vt['SubDyn']['ItfTDZss'][i] = int(ln[4])
            self.fst_vt['SubDyn']['ItfRDXss'][i] = int(ln[5])
            self.fst_vt['SubDyn']['ItfRDYss'][i] = int(ln[6])
            self.fst_vt['SubDyn']['ItfRDZss'][i] = int(ln[7])
        f.readline()
        # MEMBERS
        self.fst_vt['SubDyn']['NMembers']    = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['MemberID']    = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['MJointID1']   = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['MJointID2']   = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['MPropSetID1'] = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['MPropSetID2'] = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['MType']       = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['M_Spin']      = [None]*self.fst_vt['SubDyn']['NMembers']
        self.fst_vt['SubDyn']['M_COSMID']    = [None]*self.fst_vt['SubDyn']['NMembers']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NMembers']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['MemberID'][i]    = int(ln[0])
            self.fst_vt['SubDyn']['MJointID1'][i]   = int(ln[1])
            self.fst_vt['SubDyn']['MJointID2'][i]   = int(ln[2])
            self.fst_vt['SubDyn']['MPropSetID1'][i] = int(ln[3])
            self.fst_vt['SubDyn']['MPropSetID2'][i] = int(ln[4])
            if ln[5].lower() == '1c':
                self.fst_vt['SubDyn']['MType'][i]   =   1
            elif ln[5].lower() == '1r':
                self.fst_vt['SubDyn']['MType'][i]   =  -1
            else:
                self.fst_vt['SubDyn']['MType'][i]   =  int(ln[5])
            if self.fst_vt['SubDyn']['MType'][i] == 5:
                self.fst_vt['SubDyn']['M_Spin'][i]   = 0.
                self.fst_vt['SubDyn']['M_COSMID'][i] = int(ln[6])
            else:
                self.fst_vt['SubDyn']['M_Spin'][i]   = float(ln[6])
                self.fst_vt['SubDyn']['M_COSMID'][i] = -1
        f.readline()
        # MEMBER X-SECTION PROPERTY data 1/3
        self.fst_vt['SubDyn']['NPropSetsCyl']  = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['PropSetID1'] = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        self.fst_vt['SubDyn']['YoungE1']    = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        self.fst_vt['SubDyn']['ShearG1']    = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        self.fst_vt['SubDyn']['MatDens1']   = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        self.fst_vt['SubDyn']['XsecD']      = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        self.fst_vt['SubDyn']['XsecT']      = [None]*self.fst_vt['SubDyn']['NPropSetsCyl']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NPropSetsCyl']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['PropSetID1'][i] = int(ln[0])
            self.fst_vt['SubDyn']['YoungE1'][i]    = float(ln[1])
            self.fst_vt['SubDyn']['ShearG1'][i]    = float(ln[2])
            self.fst_vt['SubDyn']['MatDens1'][i]   = float(ln[3])
            self.fst_vt['SubDyn']['XsecD'][i]      = float(ln[4])
            self.fst_vt['SubDyn']['XsecT'][i]      = float(ln[5])
        f.readline()
        # MEMBER X-SECTION PROPERTY data 2/3
        self.fst_vt['SubDyn']['NPropSetsRec']  = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['PropSetID2'] = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['YoungE2']    = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['ShearG2']    = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['MatDens2']   = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['XsecSa']     = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['XsecSb']     = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        self.fst_vt['SubDyn']['XsecT2']     = [None]*self.fst_vt['SubDyn']['NPropSetsRec']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NPropSetsRec']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['PropSetID2'][i] = int(ln[0])
            self.fst_vt['SubDyn']['YoungE2'][i]    = float(ln[1])
            self.fst_vt['SubDyn']['ShearG2'][i]    = float(ln[2])
            self.fst_vt['SubDyn']['MatDens2'][i]   = float(ln[3])
            self.fst_vt['SubDyn']['XsecSa'][i]     = float(ln[4])
            self.fst_vt['SubDyn']['XsecSb'][i]     = float(ln[5])
            self.fst_vt['SubDyn']['XsecT2'][i]     = float(ln[6])
        f.readline()
        # MEMBER X-SECTION PROPERTY data 3/3
        self.fst_vt['SubDyn']['NXPropSets'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['PropSetID3'] = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['YoungE3']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['ShearG3']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['MatDens3']   = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecA']      = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecAsx']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecAsy']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecJxx']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecJyy']    = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecJ0']     = [None]*self.fst_vt['SubDyn']['NXPropSets']
        self.fst_vt['SubDyn']['XsecJt']     = [None]*self.fst_vt['SubDyn']['NXPropSets']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NXPropSets']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['PropSetID3'][i] = int(ln[0])
            self.fst_vt['SubDyn']['YoungE3'][i]    = float(ln[1])
            self.fst_vt['SubDyn']['ShearG3'][i]    = float(ln[2])
            self.fst_vt['SubDyn']['MatDens3'][i]   = float(ln[3])
            self.fst_vt['SubDyn']['XsecA'][i]      = float(ln[4])
            self.fst_vt['SubDyn']['XsecAsx'][i]    = float(ln[5])
            self.fst_vt['SubDyn']['XsecAsy'][i]    = float(ln[6])
            self.fst_vt['SubDyn']['XsecJxx'][i]    = float(ln[7])
            self.fst_vt['SubDyn']['XsecJyy'][i]    = float(ln[8])
            self.fst_vt['SubDyn']['XsecJ0'][i]     = float(ln[9])
            self.fst_vt['SubDyn']['XsecJt'][i]     = float(ln[10])
        # CABLE PROPERTIES
        f.readline()
        self.fst_vt['SubDyn']['NCablePropSets'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['CablePropSetID'] = [None]*self.fst_vt['SubDyn']['NCablePropSets']
        self.fst_vt['SubDyn']['CableEA']        = [None]*self.fst_vt['SubDyn']['NCablePropSets']
        self.fst_vt['SubDyn']['CableMatDens']   = [None]*self.fst_vt['SubDyn']['NCablePropSets']
        self.fst_vt['SubDyn']['CableT0']        = [None]*self.fst_vt['SubDyn']['NCablePropSets']
        f.readline()
        f.readline()
        for i in range(self.fst_vt['SubDyn']['NCablePropSets']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['CablePropSetID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['CableEA'][i]        = float(ln[1])
            self.fst_vt['SubDyn']['CableMatDens'][i]   = float(ln[2])
            self.fst_vt['SubDyn']['CableT0'][i]        = float(ln[3])
        # RIGID LINK PROPERTIES
        f.readline()
        self.fst_vt['SubDyn']['NRigidPropSets'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['RigidPropSetID'] = [None]*self.fst_vt['SubDyn']['NRigidPropSets']
        self.fst_vt['SubDyn']['RigidMatDens']   = [None]*self.fst_vt['SubDyn']['NRigidPropSets']
        f.readline()
        f.readline()
        for i in range(self.fst_vt['SubDyn']['NRigidPropSets']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['RigidPropSetID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['RigidMatDens'][i]   = float(ln[1])
        # SPRING ELEMENT PROPERTIES
        f.readline()
        self.fst_vt['SubDyn']['NSpringPropSets'] = int_read(f.readline().split()[0])    
        self.fst_vt['SubDyn']['SpringPropSetID'] = [None]*self.fst_vt['SubDyn']['NSpringPropSets']
        spring_list = ['k11','k12','k13','k14','k15','k16',
                       'k22','k23','k24','k25','k26',
                       'k33','k34','k35','k36',
                       'k44','k45','k46',
                       'k55','k56',
                       'k66']
        for sl in spring_list:  # init list
            self.fst_vt['SubDyn'][sl] = [None]*self.fst_vt['SubDyn']['NSpringPropSets']
        f.readline()
        f.readline()
        for i in range(self.fst_vt['SubDyn']['NSpringPropSets']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['SpringPropSetID'][i] = int(ln[0])
            for j, sl in enumerate(spring_list):
                self.fst_vt['SubDyn'][sl][i] = ln[j+1]
        
        # MEMBER COSINE MATRICES
        f.readline()
        self.fst_vt['SubDyn']['NCOSMs'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['COSMID'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM11'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM12'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM13'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM21'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM22'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM23'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM31'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM32'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        self.fst_vt['SubDyn']['COSM33'] = [None]*self.fst_vt['SubDyn']['NCOSMs']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NCOSMs']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['COSMID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['COSM11'][i] = float(ln[1])
            self.fst_vt['SubDyn']['COSM12'][i] = float(ln[2])
            self.fst_vt['SubDyn']['COSM13'][i] = float(ln[3])
            self.fst_vt['SubDyn']['COSM21'][i] = float(ln[4])
            self.fst_vt['SubDyn']['COSM22'][i] = float(ln[5])
            self.fst_vt['SubDyn']['COSM23'][i] = float(ln[6])
            self.fst_vt['SubDyn']['COSM31'][i] = float(ln[7])
            self.fst_vt['SubDyn']['COSM32'][i] = float(ln[8])
            self.fst_vt['SubDyn']['COSM33'][i] = float(ln[9])
        f.readline()
        # JOINT ADDITIONAL CONCENTRATED MASSES
        self.fst_vt['SubDyn']['NCmass']    = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['CMJointID'] = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMass']     = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMXX']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMYY']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMZZ']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMXY']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMXZ']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['JMYZ']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['MCGX']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['MCGY']      = [None]*self.fst_vt['SubDyn']['NCmass']
        self.fst_vt['SubDyn']['MCGZ']      = [None]*self.fst_vt['SubDyn']['NCmass']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NCmass']):
            ln = f.readline().split()
            self.fst_vt['SubDyn']['CMJointID'][i] = int(ln[0])
            self.fst_vt['SubDyn']['JMass'][i]     = float(ln[1])
            self.fst_vt['SubDyn']['JMXX'][i]      = float(ln[2])
            self.fst_vt['SubDyn']['JMYY'][i]      = float(ln[3])
            self.fst_vt['SubDyn']['JMZZ'][i]      = float(ln[4])
            self.fst_vt['SubDyn']['JMXY'][i]      = float(ln[5])
            self.fst_vt['SubDyn']['JMXZ'][i]      = float(ln[6])
            self.fst_vt['SubDyn']['JMYZ'][i]      = float(ln[7])
            self.fst_vt['SubDyn']['MCGX'][i]      = float(ln[8])
            self.fst_vt['SubDyn']['MCGY'][i]      = float(ln[9])
            self.fst_vt['SubDyn']['MCGZ'][i]      = float(ln[10])
        f.readline()
        # OUTPUT
        self.fst_vt['SubDyn']['SumPrint'] = bool_read(f.readline().split()[0])
        file_pos = f.tell()
        line = f.readline()
        if 'OutCBModes' in line:
            self.fst_vt['SubDyn']['OutCBModes'] = int_read(line.split()[0])
        else:
            f.seek(file_pos)
        file_pos = f.tell()
        line = f.readline()
        if 'OutFEMModes' in line:
            self.fst_vt['SubDyn']['OutFEMModes'] = int_read(line.split()[0])
        else:
            f.seek(file_pos)
        file_pos = f.tell()
        line = f.readline()
        if 'BUCKLMOD' in line.upper() and 'OUTBUCKLMODES' not in line.upper():
            self.fst_vt['SubDyn']['BucklMod'] = int_read(line.split()[0])
        else:
            f.seek(file_pos)
            self.fst_vt['SubDyn'].pop('BucklMod', None)
        file_pos = f.tell()
        line = f.readline()
        if 'OUTBUCKLMODES' in line.upper():
            self.fst_vt['SubDyn']['OutBucklModes'] = int_read(line.split()[0])
        else:
            f.seek(file_pos)
            self.fst_vt['SubDyn'].pop('OutBucklModes', None)
        self.fst_vt['SubDyn']['OutCOSM']  = bool_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['OutAll']   = bool_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['OutSwtch'] = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['TabDelim'] = bool_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['OutDec']   = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['OutSFmt']  = quoted_read(f.readline().split()[0])
        f.readline()
        # MEMBER OUTPUT LIST
        self.fst_vt['SubDyn']['NMOutputs']     = int_read(f.readline().split()[0])
        self.fst_vt['SubDyn']['MemberID_out']  = [None]*self.fst_vt['SubDyn']['NMOutputs']
        self.fst_vt['SubDyn']['NOutCnt']       = [None]*self.fst_vt['SubDyn']['NMOutputs']
        self.fst_vt['SubDyn']['NodeCnt']       = [[None]]*self.fst_vt['SubDyn']['NMOutputs']
        ln = f.readline().split()
        ln = f.readline().split()
        for i in range(self.fst_vt['SubDyn']['NMOutputs']):
            ln = f.readline().split('!')[0].split() # allows for comments
            self.fst_vt['SubDyn']['MemberID_out'][i] = int(ln[0])
            self.fst_vt['SubDyn']['NOutCnt'][i]      = int(ln[1])
            self.fst_vt['SubDyn']['NodeCnt'][i]      = [int(node) for node in ln[2:]]
        f.readline()
        # SSOutList
        self.read_outlist_freeForm(f,'SubDyn')
            
        f.close()

        f.close()


    def read_ExtPtfm(self, ep_file):
        # ExtPtfm file based on documentation here: https://openfast.readthedocs.io/en/main/source/user/extptfm/input_files.html

        f = open(ep_file)
        f.readline()
        f.readline()
        f.readline()

        # Simulation Control
        self.fst_vt['ExtPtfm']['Echo'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['DT'] = float_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['IntMethod'] = int_read(f.readline().split()[0])
        f.readline()

        # Reduction inputs
        self.fst_vt['ExtPtfm']['RBMod'] = int_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['Red_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
        self.fst_vt['ExtPtfm']['NActiveDOFList'] = int_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['ActiveDOFList'] = read_array(f,None,split_val='ActiveDOFList',array_type=int)
        self.fst_vt['ExtPtfm']['NInitPosList'] = int_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['InitPosList'] = read_array(f,None,split_val='InitPosList',array_type=float)
        self.fst_vt['ExtPtfm']['NInitVelList'] = int_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['InitVelList'] = read_array(f,None,split_val='InitVelList',array_type=float)
        f.readline()

        # Connection inputs
        self.fst_vt['ExtPtfm']['HasConnections'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['Conn_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
        f.readline()

        # User forcing inputs
        self.fst_vt['ExtPtfm']['HasUserForcing'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['Force_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
        self.fst_vt['ExtPtfm']['HasConnForcing'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['FConn_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
        f.readline()

        # Output
        self.fst_vt['ExtPtfm']['SumPrint'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['OutFile'] = int_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['TabDelim'] = bool_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['OutFmt'] = quoted_read(f.readline().split()[0])
        self.fst_vt['ExtPtfm']['TStart'] = float_read(f.readline().split()[0])

        # Loop through output channel lines
        f.readline()
        data = f.readline()

        # Handle the case if there are blank lines before the END statement, check if blank line
        while data.split().__len__() == 0:
            data = f.readline()

        while data.split()[0] != 'END':
            if data.find('"')>=0:
                channels = data.split('"')
                channel_list = channels[1].split(',')
            else:
                row_string = data.split(',')
                if len(row_string)==1:
                    channel_list = row_string[0].split('\n')[0]
                else:
                    channel_list = row_string
            self.set_outlist(self.fst_vt['outlist']['ExtPtfm'], channel_list) # TODO: Need to figure this out as we dont have a full outlist for now, similar to MoorDyn
            data = f.readline()

        self.fst_vt['ExtPtfm']['FlexASCII'] = {}
        self.read_Superelement(self.fst_vt['ExtPtfm']['Red_FileName'])

        if self.fst_vt['ExtPtfm']['HasConnections']:
            self.fst_vt['ExtPtfm']['Connections'] = {}
            self.read_Connections(self.fst_vt['ExtPtfm']['Conn_FileName'], self.fst_vt['ExtPtfm']['FlexASCII']['nDOF'])

        if self.fst_vt['ExtPtfm']['HasUserForcing']:
            self.fst_vt['ExtPtfm']['UserForcing'] = {}
            self.read_UserForcing(self.fst_vt['ExtPtfm']['Force_FileName'], self.fst_vt['ExtPtfm']['FlexASCII']['nDOF'])

        if self.fst_vt['ExtPtfm']['HasConnForcing']:
            self.fst_vt['ExtPtfm']['ConnForcing'] = {}
            self.read_ConnForcing(self.fst_vt['ExtPtfm']['FConn_FileName'], self.fst_vt['ExtPtfm']['Connections']['nConn'])

        f.close()


    def read_Superelement(self, superelement_file):

        def detectAndReadExtPtfmSE(lines):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L1932
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)
            
            def readmat(n,m,lines,iStart):
                M=np.zeros((n,m))
                for j in np.arange(n):
                    i=iStart+j
                    M[j,:]=np.array(lines[i].split()).astype(float)
                return M

            # --- At this stage we assume it's in the proper format
            nDOF = -1
            i=0
            try:
                while i<len(lines):
                    l=lines[i].lower()
                    if l.find('!mass')==0:
                        if nDOF < 1:
                            raise NameError('ExtPtfm system dimension/DOF not properly set.')
                        self.fst_vt['ExtPtfm']['FlexASCII']['MassMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                        i=i+nDOF
                    elif l.find('!stiffness')==0:
                        if nDOF < 1:
                            raise NameError('ExtPtfm system dimension/DOF not properly set.')
                        self.fst_vt['ExtPtfm']['FlexASCII']['StiffnessMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                        i=i+nDOF
                    elif l.find('!damping')==0:
                        if nDOF < 1:
                            raise NameError('ExtPtfm system dimension/DOF not properly set.')
                        self.fst_vt['ExtPtfm']['FlexASCII']['DampingMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                        i=i+nDOF
                    elif l.find('!weight constant')==0:
                        if nDOF < 1:
                            raise NameError('ExtPtfm system dimension/DOF not properly set.')
                        self.fst_vt['ExtPtfm']['FlexASCII']['WeightConstant'] = readmat(1,nDOF,lines,i+1)
                        i=i+1
                    elif l.find('!weight stiffness')==0:
                        if nDOF < 1:
                            raise NameError('ExtPtfm system dimension/DOF not properly set.')
                        self.fst_vt['ExtPtfm']['FlexASCII']['WeightStiffness'] = readmat(nDOF,nDOF,lines,i+1)
                        i=i+nDOF
                    elif len(l)>0:
                        if l[0]=='!':
                            if l.find('!dimension')==0:
                                self.fst_vt['ExtPtfm']['FlexASCII']['nDOF'] = int(l.split(':')[1])
                                nDOF = self.fst_vt['ExtPtfm']['FlexASCII']['nDOF']
                        elif len(l.strip())==0:
                            pass
                        else:
                            raise NameError('Unexcepted content found on line {}'.format(i))
                    i+=1
            except NameError as e:
                raise e
            except: 
                raise

            return True
        

        f = open(superelement_file)
        lines=f.read().splitlines()
        if not detectAndReadExtPtfmSE(lines):
            raise NameError('Could not read Superelement file')
        f.close()


    def read_Connections(self, connection_file, nDOF):

        def detectAndReadExtPtfmConnections(lines):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L1932
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)

            def readmat(n,m,lines,iStart):
                M=np.zeros((n,m))
                for j in np.arange(n):
                    i=iStart+j
                    M[j,:]=np.array(lines[i].split()).astype(float)
                return M

            # --- At this stage we assume it's in the proper format
            nConn = -1
            i=0
            try:
                while i<len(lines):
                    l=lines[i].lower()
                    if l.find('!connection')==0:
                        if nConn < 0:
                            raise NameError('ExtPtfm number of connections not properly set.')
                        self.fst_vt['ExtPtfm']['Connections']['Position'] = readmat(nConn,3,lines,i+1)
                        i=i+nConn
                    elif l.find('!displacement')==0:
                        if nConn < 0:
                            raise NameError('ExtPtfm number of connections not properly set.')
                        self.fst_vt['ExtPtfm']['Connections']['Displacement'] = readmat(3*nConn,nDOF,lines,i+1)
                        i=i+3*nConn
                    elif len(l)>0:
                        if l[0]=='!':
                            if l.find('!nconn')==0:
                                self.fst_vt['ExtPtfm']['Connections']['nConn'] = int(l.split(':')[1])
                                nConn = self.fst_vt['ExtPtfm']['Connections']['nConn']
                        elif len(l.strip())==0:
                            pass
                        else:
                            raise NameError('Unexcepted content found on line {}'.format(i))
                    i+=1
            except NameError as e:
                raise e
            except:
                raise

            return True


        f = open(connection_file)
        lines=f.read().splitlines()
        if not detectAndReadExtPtfmConnections(lines):
            raise NameError('Could not read Connections file')
        f.close()


    def read_UserForcing(self, userforcing_file, nDOF):

        def detectAndReadExtPtfmUserForcing(lines):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L1932
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)

            def readmat(n,m,lines,iStart):
                M=np.zeros((n,m))
                for j in np.arange(n):
                    i=iStart+j
                    M[j,:]=np.array(lines[i].split()).astype(float)
                return M

            # --- At this stage we assume it's in the proper format
            NSteps = -1
            i=0
            try:
                while i<len(lines):
                    l=lines[i].lower()
                    if l.find('!forcing')==0:
                        if nSteps < 0:
                            raise NameError('ExtPtfm user forcing number of time steps not properly set.')
                        self.fst_vt['ExtPtfm']['UserForcing']['ForceTimeSeries'] = readmat(nSteps,1+nDOF,lines,i+1)
                        i=i+nSteps
                    elif len(l)>0:
                        if l[0]=='!':
                            if l.find('!nsteps')==0:
                                self.fst_vt['ExtPtfm']['UserForcing']['nSteps'] = int(l.split(':')[1])
                                nSteps = self.fst_vt['ExtPtfm']['UserForcing']['nSteps']
                        elif len(l.strip())==0:
                            pass
                        else:
                            raise NameError('Unexcepted content found on line {}'.format(i))
                    i+=1
            except NameError as e:
                raise e
            except:
                raise

            return True


        f = open(userforcing_file)
        lines=f.read().splitlines()
        if not detectAndReadExtPtfmUserForcing(lines):
            raise NameError('Could not read User Forcing file')
        f.close()


    def read_ConnForcing(self, connforcing_file, nConn):

        def detectAndReadExtPtfmConnForcing(lines):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L1932
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)

            def readmat(n,m,lines,iStart):
                M=np.zeros((n,m))
                for j in np.arange(n):
                    i=iStart+j
                    M[j,:]=np.array(lines[i].split()).astype(float)
                return M

            # --- At this stage we assume it's in the proper format
            NSteps = -1
            i=0
            try:
                while i<len(lines):
                    l=lines[i].lower()
                    if l.find('!forcing')==0:
                        if nSteps < 0:
                            raise NameError('ExtPtfm connections forcing number of time steps not properly set.')
                        self.fst_vt['ExtPtfm']['ConnForcing']['ForceTimeSeries'] = readmat(nSteps,1+3*nConn,lines,i+1)
                        i=i+nSteps
                    elif len(l)>0:
                        if l[0]=='!':
                            if l.find('!nsteps')==0:
                                self.fst_vt['ExtPtfm']['ConnForcing']['nSteps'] = int(l.split(':')[1])
                                nSteps = self.fst_vt['ExtPtfm']['ConnForcing']['nSteps']
                        elif len(l.strip())==0:
                            pass
                        else:
                            raise NameError('Unexcepted content found on line {}'.format(i))
                    i+=1
            except NameError as e:
                raise e
            except:
                raise

            return True


        f = open(connforcing_file)
        lines=f.read().splitlines()
        if not detectAndReadExtPtfmConnForcing(lines):
            raise NameError('Could not read Connections Forcing file')
        f.close()


    def read_MAP(self, map_file):
        # MAP++

        f = open(map_file)
        f.readline()
        f.readline()
        f.readline()

        # Init line dictionary
        line_dict = ['LineType',     'Diam',     'MassDenInAir',    'EA',        'CB',   'CIntDamp',  'Ca',   'Cdn',  'Cdt']
        for ld in line_dict:
            self.fst_vt['MAP'][ld] = []

        data_line = f.readline().strip().split()
        while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
            self.fst_vt['MAP']['LineType'].append(      str(data_line[0]))
            self.fst_vt['MAP']['Diam'].append(          float_read(data_line[1]))
            self.fst_vt['MAP']['MassDenInAir'].append(  float_read(data_line[2]))
            self.fst_vt['MAP']['EA'].append(            float_read(data_line[3]))
            self.fst_vt['MAP']['CB'].append(            float_read(data_line[4]))
            self.fst_vt['MAP']['CIntDamp'].append(      float_read(data_line[5]))
            self.fst_vt['MAP']['Ca'].append(            float_read(data_line[6]))
            self.fst_vt['MAP']['Cdn'].append(           float_read(data_line[7]))
            self.fst_vt['MAP']['Cdt'].append(           float_read(data_line[8]))
            data_line = f.readline().strip().split()
        #f.readline()
        f.readline()
        f.readline()

        # Init map nodes
        node_types = ['Node','Type','X','Y','Z','M','B','FX','FY','FZ']
        for nt in node_types:
            self.fst_vt['MAP'][nt] = []

        data_node = f.readline().strip().split()
        while data_node[0] and data_node[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
            self.fst_vt['MAP']['Node'].append(int(data_node[0]))
            self.fst_vt['MAP']['Type'].append(str(data_node[1]))
            self.fst_vt['MAP']['X'].append(float_read(data_node[2]))
            self.fst_vt['MAP']['Y'].append(float_read(data_node[3]))
            self.fst_vt['MAP']['Z'].append(float_read(data_node[4]))
            self.fst_vt['MAP']['M'].append(float_read(data_node[5]))
            self.fst_vt['MAP']['B'].append(float_read(data_node[6]))
            self.fst_vt['MAP']['FX'].append(float_read(data_node[7]))
            self.fst_vt['MAP']['FY'].append(float_read(data_node[8]))
            self.fst_vt['MAP']['FZ'].append(float_read(data_node[9]))
            data_node = f.readline().strip().split()
        data_node = ''.join(data_node)  # re-join for reading next section uniformly
        # f.readline()
        f.readline()
        f.readline()

        # Init line properties
        line_prop = ['Line',    'LineType',  'UnstrLen',    'NodeAnch',  'NodeFair',  'Flags']
        for lp in line_prop:
            self.fst_vt['MAP'][lp] = []

        data_line_prop = f.readline().strip().split()
        while data_line_prop[0] and data_line_prop[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
            self.fst_vt['MAP']['Line']    .append(  int(data_line_prop[0]))
            self.fst_vt['MAP']['LineType'].append(  str(data_line_prop[1]))
            self.fst_vt['MAP']['UnstrLen'].append(  float_read(data_line_prop[2]))
            self.fst_vt['MAP']['NodeAnch'].append(  int(data_line_prop[3]))
            self.fst_vt['MAP']['NodeFair'].append(  int(data_line_prop[4]))
            self.fst_vt['MAP']['Flags']   .append(  [str(val) for val in data_line_prop[5:]] )
            data_line_prop = f.readline().strip().split()
        data_line_prop = ''.join(data_line_prop)  # re-join for reading next section uniformly
        # f.readline()
        f.readline()
        f.readline()

        self.fst_vt['MAP']['Option'] = [] # Solver options
        # need to check for EOF here since we can have any number of solver options
        data_solver = f.readline().strip().split() # Solver options
        while len(data_solver) > 0: # stopping if we hit blank lines
            self.fst_vt['MAP']['Option'].append([str(val) for val in data_solver])
            data_solver = f.readline().strip().split()
        # self.fst_vt['MAP']['Option']   = [str(val) for val in f.readline().strip().split()]
        f.close()

    def read_MoorDyn(self, moordyn_file):

        f = open(moordyn_file)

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
