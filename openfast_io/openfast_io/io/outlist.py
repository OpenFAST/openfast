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

from functools import reduce
import operator
import copy
from openfast_io.parsing import readline_skipBlank


def set_outlist(fst_vt, vartree_head, channel_list):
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


def read_outlist_freeForm(fst_vt, f, module):
    '''
    Replacement for set_outlist that doesn't care about whether the channel is in the outlist vartree
    Easier, but riskier because OpenFAST can crash

    Inputs: f - file handle
            module - of OpenFAST, e.g. SubDyn, SeaState (these modules use this)
    '''
    all_channels = []
    data = readline_skipBlank(f)

    while data != '' and not data.strip().startswith('END'):
        # Get part before the dash (comment)
        line = data.split('-')[0]
            
        # Replace all delimiters with spaces
        for delim in ['"', "'", ',', ';', '\t']:
            line = line.replace(delim, ' ')
            
        # Split into words and add non-empty ones to the channel list
        line_channels = [word.strip() for word in line.split() if word.strip()]
        if line_channels:
            all_channels.extend(line_channels)
            
        # Read next line, skipping blank lines; readline_skipBlank returns '' at true EOF
        data = readline_skipBlank(f)

    if data == '':
        # NWTC_IO.f90 ReadOutputList loops on ReadVar until a line starting
        # with 'END'; ReadVar->CheckIOS treats IOS<0 (true EOF) as ErrID_Fatal
        # ('Premature EOF...'), which aborts the run. A missing END before EOF is an error,
        # not an accepted end-of-list, so match that here instead of accepting/looping.
        fname = getattr(f, "name", "?")
        raise Exception(f"Premature EOF for file '{fname}' while trying to read the OutList for module '{module}' (no END line).")

    # Store all channels in the outlist
    for channel in all_channels:
        fst_vt['outlist'][module][channel] = True


def read_outlist(fst_vt, f, module):
    '''
    Read the outlist section of the FAST input file, generalized for most modules

    Inputs: f - file handle
            module - of OpenFAST, e.g. ElastoDyn, ServoDyn, AeroDyn, AeroDisk, etc.

    Returns: List of channel names
    '''
    all_channels = []
    data = readline_skipBlank(f)

    while data != '' and not data.strip().startswith('END'):
        # Get part before the dash (comment)
        line = data.split('-')[0]
            
        # Replace all delimiters with spaces
        for delim in ['"', "'", ',', ';', '\t']:
            line = line.replace(delim, ' ')
            
        # Split into words and add non-empty ones to the channel list
        line_channels = [word.strip() for word in line.split() if word.strip()]
        if line_channels:
            all_channels.extend(line_channels)
            
        # Read next line, skipping blank lines; readline_skipBlank returns '' at true EOF
        data = readline_skipBlank(f)

    if data == '':
        # See read_outlist_freeForm above: NWTC_IO.f90 ReadOutputList / CheckIOS treats a
        # missing END before true EOF as a fatal error, not an accepted end-of-list.
        fname = getattr(f, "name", "?")
        raise Exception(f"Premature EOF for file '{fname}' while trying to read the OutList for module '{module}' (no END line).")

    # Store all channels in the outlist
    if all_channels:
        set_outlist(fst_vt, fst_vt['outlist'][module], all_channels)
        
    return all_channels


def get_outlist(fst_vt, vartree_head, channel_list=[]):
    """ Loop through a list of output channel names, recursively find values set to True in the nested outlist dict """

    # recursively search nested dictionaries
    def loop_dict(vartree, outlist_i):
        for var in vartree.keys():
            if type(vartree[var]) is dict:
                loop_dict(vartree[var], outlist_i)
            else:
                if vartree[var]:
                    outlist_i.append(var)
        return outlist_i

    # if specific outlist branches are not specified, get all
    if not channel_list:
        channel_list = vartree_head.keys()

    # loop through top level of dictionary
    outlist = []
    for var in channel_list:
        var = var.replace(' ', '')
        outlist_i = []
        outlist_i = loop_dict(vartree_head[var], outlist_i)
        if outlist_i:
            outlist.append(sorted(outlist_i))

    return outlist
