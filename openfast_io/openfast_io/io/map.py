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

from openfast_io.parsing import float_read
import os


def read_MAP(fst_vt, map_file):
    # MAP++

    f = open(map_file)
    f.readline()
    f.readline()
    f.readline()

    # Init line dictionary
    line_dict = ['LineType',     'Diam',     'MassDenInAir',    'EA',        'CB',   'CIntDamp',  'Ca',   'Cdn',  'Cdt']
    for ld in line_dict:
        fst_vt['MAP'][ld] = []

    data_line = f.readline().strip().split()
    while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
        fst_vt['MAP']['LineType'].append(      str(data_line[0]))
        fst_vt['MAP']['Diam'].append(          float_read(data_line[1]))
        fst_vt['MAP']['MassDenInAir'].append(  float_read(data_line[2]))
        fst_vt['MAP']['EA'].append(            float_read(data_line[3]))
        fst_vt['MAP']['CB'].append(            float_read(data_line[4]))
        fst_vt['MAP']['CIntDamp'].append(      float_read(data_line[5]))
        fst_vt['MAP']['Ca'].append(            float_read(data_line[6]))
        fst_vt['MAP']['Cdn'].append(           float_read(data_line[7]))
        fst_vt['MAP']['Cdt'].append(           float_read(data_line[8]))
        data_line = f.readline().strip().split()
    #f.readline()
    f.readline()
    f.readline()

    # Init map nodes
    node_types = ['Node','Type','X','Y','Z','M','B','FX','FY','FZ']
    for nt in node_types:
        fst_vt['MAP'][nt] = []

    data_node = f.readline().strip().split()
    while data_node[0] and data_node[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
        fst_vt['MAP']['Node'].append(int(data_node[0]))
        fst_vt['MAP']['Type'].append(str(data_node[1]))
        fst_vt['MAP']['X'].append(float_read(data_node[2]))
        fst_vt['MAP']['Y'].append(float_read(data_node[3]))
        fst_vt['MAP']['Z'].append(float_read(data_node[4]))
        fst_vt['MAP']['M'].append(float_read(data_node[5]))
        fst_vt['MAP']['B'].append(float_read(data_node[6]))
        fst_vt['MAP']['FX'].append(float_read(data_node[7]))
        fst_vt['MAP']['FY'].append(float_read(data_node[8]))
        fst_vt['MAP']['FZ'].append(float_read(data_node[9]))
        data_node = f.readline().strip().split()
    data_node = ''.join(data_node)  # re-join for reading next section uniformly
    # f.readline()
    f.readline()
    f.readline()

    # Init line properties
    line_prop = ['Line',    'LineType',  'UnstrLen',    'NodeAnch',  'NodeFair',  'Flags']
    for lp in line_prop:
        fst_vt['MAP'][lp] = []

    data_line_prop = f.readline().strip().split()
    while data_line_prop[0] and data_line_prop[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
        fst_vt['MAP']['Line']    .append(  int(data_line_prop[0]))
        fst_vt['MAP']['LineType'].append(  str(data_line_prop[1]))
        fst_vt['MAP']['UnstrLen'].append(  float_read(data_line_prop[2]))
        fst_vt['MAP']['NodeAnch'].append(  int(data_line_prop[3]))
        fst_vt['MAP']['NodeFair'].append(  int(data_line_prop[4]))
        fst_vt['MAP']['Flags']   .append(  [str(val) for val in data_line_prop[5:]] )
        data_line_prop = f.readline().strip().split()
    data_line_prop = ''.join(data_line_prop)  # re-join for reading next section uniformly
    # f.readline()
    f.readline()
    f.readline()

    fst_vt['MAP']['Option'] = [] # Solver options
    # need to check for EOF here since we can have any number of solver options
    data_solver = f.readline().strip().split() # Solver options
    while len(data_solver) > 0: # stopping if we hit blank lines
        fst_vt['MAP']['Option'].append([str(val) for val in data_solver])
        data_solver = f.readline().strip().split()
    # fst_vt['MAP']['Option']   = [str(val) for val in f.readline().strip().split()]
    f.close()


def write_MAP(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    # Generate MAP++ input file
    fst_vt['Fst']['MooringFile'] = FAST_namingOut + '_MAP.dat'
    map_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['MooringFile'])
    f = open(map_file, 'w')
        
    f.write('---------------------- LINE DICTIONARY ---------------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['LineType', 'Diam', 'MassDenInAir', 'EA', 'CB', 'CIntDamp', 'Ca', 'Cdn', 'Cdt']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(m)', '(kg/m)', '(N)', '(-)', '(Pa-s)', '(-)', '(-)', '(-)']])+'\n')
    ln =[]
    for i in range(1):
        ln = []
        ln.append('{:^11}'.format(fst_vt['MAP']['LineType'][i]))
        ln.append('{:^11}'.format(fst_vt['MAP']['Diam'][i]))
        ln.append('{:^11}'.format(fst_vt['MAP']['MassDenInAir'][i]))
        ln.append('{:^11}'.format(fst_vt['MAP']['EA'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['CB'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['CIntDamp'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Ca'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Cdn'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Cdt'][i]))
    f.write(" ".join(ln) + '\n')
    f.write('---------------------- NODE PROPERTIES ---------------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['Node', 'Type', 'X', 'Y', 'Z', 'M', 'B', 'FX', 'FY', 'FZ']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(-)', '(m)', '(m)', '(m)', '(kg)', '(m^3)', '(N)', '(N)', '(N)']])+'\n')
    for i, type in enumerate(fst_vt['MAP']['Type']):
        ln = []
        ln.append('{:<11}'.format(fst_vt['MAP']['Node'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Type'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['X'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Y'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['Z'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['M'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['B'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['FX'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['FY'][i]))
        ln.append('{:<11}'.format(fst_vt['MAP']['FZ'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- LINE PROPERTIES ---------------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['Line', 'LineType', 'UnstrLen', 'NodeAnch', 'NodeFair', 'Flags']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(-)', '(m)', '(-)', '(-)', '(-)']])+'\n')
    for i in range(len(fst_vt['MAP']['Line'])):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['MAP']['Line'][i]))
        ln.append('{:^11}'.format(fst_vt['MAP']['LineType'][i]))
        ln.append('{:^11}'.format(fst_vt['MAP']['UnstrLen'][i]))
        ln.append('{:^11d}'.format(fst_vt['MAP']['NodeAnch'][i]))
        ln.append('{:^11d}'.format(fst_vt['MAP']['NodeFair'][i]))
        # ln.append('{:^11}'.format(fst_vt['MAP']['Outputs'][i]))
        ln.append('{:<11}'.format(" ".join(fst_vt['MAP']['Flags'][i])))
        f.write(" ".join(ln) + '\n')
    ln =[]
    f.write('---------------------- SOLVER OPTIONS-----------------------------------------\n')
    f.write('{:<11s}'.format('Option'+'\n'))
    f.write('{:<11s}'.format('(-)')+'\n')
    for i in range(len(fst_vt['MAP']['Option'])):
        ln = []
        ln.append('{:<11}'.format(" ".join(fst_vt['MAP']['Option'][i])))
        f.write("\n".join(ln) + '\n')
    ln = []
    f.write('\n') # adding a blank line after all solver options
    f.flush()
    os.fsync(f)
    f.close()
