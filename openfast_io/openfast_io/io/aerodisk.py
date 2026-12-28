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
from openfast_io.FAST_output_reader import load_ascii_output


def read_AeroDisk(fst_vt, *, FAST_directory):
    ''''
    Reading the AeroDisk input file.
    '''

    fastdir = '' if FAST_directory is None else FAST_directory
    aDisk_file = os.path.join(fastdir, fst_vt['Fst']['AeroFile'])
    f = open(aDisk_file)
    f.readline()
    f.readline()
    f.readline()

    # Simulation Control
    fst_vt['AeroDisk']['Echo'] = bool_read(f.readline().split()[0])
    fst_vt['AeroDisk']['DT'] = float_read(f.readline().split()[0])

    # Environmental Conditions
    f.readline()
    fst_vt['AeroDisk']['AirDens'] = float_read(f.readline().split()[0])

    # Actuator Disk Properties
    f.readline()
    fst_vt['AeroDisk']['RotorRad'] = float_read(f.readline().split()[0])
        
    # read InColNames      - Input column headers (string) {may include a combination of "TSR, RtSpd, VRel, Pitch, Skew"} (up to 4 columns) 
    # Read between the quotes
    fst_vt['AeroDisk']['InColNames'] = [x.strip() for x in quoted_read(f.readline().split('InColNames')[0]).split(',')]

    # read InColDims       - Number of unique values in each column (-) (must have same number of columns as InColName) [each >=2]
    fst_vt['AeroDisk']['InColDims'] = [int(x) for x in f.readline().split('InColDims')[0].split(',')]

    # read the contents table of the CSV file referenced next
    # if the next line starts with an @, then it is a file reference
    line = f.readline()
    if line[0] == '@':
        fst_vt['AeroDisk']['actuatorDiskFile'] = os.path.join(fastdir, line[1:].strip())

        # using the load_ascii_output function to read the CSV file, ;)
        data, info = load_ascii_output(fst_vt['AeroDisk']['actuatorDiskFile'], headerLines=3,
                                       descriptionLine=0, attributeLine=1, unitLine=2, delimiter = ',')
        fst_vt['AeroDisk']['actuatorDiskTable'] = {'dsc': info['description'], 
                                                        'attr': info['attribute_names'], 
                                                        'units': info['attribute_units'], 
                                                        'data': data} 
    else:
        raise Exception('Expecting a file reference to the actuator disk CSV file')

    # read the output list
    f.readline()
    f.readline()

    read_outlist(fst_vt, f,'AeroDisk')

    f.close()


def write_AeroDisk(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Writing the aeroDisk input file
    fst_vt['Fst']['AeroFile'] = FAST_namingOut + '_AeroDisk.dat'
    adisk_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['AeroFile'])
    f = open(adisk_file,'w')

    f.write('--- AERO DISK INPUT FILE -------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('--- SIMULATION CONTROL ---------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['AeroDisk']['Echo'], 'Echo', '- Echo input data to "<RootName>.ADsk.ech" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['AeroDisk']['DT'], 'DT', '- Integration time step (s)\n'))   
    f.write('--- ENVIRONMENTAL CONDITIONS ---\n')
    f.write('{:<22f} {:<11} {:}'.format(fst_vt['AeroDisk']['AirDens'], 'AirDens', '- Air density (kg/m^3) (or "default")\n'))
    f.write('--- ACTUATOR DISK PROPERTIES ---\n')
    f.write('{:<22f} {:<11} {:}'.format(fst_vt['AeroDisk']['RotorRad'], 'RotorRad', '- Rotor radius (m) (or "default")\n'))
    f.write('"{:<22}" {:<11} {:}'.format(', '.join(['%s'%i for i in fst_vt['AeroDisk']['InColNames']]), 'InColNames', '- Input column headers (string) {may include a combination of "TSR, RtSpd, VRel, Pitch, Skew"} (up to 4 columns) [choose TSR or RtSpd,VRel; if Skew is absent, Skew is modeled as (COS(Skew))^2]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(['%s'%i for i in fst_vt['AeroDisk']['InColDims']]), 'InColDims', '- Number of unique values in each column (-) (must have same number of columns as InColName) [each >=2]\n'))
    write_AeroDiskProp(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)
    f.write('@{:<22} {:}'.format(fst_vt['AeroDisk']['actuatorDiskFile'], '\n'))
    f.write('--- OUTPUTS --------------------\n')
    f.write('{:<22} {:<11} {:}'.format('OutList', 'OutList', '- The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n'))

    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['AeroDisk'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')

    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
    f.write('---------------------------------------------------------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()


def write_AeroDiskProp(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Writing the aeroDiskProp input file

    fst_vt['AeroDisk']['actuatorDiskFile'] = FAST_namingOut + '_AeroDiskProp.csv'
    adiskprop_file = os.path.join(FAST_runDirectory,fst_vt['AeroDisk']['actuatorDiskFile'])
    f = open(adiskprop_file,'w')

    f.write('{:<22} {:}'.format(fst_vt['AeroDisk']['actuatorDiskTable']['dsc'],'\n'))
    f.write('{:<22} {:}'.format(', '.join(['%s'%i for i in fst_vt['AeroDisk']['actuatorDiskTable']['attr']]), '\n'))
    f.write('{:<22} {:}'.format(', '.join(['%s'%i for i in fst_vt['AeroDisk']['actuatorDiskTable']['units']]), '\n'))
    for idx in range(len(fst_vt['AeroDisk']['actuatorDiskTable']['data'])):
        f.write('{:<22} {:}'.format(', '.join(['%.6f'%i for i in fst_vt['AeroDisk']['actuatorDiskTable']['data'][idx]]), '\n'))
        
    f.flush()
    os.fsync(f)
    f.close()
