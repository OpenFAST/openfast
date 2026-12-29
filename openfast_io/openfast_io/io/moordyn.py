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

from openfast_io.parsing import float_default_out, float_read, int_default_out, int_read, read_array, readline_filterComments
from openfast_io.io.outlist import get_outlist
import os
import re


def read_MoorDyn(fst_vt, moordyn_file):

    f = open(moordyn_file)

    # Init optional headers so they exist for writer, even if not read
    fst_vt['MoorDyn']['Rod_Name'] = []
    fst_vt['MoorDyn']['Body_ID'] = []
    fst_vt['MoorDyn']['Rod_ID'] = []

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
            fst_vt['MoorDyn']['Name'] = []
            fst_vt['MoorDyn']['Diam']     = []
            fst_vt['MoorDyn']['MassDen']  = []
            fst_vt['MoorDyn']['EA']       = []
            fst_vt['MoorDyn']['NonLinearEA']       = []
            fst_vt['MoorDyn']['BA_zeta']  = []
            fst_vt['MoorDyn']['EI']  = []
            fst_vt['MoorDyn']['Cd']      = []
            fst_vt['MoorDyn']['Ca']      = []
            fst_vt['MoorDyn']['CdAx']      = []
            fst_vt['MoorDyn']['CaAx']      = []
            fst_vt['MoorDyn']['Cl']      = []
            fst_vt['MoorDyn']['dF']      = []
            fst_vt['MoorDyn']['cF']      = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same.
                fst_vt['MoorDyn']['Name'].append(str(data_line[0]))
                fst_vt['MoorDyn']['Diam'].append(float(data_line[1]))
                fst_vt['MoorDyn']['MassDen'].append(float(data_line[2]))
                fst_vt['MoorDyn']['EA'].append([float_read(dl) for dl in data_line[3].split('|')])
                fst_vt['MoorDyn']['BA_zeta'].append([float(dl) for dl in data_line[4].split('|')])
                fst_vt['MoorDyn']['EI'].append(float(data_line[5]))
                fst_vt['MoorDyn']['Cd'].append(float(data_line[6]))
                fst_vt['MoorDyn']['Ca'].append(float(data_line[7]))
                fst_vt['MoorDyn']['CdAx'].append(float(data_line[8]))
                fst_vt['MoorDyn']['CaAx'].append(float(data_line[9]))
                if len(data_line) == 10:
                    fst_vt['MoorDyn']['Cl'].append(None)
                    fst_vt['MoorDyn']['dF'].append(None)
                    fst_vt['MoorDyn']['cF'].append(None)
                elif (len(data_line) == 11):
                    fst_vt['MoorDyn']['Cl'].append(float(data_line[10]))
                    fst_vt['MoorDyn']['dF'].append(None)
                    fst_vt['MoorDyn']['cF'].append(None)
                elif (len(data_line) == 13):
                    fst_vt['MoorDyn']['Cl'].append(float(data_line[10]))
                    fst_vt['MoorDyn']['dF'].append(float(data_line[11]))
                    fst_vt['MoorDyn']['cF'].append(float(data_line[12]))

                if type(fst_vt['MoorDyn']['EA'][0]) is str:
                    EA_file = os.path.normpath(os.path.join(os.path.dirname(moordyn_file), fst_vt['MoorDyn']['EA'][0]))
                    fst_vt['MoorDyn']['NonLinearEA'].append(read_NonLinearEA(fst_vt, EA_file))
                else:
                    fst_vt['MoorDyn']['NonLinearEA'].append(None) # Empty to keep track of which non-linear EA files go with what line

                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join

        elif 'rodtypes' in data_line or 'roddictionary' in data_line: 
            data_line = f.readline()
            data_line = f.readline()

            fst_vt['MoorDyn']['Rod_Diam'] = []
            fst_vt['MoorDyn']['Rod_MassDen'] = []
            fst_vt['MoorDyn']['Rod_Cd'] = []
            fst_vt['MoorDyn']['Rod_Ca'] = []
            fst_vt['MoorDyn']['Rod_CdEnd'] = []
            fst_vt['MoorDyn']['Rod_CaEnd'] = []

            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Rod_Name'].append(data_line[0]) 
                fst_vt['MoorDyn']['Rod_Diam'].append(float(data_line[1]))
                fst_vt['MoorDyn']['Rod_MassDen'].append(float(data_line[2]))
                fst_vt['MoorDyn']['Rod_Cd'].append(float(data_line[3]))
                fst_vt['MoorDyn']['Rod_Ca'].append(float(data_line[4]))
                fst_vt['MoorDyn']['Rod_CdEnd'].append(float(data_line[5]))
                fst_vt['MoorDyn']['Rod_CaEnd'].append(float(data_line[6]))
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly        

            
        elif 'bodies' in data_line or 'bodylist' in data_line or 'bodyproperties' in data_line:
                        
            f.readline()
            f.readline()
            fst_vt['MoorDyn']['Body_ID'] = []
            fst_vt['MoorDyn']['Body_Attachment'] = []
            fst_vt['MoorDyn']['X0']    = []
            fst_vt['MoorDyn']['Y0']    = []
            fst_vt['MoorDyn']['Z0']    = []
            fst_vt['MoorDyn']['r0']    = []
            fst_vt['MoorDyn']['p0']    = []
            fst_vt['MoorDyn']['y0']    = []
            fst_vt['MoorDyn']['Body_Mass']    = []
            fst_vt['MoorDyn']['Body_CG']    = []
            fst_vt['MoorDyn']['Body_I']  = []
            fst_vt['MoorDyn']['Body_Volume']   = []
            fst_vt['MoorDyn']['Body_CdA']   = []
            fst_vt['MoorDyn']['Body_Ca']   = []

            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Body_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['Body_Attachment'].append(data_line[1])
                fst_vt['MoorDyn']['X0'].append(float(data_line[2]))
                fst_vt['MoorDyn']['Y0'].append(float(data_line[3]))
                fst_vt['MoorDyn']['Z0'].append(float(data_line[4]))
                fst_vt['MoorDyn']['r0'].append(float(data_line[5]))
                fst_vt['MoorDyn']['p0'].append(float(data_line[6]))
                fst_vt['MoorDyn']['y0'].append(float(data_line[7]))
                fst_vt['MoorDyn']['Body_Mass'].append(float(data_line[8]))
                fst_vt['MoorDyn']['Body_CG'].append([float(dl) for dl in data_line[9].split('|')])
                fst_vt['MoorDyn']['Body_I'].append([float(dl) for dl in data_line[10].split('|')])
                fst_vt['MoorDyn']['Body_Volume'].append(float(data_line[11]))
                fst_vt['MoorDyn']['Body_CdA'].append([float(dl) for dl in data_line[12].split('|')])
                fst_vt['MoorDyn']['Body_Ca'].append([float(dl) for dl in data_line[13].split('|')])
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly        


        elif 'rods' in data_line or 'rodlist' in data_line or 'rodproperties' in data_line: 
            f.readline()
            f.readline()
            fst_vt['MoorDyn']['Rod_ID'] = []
            fst_vt['MoorDyn']['Rod_Type'] = []
            fst_vt['MoorDyn']['Rod_Attachment'] = []
            fst_vt['MoorDyn']['Xa']    = []
            fst_vt['MoorDyn']['Ya']    = []
            fst_vt['MoorDyn']['Za']    = []
            fst_vt['MoorDyn']['Xb']    = []
            fst_vt['MoorDyn']['Yb']    = []
            fst_vt['MoorDyn']['Zb']    = []
            fst_vt['MoorDyn']['Rod_NumSegs']    = []
            fst_vt['MoorDyn']['RodOutputs']    = []

            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Rod_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['Rod_Type'].append(data_line[1])
                fst_vt['MoorDyn']['Rod_Attachment'].append(data_line[2])
                fst_vt['MoorDyn']['Xa'].append(float(data_line[3]))
                fst_vt['MoorDyn']['Ya'].append(float(data_line[4]))
                fst_vt['MoorDyn']['Za'].append(float(data_line[5]))
                fst_vt['MoorDyn']['Xb'].append(float(data_line[6]))
                fst_vt['MoorDyn']['Yb'].append(float(data_line[7]))
                fst_vt['MoorDyn']['Zb'].append(float(data_line[8]))
                fst_vt['MoorDyn']['Rod_NumSegs'].append(int(data_line[9]))
                fst_vt['MoorDyn']['RodOutputs'].append(data_line[10])
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly     

        elif 'points' in data_line or 'connectionproperties' in data_line or \
            'nodeproperties' in data_line or 'pointproperties' in data_line or \
                'pointlist' in data_line:

            f.readline()
            f.readline()
            fst_vt['MoorDyn']['Point_ID'] = []
            fst_vt['MoorDyn']['Attachment'] = []
            fst_vt['MoorDyn']['X']    = []
            fst_vt['MoorDyn']['Y']    = []
            fst_vt['MoorDyn']['Z']    = []
            fst_vt['MoorDyn']['M']    = []
            fst_vt['MoorDyn']['V']    = []
            fst_vt['MoorDyn']['CdA']  = []
            fst_vt['MoorDyn']['CA']   = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Point_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['Attachment'].append(str(data_line[1]))
                fst_vt['MoorDyn']['X'].append(float(data_line[2]))
                fst_vt['MoorDyn']['Y'].append(float(data_line[3]))
                fst_vt['MoorDyn']['Z'].append(float(data_line[4]))
                fst_vt['MoorDyn']['M'].append(float(data_line[5]))
                fst_vt['MoorDyn']['V'].append(float(data_line[6]))
                fst_vt['MoorDyn']['CdA'].append(float(data_line[7]))
                fst_vt['MoorDyn']['CA'].append(float(data_line[8]))
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly     

        elif 'lines' in data_line or 'lineproperties' in data_line or 'linelist' in data_line: 
            f.readline()
            f.readline()

            # Lines
            fst_vt['MoorDyn']['Line_ID']     = []
            fst_vt['MoorDyn']['LineType']    = []
            fst_vt['MoorDyn']['AttachA']     = []
            fst_vt['MoorDyn']['AttachB']     = []
            fst_vt['MoorDyn']['UnstrLen']    = []
            fst_vt['MoorDyn']['NumSegs']     = []
            fst_vt['MoorDyn']['Outputs']     = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Line_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['LineType'].append(str(data_line[1]))
                fst_vt['MoorDyn']['AttachA'].append(str(data_line[2]))
                fst_vt['MoorDyn']['AttachB'].append(str(data_line[3]))
                fst_vt['MoorDyn']['UnstrLen'].append(float(data_line[4]))
                fst_vt['MoorDyn']['NumSegs'].append(int(data_line[5]))
                fst_vt['MoorDyn']['Outputs'].append(str(data_line[6]))
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly

        elif '---' in data_line and 'slipsupport' in data_line: 
            f.readline()
            f.readline()

            # Lines
            fst_vt['MoorDyn']['SlipSupport_ID']        = []
            fst_vt['MoorDyn']['SlipSupport_Point']     = []
            fst_vt['MoorDyn']['SlipSupport_Line']      = []
            fst_vt['MoorDyn']['SlipSupport_Width']     = []
            fst_vt['MoorDyn']['SlipSupport_K']         = []
            fst_vt['MoorDyn']['SlipSupport_Zeta']      = []
            fst_vt['MoorDyn']['SlipSupport_MuS']       = []
            fst_vt['MoorDyn']['SlipSupport_MuK']       = []
            fst_vt['MoorDyn']['SlipSupport_VTol']      = []
            fst_vt['MoorDyn']['SlipSupport_VS']        = []
            fst_vt['MoorDyn']['SlipSupport_StickDisp'] = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['SlipSupport_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['SlipSupport_Point'].append(int(data_line[1]))
                fst_vt['MoorDyn']['SlipSupport_Line'].append(int(data_line[2]))
                fst_vt['MoorDyn']['SlipSupport_Width'].append(float(data_line[3]))
                fst_vt['MoorDyn']['SlipSupport_K'].append(float(data_line[4]))
                fst_vt['MoorDyn']['SlipSupport_Zeta'].append(float(data_line[5]))
                fst_vt['MoorDyn']['SlipSupport_MuS'].append(float(data_line[6]))
                fst_vt['MoorDyn']['SlipSupport_MuK'].append(float(data_line[7]))
                fst_vt['MoorDyn']['SlipSupport_VTol'].append(float(data_line[8]))
                fst_vt['MoorDyn']['SlipSupport_VS'].append(float(data_line[9]))
                fst_vt['MoorDyn']['SlipSupport_StickDisp'].append(float(data_line[10]))
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly

        elif 'failure' in data_line.lower(): 
            f.readline()
            f.readline()

            fst_vt['MoorDyn']['Failure_ID'] = []
            fst_vt['MoorDyn']['Failure_Point'] = []
            fst_vt['MoorDyn']['Failure_Line(s)'] = []
            fst_vt['MoorDyn']['FailTime'] = []
            fst_vt['MoorDyn']['FailTen'] = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['Failure_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['Failure_Point'].append(data_line[1])
                fst_vt['MoorDyn']['Failure_Line(s)'].append([int(dl) for dl in data_line[2].split(',')])
                fst_vt['MoorDyn']['FailTime'].append(float(data_line[3]))
                fst_vt['MoorDyn']['FailTen'].append(float(data_line[4]))
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly 

        elif 'control' in data_line.lower():
            f.readline()
            f.readline()
        
            # read optional control inputs, there are other optional MoorDyn sections/inputs
            fst_vt['MoorDyn']['ChannelID'] = []
            fst_vt['MoorDyn']['Lines_Control'] = []

            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['ChannelID'].append(int(data_line[0]))
                # Line(s) is a list of mooring lines, spaces are allowed between commas
                control_lines = []
                for lines in data_line[1:]:
                    for line in lines.split(','):
                        control_lines.append(line.strip(','))

                # Spaces show up in control_lines as '', remove them all
                while '' in control_lines:
                    control_lines.remove('')

                fst_vt['MoorDyn']['Lines_Control'].append(control_lines)
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly     

        elif 'external' in data_line.lower(): 
            f.readline()
            f.readline()

            fst_vt['MoorDyn']['External_ID'] = []
            fst_vt['MoorDyn']['Object'] = []
            fst_vt['MoorDyn']['Fext'] = []
            fst_vt['MoorDyn']['Blin'] = []
            fst_vt['MoorDyn']['Bquad'] = []
            fst_vt['MoorDyn']['CSys'] = []
            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
                fst_vt['MoorDyn']['External_ID'].append(int(data_line[0]))
                fst_vt['MoorDyn']['Object'].append(data_line[1])
                fst_vt['MoorDyn']['Fext'].append([float(dl) for dl in data_line[2].split('|')])
                fst_vt['MoorDyn']['Blin'].append([float(dl) for dl in data_line[3].split('|')])
                fst_vt['MoorDyn']['Bquad'].append([float(dl) for dl in data_line[4].split('|')])
                fst_vt['MoorDyn']['CSys'].append(data_line[5])
                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly     

        elif 'options' in data_line:

            # MoorDyn lets options be written in any order
            # Solver options
            fst_vt['MoorDyn']['option_values'] = [] 
            fst_vt['MoorDyn']['option_names'] = []  # keep list of MoorDyn options
            fst_vt['MoorDyn']['option_descriptions'] = []  

            data_line = readline_filterComments(f).split()
            while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same

                option_value = data_line[0].upper() # MD is case insensitive
                option_name = data_line[1].upper() # MD is case insensitive
                if len(data_line) > 2:
                    option_description = ' '.join(data_line[2:])
                else:
                    option_description = '-'

                if option_name.upper() == 'WATERKIN':
                    fst_vt['MoorDyn']['WaterKin'] = option_value.strip('"')
                    WaterKin_file = os.path.normpath(os.path.join(os.path.dirname(moordyn_file), fst_vt['MoorDyn']['WaterKin']))
                    if fst_vt['MoorDyn']['WaterKin'].upper() not in ['0','UNUSED','SEASTATE']:
                        read_WaterKin(fst_vt, WaterKin_file)

                fst_vt['MoorDyn']['option_values'].append(float_read(option_value.strip('"'))) # some options values can be strings or floats
                fst_vt['MoorDyn']['option_names'].append(option_name)
                fst_vt['MoorDyn']['option_descriptions'].append(option_description)

                data_line = readline_filterComments(f).split()
            data_line = ''.join(data_line)  # re-join for reading next section uniformly   

        elif 'outputs' in data_line:

            data_line = readline_filterComments(f)

            while (data_line[0] and data_line[:3] != '---') and not ('END' in data_line): # OpenFAST searches for --- and END, so we'll do the same

                if '"' in data_line:
                    pattern = r'"?(.*?)"?'    # grab only the text between quotes
                    data_line = re.findall(pattern, data_line)[0]

                channels = data_line.split(',')  # split on commas
                channels = [c.strip() for c in channels]  # strip whitespace
                for c in channels:
                    fst_vt['outlist']['MoorDyn'][c] = True
                data_line = readline_filterComments(f)

            f.close()
            break

        else: # we must be in the header section, unlimited lines of text allowed here so skip until we hit the first line w/ keywords 'Line Types' or 'Line Dictionary'
            data_line = f.readline()


def write_MoorDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    fst_vt['Fst']['MooringFile'] = FAST_namingOut + '_MoorDyn.dat'
    moordyn_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['MooringFile'])
    f = open(moordyn_file, 'w')

    f.write('--------------------- MoorDyn Input File ------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('Comments from seed file have been dropped. Output Channels are not yet fully supported\n')
    f.write('NOTE: MoorDyn does not use ECHO, instead use WriteLog of 0, 1, 2, or 3 in the options list \n')
    f.write('----------------------- LINE TYPES ------------------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['Name', 'Diam', 'MassDen', 'EA', 'BA/-zeta', 'EI', 'Cd', 'Ca', 'CdAx', 'CaAx', 'Cl (optional)', 'dF (optional)', 'cF (optional)']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(m)', '(kg/m)', '(N)', '(N-s/-)', '(N-m^2)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)']])+'\n')
    for i in range(len(fst_vt['MoorDyn']['Name'])):
        ln = []
        ln.append('{:<11}'.format(fst_vt['MoorDyn']['Name'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Diam'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['MassDen'][i]))
        ln.append('|'.join([float_default_out(a, trim=True) for a in fst_vt['MoorDyn']['EA'][i]]))
        ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['BA_zeta'][i]]))
        ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['EI'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Cd'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Ca'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['CdAx'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['CaAx'][i]))
        if fst_vt['MoorDyn']['Cl'][i] != None: 
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Cl'][i]))
        if fst_vt['MoorDyn']['dF'][i] != None: 
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['dF'][i]))
        if fst_vt['MoorDyn']['cF'][i] != None: 
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['cF'][i]))
        f.write(" ".join(ln) + '\n')

        if fst_vt['MoorDyn']['NonLinearEA'][i] != None:
            write_NonLinearEA(fst_vt, fst_vt['MoorDyn']['EA'][i][0], fst_vt['MoorDyn']['Name'][i], fst_vt['MoorDyn']['NonLinearEA'][i])

    if 'Rod_Name' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['Rod_Name']:
        f.write('----------------------- ROD TYPES ------------------------------------------\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['TypeName', 'Diam', 'Mass/m', 'Cd', 'Ca', 'CdEnd', 'CaEnd']])+'\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['(name)', '(m)', '(kg/m)', '(-)', '(-)', '(-)', '(-)']])+'\n')
        for i in range(len(fst_vt['MoorDyn']['Rod_Name'])):
            ln = []
            ln.append('{:<11}'.format(fst_vt['MoorDyn']['Rod_Name'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_Diam'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_MassDen'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_Cd'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_Ca'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_CdEnd'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Rod_CaEnd'][i]))
            f.write(" ".join(ln) + '\n')


    if 'Body_ID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['Body_ID']:
        f.write('----------------------- BODIES ------------------------------------------\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['ID', 'Attachement', 'X0', 'Y0', 'Z0', 'r0',  'p0','y0','Mass','CG*','I*','Volume','CdA*','Ca*']])+'\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['(#)', '(word)', '(m)', '(m)', '(m)', '(deg)',  '(deg)','(deg)','(kg)','(m)','(kg-m^2)','(m^3)','m^2','(kg/m^3)']])+'\n')
        for i in range(len(fst_vt['MoorDyn']['Body_ID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['Body_ID'][i]))
            ln.append('{:^11}'.format(fst_vt['MoorDyn']['Body_Attachment'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['X0'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Y0'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Z0'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['r0'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['p0'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['y0'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['Body_Mass'][i]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Body_CG'][i]]))
            ln.append('|'.join(['{:^.4e}'.format(a) for a in fst_vt['MoorDyn']['Body_I'][i]]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['Body_Volume'][i]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Body_CdA'][i]]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Body_Ca'][i]]))
            f.write(" ".join(ln) + '\n')

    if 'Rod_ID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['Rod_ID']:
        f.write('----------------------- RODS ------------------------------------------\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['ID', 'RodType', 'Attachment', 'Xa', 'Ya', 'Za', 'Xb','Yb','Zb','NumSegs','RodOutputs']])+'\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['(#)', '(name)', '(word/ID)', '(m)', '(m)', '(m)', '(m)','(m)','(m)','(-)','(-)']])+'\n')
        for i in range(len(fst_vt['MoorDyn']['Rod_ID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['Rod_ID'][i]))
            ln.append('{:^11}'.format(fst_vt['MoorDyn']['Rod_Type'][i]))
            ln.append('{:^11}'.format(fst_vt['MoorDyn']['Rod_Attachment'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Xa'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Ya'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Za'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Xb'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Yb'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Zb'][i]))
            ln.append('{:^11d}'.format(fst_vt['MoorDyn']['Rod_NumSegs'][i]))
            ln.append('{:^11}'.format(fst_vt['MoorDyn']['RodOutputs'][i]))
            f.write(" ".join(ln) + '\n')
        

    f.write('---------------------- POINTS --------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['ID', 'Attachment', 'X', 'Y', 'Z', 'M', 'V', 'CdA', 'CA']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(-)', '(m)', '(m)', '(m)', '(kg)', '(m^3)', '(m^2)', '(-)']])+'\n')
    for i in range(len(fst_vt['MoorDyn']['Point_ID'])):
        ln = []
        ln.append('{:<7d}'.format(fst_vt['MoorDyn']['Point_ID'][i]))
        ln.append('{:^11}'.format(fst_vt['MoorDyn']['Attachment'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['X'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Y'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['Z'][i]))
        ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['M'][i]))
        ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['V'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['CdA'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['CA'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- LINES --------------------------------------\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['Line', 'LineType', 'AttachA', 'AttachB', 'UnstrLen', 'NumSegs',  'Outputs']])+'\n')
    f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(-)', '(-)', '(-)', '(m)', '(-)',  '(-)']])+'\n')
    for i in range(len(fst_vt['MoorDyn']['Line_ID'])):
        ln = []
        ln.append('{:<7d}'.format(fst_vt['MoorDyn']['Line_ID'][i]))
        ln.append('{:^11}'.format(fst_vt['MoorDyn']['LineType'][i]))
        ln.append('{:^11}'.format(fst_vt['MoorDyn']['AttachA'][i]))
        ln.append('{:^11}'.format(fst_vt['MoorDyn']['AttachB'][i]))
        ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['UnstrLen'][i]))
        ln.append('{:^11d}'.format(fst_vt['MoorDyn']['NumSegs'][i]))
        ln.append('{:^11}'.format(fst_vt['MoorDyn']['Outputs'][i]))
        f.write(" ".join(ln) + '\n')

    if 'SlipSupport_ID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['SlipSupport_ID']: # there are slip support inputs
        f.write('---------------------- SLIP SUPPORTS ----------------------\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['ID', 'Point', 'Line', 'Width', 'K', 'Zeta', 'MuS', 'MuK', 'VTol', 'VS', 'StickDisp']])+'\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['(-)', '(-)', '(-)', '(h)', '(N/m)', '(-)',  '(-)', '(-)', '(m/s)', '(m/s)', '(m)']])+'\n')
        for i in range(len(fst_vt['MoorDyn']['SlipSupport_ID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['SlipSupport_ID'][i]))
            ln.append('{:^11d}'.format(fst_vt['MoorDyn']['SlipSupport_Point'][i]))
            ln.append('{:^11d}'.format(fst_vt['MoorDyn']['SlipSupport_Line'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['SlipSupport_Width'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['SlipSupport_K'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['SlipSupport_Zeta'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['SlipSupport_MuS'][i]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['SlipSupport_MuK'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['SlipSupport_VTol'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['SlipSupport_VS'][i]))
            ln.append('{:^11.4e}'.format(fst_vt['MoorDyn']['SlipSupport_StickDisp'][i]))
            f.write(" ".join(ln) + '\n')

    if 'Failure_ID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['Failure_ID']: # there are failure inputs
        f.write('---------------------- FAILURE ----------------------\n')
        f.write('FailureID  Point    Line(s)   FailTime   FailTen\n')
        f.write('()           ()       (,)      (s or 0)   (N or 0)\n')
        for i_line in range(len(fst_vt['MoorDyn']['Failure_ID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['Failure_ID'][i_line]))
            ln.append('{:^11s}'.format(fst_vt['MoorDyn']['Failure_Point'][i_line]))
            ln.append('{:^11s}'.format(','.join(['{:^d}'.format(a) for a in fst_vt['MoorDyn']['Failure_Line(s)'][i_line]])))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['FailTime'][i_line]))
            ln.append('{:^11.4f}'.format(fst_vt['MoorDyn']['FailTen'][i_line]))
            f.write(" ".join(ln) + '\n')

    if 'ChannelID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['ChannelID']: # There are control inputs
        f.write('---------------------- CONTROL ---------------------------------------\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['ChannelID', 'Line(s)']])+'\n')
        f.write(" ".join(['{:<11s}'.format(i) for i in ['()', '(,)']])+'\n')
        for i_line in range(len(fst_vt['MoorDyn']['ChannelID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['ChannelID'][i_line]))
            ln.append(','.join(fst_vt['MoorDyn']['Lines_Control'][i_line]))
            f.write(" ".join(ln) + '\n')

    if 'External_ID' in fst_vt['MoorDyn'] and fst_vt['MoorDyn']['External_ID']: # there are external load outputs
        f.write('---------------------- EXTERNAL LOADS --------------------------------\n')
        f.write('ID    Object          Fext             Blin          Bquad         CSys\n')
        f.write('(#)   (name)           (N)            (Ns/m)       (Ns^2/m^2)      (-)\n')
        for i_line in range(len(fst_vt['MoorDyn']['External_ID'])):
            ln = []
            ln.append('{:<7d}'.format(fst_vt['MoorDyn']['External_ID'][i_line]))
            ln.append('{:^11s}'.format(fst_vt['MoorDyn']['Object'][i_line]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Fext'][i_line]]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Blin'][i_line]]))
            ln.append('|'.join(['{:^.4f}'.format(a) for a in fst_vt['MoorDyn']['Bquad'][i_line]]))
            ln.append('{:^11s}'.format(fst_vt['MoorDyn']['CSys'][i_line]))
            f.write(" ".join(ln) + '\n')

    f.write('---------------------- SOLVER OPTIONS ---------------------------------------\n') 
    for i in range(len(fst_vt['MoorDyn']['option_values'])):

        if fst_vt['MoorDyn']['option_names'][i].upper() == 'WATERKIN' and fst_vt['WaterKin']:
            # WATERKIN needs to be a string, and should have already been read in and part of fst_vt                
            fst_vt['MoorDyn']['WaterKin_file'] = FAST_namingOut + '_WaterKin.dat'
            f.write('{:<22} {:<11} {:}'.format('"'+fst_vt['MoorDyn']['WaterKin_file']+'"', fst_vt['MoorDyn']['option_names'][i], fst_vt['MoorDyn']['option_descriptions'][i]+'\n'))
        elif fst_vt['MoorDyn']['option_names'][i].upper() in ['INERTIALF','WATERKIN']:
            # These options need to be an integer
            f.write('{:<22} {:<11} {:}'.format(int_default_out(fst_vt['MoorDyn']['option_values'][i]), fst_vt['MoorDyn']['option_names'][i], fst_vt['MoorDyn']['option_descriptions'][i]+'\n'))
        else: # if not handle normally
            f.write('{:<22} {:<11} {:}'.format(float_default_out(fst_vt['MoorDyn']['option_values'][i]), fst_vt['MoorDyn']['option_names'][i], fst_vt['MoorDyn']['option_descriptions'][i]+'\n'))

    f.write('------------------------ OUTPUTS --------------------------------------------\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['MoorDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write(channel_list[i] + '\n')
    f.write('------------------------- END --------------------------------------\n')

    f.flush()
    os.fsync(f)
    f.close()


def read_WaterKin(fst_vt, WaterKin_file):

    fst_vt['WaterKin']['z-depth'] = []
    fst_vt['WaterKin']['x-current'] = []
    fst_vt['WaterKin']['y-current'] = []

    f = open(WaterKin_file)
    f.readline()
    f.readline()
    f.readline()

    fst_vt['WaterKin']['WaveKinMod']  = int_read(f.readline().split()[0])
    fst_vt['WaterKin']['WaveKinFile']  = f.readline().split()[0]  # Will want to update this somehow with wave elevation
    fst_vt['WaterKin']['dtWave']  = float_read(f.readline().split()[0])
    fst_vt['WaterKin']['WaveDir']  = float_read(f.readline().split()[0])
    fst_vt['WaterKin']['X_Type']  = int_read(f.readline().split()[0])
    fst_vt['WaterKin']['X_Grid']  = read_array(f,None,split_val='-',array_type=float)
    # re.split(',| ',f.readline().strip())
    fst_vt['WaterKin']['Y_Type']  = int_read(f.readline().split()[0])
    fst_vt['WaterKin']['Y_Grid']  = read_array(f,None,split_val='-',array_type=float)
    fst_vt['WaterKin']['Z_Type']  = int_read(f.readline().split()[0])
    fst_vt['WaterKin']['Z_Grid']  = read_array(f,None,split_val='-',array_type=float)
    f.readline()
    fst_vt['WaterKin']['CurrentMod']  = int_read(f.readline().split()[0])
    # depending on CurrentMod, the rest of the WaterKin input file changes
    if fst_vt['WaterKin']['CurrentMod'] == 2: # user provided depths 
        fst_vt['WaterKin']['current_Z_Type'] = int_read(f.readline().split()[0])
        fst_vt['WaterKin']['current_Z_Grid']  = read_array(f,None,split_val='-',array_type=float)
    elif fst_vt['WaterKin']['CurrentMod'] == 1: # user provided depths and current speeds
        f.readline()
        f.readline()
        data_line = readline_filterComments(f).split()
        while data_line[0] and data_line[0][:3] != '---': # OpenFAST searches for ---, so we'll do the same
            fst_vt['WaterKin']['z-depth'].append(float(data_line[0]))     
            fst_vt['WaterKin']['x-current'].append(float(data_line[1]))      
            fst_vt['WaterKin']['y-current'].append(float(data_line[2]))
            data_line = readline_filterComments(f).split() 
    f.close()


def write_WaterKin(fst_vt, WaterKin_file):
    f = open(WaterKin_file, 'w')

    f.write('MoorDyn v2 Waves and Currents input file set up\n')
    f.write('This file was written by FAST_writer.py, comments from seed file have been dropped.\n')
    f.write('--------------------------- WAVES -------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['WaterKin']['WaveKinMod'], 'WaveKinMod', '- flag for waves (0 no waves; 1 compute waves using provided elevation timeseries; 2 use wave elevation data from seastate)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['WaterKin']['WaveKinFile'], 'WaveKinFile', '- file containing wave elevation time series at 0,0,0. This is ignored if WaveKinMod is not 1\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['WaterKin']['dtWave'], 'dtWave', '- time step to use in setting up wave kinematics grid (s). This is ignored if WaveKinMod is not 1\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['WaterKin']['WaveDir'], 'WaveDir', '- wave heading (deg). This is ignored if WaveKinMod is not 1\n'))
    f.write('{:<22} {:}'.format(fst_vt['WaterKin']['X_Type'], '- X wave input type (0: not used; 1: list values in ascending order; 2: uniform specified by -xlim, xlim, num)\n'))
    f.write('{:<22} {:}'.format(', '.join(['{:.3f}'.format(i) for i in fst_vt['WaterKin']['X_Grid']]), '- X wave grid point data separated by commas\n'))
    f.write('{:<22} {:}'.format(fst_vt['WaterKin']['Y_Type'], '- Y wave input type (0: not used; 1: list values in ascending order; 2: uniform specified by -Ylim, Ylim, num)\n'))
    f.write('{:<22} {:}'.format(', '.join(['{:.3f}'.format(i) for i in fst_vt['WaterKin']['Y_Grid']]), '- Y wave grid point data separated by commas\n'))
    f.write('{:<22} {:}'.format(fst_vt['WaterKin']['Z_Type'], '- Z wave input type (0: not used; 1: list values in ascending order; 2: uniform specified by -Zlim, Zlim, num)\n'))
    f.write('{:<22} {:}'.format(', '.join(['{:.3f}'.format(i) for i in fst_vt['WaterKin']['Z_Grid']]), '- Z wave grid point data separated by commas\n'))
    f.write('--------------------------- CURRENT -------------------------------------\n')
    f.write('{:}                    CurrentMod  - flag for currents (0 no current; 1 use depth and current described below; 2 use current speed data from SeaState and depth spacing defined below) \n'.format(fst_vt['WaterKin']['CurrentMod']))
    # depending on CurrentMod, the rest of the WaterKin input file changes
    if fst_vt['WaterKin']['CurrentMod'] == 2: # user provided depths 
        f.write('{:<22} {:}'.format(fst_vt['WaterKin']['current_Z_Type'], '- Z current input type (0: not used; 1: list values in ascending order; 2: uniform specified by -Zlim, Zlim, num). This is ignored unless CurrentMod = 2\n'))
        f.write('{:<22} {:}'.format(', '.join(['{:.3f}'.format(i) for i in fst_vt['WaterKin']['current_Z_Grid']]), '- Z current grid point data separated by commas. This is ignored unless CurrentMod = 2\n'))
    elif fst_vt['WaterKin']['CurrentMod'] == 1: # user provided depths and current speeds
        f.write('z-depth     x-current      y-current  - This table is ignored unless CurrentMod = 1\n')
        f.write('(m)           (m/s)         (m/s)\n')
        if fst_vt['WaterKin']['z-depth']:
            for i in range(len(fst_vt['WaterKin']['z-depth'])):
                f.write('{:.3f} {:.3f} {:.3f}\n'.format(fst_vt['WaterKin']['z-depth'][i], fst_vt['WaterKin']['x-current'][i], fst_vt['WaterKin']['y-current'][i]))
    f.write('--------------------- need this line ------------------\n')

    f.flush()
    os.fsync(f)
    f.close()


def read_NonLinearEA(fst_vt, Stiffness_file):
        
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


def write_NonLinearEA(fst_vt, Stiffness_file, Linetype, NonLinearEA):
    f = open(Stiffness_file, 'w')

    f.write('---{:}---\n'.format(Linetype))
    f.write('Strain    Tension\n')
    f.write('(-)       (N)\n')
    for i in range(len(NonLinearEA["Strain"])):
        f.write('{:.3f} {:.3f}'.format(NonLinearEA["Strain"][i], NonLinearEA["Tension"][i]))

    f.flush()
    os.fsync(f)
    f.close()
