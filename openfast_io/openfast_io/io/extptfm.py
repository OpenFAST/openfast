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

from openfast_io.parsing import bool_read, float_read, int_read, quoted_read, read_array, readline_skipBlank
from openfast_io.io.outlist import get_outlist, set_outlist
import os
import numpy as np


def read_ExtPtfm(fst_vt, ep_file):
    # ExtPtfm file based on documentation here: https://openfast.readthedocs.io/en/main/source/user/extptfm/input_files.html

    f = open(ep_file)
    f.readline()
    f.readline()
    f.readline()

    # Simulation Control
    fst_vt['ExtPtfm']['Echo'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['DT'] = float_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['IntMethod'] = int_read(f.readline().split()[0])
    f.readline()

    # Reduction inputs
    fst_vt['ExtPtfm']['RBMod'] = int_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['Red_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
    fst_vt['ExtPtfm']['NActiveDOFList'] = int_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['ActiveDOFList'] = read_array(f,None,split_val='ActiveDOFList',array_type=int)
    fst_vt['ExtPtfm']['NInitPosList'] = int_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['InitPosList'] = read_array(f,None,split_val='InitPosList',array_type=float)
    fst_vt['ExtPtfm']['NInitVelList'] = int_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['InitVelList'] = read_array(f,None,split_val='InitVelList',array_type=float)
    f.readline()

    # Connection inputs
    fst_vt['ExtPtfm']['HasConnections'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['Conn_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
    f.readline()

    # User forcing inputs
    fst_vt['ExtPtfm']['HasUserForcing'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['Force_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
    fst_vt['ExtPtfm']['HasConnForcing'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['FConn_FileName'] = os.path.join(os.path.dirname(ep_file), quoted_read(f.readline().split()[0]))
    f.readline()

    # Output
    fst_vt['ExtPtfm']['SumPrint'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['OutFile'] = int_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['TabDelim'] = bool_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['OutFmt'] = quoted_read(f.readline().split()[0])
    fst_vt['ExtPtfm']['TStart'] = float_read(f.readline().split()[0])

    # Loop through output channel lines
    f.readline()
    data = readline_skipBlank(f)

    # readline_skipBlank skips blank lines before the END statement and returns '' at true EOF
    while data != '' and data.split()[0] != 'END':
        if data.find('"')>=0:
            channels = data.split('"')
            channel_list = channels[1].split(',')
        else:
            row_string = data.split(',')
            if len(row_string)==1:
                channel_list = row_string[0].split('\n')[0]
            else:
                channel_list = row_string
        set_outlist(fst_vt, fst_vt['outlist']['ExtPtfm'], channel_list) # TODO: Need to figure this out as we dont have a full outlist for now, similar to MoorDyn
        data = readline_skipBlank(f)

    if data == '':
        # NWTC_IO.f90 ReadOutputList / CheckIOS: a missing END before
        # true EOF is a fatal "Premature EOF" error in the Fortran reader, not an accepted end-of-list.
        fname = getattr(f, "name", "?")
        raise Exception(f"Premature EOF for file '{fname}' while trying to read the ExtPtfm OutList (no END line).")

    fst_vt['ExtPtfm']['FlexASCII'] = {}
    read_Superelement(fst_vt, fst_vt['ExtPtfm']['Red_FileName'])

    if fst_vt['ExtPtfm']['HasConnections']:
        fst_vt['ExtPtfm']['Connections'] = {}
        read_Connections(fst_vt, fst_vt['ExtPtfm']['Conn_FileName'], fst_vt['ExtPtfm']['FlexASCII']['nDOF'])

    if fst_vt['ExtPtfm']['HasUserForcing']:
        fst_vt['ExtPtfm']['UserForcing'] = {}
        read_UserForcing(fst_vt, fst_vt['ExtPtfm']['Force_FileName'], fst_vt['ExtPtfm']['FlexASCII']['nDOF'])

    if fst_vt['ExtPtfm']['HasConnForcing']:
        fst_vt['ExtPtfm']['ConnForcing'] = {}
        read_ConnForcing(fst_vt, fst_vt['ExtPtfm']['FConn_FileName'], fst_vt['ExtPtfm']['Connections']['nConn'])

    f.close()


def write_ExtPtfm(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Generate ExtPtfm input files

    write_Superelement(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)

    if fst_vt['ExtPtfm']['HasConnections']:
        write_Connections(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)

    if fst_vt['ExtPtfm']['HasUserForcing']:
        write_UserForcing(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)

    if fst_vt['ExtPtfm']['HasConnForcing']:
        write_ConnForcing(fst_vt, FAST_runDirectory=FAST_runDirectory, FAST_namingOut=FAST_namingOut)

    fst_vt['Fst']['SubFile'] = FAST_namingOut + '_ExtPtfm.dat'
    ep_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['SubFile'])
    f = open(ep_file, 'w')

    f.write('---------------------- EXTPTFM INPUT FILE --------------------------------------\n')
    f.write('Comment describing the model\n')
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['Echo'], 'Echo', '- Echo input data to <RootName>.ech (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['DT'], 'DT', '- Communication interval for controllers (s) (or "default")\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['IntMethod'], 'IntMethod', '- Integration Method {1:RK4; 2:AB4, 3:ABM4} (switch)\n'))
    f.write('---------------------- REDUCTION INPUTS ----------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['RBMod'], 'RBMod', '- Method for handling rigid-body motion (switch) {0: No special handling for rigid-body motion; 1: Transform to rigid-body frame of reference; 2: Transform to rigid-body frame of reference and add fictitious forces and exact self-weight}\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['Red_FileName'], 'Red_FileName', '- Path of the file containing Guyan/Craig-Bampton inputs (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['NActiveDOFList'], 'NActiveDOFList', '- Number of active CB mode listed in ActiveDOFList, use -1 for all modes (integer)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['ExtPtfm']['ActiveDOFList']]), 'ActiveDOFList', '- List of CB modes index that are active, [unused if NActiveDOFList<=0]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['NInitPosList'], 'NInitPosList', '- Number of initial positions listed in InitPosList, using 0 implies all DOF initialized to 0  (integer)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['ExtPtfm']['InitPosList']]), 'InitPosList', '- List of initial positions for the CB modes  [unused if NInitPosList<=0 or EquilStart=True]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['NInitVelList'], 'NInitVelList', '- Number of initial positions listed in InitVelList, using 0 implies all DOF initialized to 0  (integer)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['ExtPtfm']['InitVelList']]), 'InitVelList', '- List of initial velocities for the CB modes  [unused if NInitVelPosList<=0 or EquilStart=True]\n'))
    f.write('---------------------- CONNECTION INPUTS ---------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['HasConnections'], 'Connections', '- Flag for connection points on the structure (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['Conn_FileName'], 'Conn_FileName', '- Path of the file containing connection points (-)\n'))
    f.write('---------------------- USER FORCING INPUTS -------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['HasUserForcing'], 'UserForcing', '- Flag for user-prescribed modal forcing (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['Force_FileName'], 'Force_FileName', '- Path of the file containing user forcing time series (-)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['HasConnForcing'], 'ConnForcing', '- Flag for user-prescribed connection forcing (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['FConn_FileName'], 'FConn_FileName', '- Path of the file containing user connection force time series (-)\n'))
    f.write('---------------------- OUTPUT --------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['SumPrint'], 'SumPrint', '- Print summary data to <RootName>.sum (flag)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['ExtPtfm']['OutFile'], 'OutFile', '- Switch to determine where output will be placed: {1: in module output file only; 2: in glue code output file only; 3: both} (currently unused)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['TabDelim'], 'TabDelim', '- Use tab delimiters in text tabular output file? (flag) (currently unused)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['ExtPtfm']['OutFmt'], 'OutFmt', '- Format used for text tabular output (except time).  Resulting field should be 10 characters. (quoted string) (currently unused)\n'))
    f.write('{:<22f} {:<11} {:}'.format(fst_vt['ExtPtfm']['TStart'], 'TStart', '- Time to begin tabular output (s) (currently unused)\n'))
    f.write('                    OutList      - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx for a listing of available output channels, (-)\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['ExtPtfm'])

    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
    f.flush()
    os.fsync(f)
    f.close()


def read_Superelement(fst_vt, superelement_file):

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
                    fst_vt['ExtPtfm']['FlexASCII']['MassMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                    i=i+nDOF
                elif l.find('!stiffness')==0:
                    if nDOF < 1:
                        raise NameError('ExtPtfm system dimension/DOF not properly set.')
                    fst_vt['ExtPtfm']['FlexASCII']['StiffnessMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                    i=i+nDOF
                elif l.find('!damping')==0:
                    if nDOF < 1:
                        raise NameError('ExtPtfm system dimension/DOF not properly set.')
                    fst_vt['ExtPtfm']['FlexASCII']['DampingMatrix'] = readmat(nDOF,nDOF,lines,i+1)
                    i=i+nDOF
                elif l.find('!weight constant')==0:
                    if nDOF < 1:
                        raise NameError('ExtPtfm system dimension/DOF not properly set.')
                    fst_vt['ExtPtfm']['FlexASCII']['WeightConstant'] = readmat(1,nDOF,lines,i+1)
                    i=i+1
                elif l.find('!weight stiffness')==0:
                    if nDOF < 1:
                        raise NameError('ExtPtfm system dimension/DOF not properly set.')
                    fst_vt['ExtPtfm']['FlexASCII']['WeightStiffness'] = readmat(nDOF,nDOF,lines,i+1)
                    i=i+nDOF
                elif len(l)>0:
                    if l[0]=='!':
                        if l.find('!dimension')==0:
                            fst_vt['ExtPtfm']['FlexASCII']['nDOF'] = int(l.split(':')[1])
                            nDOF = fst_vt['ExtPtfm']['FlexASCII']['nDOF']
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


def write_Superelement(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    def toString(SuperElement):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L2034
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)
        s=''
        s+='!Dimension: {}\n'.format(SuperElement['nDOF'])

        s+='\n!Mass Matrix\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in SuperElement['MassMatrix'])

        s+='\n\n!Stiffness Matrix\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in SuperElement['StiffnessMatrix'])

        s+='\n\n!Damping Matrix\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in SuperElement['DampingMatrix'])

        s+='\n\n!Weight constant\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in SuperElement['WeightConstant'])

        s+='\n\n!Weight stiffness matrix\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in SuperElement['WeightStiffness'])

        return s

    # Generate Superelement input file
    fst_vt['ExtPtfm']['Red_FileName'] = FAST_namingOut + '_ExtPtfm_SE.dat'
    se_file = os.path.join(FAST_runDirectory, fst_vt['ExtPtfm']['Red_FileName'])
    f = open(se_file, 'w')

    f.write(toString(fst_vt['ExtPtfm']['FlexASCII']))

    f.flush()
    os.fsync(f)
    f.close()


def read_Connections(fst_vt, connection_file, nDOF):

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
                    fst_vt['ExtPtfm']['Connections']['Position'] = readmat(nConn,3,lines,i+1)
                    i=i+nConn
                elif l.find('!displacement')==0:
                    if nConn < 0:
                        raise NameError('ExtPtfm number of connections not properly set.')
                    fst_vt['ExtPtfm']['Connections']['Displacement'] = readmat(3*nConn,nDOF,lines,i+1)
                    i=i+3*nConn
                elif len(l)>0:
                    if l[0]=='!':
                        if l.find('!nconn')==0:
                            fst_vt['ExtPtfm']['Connections']['nConn'] = int(l.split(':')[1])
                            nConn = fst_vt['ExtPtfm']['Connections']['nConn']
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


def write_Connections(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    def toString(Connections):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L2034
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)
        s=''
        s+='!nConn: {}\n'.format(Connections['nConn'])

        s+='\n!Connections\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in Connections['Position'])

        s+='\n\n!Displacement\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in Connections['Displacement'])

        return s

    # Generate Superelement input file
    fst_vt['ExtPtfm']['Conn_FileName'] = FAST_namingOut + '_ExtPtfm_Conn.dat'
    conn_file = os.path.join(FAST_runDirectory, fst_vt['ExtPtfm']['Conn_FileName'])
    f = open(conn_file, 'w')

    f.write(toString(fst_vt['ExtPtfm']['Connections']))

    f.flush()
    os.fsync(f)
    f.close()


def read_UserForcing(fst_vt, userforcing_file, nDOF):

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
                    fst_vt['ExtPtfm']['UserForcing']['ForceTimeSeries'] = readmat(nSteps,1+nDOF,lines,i+1)
                    i=i+nSteps
                elif len(l)>0:
                    if l[0]=='!':
                        if l.find('!nsteps')==0:
                            fst_vt['ExtPtfm']['UserForcing']['nSteps'] = int(l.split(':')[1])
                            nSteps = fst_vt['ExtPtfm']['UserForcing']['nSteps']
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


def write_UserForcing(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    def toString(UserForcing):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L2034
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)
        s=''
        s+='!nSteps: {}\n'.format(UserForcing['nSteps'])

        s+='\n!Forcing:\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in UserForcing['ForceTimeSeries'])

        return s

    # Generate user forcing input file
    fst_vt['ExtPtfm']['Force_FileName'] = FAST_namingOut + '_ExtPtfm_UserFrc.dat'
    UserFrc_file = os.path.join(FAST_runDirectory, fst_vt['ExtPtfm']['Force_FileName'])
    f = open(UserFrc_file, 'w')

    f.write(toString(fst_vt['ExtPtfm']['UserForcing']))

    f.flush()
    os.fsync(f)
    f.close()


def read_ConnForcing(fst_vt, connforcing_file, nConn):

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
                    fst_vt['ExtPtfm']['ConnForcing']['ForceTimeSeries'] = readmat(nSteps,1+3*nConn,lines,i+1)
                    i=i+nSteps
                elif len(l)>0:
                    if l[0]=='!':
                        if l.find('!nsteps')==0:
                            fst_vt['ExtPtfm']['ConnForcing']['nSteps'] = int(l.split(':')[1])
                            nSteps = fst_vt['ExtPtfm']['ConnForcing']['nSteps']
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


def write_ConnForcing(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    def toString(ConnForcing):
        # Function based on https://github.com/OpenFAST/openfast_toolbox/blob/353643ed917d113ec8dfd765813fef7d09752757/openfast_toolbox/io/fast_input_file.py#L2034
        # Developed by Emmanuel Branlard (https://github.com/ebranlard)
        s=''
        s+='!nSteps: {}\n'.format(ConnForcing['nSteps'])

        s+='\n!Forcing:\n'
        s+='\n'.join(''.join('{:16.8e}'.format(x) for x in y) for y in ConnForcing['ForceTimeSeries'])

        return s

    # Generate user forcing input file
    fst_vt['ExtPtfm']['FConn_FileName'] = FAST_namingOut + '_ExtPtfm_ConnFrc.dat'
    ConnFrc_file = os.path.join(FAST_runDirectory, fst_vt['ExtPtfm']['FConn_FileName'])
    f = open(ConnFrc_file, 'w')

    f.write(toString(fst_vt['ExtPtfm']['ConnForcing']))

    f.flush()
    os.fsync(f)
    f.close()
