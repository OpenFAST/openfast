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

from openfast_io.parsing import bool_read, float_read, int_read, quoted_read, read_array
from openfast_io.io.outlist import get_outlist, read_outlist_freeForm
import os
import numpy as np


def read_SubDyn(fst_vt, sd_file):

    f = open(sd_file)
    f.readline()
    f.readline()
    f.readline()
    # SIMULATION CONTROL
    fst_vt['SubDyn']['Echo']      = bool_read(f.readline().split()[0])
    fst_vt['SubDyn']['SDdeltaT']  = float_read(f.readline().split()[0])
    fst_vt['SubDyn']['IntMethod'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['SttcSolve'] = bool_read(f.readline().split()[0])
    # fst_vt['SubDyn']['GuyanLoadCorrection'] = bool_read(f.readline().split()[0])
    f.readline()
    # FEA and CRAIG-BAMPTON PARAMETERS
    fst_vt['SubDyn']['FEMMod']    = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['NDiv']      = int_read(f.readline().split()[0])
    # fst_vt['SubDyn']['CBMod']     = bool_read(f.readline().split()[0])
    fst_vt['SubDyn']['Nmodes']    = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['JDampings'] = float_read(f.readline().split()[0])
    fst_vt['SubDyn']['GuyanDampMod'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['RayleighDamp'] = read_array(f,2,array_type=float)
    fst_vt['SubDyn']['GuyanDampSize'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['GuyanDamp'] = np.array([[float(idx) for idx in f.readline().strip().split()[:fst_vt['SubDyn']['GuyanDampSize']]] for i in range(fst_vt['SubDyn']['GuyanDampSize'])])

    f.readline()
    f.readline()
    f.readline()
    # INITIAL RIGID-BODY POSITION
    ln = f.readline().split()
    fst_vt['SubDyn']['RBSurge'] = float(ln[0])
    fst_vt['SubDyn']['RBSway']  = float(ln[1])
    fst_vt['SubDyn']['RBHeave'] = float(ln[2])
    fst_vt['SubDyn']['RBRoll']  = float(ln[3])
    fst_vt['SubDyn']['RBPitch'] = float(ln[4])
    fst_vt['SubDyn']['RBYaw']   = float(ln[5])

    f.readline()
    # STRUCTURE JOINTS
    fst_vt['SubDyn']['NJoints']   = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['JointID']   = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointXss']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointYss']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointZss']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointType']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointDirX']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointDirY']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointDirZ']  = [None]*fst_vt['SubDyn']['NJoints']
    fst_vt['SubDyn']['JointStiff']  = [None]*fst_vt['SubDyn']['NJoints']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NJoints']):
        ln = f.readline().split()
        fst_vt['SubDyn']['JointID'][i]    = int(ln[0])
        fst_vt['SubDyn']['JointXss'][i]   = float(ln[1])
        fst_vt['SubDyn']['JointYss'][i]   = float(ln[2])
        fst_vt['SubDyn']['JointZss'][i]   = float(ln[3])
        fst_vt['SubDyn']['JointType'][i]   = int(ln[4])
        fst_vt['SubDyn']['JointDirX'][i]   = float(ln[5])
        fst_vt['SubDyn']['JointDirY'][i]   = float(ln[6])
        fst_vt['SubDyn']['JointDirZ'][i]   = float(ln[7])
        fst_vt['SubDyn']['JointStiff'][i]   = float(ln[8])
    f.readline()
    # BASE REACTION JOINTS
    fst_vt['SubDyn']['NReact']   = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['RJointID'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctTDXss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctTDYss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctTDZss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctRDXss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctRDYss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['RctRDZss'] = [None]*fst_vt['SubDyn']['NReact']
    fst_vt['SubDyn']['Rct_SoilFile'] = [None]*fst_vt['SubDyn']['NReact']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NReact']):
        ln = f.readline().split()
        fst_vt['SubDyn']['RJointID'][i] = int(ln[0])
        fst_vt['SubDyn']['RctTDXss'][i] = int(ln[1])
        fst_vt['SubDyn']['RctTDYss'][i] = int(ln[2])
        fst_vt['SubDyn']['RctTDZss'][i] = int(ln[3])
        fst_vt['SubDyn']['RctRDXss'][i] = int(ln[4])
        fst_vt['SubDyn']['RctRDYss'][i] = int(ln[5])
        fst_vt['SubDyn']['RctRDZss'][i] = int(ln[6])
        if len(ln) == 8:
            fst_vt['SubDyn']['Rct_SoilFile'][i] = ln[7]
        else:
            fst_vt['SubDyn']['Rct_SoilFile'][i] = 'None'
    f.readline()
    # INTERFACE JOINTS
    fst_vt['SubDyn']['NInterf']  = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['IJointID'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['TPID']     = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfTDXss'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfTDYss'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfTDZss'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfRDXss'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfRDYss'] = [None]*fst_vt['SubDyn']['NInterf']
    fst_vt['SubDyn']['ItfRDZss'] = [None]*fst_vt['SubDyn']['NInterf']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NInterf']):
        ln = f.readline().split()
        fst_vt['SubDyn']['IJointID'][i] = int(ln[0])
        fst_vt['SubDyn']['TPID'][i]     = int(ln[1])
        fst_vt['SubDyn']['ItfTDXss'][i] = int(ln[2])
        fst_vt['SubDyn']['ItfTDYss'][i] = int(ln[3])
        fst_vt['SubDyn']['ItfTDZss'][i] = int(ln[4])
        fst_vt['SubDyn']['ItfRDXss'][i] = int(ln[5])
        fst_vt['SubDyn']['ItfRDYss'][i] = int(ln[6])
        fst_vt['SubDyn']['ItfRDZss'][i] = int(ln[7])
    f.readline()
    # MEMBERS
    fst_vt['SubDyn']['NMembers']    = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['MemberID']    = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['MJointID1']   = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['MJointID2']   = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['MPropSetID1'] = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['MPropSetID2'] = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['MType']       = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['M_Spin']      = [None]*fst_vt['SubDyn']['NMembers']
    fst_vt['SubDyn']['M_COSMID']    = [None]*fst_vt['SubDyn']['NMembers']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NMembers']):
        ln = f.readline().split()
        fst_vt['SubDyn']['MemberID'][i]    = int(ln[0])
        fst_vt['SubDyn']['MJointID1'][i]   = int(ln[1])
        fst_vt['SubDyn']['MJointID2'][i]   = int(ln[2])
        fst_vt['SubDyn']['MPropSetID1'][i] = int(ln[3])
        fst_vt['SubDyn']['MPropSetID2'][i] = int(ln[4])
        if ln[5].lower() == '1c':
            fst_vt['SubDyn']['MType'][i]   =   1
        elif ln[5].lower() == '1r':
            fst_vt['SubDyn']['MType'][i]   =  -1
        else:
            fst_vt['SubDyn']['MType'][i]   =  int(ln[5])
        if fst_vt['SubDyn']['MType'][i] == 5:
            fst_vt['SubDyn']['M_Spin'][i]   = 0.
            fst_vt['SubDyn']['M_COSMID'][i] = int(ln[6])
        else:
            fst_vt['SubDyn']['M_Spin'][i]   = float(ln[6])
            fst_vt['SubDyn']['M_COSMID'][i] = -1
    f.readline()
    # MEMBER X-SECTION PROPERTY data 1/3
    fst_vt['SubDyn']['NPropSetsCyl']  = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['PropSetID1'] = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    fst_vt['SubDyn']['YoungE1']    = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    fst_vt['SubDyn']['ShearG1']    = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    fst_vt['SubDyn']['MatDens1']   = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    fst_vt['SubDyn']['XsecD']      = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    fst_vt['SubDyn']['XsecT']      = [None]*fst_vt['SubDyn']['NPropSetsCyl']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NPropSetsCyl']):
        ln = f.readline().split()
        fst_vt['SubDyn']['PropSetID1'][i] = int(ln[0])
        fst_vt['SubDyn']['YoungE1'][i]    = float(ln[1])
        fst_vt['SubDyn']['ShearG1'][i]    = float(ln[2])
        fst_vt['SubDyn']['MatDens1'][i]   = float(ln[3])
        fst_vt['SubDyn']['XsecD'][i]      = float(ln[4])
        fst_vt['SubDyn']['XsecT'][i]      = float(ln[5])
    f.readline()
    # MEMBER X-SECTION PROPERTY data 2/3
    fst_vt['SubDyn']['NPropSetsRec']  = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['PropSetID2'] = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['YoungE2']    = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['ShearG2']    = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['MatDens2']   = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['XsecSa']     = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['XsecSb']     = [None]*fst_vt['SubDyn']['NPropSetsRec']
    fst_vt['SubDyn']['XsecT2']     = [None]*fst_vt['SubDyn']['NPropSetsRec']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NPropSetsRec']):
        ln = f.readline().split()
        fst_vt['SubDyn']['PropSetID2'][i] = int(ln[0])
        fst_vt['SubDyn']['YoungE2'][i]    = float(ln[1])
        fst_vt['SubDyn']['ShearG2'][i]    = float(ln[2])
        fst_vt['SubDyn']['MatDens2'][i]   = float(ln[3])
        fst_vt['SubDyn']['XsecSa'][i]     = float(ln[4])
        fst_vt['SubDyn']['XsecSb'][i]     = float(ln[5])
        fst_vt['SubDyn']['XsecT2'][i]     = float(ln[6])
    f.readline()
    # MEMBER X-SECTION PROPERTY data 3/3
    fst_vt['SubDyn']['NXPropSets'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['PropSetID3'] = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['YoungE3']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['ShearG3']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['MatDens3']   = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecA']      = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecAsx']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecAsy']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecJxx']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecJyy']    = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecJ0']     = [None]*fst_vt['SubDyn']['NXPropSets']
    fst_vt['SubDyn']['XsecJt']     = [None]*fst_vt['SubDyn']['NXPropSets']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NXPropSets']):
        ln = f.readline().split()
        fst_vt['SubDyn']['PropSetID3'][i] = int(ln[0])
        fst_vt['SubDyn']['YoungE3'][i]    = float(ln[1])
        fst_vt['SubDyn']['ShearG3'][i]    = float(ln[2])
        fst_vt['SubDyn']['MatDens3'][i]   = float(ln[3])
        fst_vt['SubDyn']['XsecA'][i]      = float(ln[4])
        fst_vt['SubDyn']['XsecAsx'][i]    = float(ln[5])
        fst_vt['SubDyn']['XsecAsy'][i]    = float(ln[6])
        fst_vt['SubDyn']['XsecJxx'][i]    = float(ln[7])
        fst_vt['SubDyn']['XsecJyy'][i]    = float(ln[8])
        fst_vt['SubDyn']['XsecJ0'][i]     = float(ln[9])
        fst_vt['SubDyn']['XsecJt'][i]     = float(ln[10])
    # CABLE PROPERTIES
    f.readline()
    fst_vt['SubDyn']['NCablePropSets'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['CablePropSetID'] = [None]*fst_vt['SubDyn']['NCablePropSets']
    fst_vt['SubDyn']['CableEA']        = [None]*fst_vt['SubDyn']['NCablePropSets']
    fst_vt['SubDyn']['CableMatDens']   = [None]*fst_vt['SubDyn']['NCablePropSets']
    fst_vt['SubDyn']['CableT0']        = [None]*fst_vt['SubDyn']['NCablePropSets']
    f.readline()
    f.readline()
    for i in range(fst_vt['SubDyn']['NCablePropSets']):
        ln = f.readline().split()
        fst_vt['SubDyn']['CablePropSetID'][i] = int(ln[0])
        fst_vt['SubDyn']['CableEA'][i]        = float(ln[1])
        fst_vt['SubDyn']['CableMatDens'][i]   = float(ln[2])
        fst_vt['SubDyn']['CableT0'][i]        = float(ln[3])
    # RIGID LINK PROPERTIES
    f.readline()
    fst_vt['SubDyn']['NRigidPropSets'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['RigidPropSetID'] = [None]*fst_vt['SubDyn']['NRigidPropSets']
    fst_vt['SubDyn']['RigidMatDens']   = [None]*fst_vt['SubDyn']['NRigidPropSets']
    f.readline()
    f.readline()
    for i in range(fst_vt['SubDyn']['NRigidPropSets']):
        ln = f.readline().split()
        fst_vt['SubDyn']['RigidPropSetID'][i] = int(ln[0])
        fst_vt['SubDyn']['RigidMatDens'][i]   = float(ln[1])
    # SPRING ELEMENT PROPERTIES
    f.readline()
    fst_vt['SubDyn']['NSpringPropSets'] = int_read(f.readline().split()[0])    
    fst_vt['SubDyn']['SpringPropSetID'] = [None]*fst_vt['SubDyn']['NSpringPropSets']
    spring_list = ['k11','k12','k13','k14','k15','k16',
                   'k22','k23','k24','k25','k26',
                   'k33','k34','k35','k36',
                   'k44','k45','k46',
                   'k55','k56',
                   'k66']
    for sl in spring_list:  # init list
        fst_vt['SubDyn'][sl] = [None]*fst_vt['SubDyn']['NSpringPropSets']
    f.readline()
    f.readline()
    for i in range(fst_vt['SubDyn']['NSpringPropSets']):
        ln = f.readline().split()
        fst_vt['SubDyn']['SpringPropSetID'][i] = int(ln[0])
        for j, sl in enumerate(spring_list):
            fst_vt['SubDyn'][sl][i] = ln[j+1]
        
    # MEMBER COSINE MATRICES
    f.readline()
    fst_vt['SubDyn']['NCOSMs'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['COSMID'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM11'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM12'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM13'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM21'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM22'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM23'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM31'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM32'] = [None]*fst_vt['SubDyn']['NCOSMs']
    fst_vt['SubDyn']['COSM33'] = [None]*fst_vt['SubDyn']['NCOSMs']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NCOSMs']):
        ln = f.readline().split()
        fst_vt['SubDyn']['COSMID'][i] = int(ln[0])
        fst_vt['SubDyn']['COSM11'][i] = float(ln[1])
        fst_vt['SubDyn']['COSM12'][i] = float(ln[2])
        fst_vt['SubDyn']['COSM13'][i] = float(ln[3])
        fst_vt['SubDyn']['COSM21'][i] = float(ln[4])
        fst_vt['SubDyn']['COSM22'][i] = float(ln[5])
        fst_vt['SubDyn']['COSM23'][i] = float(ln[6])
        fst_vt['SubDyn']['COSM31'][i] = float(ln[7])
        fst_vt['SubDyn']['COSM32'][i] = float(ln[8])
        fst_vt['SubDyn']['COSM33'][i] = float(ln[9])
    f.readline()
    # JOINT ADDITIONAL CONCENTRATED MASSES
    fst_vt['SubDyn']['NCmass']    = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['CMJointID'] = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMass']     = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMXX']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMYY']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMZZ']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMXY']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMXZ']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['JMYZ']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['MCGX']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['MCGY']      = [None]*fst_vt['SubDyn']['NCmass']
    fst_vt['SubDyn']['MCGZ']      = [None]*fst_vt['SubDyn']['NCmass']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NCmass']):
        ln = f.readline().split()
        fst_vt['SubDyn']['CMJointID'][i] = int(ln[0])
        fst_vt['SubDyn']['JMass'][i]     = float(ln[1])
        fst_vt['SubDyn']['JMXX'][i]      = float(ln[2])
        fst_vt['SubDyn']['JMYY'][i]      = float(ln[3])
        fst_vt['SubDyn']['JMZZ'][i]      = float(ln[4])
        fst_vt['SubDyn']['JMXY'][i]      = float(ln[5])
        fst_vt['SubDyn']['JMXZ'][i]      = float(ln[6])
        fst_vt['SubDyn']['JMYZ'][i]      = float(ln[7])
        fst_vt['SubDyn']['MCGX'][i]      = float(ln[8])
        fst_vt['SubDyn']['MCGY'][i]      = float(ln[9])
        fst_vt['SubDyn']['MCGZ'][i]      = float(ln[10])
    f.readline()
    # OUTPUT
    fst_vt['SubDyn']['SumPrint'] = bool_read(f.readline().split()[0])
    file_pos = f.tell()
    line = f.readline()
    if 'OutCBModes' in line:
        fst_vt['SubDyn']['OutCBModes'] = int_read(line.split()[0])
    else:
        f.seek(file_pos)
    file_pos = f.tell()
    line = f.readline()
    if 'OutFEMModes' in line:
        fst_vt['SubDyn']['OutFEMModes'] = int_read(line.split()[0])
    else:
        f.seek(file_pos)
    fst_vt['SubDyn']['OutCOSM']  = bool_read(f.readline().split()[0])
    fst_vt['SubDyn']['OutAll']   = bool_read(f.readline().split()[0])
    fst_vt['SubDyn']['OutSwtch'] = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['TabDelim'] = bool_read(f.readline().split()[0])
    fst_vt['SubDyn']['OutDec']   = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['OutFmt']   = quoted_read(f.readline().split()[0])
    fst_vt['SubDyn']['OutSFmt']  = quoted_read(f.readline().split()[0])
    f.readline()
    # MEMBER OUTPUT LIST
    fst_vt['SubDyn']['NMOutputs']     = int_read(f.readline().split()[0])
    fst_vt['SubDyn']['MemberID_out']  = [None]*fst_vt['SubDyn']['NMOutputs']
    fst_vt['SubDyn']['NOutCnt']       = [None]*fst_vt['SubDyn']['NMOutputs']
    fst_vt['SubDyn']['NodeCnt']       = [[None]]*fst_vt['SubDyn']['NMOutputs']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['SubDyn']['NMOutputs']):
        ln = f.readline().split('!')[0].split() # allows for comments
        fst_vt['SubDyn']['MemberID_out'][i] = int(ln[0])
        fst_vt['SubDyn']['NOutCnt'][i]      = int(ln[1])
        fst_vt['SubDyn']['NodeCnt'][i]      = [int(node) for node in ln[2:]]
    f.readline()
    # SSOutList
    read_outlist_freeForm(fst_vt, f,'SubDyn')
            
    f.close()

    f.close()


def write_SubDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):
    # Generate SubDyn input file
    fst_vt['Fst']['SubFile'] = FAST_namingOut + '_SubDyn.dat'
    sd_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['SubFile'])
    f = open(sd_file, 'w')

    f.write('----------- SubDyn MultiMember Support Structure Input File ------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('-------------------------- SIMULATION CONTROL  ---------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['Echo'], 'Echo', '- Echo input data to "<rootname>.SD.ech" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SubDyn']['SDdeltaT'], 'SDdeltaT', '- Local Integration Step. If "default", the glue-code integration step will be used.\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['IntMethod'], 'IntMethod', '- Integration Method [1/2/3/4 = RK4/AB4/ABM4/AM2].\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['SttcSolve'], 'SttcSolve', '- Solve dynamics about static equilibrium point\n'))
    # f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['GuyanLoadCorrection'], 'GuyanLoadCorrection', '- Include extra moment from lever arm at interface and rotate FEM for floating.\n'))
    f.write('-------------------- FEA and CRAIG-BAMPTON PARAMETERS---------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['FEMMod'], 'FEMMod', '- FEM switch: element model in the FEM. [1= Euler-Bernoulli(E-B);  2=Tapered E-B (unavailable);  3= 2-node Timoshenko;  4= 2-node tapered Timoshenko (unavailable)]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NDiv'], 'NDiv', '- Number of sub-elements per member\n'))
    # f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['CBMod'], 'CBMod', '- [T/F] If True perform C-B reduction, else full FEM dofs will be retained. If True, select Nmodes to retain in C-B reduced system.\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['Nmodes'], 'Nmodes', '- Number of internal modes to retain. If Nmodes=0 --> Guyan Reduction. If Nmodes<0 --> retain all modes.\n'))
        
    JDampings = fst_vt['SubDyn']['JDampings']
    if isinstance(JDampings, float):
        f.write('{:<22} {:<11} {:}'.format(fst_vt['SubDyn']['JDampings'], 'JDampings', '- Damping Ratios for each retained mode (% of critical) If Nmodes>0, list Nmodes structural damping ratios for each retained mode (% of critical), or a single damping ratio to be applied to all retained modes. (last entered value will be used for all remaining modes).\n'))
    else: # list of floats
        f.write('{:<22} {:<11} {:}'.format(", ".join([f'{d:f}' for d in fst_vt['SubDyn']['JDampings']]), 'JDampings', '- Damping Ratios for each retained mode (% of critical) If Nmodes>0, list Nmodes structural damping ratios for each retained mode (% of critical), or a single damping ratio to be applied to all retained modes. (last entered value will be used for all remaining modes).\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['GuyanDampMod'], 'GuyanDampMod', '- Guyan damping {0=none, 1=Rayleigh Damping, 2=user specified 6x6 matrix}.\n'))
    f.write('{:<10} {:<10} {:<11} {:}'.format(fst_vt['SubDyn']['RayleighDamp'][0], fst_vt['SubDyn']['RayleighDamp'][1], 'RayleighDamp', '- Mass and stiffness proportional damping  coefficients (Rayleigh Damping) [only if GuyanDampMod=1].\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['GuyanDampSize'], 'GuyanDampSize', '- Guyan damping matrix (6nTPx6nTP if fixed bottom or 6(nTP-1)-by-6(nTP-1) if floating) [only if GuyanDampMod=2].\n'))
    for j in range(fst_vt['SubDyn']['GuyanDampSize']):
        try:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['SubDyn']['GuyanDamp'][j,:]])
        except:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['SubDyn']['GuyanDamp'][j]])
        ln += "\n"
        f.write(ln)
        
    f.write('------- INITIAL RIGID-BODY POSITION [used only for floating structure with more than one transition pieces] -------\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['RBSurge', 'RBSway', 'RBHeave', 'RBRoll', 'RBPitch', 'RBYaw']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(m)', '(m)', '(m)', '(deg)', '(deg)', '(deg)']])+'\n')
    ln = []
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBSurge']))
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBSway']))
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBHeave']))
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBRoll']))
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBPitch']))
    ln.append('{:^11}'.format(fst_vt['SubDyn']['RBYaw']))
    f.write(" ".join(ln) + '\n')

    f.write('---- STRUCTURE JOINTS: joints connect structure members (~Hydrodyn Input File)---\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NJoints'], 'NJoints', '- Number of joints (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['JointID','JointXss','JointYss','JointZss','JointType','JointDirX','JointDirY','JointDirZ','JointStiff']])+' ![Coordinates of Member joints in SS-Coordinate System][JointType={1:cantilever, 2:universal joint, 3:revolute joint, 4:spherical joint}]\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(m)','(m)','(m)','(-)','(-)','(-)','(-)','(Nm/rad)']])+'\n')
    for i in range(fst_vt['SubDyn']['NJoints']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['JointID'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointXss'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointYss'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointZss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['JointType'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointDirX'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointDirY'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointDirZ'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JointStiff'][i]))
        f.write(" ".join(ln) + '\n')        
    f.write('------------------- BASE REACTION JOINTS: 1/0 for Locked/Free DOF @ each Reaction Node ---------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NReact'], 'NReact', '- Number of Joints with reaction forces; be sure to remove all rigid motion DOFs of the structure  (else det([K])=[0])\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['RJointID', 'RctTDXss', 'RctTDYss', 'RctTDZss', 'RctRDXss', 'RctRDYss', 'RctRDZss','SSIfile']])+' ! [Global Coordinate System]\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(flag)', '(flag)', '(flag)', '(flag)', '(flag)', '(flag)', '(string)']])+'\n')
    for i in range(fst_vt['SubDyn']['NReact']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RJointID'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctTDXss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctTDYss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctTDZss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctRDXss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctRDYss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RctRDZss'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['Rct_SoilFile'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('------- INTERFACE JOINTS: 1/0 for Locked (to the TP)/Free DOF @each Interface Joint (only Locked-to-TP implemented thus far (=rigid TP)) ---------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NInterf'], 'NInterf', '- Number of interface joints locked to the Transition Piece (TP):  be sure to remove all rigid motion dofs\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['IJointID', 'TPID', 'ItfTDXss', 'ItfTDYss', 'ItfTDZss', 'ItfRDXss', 'ItfRDYss', 'ItfRDZss']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(-)', '(flag)', '(flag)', '(flag)', '(flag)', '(flag)', '(flag)']])+'\n')
    for i in range(fst_vt['SubDyn']['NInterf']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['IJointID'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['TPID'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfTDXss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfTDYss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfTDZss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfRDXss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfRDYss'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['ItfRDZss'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('----------------------------------- MEMBERS --------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NMembers'], 'NMembers', '- Number of frame members\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['MemberID', 'MJointID1', 'MJointID2', 'MPropSetID1', 'MPropSetID2', 'MType', 'MSpin/COSMID']])+' ![MType={1c:beam circ., 1r: beam rect., 2:cable, 3:rigid, 4:beam arb., 5:spring}. COMSID={-1:none}]\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(-)','(-)','(-)','(-)','(-)','(deg/-)']])+'\n')
    for i in range(fst_vt['SubDyn']['NMembers']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MemberID'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MJointID1'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MJointID2'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MPropSetID1'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MPropSetID2'][i]))
        if fst_vt['SubDyn']['MType'][i] == -1:
            ln.append('{:^11s}'.format('1r'))
        elif fst_vt['SubDyn']['MType'][i] == 1:
            ln.append('{:^11s}'.format('1c'))
        else:
            ln.append('{:^11d}'.format(fst_vt['SubDyn']['MType'][i]))
        # Need to change M_COSMID None elements to -1
        fst_vt['SubDyn']['M_COSMID'][i] = -1 if fst_vt['SubDyn']['M_COSMID'][i] is None else fst_vt['SubDyn']['M_COSMID'][i]

        if fst_vt['SubDyn']['MType'][i] == 5:
            ln.append('{:^11d}'.format(fst_vt['SubDyn']['M_COSMID'][i]))
        else:
            ln.append('{:^11}'.format(fst_vt['SubDyn']['M_Spin'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('------------------ CIRCULAR BEAM CROSS-SECTION PROPERTIES -----------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NPropSetsCyl'], 'NPropSetsCyl', '- Number of structurally unique circular cross-sections (if 0 the following table is ignored)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'YoungE', 'ShearG', 'MatDens', 'XsecD', 'XsecT']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(N/m2)','(N/m2)','(kg/m3)','(m)','(m)']])+'\n')
    for i in range(fst_vt['SubDyn']['NPropSetsCyl']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['PropSetID1'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['YoungE1'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['ShearG1'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MatDens1'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecD'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecT'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('------------------ RECTANGULAR BEAM CROSS-SECTION PROPERTIES -----------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NPropSetsRec'], 'NPropSetsRec', '- Number of structurally unique rectangular cross-sections (if 0 the following table is ignored)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'YoungE', 'ShearG', 'MatDens', 'XsecSa', 'XsecSb', 'XsecT']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(N/m2)','(N/m2)','(kg/m3)','(m)','(m)','(m)']])+'\n')
    for i in range(fst_vt['SubDyn']['NPropSetsRec']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['PropSetID2'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['YoungE2'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['ShearG2'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MatDens2'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecSa'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecSb'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecT2'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('----------------- ARBITRARY BEAM CROSS-SECTION PROPERTIES -----------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NXPropSets'], 'NXPropSets', '- Number of structurally unique arbitrary cross-sections (if 0 the following table is ignored)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'YoungE', 'ShearG', 'MatDens', 'XsecA', 'XsecAsx', 'XsecAsy', 'XsecJxx', 'XsecJyy', 'XsecJ0', 'XsecJt']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(N/m2)','(N/m2)','(kg/m3)','(m2)','(m2)','(m2)','(m4)','(m4)','(m4)','(m4)']])+'\n')
    for i in range(fst_vt['SubDyn']['NXPropSets']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['PropSetID3'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['YoungE3'][i]))
        ln.append('{:^11e}'.format(fst_vt['SubDyn']['ShearG3'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MatDens3'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecA'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecAsx'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecAsy'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecJxx'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecJyy'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecJ0'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['XsecJt'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('-------------------------- CABLE PROPERTIES  -------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NCablePropSets'], 'NCablePropSets', '- Number of cable cable properties\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'EA', 'MatDens', 'T0']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(N)','(kg/m)','(N)']])+'\n')
    for i in range(fst_vt['SubDyn']['NCablePropSets']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['CablePropSetID'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['CableEA'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['CableMatDens'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['CableT0'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('----------------------- RIGID LINK PROPERTIES ------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NRigidPropSets'], 'NRigidPropSets', '- Number of rigid link properties\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'MatDens']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(kg/m)']])+'\n')
    for i in range(fst_vt['SubDyn']['NRigidPropSets']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['RigidPropSetID'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['RigidMatDens'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('----------------------- SPRING ELEMENT PROPERTIES ------------------------------------\n')
    spring_list = ['k11','k12','k13','k14','k15','k16',
                   'k22','k23','k24','k25','k26',
                   'k33','k34','k35','k36',
                   'k44','k45','k46',
                   'k55','k56',
                   'k66']
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NSpringPropSets'], 'NSpringPropSets', '- Number of spring properties\n'))
    f.write("PropSetID   k11     k12     k13     k14     k15     k16     k22     k23     k24     k25     k26     k33     k34     k35     k36     k44      k45      k46      k55      k56      k66    \n")
    f.write("  (-)      (N/m)   (N/m)   (N/m)  (N/rad) (N/rad) (N/rad)  (N/m)   (N/m)  (N/rad) (N/rad) (N/rad)  (N/m)  (N/rad) (N/rad) (N/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) (Nm/rad) \n")
    for i in range(fst_vt['SubDyn']['NSpringPropSets']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['SpringPropSetID'][i]))
        for sl in spring_list:
            ln.append('{:^11}'.format(fst_vt['SubDyn'][sl][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- MEMBER COSINE MATRICES COSM(i,j) ------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NCOSMs'], 'NCOSMs', '- Number of unique cosine matrices (i.e., of unique member alignments including principal axis rotations); ignored if NXPropSets=0   or 9999 in any element below\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['COSMID', 'COSM11', 'COSM12', 'COSM13', 'COSM21', 'COSM22', 'COSM23', 'COSM31', 'COSM32', 'COSM33']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(-)','(-)','(-)','(-)','(-)','(-)','(-)','(-)','(-)']])+'\n')
    for i in range(fst_vt['SubDyn']['NCOSMs']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['COSMID'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM11'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM12'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM13'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM21'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM22'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM23'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM31'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM32'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['COSM33'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('------------------------ JOINT ADDITIONAL CONCENTRATED MASSES--------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NCmass'], 'NCmass', '- Number of joints with concentrated masses; Global Coordinate System\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['CMJointID','JMass','JMXX','JMYY','JMZZ','JMXY','JMXZ','JMYZ','MCGX','MCGY','MCGZ']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(kg)','(kg*m^2)','(kg*m^2)','(kg*m^2)','(kg*m^2)','(kg*m^2)','(kg*m^2)','(m)','(m)','(m)']])+'\n')
    for i in range(fst_vt['SubDyn']['NCmass']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['CMJointID'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMass'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMXX'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMYY'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMZZ'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMXY'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMXZ'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['JMYZ'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MCGX'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MCGY'][i]))
        ln.append('{:^11}'.format(fst_vt['SubDyn']['MCGZ'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------------- OUTPUT: SUMMARY & OUTFILE ------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['SumPrint'], 'SumPrint', '- Output a Summary File (flag).It contains: matrices K,M  and C-B reduced M_BB, M-BM, K_BB, K_MM(OMG^2), PHI_R, PHI_L. It can also contain COSMs if requested.\n'))
    if 'OutCBModes' in fst_vt['SubDyn']:
        f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['OutCBModes'], 'OutCBModes', '- Output Guyan and Craig-Bampton modes {0 No output, 1 JSON output}, (flag)\n'))
    if 'OutFEMModes' in fst_vt['SubDyn']:
        f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['OutFEMModes'], 'OutFEMModes', '-  Output first 30 FEM modes {0 No output, 1 JSON output} (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['OutCOSM'], 'OutCOSM', '- Output cosine matrices with the selected output member forces (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['OutAll'], 'OutAll', "- [T/F] Output all members' end forces\n"))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['OutSwtch'], 'OutSwtch', '- [1/2/3] Output requested channels to: 1=<rootname>.SD.out;  2=<rootname>.out (generated by FAST);  3=both files.\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['SubDyn']['TabDelim'], 'TabDelim', '- Generate a tab-delimited output in the <rootname>.SD.out file\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['OutDec'], 'OutDec', '- Decimation of output in the <rootname>.SD.out file\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SubDyn']['OutFmt'], 'OutFmt', '- Output format for numerical results in the <rootname>.SD.out file\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['SubDyn']['OutSFmt'], 'OutSFmt', '- Output format for header strings in the <rootname>.SD.out file\n'))
    f.write('------------------------- MEMBER OUTPUT LIST ------------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['SubDyn']['NMOutputs'], 'NMOutputs', '- Number of members whose forces/displacements/velocities/accelerations will be output (-) [Must be <= 99].\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['MemberID', 'NOutCnt', 'NodeCnt']])+' ! [NOutCnt=how many nodes to get output for [< 10]; NodeCnt are local ordinal numbers from the start of the member, and must be >=1 and <= NDiv+1] If NMOutputs=0 leave blank as well.\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(-)','(-)']])+'\n')
    for i in range(fst_vt['SubDyn']['NMOutputs']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['MemberID_out'][i]))
        ln.append('{:^11d}'.format(fst_vt['SubDyn']['NOutCnt'][i]))
        ln.append(" ".join(['{:^11d}'.format(node) for node in fst_vt['SubDyn']['NodeCnt'][i]]))
        f.write(" ".join(ln) + '\n')
    f.write('------------------------- SDOutList: The next line(s) contains a list of output parameters that will be output in <rootname>.SD.out or <rootname>.out. ------\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['SubDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
    f.write('END of output channels and end of file. (the word "END" must appear in the first 3 columns of this line)\n')
    f.flush()
    os.fsync(f)
    f.close()
