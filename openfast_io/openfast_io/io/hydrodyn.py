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
from openfast_io.io.outlist import get_outlist, read_outlist
import os
import re
import numpy as np


def read_HydroDyn(fst_vt, hd_file):

    f = open(hd_file)

    f.readline()
    f.readline()

    fst_vt['HydroDyn']['Echo'] = bool_read(f.readline().split()[0])

    # FLOATING PLATFORM
    f.readline()
    fst_vt['HydroDyn']['PotMod']        = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['ExctnMod']      = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['ExctnDisp']     = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['ExctnCutOff']   = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['PtfmYMod']      = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['PtfmRefY']      = float_read(f.readline().split()[0])
    fst_vt['HydroDyn']['PtfmYCutOff']   = float_read(f.readline().split()[0])
    fst_vt['HydroDyn']['NExctnHdg']     = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['RdtnMod']       = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['RdtnTMax']      = float_read(f.readline().split()[0])
    fst_vt['HydroDyn']['RdtnDT']        = float_read(f.readline().split()[0])
    fst_vt['HydroDyn']['NBody']         = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['NBodyMod']      = int_read(f.readline().split()[0])
        
    # Get multiple potential files
    if fst_vt['HydroDyn']['NBodyMod'] == 1:
        fst_vt['HydroDyn']['PotFile']   = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],quoted_read(f.readline().split()[0])))]
        fst_vt['HydroDyn']['WAMITULEN'] = [float_read(f.readline().split()[0])]
    else:
        pot_strings = read_array(f,fst_vt['HydroDyn']['NBody'],str) #re.split(',| ',f.readline().strip())
        pot_strings = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],ps)) for ps in pot_strings]  # make relative to hd_file
        fst_vt['HydroDyn']['PotFile']   = pot_strings
        fst_vt['HydroDyn']['WAMITULEN'] = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmRefxt']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmRefyt']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmRefzt']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmRefztRot']  = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmVol0']      = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmCOBxt']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['PtfmCOByt']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=float)
    fst_vt['HydroDyn']['NAddDOF']       = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=int)
    if fst_vt['HydroDyn']['NBodyMod'] == 1:
        fst_vt['HydroDyn']['FKMod']     = int_read(f.readline().split()[0])
    else:
        fst_vt['HydroDyn']['FKMod']     = read_array(f,fst_vt['HydroDyn']['NBody'], array_type=int)
    geo_strings = read_array(f,fst_vt['HydroDyn']['NBody'],str) #re.split(',| ',f.readline().strip())
    geo_strings = [os.path.normpath(os.path.join(os.path.split(hd_file)[0],gs)) for gs in geo_strings]  # make relative to hd_file
    fst_vt['HydroDyn']['GeoFile']       = geo_strings

    # 2ND-ORDER FLOATING PLATFORM FORCES
    f.readline()
    fst_vt['HydroDyn']['MnDrift']       = int_read(f.readline().split()[0]) # ?
    fst_vt['HydroDyn']['NewmanApp']     = int_read(f.readline().split()[0]) # ?
    fst_vt['HydroDyn']['DiffQTF']       = int_read(f.readline().split()[0]) # ?
    fst_vt['HydroDyn']['SumQTF']        = int_read(f.readline().split()[0]) # ?

    # PLATFORM ADDITIONAL STIFFNESS AND DAMPING
    f.readline()
    # Get number of F0 terms [If NBodyMod=1, one size 6*NBody x 1 vector; if NBodyMod>1, NBody size 6 x 1 vectors]
    NBody = fst_vt['HydroDyn']['NBody']
    if fst_vt['HydroDyn']['NBodyMod'] == 1:
        fst_vt['HydroDyn']['AddF0']         = [float(f.readline().strip().split()[0]) for i in range(6*NBody)]
    elif fst_vt['HydroDyn']['NBodyMod'] > 1:
        fst_vt['HydroDyn']['AddF0']         = [[float(idx) for idx in f.readline().strip().split()[:NBody]] for i in range(6)]
    else:
        raise Exception("Invalid value for fst_vt['HydroDyn']['NBodyMod']")

    fst_vt['HydroDyn']['AddCLin']       = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])
    fst_vt['HydroDyn']['AddBLin']       = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])
    fst_vt['HydroDyn']['AddBQuad']      = np.array([[float(idx) for idx in f.readline().strip().split()[:6*NBody]] for i in range(6)])

    #STRIP THEORY OPTIONS
    f.readline()
    fst_vt['HydroDyn']['WaveDisp']     = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['HstMod']       = int_read(f.readline().split()[0])

    #AXIAL COEFFICIENTS
    f.readline()
    fst_vt['HydroDyn']['NAxCoef']       = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['AxCoefID']      = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxCd']          = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxCa']          = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxCp']          = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxFDMod']       = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxVnCOff']      = [None]*fst_vt['HydroDyn']['NAxCoef']
    fst_vt['HydroDyn']['AxFDLoFSc']     = [None]*fst_vt['HydroDyn']['NAxCoef']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NAxCoef']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['AxCoefID'][i]  = int(ln[0])
        fst_vt['HydroDyn']['AxCd'][i]      = float_read(ln[1])
        fst_vt['HydroDyn']['AxCa'][i]      = float_read(ln[2])
        fst_vt['HydroDyn']['AxCp'][i]      = float_read(ln[3])
        fst_vt['HydroDyn']['AxFDMod'][i]   = float_read(ln[4])
        fst_vt['HydroDyn']['AxVnCOff'][i]  = float_read(ln[5])
        fst_vt['HydroDyn']['AxFDLoFSc'][i] = float_read(ln[6])

    #MEMBER JOINTS
    readline_skipBlank(f)
    fst_vt['HydroDyn']['NJoints']    = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['JointID']    = [None]*fst_vt['HydroDyn']['NJoints']
    fst_vt['HydroDyn']['Jointxi']    = [None]*fst_vt['HydroDyn']['NJoints']
    fst_vt['HydroDyn']['Jointyi']    = [None]*fst_vt['HydroDyn']['NJoints']
    fst_vt['HydroDyn']['Jointzi']    = [None]*fst_vt['HydroDyn']['NJoints']
    fst_vt['HydroDyn']['JointAxID']  = [None]*fst_vt['HydroDyn']['NJoints']
    fst_vt['HydroDyn']['JointOvrlp'] = [None]*fst_vt['HydroDyn']['NJoints']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NJoints']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['JointID'][i]    = int(ln[0])
        fst_vt['HydroDyn']['Jointxi'][i]    = float(ln[1])
        fst_vt['HydroDyn']['Jointyi'][i]    = float(ln[2])
        fst_vt['HydroDyn']['Jointzi'][i]    = float(ln[3])
        fst_vt['HydroDyn']['JointAxID'][i]  = int(ln[4])
        fst_vt['HydroDyn']['JointOvrlp'][i] = int(ln[5])

    #CIRCULAR MEMBER CROSS-SECTION PROPERTIES
    readline_skipBlank(f)
    fst_vt['HydroDyn']['NPropSetsCyl'] = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['CylPropSetID'] = [None]*fst_vt['HydroDyn']['NPropSetsCyl']
    fst_vt['HydroDyn']['CylPropD']     = [None]*fst_vt['HydroDyn']['NPropSetsCyl']
    fst_vt['HydroDyn']['CylPropThck']  = [None]*fst_vt['HydroDyn']['NPropSetsCyl']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NPropSetsCyl']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['CylPropSetID'][i] = int(ln[0])
        fst_vt['HydroDyn']['CylPropD'][i]     = float(ln[1])
        fst_vt['HydroDyn']['CylPropThck'][i]  = float(ln[2])

    #RECTANGULAR MEMBER CROSS-SECTION PROPERTIES
    readline_skipBlank(f)
    fst_vt['HydroDyn']['NPropSetsRec'] = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['RecPropSetID'] = [None]*fst_vt['HydroDyn']['NPropSetsRec']
    fst_vt['HydroDyn']['RecPropA']     = [None]*fst_vt['HydroDyn']['NPropSetsRec']
    fst_vt['HydroDyn']['RecPropB']     = [None]*fst_vt['HydroDyn']['NPropSetsRec']
    fst_vt['HydroDyn']['RecPropThck']  = [None]*fst_vt['HydroDyn']['NPropSetsRec']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NPropSetsRec']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['RecPropSetID'][i] = int(ln[0])
        fst_vt['HydroDyn']['RecPropA'][i]     = float(ln[1])
        fst_vt['HydroDyn']['RecPropB'][i]     = float(ln[2])
        fst_vt['HydroDyn']['RecPropThck'][i]  = float(ln[3])

    #SIMPLE CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    readline_skipBlank(f)
    f.readline()
    f.readline()
    ln = f.readline().split()
    fst_vt['HydroDyn']['CylSimplCd']      = float_read(ln[0])
    fst_vt['HydroDyn']['CylSimplCdMG']    = float_read(ln[1])
    fst_vt['HydroDyn']['CylSimplCa']      = float_read(ln[2])
    fst_vt['HydroDyn']['CylSimplCaMG']    = float_read(ln[3])
    fst_vt['HydroDyn']['CylSimplCp']      = float_read(ln[4])
    fst_vt['HydroDyn']['CylSimplCpMG']    = float_read(ln[5])
    fst_vt['HydroDyn']['CylSimplAxCd']    = float_read(ln[6])
    fst_vt['HydroDyn']['CylSimplAxCdMG']  = float_read(ln[7])
    fst_vt['HydroDyn']['CylSimplAxCa']    = float_read(ln[8])
    fst_vt['HydroDyn']['CylSimplAxCaMG']  = float_read(ln[9])
    fst_vt['HydroDyn']['CylSimplAxCp']    = float_read(ln[10])
    fst_vt['HydroDyn']['CylSimplAxCpMG']  = float_read(ln[11])
    fst_vt['HydroDyn']['CylSimplCb']      = float_read(ln[12])
    fst_vt['HydroDyn']['CylSimplCbMG']    = float_read(ln[13])

    #SIMPLE RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    f.readline()
    f.readline()
    f.readline()
    ln = f.readline().split()
    fst_vt['HydroDyn']['RecSimplCdA']     = float_read(ln[0])
    fst_vt['HydroDyn']['RecSimplCdAMG']   = float_read(ln[1])
    fst_vt['HydroDyn']['RecSimplCdB']     = float_read(ln[2])
    fst_vt['HydroDyn']['RecSimplCdBMG']   = float_read(ln[3])
    fst_vt['HydroDyn']['RecSimplCaA']     = float_read(ln[4])
    fst_vt['HydroDyn']['RecSimplCaAMG']   = float_read(ln[5])
    fst_vt['HydroDyn']['RecSimplCaB']     = float_read(ln[6])
    fst_vt['HydroDyn']['RecSimplCaBMG']   = float_read(ln[7])
    fst_vt['HydroDyn']['RecSimplCp']      = float_read(ln[8])
    fst_vt['HydroDyn']['RecSimplCpMG']    = float_read(ln[9])
    fst_vt['HydroDyn']['RecSimplAxCd']    = float_read(ln[10])
    fst_vt['HydroDyn']['RecSimplAxCdMG']  = float_read(ln[11])
    fst_vt['HydroDyn']['RecSimplAxCa']    = float_read(ln[12])
    fst_vt['HydroDyn']['RecSimplAxCaMG']  = float_read(ln[13])
    fst_vt['HydroDyn']['RecSimplAxCp']    = float_read(ln[14])
    fst_vt['HydroDyn']['RecSimplAxCpMG']  = float_read(ln[15])
    fst_vt['HydroDyn']['RecSimplCb']      = float_read(ln[16])
    fst_vt['HydroDyn']['RecSimplCbMG']    = float_read(ln[17])

    #DEPTH-BASED CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    f.readline()
    fst_vt['HydroDyn']['NCoefDpthCyl']  = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['CylDpth']       = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCd']     = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCdMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCa']     = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCaMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCp']     = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCpMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCd']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCdMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCa']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCaMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCp']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthAxCpMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCb']     = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    fst_vt['HydroDyn']['CylDpthCbMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthCyl']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NCoefDpthCyl']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['CylDpth'][i]       = float_read(ln[0])
        fst_vt['HydroDyn']['CylDpthCd'][i]     = float_read(ln[1])
        fst_vt['HydroDyn']['CylDpthCdMG'][i]   = float_read(ln[2])
        fst_vt['HydroDyn']['CylDpthCa'][i]     = float_read(ln[3])
        fst_vt['HydroDyn']['CylDpthCaMG'][i]   = float_read(ln[4])
        fst_vt['HydroDyn']['CylDpthCp'][i]     = float_read(ln[5])
        fst_vt['HydroDyn']['CylDpthCpMG'][i]   = float_read(ln[6])
        fst_vt['HydroDyn']['CylDpthAxCd'][i]   = float_read(ln[7])
        fst_vt['HydroDyn']['CylDpthAxCdMG'][i] = float_read(ln[8])
        fst_vt['HydroDyn']['CylDpthAxCa'][i]   = float_read(ln[9])
        fst_vt['HydroDyn']['CylDpthAxCaMG'][i] = float_read(ln[10])
        fst_vt['HydroDyn']['CylDpthAxCp'][i]   = float_read(ln[11])
        fst_vt['HydroDyn']['CylDpthAxCpMG'][i] = float_read(ln[12])
        fst_vt['HydroDyn']['CylDpthCb'][i]     = float_read(ln[13])
        fst_vt['HydroDyn']['CylDpthCbMG'][i]   = float_read(ln[14])

    #DEPTH-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    f.readline()
    fst_vt['HydroDyn']['NCoefDpthRec']  = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['RecDpth']       = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCdA']    = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCdAMG']  = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCdB']    = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCdBMG']  = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCaA']    = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCaAMG']  = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCaB']    = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCaBMG']  = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCp']     = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCpMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCd']   = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCdMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCa']   = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCaMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCp']   = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthAxCpMG'] = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCb']     = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    fst_vt['HydroDyn']['RecDpthCbMG']   = [None]*fst_vt['HydroDyn']['NCoefDpthRec']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NCoefDpthRec']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['RecDpth'][i]       = float_read(ln[0])
        fst_vt['HydroDyn']['RecDpthCdA'][i]    = float_read(ln[1])
        fst_vt['HydroDyn']['RecDpthCdAMG'][i]  = float_read(ln[2])
        fst_vt['HydroDyn']['RecDpthCdB'][i]    = float_read(ln[3])
        fst_vt['HydroDyn']['RecDpthCdBMG'][i]  = float_read(ln[4])
        fst_vt['HydroDyn']['RecDpthCaA'][i]    = float_read(ln[5])
        fst_vt['HydroDyn']['RecDpthCaAMG'][i]  = float_read(ln[6])
        fst_vt['HydroDyn']['RecDpthCaB'][i]    = float_read(ln[7])
        fst_vt['HydroDyn']['RecDpthCaBMG'][i]  = float_read(ln[8])
        fst_vt['HydroDyn']['RecDpthCp'][i]     = float_read(ln[9])
        fst_vt['HydroDyn']['RecDpthCpMG'][i]   = float_read(ln[10])
        fst_vt['HydroDyn']['RecDpthAxCd'][i]   = float_read(ln[11])
        fst_vt['HydroDyn']['RecDpthAxCdMG'][i] = float_read(ln[12])
        fst_vt['HydroDyn']['RecDpthAxCa'][i]   = float_read(ln[13])
        fst_vt['HydroDyn']['RecDpthAxCaMG'][i] = float_read(ln[14])
        fst_vt['HydroDyn']['RecDpthAxCp'][i]   = float_read(ln[15])
        fst_vt['HydroDyn']['RecDpthAxCpMG'][i] = float_read(ln[16])
        fst_vt['HydroDyn']['RecDpthCb'][i]     = float_read(ln[17])
        fst_vt['HydroDyn']['RecDpthCbMG'][i]   = float_read(ln[18])

    #MEMBER-BASED CIRCULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    f.readline()
    fst_vt['HydroDyn']['NCoefMembersCyl']  = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['MemberID_HydCCyl'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCd1']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCd2']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCdMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCdMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCa1']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCa2']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCaMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCaMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCp1']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCp2']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCpMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCpMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCd1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCd2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCdMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCdMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCa1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCa2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCaMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCaMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCp1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCp2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCpMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberAxCpMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCb1']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCb2']     = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCbMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']
    fst_vt['HydroDyn']['CylMemberCbMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersCyl']

    f.readline()
    f.readline()
    for i in range(fst_vt['HydroDyn']['NCoefMembersCyl']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['MemberID_HydCCyl'][i] = int(ln[0])
        fst_vt['HydroDyn']['CylMemberCd1'][i]     = float_read(ln[1])
        fst_vt['HydroDyn']['CylMemberCd2'][i]     = float_read(ln[2])
        fst_vt['HydroDyn']['CylMemberCdMG1'][i]   = float_read(ln[3])
        fst_vt['HydroDyn']['CylMemberCdMG2'][i]   = float_read(ln[4])
        fst_vt['HydroDyn']['CylMemberCa1'][i]     = float_read(ln[5])
        fst_vt['HydroDyn']['CylMemberCa2'][i]     = float_read(ln[6])
        fst_vt['HydroDyn']['CylMemberCaMG1'][i]   = float_read(ln[7])
        fst_vt['HydroDyn']['CylMemberCaMG2'][i]   = float_read(ln[8])
        fst_vt['HydroDyn']['CylMemberCp1'][i]     = float_read(ln[9])
        fst_vt['HydroDyn']['CylMemberCp2'][i]     = float_read(ln[10])
        fst_vt['HydroDyn']['CylMemberCpMG1'][i]   = float_read(ln[11])
        fst_vt['HydroDyn']['CylMemberCpMG2'][i]   = float_read(ln[12])
        fst_vt['HydroDyn']['CylMemberAxCd1'][i]   = float_read(ln[13])
        fst_vt['HydroDyn']['CylMemberAxCd2'][i]   = float_read(ln[14])
        fst_vt['HydroDyn']['CylMemberAxCdMG1'][i] = float_read(ln[15])
        fst_vt['HydroDyn']['CylMemberAxCdMG2'][i] = float_read(ln[16])
        fst_vt['HydroDyn']['CylMemberAxCa1'][i]   = float_read(ln[17])
        fst_vt['HydroDyn']['CylMemberAxCa2'][i]   = float_read(ln[18])
        fst_vt['HydroDyn']['CylMemberAxCaMG1'][i] = float_read(ln[19])
        fst_vt['HydroDyn']['CylMemberAxCaMG2'][i] = float_read(ln[20])
        fst_vt['HydroDyn']['CylMemberAxCp1'][i]   = float_read(ln[21])
        fst_vt['HydroDyn']['CylMemberAxCp2'][i]   = float_read(ln[22])
        fst_vt['HydroDyn']['CylMemberAxCpMG1'][i] = float_read(ln[23])
        fst_vt['HydroDyn']['CylMemberAxCpMG2'][i] = float_read(ln[24])
        fst_vt['HydroDyn']['CylMemberCb1'][i]     = float_read(ln[25])
        fst_vt['HydroDyn']['CylMemberCb2'][i]     = float_read(ln[26])
        fst_vt['HydroDyn']['CylMemberCbMG1'][i]   = float_read(ln[27])
        fst_vt['HydroDyn']['CylMemberCbMG2'][i]   = float_read(ln[28])

    #MEMBER-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS
    f.readline()
    fst_vt['HydroDyn']['NCoefMembersRec']  = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['MemberID_HydCRec'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdA1']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdA2']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdAMG1']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdAMG2']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdB1']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdB2']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdBMG1']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCdBMG2']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaA1']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaA2']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaAMG1']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaAMG2']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaB1']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaB2']    = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaBMG1']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCaBMG2']  = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCp1']     = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCp2']     = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCpMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCpMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCd1']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCd2']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCdMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCdMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCa1']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCa2']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCaMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCaMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCp1']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCp2']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCpMG1'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberAxCpMG2'] = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCb1']     = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCb2']     = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCbMG1']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']
    fst_vt['HydroDyn']['RecMemberCbMG2']   = [None]*fst_vt['HydroDyn']['NCoefMembersRec']

    f.readline()
    f.readline()
    for i in range(fst_vt['HydroDyn']['NCoefMembersRec']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['MemberID_HydCRec'][i] = int(ln[0])
        fst_vt['HydroDyn']['RecMemberCdA1'][i]    = float_read(ln[1])
        fst_vt['HydroDyn']['RecMemberCdA2'][i]    = float_read(ln[2])
        fst_vt['HydroDyn']['RecMemberCdAMG1'][i]  = float_read(ln[3])
        fst_vt['HydroDyn']['RecMemberCdAMG2'][i]  = float_read(ln[4])
        fst_vt['HydroDyn']['RecMemberCdB1'][i]    = float_read(ln[5])
        fst_vt['HydroDyn']['RecMemberCdB2'][i]    = float_read(ln[6])
        fst_vt['HydroDyn']['RecMemberCdBMG1'][i]  = float_read(ln[7])
        fst_vt['HydroDyn']['RecMemberCdBMG2'][i]  = float_read(ln[8])
        fst_vt['HydroDyn']['RecMemberCaA1'][i]    = float_read(ln[9])
        fst_vt['HydroDyn']['RecMemberCaA2'][i]    = float_read(ln[10])
        fst_vt['HydroDyn']['RecMemberCaAMG1'][i]  = float_read(ln[11])
        fst_vt['HydroDyn']['RecMemberCaAMG2'][i]  = float_read(ln[12])
        fst_vt['HydroDyn']['RecMemberCaB1'][i]    = float_read(ln[13])
        fst_vt['HydroDyn']['RecMemberCaB2'][i]    = float_read(ln[14])
        fst_vt['HydroDyn']['RecMemberCaBMG1'][i]  = float_read(ln[15])
        fst_vt['HydroDyn']['RecMemberCaBMG2'][i]  = float_read(ln[16])
        fst_vt['HydroDyn']['RecMemberCp1'][i]     = float_read(ln[17])
        fst_vt['HydroDyn']['RecMemberCp2'][i]     = float_read(ln[18])
        fst_vt['HydroDyn']['RecMemberCpMG1'][i]   = float_read(ln[19])
        fst_vt['HydroDyn']['RecMemberCpMG2'][i]   = float_read(ln[20])
        fst_vt['HydroDyn']['RecMemberAxCd1'][i]   = float_read(ln[21])
        fst_vt['HydroDyn']['RecMemberAxCd2'][i]   = float_read(ln[22])
        fst_vt['HydroDyn']['RecMemberAxCdMG1'][i] = float_read(ln[23])
        fst_vt['HydroDyn']['RecMemberAxCdMG2'][i] = float_read(ln[24])
        fst_vt['HydroDyn']['RecMemberAxCa1'][i]   = float_read(ln[25])
        fst_vt['HydroDyn']['RecMemberAxCa2'][i]   = float_read(ln[26])
        fst_vt['HydroDyn']['RecMemberAxCaMG1'][i] = float_read(ln[27])
        fst_vt['HydroDyn']['RecMemberAxCaMG2'][i] = float_read(ln[28])
        fst_vt['HydroDyn']['RecMemberAxCp1'][i]   = float_read(ln[29])
        fst_vt['HydroDyn']['RecMemberAxCp2'][i]   = float_read(ln[30])
        fst_vt['HydroDyn']['RecMemberAxCpMG1'][i] = float_read(ln[31])
        fst_vt['HydroDyn']['RecMemberAxCpMG2'][i] = float_read(ln[32])
        fst_vt['HydroDyn']['RecMemberCb1'][i]     = float_read(ln[33])
        fst_vt['HydroDyn']['RecMemberCb2'][i]     = float_read(ln[34])
        fst_vt['HydroDyn']['RecMemberCbMG1'][i]   = float_read(ln[35])
        fst_vt['HydroDyn']['RecMemberCbMG2'][i]   = float_read(ln[36])

    #MEMBERS
    f.readline()
    fst_vt['HydroDyn']['NMembers']    = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['MemberID']    = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MJointID1']   = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MJointID2']   = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MPropSetID1'] = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MPropSetID2'] = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MSecGeom']    = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MSpinOrient'] = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MDivSize']    = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MCoefMod']    = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['MHstLMod']    = [None]*fst_vt['HydroDyn']['NMembers']
    fst_vt['HydroDyn']['PropPot']     = [None]*fst_vt['HydroDyn']['NMembers']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NMembers']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['MemberID'][i]    = int(ln[0])
        fst_vt['HydroDyn']['MJointID1'][i]   = int(ln[1])
        fst_vt['HydroDyn']['MJointID2'][i]   = int(ln[2])
        fst_vt['HydroDyn']['MPropSetID1'][i] = int(ln[3])
        fst_vt['HydroDyn']['MPropSetID2'][i] = int(ln[4])
        fst_vt['HydroDyn']['MSecGeom'][i]    = int(ln[5])
        fst_vt['HydroDyn']['MSpinOrient'][i] = float(ln[6])
        fst_vt['HydroDyn']['MDivSize'][i]    = float(ln[7])
        fst_vt['HydroDyn']['MCoefMod'][i]    = int(ln[8])
        fst_vt['HydroDyn']['MHstLMod'][i]    = int(ln[9])
        fst_vt['HydroDyn']['PropPot'][i]     = bool_read(ln[10])

    #FILLED MEMBERS
    f.readline()
    fst_vt['HydroDyn']['NFillGroups'] = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['FillNumM']    = [None]*fst_vt['HydroDyn']['NFillGroups']
    fst_vt['HydroDyn']['FillMList']   = [None]*fst_vt['HydroDyn']['NFillGroups']
    fst_vt['HydroDyn']['FillFSLoc']   = [None]*fst_vt['HydroDyn']['NFillGroups']
    fst_vt['HydroDyn']['FillDens']    = [None]*fst_vt['HydroDyn']['NFillGroups']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NFillGroups']):
        ln = f.readline().split()
        n_fill =  int(ln[0])
        fst_vt['HydroDyn']['FillNumM'][i]  = n_fill
        fst_vt['HydroDyn']['FillMList'][i] = [int(j) for j in ln[1:1+n_fill]]
        fst_vt['HydroDyn']['FillFSLoc'][i] = float(ln[n_fill+1])
        if ln[n_fill+2] == 'DEFAULT':
            fst_vt['HydroDyn']['FillDens'][i]  = 'DEFAULT'
        else:
            fst_vt['HydroDyn']['FillDens'][i]  = float(ln[n_fill+2])

    #MARINE GROWTH
    f.readline()
    fst_vt['HydroDyn']['NMGDepths'] = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['MGDpth']    = [None]*fst_vt['HydroDyn']['NMGDepths']
    fst_vt['HydroDyn']['MGThck']    = [None]*fst_vt['HydroDyn']['NMGDepths']
    fst_vt['HydroDyn']['MGDens']    = [None]*fst_vt['HydroDyn']['NMGDepths']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NMGDepths']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['MGDpth'][i] = float(ln[0])
        fst_vt['HydroDyn']['MGThck'][i] = float(ln[1])
        fst_vt['HydroDyn']['MGDens'][i] = float(ln[2])

    #MEMBER OUTPUT LIST
    f.readline()
    fst_vt['HydroDyn']['NMOutputs'] = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['MemberID_out']  = [None]*fst_vt['HydroDyn']['NMOutputs']
    fst_vt['HydroDyn']['NOutLoc']   = [None]*fst_vt['HydroDyn']['NMOutputs']
    fst_vt['HydroDyn']['NodeLocs']  = [None]*fst_vt['HydroDyn']['NMOutputs']
    ln = f.readline().split()
    ln = f.readline().split()
    for i in range(fst_vt['HydroDyn']['NMOutputs']):
        ln = f.readline().split()
        fst_vt['HydroDyn']['MemberID_out'][i] = int(ln[0])
        fst_vt['HydroDyn']['NOutLoc'][i]  = int(ln[1])
        fst_vt['HydroDyn']['NodeLocs'][i] = float(ln[2])

    #JOINT OUTPUT LIST
    f.readline()
    fst_vt['HydroDyn']['NJOutputs'] = int_read(f.readline().split()[0])
    if int(fst_vt['HydroDyn']['NJOutputs']) > 0:
        fst_vt['HydroDyn']['JOutLst']   = [int(idx.strip()) for idx in f.readline().split('JOutLst')[0].split(',')]
    else:
        f.readline()
        fst_vt['HydroDyn']['JOutLst']   = [0]

    #OUTPUT
    f.readline()
    fst_vt['HydroDyn']['HDSum']     = bool_read(f.readline().split()[0])
    fst_vt['HydroDyn']['OutAll']    = bool_read(f.readline().split()[0])
    fst_vt['HydroDyn']['OutSwtch']  = int_read(f.readline().split()[0])
    fst_vt['HydroDyn']['OutFmt']    = quoted_read(f.readline().split()[0])
    fst_vt['HydroDyn']['OutSFmt']   = quoted_read(f.readline().split()[0])

    # HydroDyn Outlist
    f.readline()
    read_outlist(fst_vt, f, 'HydroDyn')

    f.close()


def write_HydroDyn(fst_vt, *, FAST_runDirectory, FAST_namingOut):

    # Generate HydroDyn input file
    fst_vt['Fst']['HydroFile'] = FAST_namingOut + '_HydroDyn.dat'
    hd_file = os.path.join(FAST_runDirectory, fst_vt['Fst']['HydroFile'])
    f = open(hd_file, 'w')

    f.write('------- HydroDyn Input File --------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['Echo'], 'Echo', '- Echo the input file data (flag)\n'))
    f.write('---------------------- FLOATING PLATFORM --------------------------------------- [only ExctnDisp, ExctnCutOff, PtfmYMod, PtfmRefY, and PtfmYCutOff used with WaveMod=6]\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['PotMod'], 'PotMod', '- Potential-flow model {0: none=no potential flow, 1: frequency-to-time-domain transforms based on WAMIT output, 2: fluid-impulse theory (FIT)} (switch)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['ExctnMod'], 'ExctnMod', '- Wave-excitation model {0: no wave-excitation calculation, 1: DFT, 2: state-space} (switch) [only used when PotMod=1; STATE-SPACE REQUIRES *.ssexctn INPUT FILE]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['ExctnDisp'], 'ExctnDisp','- Method of computing Wave Excitation {0: use undisplaced position, 1: use displaced position, 2: use low-pass filtered displaced position} [used by potential flow when PotMod=1, ExctnMod>0, and SeaState\'s WaveMod>0; also used by strip theory when WaveDisp=0] (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['ExctnCutOff'], 'ExctnCutOff','- Cutoff (corner) frequency of the low-pass time-filtered displaced position (Hz) [>0.0; only used when ExctnDisp=2]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['PtfmYMod'], 'PtfmYMod', '- Model for large platform yaw offset {0: Static reference yaw offset based on PtfmRefY, 1: dynamic reference yaw offset based on low-pass filtering the PRP yaw motion with cutoff frequency PtfmYCutOff} (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['PtfmRefY'], 'PtfmRefY', '- Constant (if PtfmYMod=0) or initial (if PtfmYMod=1) platform reference yaw offset (deg)\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['PtfmYCutOff'], 'PtfmYCutOff', '- Cutoff frequency for the low-pass filtering of PRP yaw motion when PtfmYMod=1 [unused when PtfmYMod=0] (Hz)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['NExctnHdg'], 'NExctnHdg', '- Number of evenly distributed platform yaw/heading angles over the range of [-180, 180) deg for which the wave excitation shall be computed [only used when PtfmYMod=1] (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['RdtnMod'], 'RdtnMod', '- Radiation memory-effect model {0: no memory-effect calculation, 1: convolution, 2: state-space} (switch) [only used when PotMod=1; STATE-SPACE REQUIRES *.ss INPUT FILE]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['RdtnTMax'], 'RdtnTMax', '- Analysis time for wave radiation kernel calculations (sec) [only used when PotMod=1 and RdtnMod>0; determines RdtnDOmega=Pi/RdtnTMax in the cosine transform; MAKE SURE THIS IS LONG ENOUGH FOR THE RADIATION IMPULSE RESPONSE FUNCTIONS TO DECAY TO NEAR-ZERO FOR THE GIVEN PLATFORM!]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['RdtnDT'], 'RdtnDT', '- Time step for wave radiation kernel calculations (sec) [only used when PotMod=1 and ExctnMod>0 or RdtnMod>0; DT<=RdtnDT<=0.1 recommended; determines RdtnOmegaMax=Pi/RdtnDT in the cosine transform]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['NBody'], 'NBody', '- Number of WAMIT bodies to be used (-) [>=1; only used when PotMod=1. If NBodyMod=1, the WAMIT data contains a vector of size 6*NBody x 1 and matrices of size 6*NBody x 6*NBody; if NBodyMod>1, there are NBody sets of WAMIT data each with a vector of size 6 x 1 and matrices of size 6 x 6]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['NBodyMod'], 'NBodyMod', '- Body coupling model {1: include coupling terms between each body and NBody in HydroDyn equals NBODY in WAMIT, 2: neglect coupling terms between each body and NBODY=1 with XBODY=0 in WAMIT, 3: Neglect coupling terms between each body and NBODY=1 with XBODY=/0 in WAMIT} (switch) [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format('"{}"'.format('", "'.join(fst_vt['HydroDyn']['PotFile'])), 'PotFile', '- Root name of potential-flow model data; WAMIT output files containing the linear, nondimensionalized, hydrostatic restoring matrix (.hst), frequency-dependent hydrodynamic added mass matrix and damping matrix (.1), and frequency- and direction-dependent wave excitation force vector per unit wave amplitude (.3 if FKMod=0 and .3sc if FKMod=1) (quoted string) [1 to NBody if NBodyMod>1] [MAKE SURE THE FREQUENCIES INHERENT IN THESE WAMIT FILES SPAN THE PHYSICALLY-SIGNIFICANT RANGE OF FREQUENCIES FOR THE GIVEN PLATFORM; THEY MUST CONTAIN THE ZERO- AND INFINITE-FREQUENCY LIMITS!]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['WAMITULEN']]), 'WAMITULEN', '- Characteristic body length scale used to redimensionalize WAMIT output (meters) [1 to NBody if NBodyMod>1] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmRefxt']]), 'PtfmRefxt', '- The xt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmRefyt']]), 'PtfmRefyt', '- The yt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmRefzt']]), 'PtfmRefzt', '- The zt offset of the body reference point(s) from (0,0,0) (meters) [1 to NBody] [only used when PotMod=1. If NBodyMod=2,PtfmRefzt=0.0]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmRefztRot']]), 'PtfmRefztRot', '- The rotation about zt of the body reference frame(s) from xt/yt (degrees) [1 to NBody] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmVol0']]), 'PtfmVol0', '- Displaced volume of water when the body is in its undisplaced position (m^3) [1 to NBody] [only used when PotMod=1; USE THE SAME VALUE COMPUTED BY WAMIT AS OUTPUT IN THE .OUT FILE!]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmCOBxt']]), 'PtfmCOBxt', '- The xt offset of the center of buoyancy (COB) from (0,0) (meters) [1 to NBody] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['PtfmCOByt']]), 'PtfmCOByt', '- The yt offset of the center of buoyancy (COB) from (0,0) (meters) [1 to NBody] [only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['NAddDOF']]), 'NAddDOF', '- Number of additional generalized DOF of each WAMIT body (-) [1 to NBody] [>=0; =0 if NBody>1; only used when PotMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join([f'{val}' for val in fst_vt['HydroDyn']['FKMod']]) if isinstance(fst_vt['HydroDyn']['FKMod'], list) else fst_vt['HydroDyn']['FKMod'], 'FKMod', '- Nonlinear Froude-Krylov and hydrostatic load model {0: none, 1: nonlinear F-K and hydrostatics} (switch) [1 to NBody if NBodyMod>1; only used when PotMod=1; must provide GeoFile if FKMod=1]\n'))
    f.write('{:<22} {:<11} {:}'.format('"{}"'.format('", "'.join(fst_vt['HydroDyn']['GeoFile']) if isinstance(fst_vt['HydroDyn']['GeoFile'], list) else fst_vt['HydroDyn']['GeoFile']), 'GeoFile', '- Full name(s) of geometry file (ASCII STL format) for nonlinear Froude-Krylov and hydrostatic load integration [1 to NBody; only used when PotMod=1 and when the corresponding FKMod=1]\n'))

    f.write('---------------------- 2ND-ORDER FLOATING PLATFORM FORCES ---------------------- [unused with WaveMod=0 or 6, or PotMod=0 or 2]\n')
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['MnDrift'], 'MnDrift', "- Mean-drift 2nd-order forces computed                                       {0: None; [7, 8, 9, 10, 11, or 12]: WAMIT file to use} [Only one of MnDrift, NewmanApp, or DiffQTF can be non-zero]\n"))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['NewmanApp'], 'NewmanApp', "- Mean- and slow-drift 2nd-order forces computed with Newman's approximation {0: None; [7, 8, 9, 10, 11, or 12]: WAMIT file to use} [Only one of MnDrift, NewmanApp, or DiffQTF can be non-zero. Used only when WaveDirMod=0]\n"))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['DiffQTF'], 'DiffQTF', "- Full difference-frequency 2nd-order forces computed with full QTF          {0: None; [10, 11, or 12]: WAMIT file to use}          [Only one of MnDrift, NewmanApp, or DiffQTF can be non-zero]\n"))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['SumQTF'], 'SumQTF', "- Full summation -frequency 2nd-order forces computed with full QTF          {0: None; [10, 11, or 12]: WAMIT file to use}\n"))
    f.write('---------------------- PLATFORM ADDITIONAL STIFFNESS AND DAMPING  -------------- [unused with PotMod=0 or 2]\n')
    for j in range(6):
        if type(fst_vt['HydroDyn']['AddF0'][j]) == float:
            ln = '{:14}   '.format(fst_vt['HydroDyn']['AddF0'][j])  
        elif type(fst_vt['HydroDyn']['AddF0'][j]) in [list, np.ndarray]:
            ln = '{:14}   '.format(' '.join([f'{val}' for val in fst_vt['HydroDyn']['AddF0'][j]]))
        else:
            raise Exception("Check type of fst_vt['HydroDyn']['AddF0']")
            
        if j == 0:
            ln = ln + 'AddF0    - Additional preload (N, N-m) [If NBodyMod=1, one size 6*NBody x 1 vector; if NBodyMod>1, NBody size 6 x 1 vectors]\n'
        else:
            ln = ln + '\n'
        f.write(ln)
    for j in range(6):
        try:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddCLin'][j,:]])
        except:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddCLin'][j]])
        if j == 0:
            ln = ln + "   AddCLin  - Additional linear stiffness (N/m, N/rad, N-m/m, N-m/rad) [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]\n"
        else:
            ln = ln  + "\n"
        f.write(ln)
    for j in range(6):
        try:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddBLin'][j,:]])
        except:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddBLin'][j]])
        if j == 0:
            ln = ln + "   AddBLin  - Additional linear damping(N/(m/s), N/(rad/s), N-m/(m/s), N-m/(rad/s)) [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]\n"
        else:
            ln = ln  + "\n"
        f.write(ln)
    for j in range(6):
        try:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddBQuad'][j,:]])
        except:
            ln = " ".join(['{:14}'.format(i) for i in fst_vt['HydroDyn']['AddBQuad'][j]])
        if j == 0:
            ln = ln + "   AddBQuad - Additional quadratic drag(N/(m/s)^2, N/(rad/s)^2, N-m(m/s)^2, N-m/(rad/s)^2) [If NBodyMod=1, one size 6*NBody x 6*NBody matrix; if NBodyMod>1, NBody size 6 x 6 matrices]\n"
        else:
            ln = ln  + "\n"
        f.write(ln)

    f.write('---------------------- STRIP THEORY OPTIONS --------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['WaveDisp'], 'WaveDisp', '- Method of displacing strip-theory members and joints {0: use potential-flow consistent displacement, 1: use exact instantaneous displacement} (switch)\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['HstMod'], 'HstMod', '- Method of computing hydrostatic loads. (0: Up to the still water level. 1: Up to the instantaneous free surface) [overwrite to 0 when WaveStMod = 0 in SeaState]]\n'))
        
    f.write('---------------------- AXIAL COEFFICIENTS --------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['NAxCoef'], 'NAxCoef', '- Number of axial coefficients (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['AxCoefID', 'AxCd', 'AxCa', 'AxCp', 'AxFDMod', 'AxVnCOff', 'AxFDLoFSc']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(-)','(-)','(-)','(switch)','(Hz)','(-)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NAxCoef']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['AxCoefID'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxCd'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxCa'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxCp'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxFDMod'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxVnCOff'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['AxFDLoFSc'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- MEMBER JOINTS -------------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['NJoints'], 'NJoints', '- Number of joints (-)   [must be exactly 0 or at least 2]\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['JointID', 'Jointxi', 'Jointyi', 'Jointzi', 'JointAxID', 'JointOvrlp']])+'  ! [JointOvrlp= 0: do nothing at joint, 1: eliminate overlaps by calculating super member]\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(m)', '(m)', '(m)', '(-)', '(switch)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NJoints']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['JointID'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['Jointxi'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['Jointyi'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['Jointzi'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['JointAxID'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['JointOvrlp'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- CYLINDRICAL MEMBER CROSS-SECTION PROPERTIES -------------------------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NPropSetsCyl'], 'NPropSetsCyl', '- Number of cylindrical member property sets (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'PropD', 'PropThck']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(m)', '(m)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NPropSetsCyl']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['CylPropSetID'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylPropD'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylPropThck'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- RECTANGULAR MEMBER CROSS-SECTION PROPERTIES -------------------------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NPropSetsRec'], 'NPropSetsRec', '- Number of rectangular member property sets (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['PropSetID', 'PropA', 'PropB', 'PropThck']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(m)', '(m)', '(m)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NPropSetsRec']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['RecPropSetID'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecPropA'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecPropB'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecPropThck'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- SIMPLE CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 1) --------------\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['SimplCd', 'SimplCdMG', 'SimplCa', 'SimplCaMG', 'SimplCp', 'SimplCpMG', 'SimplAxCd', 'SimplAxCdMG', 'SimplAxCa', 'SimplAxCaMG', 'SimplAxCp', 'SimplAxCpMG', 'SimplCb', 'SimplCbMG']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)']*14])+'\n')
    ln = []
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCd']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCdMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCa']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCaMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCp']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCpMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCd']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCdMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCa']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCaMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCp']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplAxCpMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCb']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylSimplCbMG']))
    f.write(" ".join(ln) + '\n')
    f.write('---------------------- SIMPLE RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 1) --------------\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['SimplCdA', 'SimplCdAMG', 'SimplCdB', 'SimplCdBMG', 'SimplCaA', 'SimplCaAMG', 'SimplCaB', 'SimplCaBMG', 'SimplCp', 'SimplCpMG', 'SimplAxCd', 'SimplAxCdMG', 'SimplAxCa', 'SimplAxCaMG', 'SimplAxCp', 'SimplAxCpMG', 'SimplCb', 'SimplCbMG']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)']*18])+'\n')
    ln = []
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCdA']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCdAMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCdB']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCdBMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCaA']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCaAMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCaB']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCaBMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCp']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCpMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCd']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCdMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCa']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCaMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCp']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplAxCpMG']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCb']))
    ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecSimplCbMG']))
    f.write(" ".join(ln) + '\n')
    f.write('---------------------- DEPTH-BASED CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 2) ---------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NCoefDpthCyl'], 'NCoefDpthCyl', '- Number of depth-dependent cylindrical-member coefficients (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['Dpth', 'DpthCd', 'DpthCdMG', 'DpthCa', 'DpthCaMG', 'DpthCp', 'DpthCpMG', 'DpthAxCd', 'DpthAxCdMG', 'DpthAxCa', 'DpthAxCaMG', 'DpthAxCp', 'DpthAxCpMG', 'DpthCb', 'DpthCbMG']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(m)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NCoefDpthCyl']):
        ln = []
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpth'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCd'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCdMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCa'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCaMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCp'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCpMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCd'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCdMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCa'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCaMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCp'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthAxCpMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCb'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylDpthCbMG'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- DEPTH-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 2) ---------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NCoefDpthRec'], 'NCoefDpthRec', '- Number of depth-dependent rectangular-member coefficients (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['Dpth', 'DpthCdA', 'DpthCdAMG', 'DpthCdB', 'DpthCdBMG', 'DpthCaA', 'DpthCaAMG', 'DpthCaB', 'DpthCaBMG', 'DpthCp', 'DpthCpMG', 'DpthAxCd', 'DpthAxCdMG', 'DpthAxCa', 'DpthAxCaMG', 'DpthAxCp', 'DpthAxCpMG', 'DpthCb', 'DpthCbMG']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(m)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)', '(-)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NCoefDpthRec']):
        ln = []
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpth'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCdA'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCdAMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCdB'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCdBMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCaA'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCaAMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCaB'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCaBMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCp'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCpMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCd'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCdMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCa'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCaMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCp'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthAxCpMG'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCb'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecDpthCbMG'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- MEMBER-BASED CYLINDRICAL-MEMBER HYDRODYNAMIC COEFFICIENTS (model 3) --------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NCoefMembersCyl'], 'NCoefMembersCyl', '- Number of member-based cylindrical-member coefficients (-)\n'))
    mem_coeff_names = ['MemberID', 'MemberCd1', 'MemberCd2', 'MemberCdMG1', 'MemberCdMG2', 'MemberCa1', 'MemberCa2', 'MemberCaMG1', 'MemberCaMG2', 'MemberCp1', 'MemberCp2', 'MemberCpMG1', 'MemberCpMG2', 'MemberAxCd1', 'MemberAxCd2', 'MemberAxCdMG1', 'MemberAxCdMG2', 'MemberAxCa1', 'MemberAxCa2', 'MemberAxCaMG1', 'MemberAxCaMG2', 'MemberAxCp1', 'MemberAxCp2', 'MemberAxCpMG1', 'MemberAxCpMG2','MemberCb1','MemberCb2','MemberCbMG1','MemberCbMG2']
    f.write(" ".join(['{:^11s}'.format(i) for i in mem_coeff_names])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)']*len(mem_coeff_names)])+'\n')
    for i in range(fst_vt['HydroDyn']['NCoefMembersCyl']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MemberID_HydCCyl'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCd1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCd2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCdMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCdMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCa1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCa2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCaMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCaMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCp1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCp2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCpMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCpMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCd1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCd2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCdMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCdMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCa1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCa2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCaMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCaMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCp1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCp2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCpMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberAxCpMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCb1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCb2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCbMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['CylMemberCbMG2'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('---------------------- MEMBER-BASED RECTANGULAR-MEMBER HYDRODYNAMIC COEFFICIENTS (model 3) --------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NCoefMembersRec'], 'NCoefMembersRec', '- Number of member-based rectangular-member coefficients (-)\n'))
    mem_coeff_names = ['MemberID', 'MemberCdA1', 'MemberCdA2', 'MemberCdAMG1', 'MemberCdAMG2', 'MemberCdB1', 'MemberCdB2', 'MemberCdBMG1', 'MemberCdBMG2', 'MemberCaA1', 'MemberCaA2', 'MemberCaAMG1', 'MemberCaAMG2', 'MemberCaB1', 'MemberCaB2', 'MemberCaBMG1', 'MemberCaBMG2', 'MemberCp1', 'MemberCp2', 'MemberCpMG1', 'MemberCpMG2', 'MemberAxCd1', 'MemberAxCd2', 'MemberAxCdMG1', 'MemberAxCdMG2', 'MemberAxCa1', 'MemberAxCa2', 'MemberAxCaMG1', 'MemberAxCaMG2', 'MemberAxCp1', 'MemberAxCp2', 'MemberAxCpMG1', 'MemberAxCpMG2','MemberCb1','MemberCb2','MemberCbMG1','MemberCbMG2']
    f.write(" ".join(['{:^11s}'.format(i) for i in mem_coeff_names])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)']*len(mem_coeff_names)])+'\n')
    for i in range(fst_vt['HydroDyn']['NCoefMembersRec']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MemberID_HydCRec'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdA1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdA2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdAMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdAMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdB1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdB2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdBMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCdBMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaA1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaA2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaAMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaAMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaB1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaB2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaBMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCaBMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCp1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCp2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCpMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCpMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCd1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCd2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCdMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCdMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCa1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCa2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCaMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCaMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCp1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCp2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCpMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberAxCpMG2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCb1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCb2'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCbMG1'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['RecMemberCbMG2'][i]))
        f.write(" ".join(ln) + '\n')
    f.write('-------------------- MEMBERS -------------------------------------------------\n')
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NMembers'], 'NMembers', '- Number of members (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['MemberID', 'MJointID1', 'MJointID2', 'MPropSetID1', 'MPropSetID2', 'MSecGeom', 'MSpinOrient', 'MDivSize', 'MCoefMod', 'MHstLMod', 'PropPot']])+' !  [MCoefMod=1: use simple coeff table, 2: use depth-based coeff table, 3: use member-based coeff table] [ PropPot/=0 if member is modeled with potential-flow theory]\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(-)', '(-)', '(-)', '(-)', '(switch)', '(deg)', '(m)', '(switch)', '(switch)', '(flag)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NMembers']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MemberID'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MJointID1'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MJointID2'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MPropSetID1'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MPropSetID2'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MSecGeom'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['MSpinOrient'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['MDivSize'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MCoefMod'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MHstLMod'][i]))
        ln.append('{!s:^11}'.format(fst_vt['HydroDyn']['PropPot'][i]))
        f.write(" ".join(ln) + '\n')
    f.write("---------------------- FILLED MEMBERS ------------------------------------------\n")
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NFillGroups'], 'NFillGroups', '- Number of filled member groups (-) [If FillDens = DEFAULT, then FillDens = WtrDens; FillFSLoc is related to MSL2SWL]\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['FillNumM', 'FillMList', 'FillFSLoc', 'FillDens']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)', '(-)', '(m)', '(kg/m^3)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NFillGroups']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['FillNumM'][i]))
        ln.append(" ".join(['%d'%j for j in fst_vt['HydroDyn']['FillMList'][i]]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['FillFSLoc'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['FillDens'][i]))
        f.write(" ".join(ln) + '\n')
    f.write("---------------------- MARINE GROWTH -------------------------------------------\n")
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NMGDepths'], 'NMGDepths', '- Number of marine-growth depths specified (-)\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['MGDpth', 'MGThck', 'MGDens']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(m)', '(m)', '(kg/m^3)']])+'\n')
    for i in range(fst_vt['HydroDyn']['NMGDepths']):
        ln = []
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['MGDpth'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['MGThck'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['MGDens'][i]))
        f.write(" ".join(ln) + '\n')
    f.write("---------------------- MEMBER OUTPUT LIST --------------------------------------\n")
    f.write('{:<11d} {:<11} {:}'.format(fst_vt['HydroDyn']['NMOutputs'], 'NMOutputs', '- Number of member outputs (-) [must be <=99]\n'))
    f.write(" ".join(['{:^11s}'.format(i) for i in ['MemberID_out', 'NOutLoc', 'NodeLocs  [NOutLoc < 10; node locations are normalized distance from the start of the member, and must be >=0 and <= 1] [unused if NMOutputs=0]']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)']*3])+'\n')
    for i in range(fst_vt['HydroDyn']['NMOutputs']):
        ln = []
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['MemberID_out'][i]))
        ln.append('{:^11d}'.format(fst_vt['HydroDyn']['NOutLoc'][i]))
        ln.append('{:^11}'.format(fst_vt['HydroDyn']['NodeLocs'][i]))
        f.write(" ".join(ln) + '\n')
    f.write("---------------------- JOINT OUTPUT LIST ---------------------------------------\n")
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['NJOutputs'], 'NJOutputs', '- Number of joint outputs [Must be < 10]\n'))
    f.write('{:<22} {:<11} {:}'.format(" ".join(["%d"%i for i in fst_vt['HydroDyn']['JOutLst']]), 'JOutLst', '- List of JointIDs which are to be output (-)[unused if NJOutputs=0]\n'))
    f.write("---------------------- OUTPUT --------------------------------------------------\n")
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['HDSum'], 'HDSum', '- Output a summary file [flag]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['OutAll'], 'OutAll', '- Output all user-specified member and joint loads (only at each member end, not interior locations) [flag]\n'))
    f.write('{:<22d} {:<11} {:}'.format(fst_vt['HydroDyn']['OutSwtch'], 'OutSwtch', '- Output requested channels to: [1=Hydrodyn.out, 2=GlueCode.out, 3=both files]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['OutFmt'], 'OutFmt', '- Output format for numerical results (quoted string) [not checked for validity!]\n'))
    f.write('{:<22} {:<11} {:}'.format(fst_vt['HydroDyn']['OutSFmt'], 'OutSFmt', '- Output format for header strings (quoted string) [not checked for validity!]\n'))
    f.write('---------------------- OUTPUT CHANNELS -----------------------------------------\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['HydroDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
            
    f.write('END of output channels and end of file. (the word "END" must appear in the first 3 columns of this line)\n')
        
    f.close()
