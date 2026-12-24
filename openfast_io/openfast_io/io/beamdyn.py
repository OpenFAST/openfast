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

from openfast_io.parsing import bool_read, float_default_out, float_read, int_default_out, int_read, quoted_read
from openfast_io.io.outlist import get_outlist, read_outlist
import os
import numpy as np


def read_BeamDyn(fst_vt, bd_file, BladeNumber=0):

    # If BladeNumber is 0 or not specified, assuming all the blades are the same

    # BeamDyn Input File
    f = open(bd_file)
    f.readline()
    f.readline()
    f.readline()
    # ---------------------- SIMULATION CONTROL --------------------------------------
    fst_vt['BeamDyn'][BladeNumber]['Echo']             = bool_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['QuasiStaticInit']  = bool_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['rhoinf']           = float_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['quadrature']       = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['refine']           = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['n_fact']           = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['DTBeam']           = float_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['load_retries']     = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['NRMax']            = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['stop_tol']         = float_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['tngt_stf_fd']      = bool_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['tngt_stf_comp']    = bool_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['tngt_stf_pert']    = float_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['tngt_stf_difftol'] = float_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['RotStates']        = bool_read(f.readline().split()[0])
    f.readline()
    #---------------------- GEOMETRY PARAMETER --------------------------------------
    fst_vt['BeamDyn'][BladeNumber]['member_total']     = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['kp_total']         = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['members']          = []
    for i in range(fst_vt['BeamDyn'][BladeNumber]['member_total']):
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

        fst_vt['BeamDyn'][BladeNumber]['members'].append(member_i)
    #---------------------- MESH PARAMETER ------------------------------------------
    f.readline()
    fst_vt['BeamDyn'][BladeNumber]['order_elem']  = int_read(f.readline().split()[0])
    #---------------------- MATERIAL PARAMETER --------------------------------------
    f.readline()
    fst_vt['BeamDyn'][BladeNumber]['BldFile']     = f.readline().split()[0].replace('"','').replace("'",'')
    #---------------------- OUTPUTS -------------------------------------------------
    f.readline()
    fst_vt['BeamDyn'][BladeNumber]['SumPrint']    = bool_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['OutFmt']      = quoted_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['NNodeOuts']   = int_read(f.readline().split()[0])
    fst_vt['BeamDyn'][BladeNumber]['OutNd']       = [idx.strip() for idx in f.readline().split('OutNd')[0].split(',')]
    # BeamDyn Outlist
    f.readline()
        
    read_outlist(fst_vt, f,'BeamDyn')

    # BeamDyn optional outlist
    try:
        f.readline()
        # fst_vt['BeamDyn']['BldNd_BladesOut']    = int(f.readline().split()[0])
        fst_vt['BeamDyn'][BladeNumber]['BldNd_BlOutNd']    = f.readline().split()[0]

        f.readline()

        read_outlist(fst_vt, f,'BeamDyn_Nodes')
    except:
        # The optinal outlist does not exist.
        None

    f.close()

    beamdyn_blade_file = os.path.join(os.path.dirname(bd_file), fst_vt['BeamDyn'][BladeNumber]['BldFile'])
    read_BeamDynBlade(fst_vt, beamdyn_blade_file, BladeNumber)


def write_BeamDyn(fst_vt, bldInd=None, *, FAST_runDirectory, FAST_namingOut):

    # if we have bldInd is None, 
    if bldInd is None:

        fst_vt['BeamDyn']['BldFile'] = FAST_namingOut + '_BeamDyn_Blade.dat'
        bd_dict = fst_vt['BeamDyn']
        beamdyn_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['BDBldFile(1)'])
    else:
        fst_vt['BeamDyn'][bldInd]['BldFile'] = FAST_namingOut + '_BeamDyn_Blade_%d.dat'%(bldInd+1)
        bd_dict = fst_vt['BeamDyn'][bldInd]
        beamdyn_file = os.path.join(FAST_runDirectory,fst_vt['Fst']['BDBldFile(%s)'%(bldInd+1)])


    write_BeamDynBlade(fst_vt, bldInd = bldInd, FAST_runDirectory=FAST_runDirectory)

    f            = open(beamdyn_file, 'w')

    f.write('--------- BEAMDYN with OpenFAST INPUT FILE -------------------------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('---------------------- SIMULATION CONTROL --------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['Echo'], 'Echo', '- Echo input data to "<RootName>.ech" (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['QuasiStaticInit'], 'QuasiStaticInit', '- Use quasistatic pre-conditioning with centripetal accelerations in initialization (flag) [dynamic solve only]\n'))
    f.write('{:<22} {:<11} {:}'.format(bd_dict['rhoinf'], 'rhoinf', '- Numerical damping parameter for generalized-alpha integrator\n'))
    f.write('{:<22d} {:<11} {:}'.format(bd_dict['quadrature'], 'quadrature', '- Quadrature method: 1=Gaussian; 2=Trapezoidal (switch)\n'))
    f.write('{:<22} {:<11} {:}'.format(bd_dict['refine'], 'refine', '- Refinement factor for trapezoidal quadrature (-) [DEFAULT = 1; used only when quadrature=2]\n'))
    f.write('{:<22} {:<11} {:}'.format(bd_dict['n_fact'], 'n_fact', '- Factorization frequency for the Jacobian in N-R iteration(-) [DEFAULT = 5]\n'))
    f.write(float_default_out(bd_dict['DTBeam']) + '   {:<11} {:}'.format('DTBeam', '- Time step size (s).\n'))
    f.write(int_default_out(bd_dict['load_retries']) + '   {:<11} {:}'.format('load_retries', '- Number of factored load retries before quitting the aimulation [DEFAULT = 20]\n'))
    f.write(int_default_out(bd_dict['NRMax']) + '   {:<11} {:}'.format('NRMax', '- Max number of iterations in Newton-Raphson algorithm (-). [DEFAULT = 10]\n'))
    f.write(float_default_out(bd_dict['stop_tol']) + '   {:<11} {:}'.format('stop_tol', '- Tolerance for stopping criterion (-) [DEFAULT = 1E-5]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['tngt_stf_fd'], 'tngt_stf_fd', '- Use finite differenced tangent stiffness matrix? (flag)\n'))
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['tngt_stf_comp'], 'tngt_stf_comp', '- Compare analytical finite differenced tangent stiffness matrix? (flag)\n'))
    f.write(float_default_out(bd_dict['tngt_stf_pert']) + '   {:<11} {:}'.format('tngt_stf_pert', '- Perturbation size for finite differencing (-) [DEFAULT = 1E-6]\n'))
    f.write(float_default_out(bd_dict['tngt_stf_difftol']) + '   {:<11} {:}'.format('tngt_stf_difftol', '- Maximum allowable relative difference between analytical and fd tangent stiffness (-); [DEFAULT = 0.1]\n'))
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['RotStates'], 'RotStates', '- Orient states in the rotating frame during linearization? (flag) [used only when linearizing]\n'))
    f.write('---------------------- GEOMETRY PARAMETER --------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(bd_dict['member_total'], 'member_total', '- Total number of members (-)\n'))
    f.write('{:<22d} {:<11} {:}'.format(bd_dict['kp_total'], 'kp_total', '- Total number of key points (-) [must be at least 3]\n'))
    for i in range(bd_dict['member_total']):
        mem = bd_dict['members'][i]
        f.write('{:<22} {:<11} {:}'.format(' '.join(['%d'%(i+1),'%d'%len(mem['kp_xr'])]), '', '- Member number; Number of key points in this member\n'))
        f.write(" ".join(['{:^21s}'.format(i) for i in ['kp_xr', 'kp_yr', 'kp_zr', 'initial_twist']])+'\n')
        f.write(" ".join(['{:^21s}'.format(i) for i in ['(m)', '(m)', '(m)', '(deg)']])+'\n')
        for j in range(len(mem['kp_xr'])):
            ln = []
            ln.append('{: 2.14e}'.format(mem['kp_xr'][j]))
            ln.append('{: 2.14e}'.format(mem['kp_yr'][j]))
            ln.append('{: 2.14e}'.format(mem['kp_zr'][j]))
            ln.append('{: 2.14e}'.format(mem['initial_twist'][j]))
            f.write(" ".join(ln) + '\n')
    f.write('---------------------- MESH PARAMETER ------------------------------------------\n')
    f.write('{:<22d} {:<11} {:}'.format(bd_dict['order_elem'], 'order_elem', '- Order of interpolation (basis) function (-)\n'))
    f.write('---------------------- MATERIAL PARAMETER --------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format('"'+bd_dict['BldFile']+'"', 'BldFile', '- Name of file containing properties for blade (quoted string)\n'))
    f.write('---------------------- OUTPUTS -------------------------------------------------\n')
    f.write('{!s:<22} {:<11} {:}'.format(bd_dict['SumPrint'], 'SumPrint', '- Print summary data to "<RootName>.sum" (flag)\n'))
    f.write('{:<22} {:<11} {:}'.format('"'+bd_dict['OutFmt']+'"', 'OutFmt', '- Format used for text tabular output, excluding the time channel.\n'))
    f.write('{:<22} {:<11} {:}'.format(bd_dict['NNodeOuts'], 'NNodeOuts', '- Number of nodes to output to file [0 - 9] (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(', '.join(bd_dict['OutNd']), 'OutNd', '- Nodes whose values will be output  (-)\n'))
    f.write('          OutList            - The next line(s) contains a list of output parameters. See OutListParameters.xlsx for a listing of available output channels, (-)\n')
    outlist = get_outlist(fst_vt, fst_vt['outlist'], ['BeamDyn'])
    for channel_list in outlist:
        for i in range(len(channel_list)):
            f.write('"' + channel_list[i] + '"\n')
    f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
                
    # Optional nodal output section
    if 'BldNd_BlOutNd' in bd_dict:
        f.write('====== Outputs for all blade stations (same ending as above for B1N1.... =========================== [optional section]\n')
        # f.write('{:<22d} {:<11} {:}'.format(bd_dict['BldNd_BladesOut'], 'BldNd_BladesOut', '- Number of blades to output all node information at.  Up to number of blades on turbine. (-)\n'))
        f.write('{!s:<22} {:<11} {:}'.format(bd_dict['BldNd_BlOutNd'], 'BldNd_BlOutNd', '- Future feature will allow selecting a portion of the nodes to output.  Not implemented yet. (-)\n'))
        f.write('                   OutList     - The next line(s) contains a list of output parameters.  See OutListParameters.xlsx, BeamDyn_Nodes tab for a listing of available output channels, (-)\n')
            
        opt_outlist = get_outlist(fst_vt, fst_vt['outlist'], ['BeamDyn_Nodes'])      
        for opt_channel_list in opt_outlist:
            for i in range(len(opt_channel_list)):
                f.write('"' + opt_channel_list[i] + '"\n')
        f.write('END of input file (the word "END" must appear in the first 3 columns of the last OutList line)\n')
        
    f.write('---------------------------------------------------------------------------------------')
    f.flush()
    os.fsync(f)
    f.close()


def read_BeamDynBlade(fst_vt, beamdyn_blade_file, BladeNumber=0):
    # if BladeNumber is 0 or not specified, assuming all the blades are the same
    # BeamDyn Blade

    f = open(beamdyn_blade_file)
        
    f.readline()
    f.readline()
    f.readline()
    #---------------------- BLADE PARAMETERS --------------------------------------
    fst_vt['BeamDynBlade'][BladeNumber]['station_total'] = int_read(f.readline().split()[0])
    fst_vt['BeamDynBlade'][BladeNumber]['damp_type']     = int_read(f.readline().split()[0])
    f.readline()
    f.readline()
    f.readline()
    #------ Stiffness-Proportional Damping [used only if damp_type=1] ---------------
    ln = f.readline().split()
    fst_vt['BeamDynBlade'][BladeNumber]['mu1']           = float(ln[0])
    fst_vt['BeamDynBlade'][BladeNumber]['mu2']           = float(ln[1])
    fst_vt['BeamDynBlade'][BladeNumber]['mu3']           = float(ln[2])
    fst_vt['BeamDynBlade'][BladeNumber]['mu4']           = float(ln[3])
    fst_vt['BeamDynBlade'][BladeNumber]['mu5']           = float(ln[4])
    fst_vt['BeamDynBlade'][BladeNumber]['mu6']           = float(ln[5])
    f.readline()
    # ------ Modal Damping [used only if damp_type=2] --------------------------------
    n_modes = int(f.readline().split()[0])
    fst_vt['BeamDynBlade'][BladeNumber]['n_modes']       = n_modes
    fst_vt['BeamDynBlade'][BladeNumber]['zeta']          = np.array(f.readline().strip().replace(',', ' ').split()[:n_modes], dtype=float).tolist()
    f.readline()
    #------ Distributed Properties --------------------------------------------------
        
    fst_vt['BeamDynBlade'][BladeNumber]['radial_stations'] = np.zeros((fst_vt['BeamDynBlade'][BladeNumber]['station_total']))
    fst_vt['BeamDynBlade'][BladeNumber]['beam_stiff']      = np.zeros((fst_vt['BeamDynBlade'][BladeNumber]['station_total'], 6, 6))
    fst_vt['BeamDynBlade'][BladeNumber]['beam_inertia']    = np.zeros((fst_vt['BeamDynBlade'][BladeNumber]['station_total'], 6, 6))
    for i in range(fst_vt['BeamDynBlade'][BladeNumber]['station_total']):
        fst_vt['BeamDynBlade'][BladeNumber]['radial_stations'][i]  = float_read(f.readline().split()[0])
        for j in range(6):
            fst_vt['BeamDynBlade'][BladeNumber]['beam_stiff'][i,j,:] = np.array([float(val) for val in f.readline().strip().split()])
        f.readline()
        for j in range(6):
            fst_vt['BeamDynBlade'][BladeNumber]['beam_inertia'][i,j,:] = np.array([float(val) for val in f.readline().strip().split()])
        f.readline()

    f.close()


def write_BeamDynBlade(fst_vt, bldInd=None, *, FAST_runDirectory):

    if bldInd is None:
        bd_blade_dict = fst_vt['BeamDynBlade']
        bd_blade_file = os.path.abspath(os.path.join(FAST_runDirectory, fst_vt['BeamDyn']['BldFile']))
    else:
        bd_blade_dict = fst_vt['BeamDynBlade'][bldInd]
        bd_blade_file = os.path.abspath(os.path.join(FAST_runDirectory, fst_vt['BeamDyn'][bldInd]['BldFile']))

    f = open(bd_blade_file, 'w')

    f.write('------- BEAMDYN INDIVIDUAL BLADE INPUT FILE --------------------------\n')
    f.write('Generated with OpenFAST_IO\n')
    f.write('------ Blade Parameters --------------------------------------------------------\n')
    f.write('{:<22} {:<11} {:}'.format(bd_blade_dict['station_total'], 'station_total', '- Number of blade input stations (-)\n'))
    f.write('{:<22} {:<11} {:}'.format(bd_blade_dict['damp_type'], 'damp_type', '- Damping type (switch) {0: none, 1: stiffness-proportional, 2: modal}\n'))
    f.write('------ Stiffness-Proportional Damping [used only if damp_type=1] ---------------\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['mu1','mu2','mu3','mu4','mu5','mu6']])+'\n')
    f.write(" ".join(['{:^11s}'.format(i) for i in ['(-)','(-)','(-)','(-)','(-)','(-)']])+'\n')
    mu = [bd_blade_dict['mu1'], bd_blade_dict['mu2'], bd_blade_dict['mu3'], bd_blade_dict['mu4'], bd_blade_dict['mu5'], bd_blade_dict['mu6']]
    f.write(" ".join(['{:^11f}'.format(i) for i in mu])+'\n')
    f.write('------ Modal Damping [used only if damp_type=2] --------------------------------\n')
    f.write('{:<22} {:<11} {:}\n'.format(bd_blade_dict['n_modes'], 'n_modes', '- Number of modal damping coefficients (-)'))
    f.write('{:<22} {:<11} {:}\n'.format(" ".join([repr(v) for v in bd_blade_dict['zeta']]), 'zeta', ' - Damping coefficients for mode 1 through n_modes'))
    f.write('------ Distributed Properties --------------------------------------------------\n')
    for i in range(len(bd_blade_dict['radial_stations'])):
        f.write('{: 2.15e}\n'.format(bd_blade_dict['radial_stations'][i]))
        for j in range(6):
            f.write(" ".join(['{: 2.15e}'.format(i) for i in bd_blade_dict['beam_stiff'][i,j,:]])+'\n')
        f.write('\n')
        for j in range(6):
            f.write(" ".join(['{: 2.15e}'.format(i) for i in bd_blade_dict['beam_inertia'][i,j,:]])+'\n')
        f.write('\n')

    f.write('\n')
    f.flush()
    os.fsync(f)
    f.close()
