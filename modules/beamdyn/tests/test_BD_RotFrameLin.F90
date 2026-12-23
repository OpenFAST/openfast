!*********************************************************************************************************************************
! LICENSING
! Copyright (C) 2026  National Laboratory of the Rockies
!
!    This file is part of BeamDyn.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!*********************************************************************************************************************************
module test_BD_RotFrameLin

   use, intrinsic :: iso_fortran_env, only: output_unit
   use NWTC_Library
   use BeamDyn_Types
   use BeamDyn_Subs
   use BeamDyn
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test

   implicit none

   private
   public :: test_BD_RotFrameLin_suite

   integer, parameter :: QK_RAW = selected_real_kind(33)
   integer, parameter :: QK     = merge(QK_RAW, R8Ki, QK_RAW > 0)
   logical, parameter :: verbose = .false.

contains

subroutine test_BD_RotFrameLin_suite(testsuite)
   type(unittest_type), allocatable, intent(out) :: testsuite(:)
   testsuite = [ &
      new_unittest("test_BD_RotFrame_OuterFD", test_BD_RotFrame_OuterFD), &
      new_unittest("test_BD_NonRotFrame_OuterFD", test_BD_NonRotFrame_OuterFD), &
      new_unittest("test_BD_InvTransformLinPerturb", test_BD_InvTransformLinPerturb), &
      new_unittest("test_BD_RotFrame_GateAndNegControl", test_BD_RotFrame_GateAndNegControl) &
   ]
end subroutine

!> Pure 3D quad-precision Rodrigues exponential exp(Skew(phi)) with Taylor series near 0.
pure function so3_exp_q(phi) result(R)
   real(QK), intent(in) :: phi(3)
   real(QK)             :: R(3,3)
   real(QK)             :: theta, th2, a, b, S(3,3), S2(3,3)
   integer              :: i

   theta = sqrt(dot_product(phi, phi))
   S = 0.0_QK
   S(1,2) = -phi(3); S(1,3) =  phi(2)
   S(2,1) =  phi(3); S(2,3) = -phi(1)
   S(3,1) = -phi(2); S(3,2) =  phi(1)
   S2 = matmul(S, S)

   if (theta < 1.0e-4_QK) then
      th2 = theta * theta
      a = 1.0_QK - th2 / 6.0_QK + (th2 * th2) / 120.0_QK
      b = 0.5_QK - th2 / 24.0_QK + (th2 * th2) / 720.0_QK
   else
      a = sin(theta) / theta
      b = (1.0_QK - cos(theta)) / (theta * theta)
   end if

   R = 0.0_QK
   do i = 1, 3
      R(i,i) = 1.0_QK
   end do
   R = R + a * S + b * S2
end function

!> Pure 3D quad-precision SO(3) logarithm vee(log(R)) with Taylor series near identity.
pure function so3_log_q(R) result(phi)
   real(QK), intent(in) :: R(3,3)
   real(QK)             :: phi(3)
   real(QK)             :: v(3), s, c, theta, factor

   v = 0.5_QK * [ R(3,2) - R(2,3), R(1,3) - R(3,1), R(2,1) - R(1,2) ]
   s = sqrt(dot_product(v, v))
   c = 0.5_QK * (R(1,1) + R(2,2) + R(3,3) - 1.0_QK)
   c = max(-1.0_QK, min(1.0_QK, c))
   theta = atan2(s, c)

   if (theta < 1.0e-4_QK) then
      factor = 1.0_QK + (theta * theta) / 6.0_QK + 7.0_QK * (theta**4) / 360.0_QK
   else
      factor = theta / s
   end if
   phi = factor * v
end function

subroutine write_temp_bd_files(pri_file, bld_file)
   character(*), intent(in) :: pri_file, bld_file
   integer :: u_p, u_b

   open(newunit=u_b, file=bld_file, status='replace', action='write')
   write(u_b,'(a)') '------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------'
   write(u_b,'(a)') 'Unit test non-planar twisted anisotropic blade'
   write(u_b,'(a)') '------ Blade Parameters --------------------------------------------------------'
   write(u_b,'(a)') '2                       station_total    - Number of blade input stations (-)'
   write(u_b,'(a)') '1                       damp_type        - Damping type (switch)'
   write(u_b,'(a)') '------ Stiffness-Proportional Damping ------------------------------------------'
   write(u_b,'(a)') '   mu1        mu2        mu3        mu4        mu5        mu6'
   write(u_b,'(a)') '   (-)        (-)        (-)        (-)        (-)        (-)'
   write(u_b,'(a)') '1.0E-03    1.0E-03    1.0E-03     0.0014      0.0022     0.0022'
   write(u_b,'(a)') '------ Modal Damping [used only if damp_type=2] --------------------------------'
   write(u_b,'(a)') '4                        n_modes    - Number of modal damping coefficients (-)'
   write(u_b,'(a)') '0.01 0.02 0.03 0.04      zeta       - Damping coefficients for mode 1 through n_modes'
   write(u_b,'(a)') '------ Distributed Properties --------------------------------------------------'
   write(u_b,'(a)') '  0.000000'
   write(u_b,'(a)') '   9.0E+07    0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    1.2E+08    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    9.0E+08    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    1.8E+08    2.5E+07    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    2.5E+07    2.4E+08    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00    8.0E+07'
   write(u_b,'(a)') ''
   write(u_b,'(a)') '   5.0E+02    0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    5.0E+02    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    5.0E+02    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    8.0E+02    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    9.0E+02    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00    1.7E+03'
   write(u_b,'(a)') ''
   write(u_b,'(a)') '  1.000000'
   write(u_b,'(a)') '   4.5E+07    0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    6.0E+07    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    4.5E+08    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    9.0E+07    1.2E+07    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    1.2E+07    1.2E+08    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00    4.0E+07'
   write(u_b,'(a)') ''
   write(u_b,'(a)') '   2.5E+02    0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    2.5E+02    0.0E+00    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    2.5E+02    0.0E+00    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    4.0E+02    0.0E+00    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    4.5E+02    0.0E+00'
   write(u_b,'(a)') '   0.0E+00    0.0E+00    0.0E+00    0.0E+00    0.0E+00    8.5E+02'
   close(u_b)

   open(newunit=u_p, file=pri_file, status='replace', action='write')
   write(u_p,'(a)') '--------- BEAMDYN with OpenFAST INPUT FILE -------------------------------------------'
   write(u_p,'(a)') 'Unit test blade'
   write(u_p,'(a)') '---------------------- SIMULATION CONTROL --------------------------------------'
   write(u_p,'(a)') 'False         Echo'
   write(u_p,'(a)') 'False         QuasiStaticInit'
   write(u_p,'(a)') '          0   rhoinf'
   write(u_p,'(a)') '          1   quadrature'
   write(u_p,'(a)') '"DEFAULT"     refine'
   write(u_p,'(a)') '"DEFAULT"     n_fact'
   write(u_p,'(a)') '    0.001     DTBeam'
   write(u_p,'(a)') '"DEFAULT"     load_retries'
   write(u_p,'(a)') '"DEFAULT"     NRMax'
   write(u_p,'(a)') '"DEFAULT"     stop_tol'
   write(u_p,'(a)') '"DEFAULT"     tngt_stf_fd'
   write(u_p,'(a)') '"DEFAULT"     tngt_stf_comp'
   write(u_p,'(a)') '"DEFAULT"     tngt_stf_pert'
   write(u_p,'(a)') '"DEFAULT"     tngt_stf_difftol'
   write(u_p,'(a)') 'True          RotStates'
   write(u_p,'(a)') '---------------------- GEOMETRY PARAMETER --------------------------------------'
   write(u_p,'(a)') '          1   member_total'
   write(u_p,'(a)') '          3   kp_total'
   write(u_p,'(a)') '     1      3'
   write(u_p,'(a)') '   kp_xr         kp_yr         kp_zr        initial_twist'
   write(u_p,'(a)') '   (m)            (m)          (m)            (deg)'
   write(u_p,'(a)') '0.0000000E+00  0.0000000E+00  0.0000000E+00  1.5000000E+01'
   write(u_p,'(a)') '-0.600000E+00  0.3500000E+00  1.5000000E+01  7.5000000E+00'
   write(u_p,'(a)') '-1.800000E+00  1.1000000E+00  3.0000000E+01  0.0000000E+00'
   write(u_p,'(a)') '---------------------- MESH PARAMETER ------------------------------------------'
   write(u_p,'(a)') '          3   order_elem'
   write(u_p,'(a)') '---------------------- MATERIAL PARAMETER --------------------------------------'
   write(u_p,'(a)') '"'//trim(bld_file)//'"    BldFile'
   write(u_p,'(a)') '---------------------- OUTPUTS -------------------------------------------------'
   write(u_p,'(a)') 'False         SumPrint'
   write(u_p,'(a)') '"ES10.3E2"    OutFmt'
   write(u_p,'(a)') '          0   NNodeOuts'
   write(u_p,'(a)') '          1   OutNd'
   write(u_p,'(a)') '          OutList'
   write(u_p,'(a)') '"RootFxr, RootFyr, RootFzr"'
   write(u_p,'(a)') '"RootMxr, RootMyr, RootMzr"'
   write(u_p,'(a)') '"TipTDxr, TipTDyr, TipTDzr"'
   write(u_p,'(a)') '"TipRDxr, TipRDyr, TipRDzr"'
   write(u_p,'(a)') 'END'
   write(u_p,'(a)') '====== Outputs for all blade stations =========================== (optional section)'
   write(u_p,'(a)') '"All"         BldNd_BlOutNd'
   write(u_p,'(a)') '                  OutList'
   write(u_p,'(a)') 'END'
   write(u_p,'(a)') '--------------------------------------------------------------------------------'
   close(u_p)
end subroutine

subroutine delete_temp_bd_files(pri_file, bld_file)
   character(*), intent(in) :: pri_file, bld_file
   integer :: u, ios
   open(newunit=u, file=pri_file, status='old', iostat=ios)
   if (ios == 0) close(u, status='delete')
   open(newunit=u, file=bld_file, status='old', iostat=ios)
   if (ios == 0) close(u, status='delete')
end subroutine

subroutine setup_general_3d_bd_state(InitOut, u, p, x, xd, z, OtherState, y, m, R_glb_0, x_B_op, errstat, errmsg)
   type(BD_InitOutputType),      intent(out) :: InitOut
   type(BD_InputType),           intent(out) :: u
   type(BD_ParameterType),       intent(out) :: p
   type(BD_ContinuousStateType), intent(out) :: x
   type(BD_DiscreteStateType),   intent(out) :: xd
   type(BD_ConstraintStateType), intent(out) :: z
   type(BD_OtherStateType),      intent(out) :: OtherState
   type(BD_OutputType),          intent(out) :: y
   type(BD_MiscVarType),         intent(out) :: m
   real(R8Ki),                   intent(out) :: R_glb_0(3,3)
   real(R8Ki), allocatable,      intent(out) :: x_B_op(:)
   integer(IntKi),               intent(out) :: errstat
   character(*),                 intent(out) :: errmsg

   type(BD_InitInputType) :: InitInp
   real(DbKi)             :: interval
   real(QK)               :: R_glb_q(3,3)
   real(R8Ki)             :: dcm_glb(3,3)
   real(R8Ki)             :: c_wm(3), u_def(3), udot_rel(3), thdot_rel(3)
   real(R8Ki), allocatable :: dx_tmp(:), y_tmp(:)
   integer                :: elem, elem_node, j, clk, ios
   character(32)          :: tag
   character(256)         :: tmpdir, prefix, pri_file, bld_file

   errstat = ErrID_None
   errmsg = ''

   call system_clock(clk)
   write(tag, '(i0)') clk
   tmpdir = ''
   call get_environment_variable('TMPDIR', tmpdir, status=ios)
   if (ios == 0 .and. len_trim(tmpdir) > 0) then
      prefix = trim(tmpdir) // '/bd_utest_rotlin_' // trim(tag)
   else
      prefix = 'bd_utest_rotlin_' // trim(tag)
   end if
   pri_file = trim(prefix) // '_pri.dat'
   bld_file = trim(prefix) // '_bld.dat'

   call write_temp_bd_files(trim(pri_file), trim(bld_file))

   R_glb_q = so3_exp_q([0.35_QK, -0.42_QK, 0.78_QK])
   R_glb_0 = real(R_glb_q, R8Ki)
   dcm_glb = transpose(R_glb_0)

   InitInp%InputFile    = trim(pri_file)
   InitInp%RootName     = trim(prefix)
   InitInp%gravity      = [0.0_ReKi, 0.0_ReKi, -9.80665_ReKi]
   InitInp%GlbPos       = [1.5_ReKi, -2.0_ReKi, 89.0_ReKi]
   InitInp%GlbRot       = dcm_glb
   InitInp%RootDisp     = [0.25_R8Ki, -0.18_R8Ki, 0.40_R8Ki]
   InitInp%RootOri      = dcm_glb
   InitInp%RootVel      = [1.2_ReKi, -0.8_ReKi, 0.5_ReKi, 0.6_ReKi, -0.9_ReKi, 2.6_ReKi]
   InitInp%Linearize    = .true.
   InitInp%DynamicSolve = .true.
   InitInp%CompAeroMaps = .false.
   interval = 0.001_DbKi

   call BD_Init(InitInp, u, p, x, xd, z, OtherState, y, m, interval, InitOut, errstat, errmsg)
   call delete_temp_bd_files(trim(pri_file), trim(bld_file))
   if (errstat >= AbortErrLev) return

   OtherState%RunQuasiStaticInit = .false.
   OtherState%GlbPos = real(InitInp%GlbPos, R8Ki)
   OtherState%GlbRot = R_glb_0
   call BD_CrvExtractCrv(OtherState%GlbRot, OtherState%Glb_crv, errstat, errmsg)
   if (errstat >= AbortErrLev) return
   call BD_CrvMatrixR(OtherState%Glb_crv, OtherState%GlbRot)
   R_glb_0 = OtherState%GlbRot

   ! Populate non-zero 3D global root motion & load inputs
   u%RootMotion%TranslationDisp(:,1) = [0.25_R8Ki, -0.18_R8Ki, 0.40_R8Ki]
   u%RootMotion%Orientation(:,:,1)   = transpose(R_glb_0)
   u%RootMotion%TranslationVel(:,1)  = [1.2_ReKi, -0.8_ReKi, 0.5_ReKi]
   u%RootMotion%RotationVel(:,1)     = [0.6_ReKi, -0.9_ReKi, 2.6_ReKi]
   u%RootMotion%TranslationAcc(:,1)  = [-0.6_ReKi, 1.1_ReKi, -0.4_ReKi]
   u%RootMotion%RotationAcc(:,1)     = [1.4_ReKi, -0.7_ReKi, 0.5_ReKi]
   do j = 1, u%PointLoad%Nnodes
      u%PointLoad%Force(1:3, j)  = [1200.0_ReKi * j, -850.0_ReKi * j, 600.0_ReKi * j]
      u%PointLoad%Moment(1:3, j) = [450.0_ReKi * j, 320.0_ReKi * j, -280.0_ReKi * j]
   end do
   do j = 1, u%DistrLoad%Nnodes
      u%DistrLoad%Force(1:3, j)  = [210.0_ReKi + 35.0_ReKi * j, -140.0_ReKi + 20.0_ReKi * j, 95.0_ReKi * j]
      u%DistrLoad%Moment(1:3, j) = [85.0_ReKi * j, -60.0_ReKi * j, 40.0_ReKi + 15.0_ReKi * j]
   end do

   ! Non-zero deformed blade state and non-zero relative rotating-frame rates
   allocate(x_B_op(m%Jac%Nx), dx_tmp(m%Jac%Nx), y_tmp(m%Jac%Ny))

   do elem = 1, p%elem_total
      do elem_node = 2, p%nodes_per_elem
         j = (elem - 1) * (p%nodes_per_elem - 1) + elem_node
         u_def     = [0.12_R8Ki * j, -0.09_R8Ki * j, 0.04_R8Ki * j]
         c_wm      = [0.03_R8Ki * j, -0.025_R8Ki * j, 0.02_R8Ki * j]
         udot_rel  = [0.45_R8Ki * j, -0.35_R8Ki * j, 0.25_R8Ki * j]
         thdot_rel = [-0.20_R8Ki * j, 0.30_R8Ki * j, -0.15_R8Ki * j]

         x%q(1:3, j) = u_def
         x%q(4:6, j) = c_wm
         ! Temporary staging in x_B_op via BD_VarsPackContState; overwritten below with native x_bd_out
         x%dqdt(1:3, j) = udot_rel
         x%dqdt(4:6, j) = thdot_rel
      end do
   end do

   call BD_VarsPackContState(InitOut%Vars, x, x_B_op)

   ! Build native inertial OP state x purely from outermost t0 +/- h geometry (no Eq. 18 inverse formula)
   call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                           x_B_op, dx_tmp, y_tmp, errstat, errmsg, x_bd_out=x)
end subroutine

!> Non-circular outermost rotating-frame evaluator:
!> Uses pure t0 +/- h global rotation geometry (so3_exp_q / so3_log_q) and central differences
!> in quad precision (ZERO Eq. 11 matrices, ZERO -2W / -W^2 / -W_a / -W transport formulas).
subroutine eval_rot_frame_rhs(Vars, t, u, p, xd, z, OtherState, y, m, R_glb_0, x_B_ary, dx_B_ary, y_ary, &
                              errstat, errmsg, u_phys_in, x_bd_out)
   type(ModVarsType),            intent(in)    :: Vars
   real(DbKi),                   intent(in)    :: t
   type(BD_InputType),           intent(inout) :: u
   type(BD_ParameterType),       intent(in)    :: p
   type(BD_DiscreteStateType),   intent(in)    :: xd
   type(BD_ConstraintStateType), intent(in)    :: z
   type(BD_OtherStateType),      intent(in)    :: OtherState
   type(BD_OutputType),          intent(inout) :: y
   type(BD_MiscVarType),         intent(inout) :: m
   real(R8Ki),                   intent(in)    :: R_glb_0(3,3)
   real(R8Ki),                   intent(in)    :: x_B_ary(:)
   real(R8Ki),                   intent(out)   :: dx_B_ary(:)
   real(R8Ki),                   intent(out)   :: y_ary(:)
   integer(IntKi),               intent(out)   :: errstat
   character(*),                 intent(out)   :: errmsg
   type(BD_InputType),           optional, intent(inout) :: u_phys_in
   type(BD_ContinuousStateType), optional, intent(inout) :: x_bd_out

   real(QK), parameter :: H = 1.0e-8_QK
   type(BD_ContinuousStateType) :: x_bd, dxdt_bd
   real(QK) :: p_root0(3), v_rootG(3), a_rootG(3), omG(3), alG(3), R0(3,3), Rm(3,3), Rp(3,3)
   real(QK) :: r_B0(3), udot_B(3), thdot_B(3), pG_m(3), pG_0(3), pG_p(3), v_G(3)
   real(QK) :: R_rel0_d(3,3), R_rel0(3,3), Rn_m(3,3), Rn_p(3,3), dphi_G(3), om_nG(3)
   real(QK) :: v_tG(3), a_tG(3), om_tG(3), al_tG(3), q_meas_m(3), q_meas_0(3), q_meas_p(3)
   real(QK) :: Rn_t_m(3,3), Rn_t_0(3,3), Rn_t_p(3,3), th_m(3), th_p(3)
   real(R8Ki) :: R_node_tmp(3,3)
   integer :: elem, elem_node, j, i, i1, i2
   integer(IntKi) :: errstat_d
   character(ErrMsgLen) :: errmsg_d
   real(R8Ki) :: udot_meas(3, p%node_total), thdot_meas(3, p%node_total)
   real(R8Ki) :: uddot_meas(3, p%node_total), thddot_meas(3, p%node_total)

   errstat = ErrID_None
   errmsg = ''

   call BD_CopyContState(m%x_perturb, x_bd, MESH_NEWCOPY, errstat, errmsg)
   if (errstat >= AbortErrLev) return
   call BD_CopyContState(m%x_perturb, dxdt_bd, MESH_NEWCOPY, errstat, errmsg)
   if (errstat >= AbortErrLev) then
      call BD_DestroyContState(x_bd, errstat_d, errmsg_d)
      return
   end if

   ! 1. Unpack rotating-frame positions & rates (x_B) into x_bd
   call BD_VarsUnpackContState(Vars, x_B_ary, x_bd)

   ! Nominal moving frame B always follows nominal u (held fixed under physics input perturbations u_phys_in)
   p_root0 = real(u%RootMotion%Position(:,1), QK) + real(u%RootMotion%TranslationDisp(:,1), QK)
   v_rootG = real(u%RootMotion%TranslationVel(:,1), QK)
   a_rootG = real(u%RootMotion%TranslationAcc(:,1), QK)
   omG     = real(u%RootMotion%RotationVel(:,1), QK)
   alG     = real(u%RootMotion%RotationAcc(:,1), QK)
   R0      = real(R_glb_0, QK)
   Rm      = matmul(so3_exp_q(-H * omG + 0.5_QK * (H * H) * alG), R0)
   Rp      = matmul(so3_exp_q( H * omG + 0.5_QK * (H * H) * alG), R0)

   ! 2. Map (u_B, c_B, udot_B, thdot_B) -> inertial velocities at t0 via pure t0 +/- h geometry
   do elem = 1, p%elem_total
      do elem_node = 2, p%nodes_per_elem
         j = (elem - 1) * (p%nodes_per_elem - 1) + elem_node
         r_B0    = matmul(transpose(R0), real(OtherState%GlbPos, QK) - p_root0) &
                 + real(p%uuN0(1:3, elem_node, elem) + x_bd%q(1:3, j), QK)
         udot_B  = real(x_bd%dqdt(1:3, j), QK)
         thdot_B = real(x_bd%dqdt(4:6, j), QK)

         pG_m = p_root0 - H * v_rootG + 0.5_QK * (H * H) * a_rootG + matmul(Rm, r_B0 - H * udot_B)
         pG_p = p_root0 + H * v_rootG + 0.5_QK * (H * H) * a_rootG + matmul(Rp, r_B0 + H * udot_B)
         v_G  = (pG_p - pG_m) / (2.0_QK * H)
         x_bd%dqdt(1:3, j) = real(matmul(transpose(R0), v_G), R8Ki)

         call BD_CrvMatrixR(x_bd%q(4:6, j), R_node_tmp)
         R_rel0_d = real(R_node_tmp, QK)
         Rn_m = matmul(Rm, matmul(so3_exp_q(-H * thdot_B), R_rel0_d))
         Rn_p = matmul(Rp, matmul(so3_exp_q( H * thdot_B), R_rel0_d))
         dphi_G = so3_log_q(matmul(Rn_p, transpose(Rn_m)))
         om_nG  = dphi_G / (2.0_QK * H)
         x_bd%dqdt(4:6, j) = real(matmul(transpose(R0), om_nG), R8Ki)
      end do
   end do

   if (present(x_bd_out)) then
      call BD_CopyContState(x_bd, x_bd_out, MESH_UPDATECOPY, errstat, errmsg)
      if (errstat >= AbortErrLev) then
         call cleanup_bd_temps(); return
      end if
   end if

   ! 3. Call unmodified BeamDyn output & state-derivative routines
   if (present(u_phys_in)) then
      call eval_bd(u_phys_in)
   else
      call eval_bd(u)
   end if
   if (errstat >= AbortErrLev) then
      call cleanup_bd_temps(); return
   end if

   ! 4. Reconstruct inertial node paths over [t0-h, t0+h], project into moving B(t0 +/- h), finite-diff in h
   udot_meas   = 0.0_R8Ki
   thdot_meas  = 0.0_R8Ki
   uddot_meas  = 0.0_R8Ki
   thddot_meas = 0.0_R8Ki

   do elem = 1, p%elem_total
      do elem_node = 2, p%nodes_per_elem
         j = (elem - 1) * (p%nodes_per_elem - 1) + elem_node
         v_tG  = matmul(R0, real(dxdt_bd%q(1:3, j), QK))
         om_tG = matmul(R0, real(dxdt_bd%q(4:6, j), QK))
         a_tG  = matmul(R0, real(dxdt_bd%dqdt(1:3, j), QK))
         al_tG = matmul(R0, real(dxdt_bd%dqdt(4:6, j), QK))

         pG_0 = real(OtherState%GlbPos, QK) + matmul(R0, real(p%uuN0(1:3, elem_node, elem) + x_bd%q(1:3, j), QK))
         pG_m = pG_0 - H * v_tG + 0.5_QK * (H * H) * a_tG
         pG_p = pG_0 + H * v_tG + 0.5_QK * (H * H) * a_tG

         q_meas_0 = matmul(transpose(R0), pG_0 - p_root0)
         q_meas_m = matmul(transpose(Rm), pG_m - (p_root0 - H * v_rootG + 0.5_QK * (H * H) * a_rootG))
         q_meas_p = matmul(transpose(Rp), pG_p - (p_root0 + H * v_rootG + 0.5_QK * (H * H) * a_rootG))

         udot_meas(:, j)  = real((q_meas_p - q_meas_m) / (2.0_QK * H), R8Ki)
         uddot_meas(:, j) = real((q_meas_p - 2.0_QK * q_meas_0 + q_meas_m) / (H * H), R8Ki)

         call BD_CrvMatrixR(x_bd%q(4:6, j), R_node_tmp)
         R_rel0 = real(R_node_tmp, QK)
         Rn_t_0 = matmul(R0, R_rel0)
         Rn_t_m = matmul(so3_exp_q(-H * om_tG + 0.5_QK * (H * H) * al_tG), Rn_t_0)
         Rn_t_p = matmul(so3_exp_q( H * om_tG + 0.5_QK * (H * H) * al_tG), Rn_t_0)

         ! Project relative rotation deviation R_rel,B(tau) = R_B(tau)^T R_n(tau) R_rel0^T
         ! Constant right-factor R(uuN0(4:6)) cancels identically in (Rn * R_ref0) * (R_rel0 * R_ref0)^T.
         th_m = so3_log_q(matmul(matmul(transpose(Rm), Rn_t_m), transpose(R_rel0)))
         th_p = so3_log_q(matmul(matmul(transpose(Rp), Rn_t_p), transpose(R_rel0)))

         thdot_meas(:, j)  = real((th_p - th_m) / (2.0_QK * H), R8Ki)
         thddot_meas(:, j) = real((th_p + th_m) / (H * H), R8Ki)
      end do
   end do

   do i = 1, size(Vars%x)
      j = Vars%x(i)%j
      i1 = Vars%x(i)%iLoc(1); i2 = Vars%x(i)%iLoc(2)
      if (Vars%x(i)%Field == FieldTransDisp) then
         dx_B_ary(i1:i2) = udot_meas(:, j)
      else if (Vars%x(i)%Field == FieldOrientation) then
         dx_B_ary(i1:i2) = thdot_meas(:, j)
      else if (Vars%x(i)%Field == FieldTransVel) then
         dx_B_ary(i1:i2) = uddot_meas(:, j)
      else if (Vars%x(i)%Field == FieldAngularVel) then
         dx_B_ary(i1:i2) = thddot_meas(:, j)
      end if
   end do

   call cleanup_bd_temps()

contains
   subroutine eval_bd(u_act)
      type(BD_InputType), intent(inout) :: u_act
      call BD_CalcOutput(t, u_act, p, x_bd, xd, z, OtherState, m%y_lin, m, errstat, errmsg, NeedWriteOutput=.true.)
      if (errstat >= AbortErrLev) return
      call BD_VarsPackOutput(Vars, m%y_lin, y_ary)
      call BD_CalcContStateDeriv(t, u_act, p, x_bd, xd, z, OtherState, m, dxdt_bd, errstat, errmsg)
   end subroutine

   subroutine cleanup_bd_temps()
      call BD_DestroyContState(x_bd, errstat_d, errmsg_d)
      call BD_DestroyContState(dxdt_bd, errstat_d, errmsg_d)
   end subroutine
end subroutine


!> Non-circular outermost global-frame evaluator for RotStates=False:
!! Maps global inertial frame g perturbations into BD frame r0 via pure constant R_glb_0,
!! calls unmodified BD_CalcOutput and BD_CalcContStateDeriv, and projects dxdt back to g.
subroutine eval_glb_frame_rhs(Vars, t, u, p, xd, z, OtherState, y, m, R_glb_0, x_G_ary, dx_G_ary, y_ary, &
                              errstat, errmsg, u_phys_in)
   type(ModVarsType),            intent(in)    :: Vars
   real(DbKi),                   intent(in)    :: t
   type(BD_InputType),           intent(inout) :: u
   type(BD_ParameterType),       intent(in)    :: p
   type(BD_DiscreteStateType),   intent(in)    :: xd
   type(BD_ConstraintStateType), intent(in)    :: z
   type(BD_OtherStateType),      intent(in)    :: OtherState
   type(BD_OutputType),          intent(inout) :: y
   type(BD_MiscVarType),         intent(inout) :: m
   real(R8Ki),                   intent(in)    :: R_glb_0(3,3)
   real(R8Ki),                   intent(in)    :: x_G_ary(:)
   real(R8Ki),                   intent(out)   :: dx_G_ary(:)
   real(R8Ki),                   intent(out)   :: y_ary(:)
   integer(IntKi),               intent(out)   :: errstat
   character(*),                 intent(out)   :: errmsg
   type(BD_InputType), optional, intent(inout) :: u_phys_in

   type(BD_ContinuousStateType) :: x_bd, dxdt_bd
   real(R8Ki) :: crv_g(3), R_node_g(3,3), R_rel(3,3), R0T(3,3)
   integer :: i, j, i1, i2
   integer(IntKi) :: errstat_d
   character(ErrMsgLen) :: errmsg_d

   errstat = ErrID_None
   errmsg = ''
   R0T = transpose(R_glb_0)

   call BD_CopyContState(m%x_perturb, x_bd, MESH_NEWCOPY, errstat, errmsg)
   if (errstat >= AbortErrLev) return
   call BD_CopyContState(m%x_perturb, dxdt_bd, MESH_NEWCOPY, errstat, errmsg)
   if (errstat >= AbortErrLev) then
      call BD_DestroyContState(x_bd, errstat_d, errmsg_d)
      return
   end if

   do i = 1, size(Vars%x)
      j = Vars%x(i)%j
      i1 = Vars%x(i)%iLoc(1); i2 = Vars%x(i)%iLoc(2)
      if (Vars%x(i)%Field == FieldTransDisp) then
         x_bd%q(1:3, j) = matmul(R0T, x_G_ary(i1:i2))
      else if (Vars%x(i)%Field == FieldOrientation) then
         crv_g = wm_inv(quat_to_wm(x_G_ary(i1:i2)))
         call BD_CrvMatrixR(crv_g, R_node_g)
         R_rel = matmul(R0T, R_node_g)
         call BD_CrvExtractCrv(R_rel, x_bd%q(4:6, j), errstat, errmsg)
         if (errstat >= AbortErrLev) then
            call cleanup_temps(); return
         end if
      else if (Vars%x(i)%Field == FieldTransVel) then
         x_bd%dqdt(1:3, j) = matmul(R0T, x_G_ary(i1:i2))
      else if (Vars%x(i)%Field == FieldAngularVel) then
         x_bd%dqdt(4:6, j) = matmul(R0T, x_G_ary(i1:i2))
      end if
   end do

   if (present(u_phys_in)) then
      call BD_CalcOutput(t, u_phys_in, p, x_bd, xd, z, OtherState, m%y_lin, m, errstat, errmsg, NeedWriteOutput=.true.)
      if (errstat >= AbortErrLev) then
         call cleanup_temps(); return
      end if
      call BD_VarsPackOutput(Vars, m%y_lin, y_ary)
      call BD_CalcContStateDeriv(t, u_phys_in, p, x_bd, xd, z, OtherState, m, dxdt_bd, errstat, errmsg)
   else
      call BD_CalcOutput(t, u, p, x_bd, xd, z, OtherState, m%y_lin, m, errstat, errmsg, NeedWriteOutput=.true.)
      if (errstat >= AbortErrLev) then
         call cleanup_temps(); return
      end if
      call BD_VarsPackOutput(Vars, m%y_lin, y_ary)
      call BD_CalcContStateDeriv(t, u, p, x_bd, xd, z, OtherState, m, dxdt_bd, errstat, errmsg)
   end if
   if (errstat >= AbortErrLev) then
      call cleanup_temps(); return
   end if

   dx_G_ary = 0.0_R8Ki
   do i = 1, size(Vars%x)
      j = Vars%x(i)%j
      i1 = Vars%x(i)%iLoc(1); i2 = Vars%x(i)%iLoc(2)
      if (Vars%x(i)%Field == FieldTransDisp) then
         dx_G_ary(i1:i2) = matmul(R_glb_0, dxdt_bd%q(1:3, j))
      else if (Vars%x(i)%Field == FieldOrientation) then
         dx_G_ary(i1:i2) = matmul(R_glb_0, dxdt_bd%q(4:6, j))
      else if (Vars%x(i)%Field == FieldTransVel) then
         dx_G_ary(i1:i2) = matmul(R_glb_0, dxdt_bd%dqdt(1:3, j))
      else if (Vars%x(i)%Field == FieldAngularVel) then
         dx_G_ary(i1:i2) = matmul(R_glb_0, dxdt_bd%dqdt(4:6, j))
      end if
   end do

   call cleanup_temps()
contains
   subroutine cleanup_temps()
      call BD_DestroyContState(x_bd, errstat_d, errmsg_d)
      call BD_DestroyContState(dxdt_bd, errstat_d, errmsg_d)
   end subroutine
end subroutine

subroutine test_BD_RotFrame_OuterFD(error)
   type(error_type), allocatable, intent(out) :: error

   type(BD_InitOutputType)      :: InitOut
   type(BD_InputType)           :: u, u_pert
   type(BD_ParameterType)       :: p
   type(BD_ContinuousStateType) :: x
   type(BD_DiscreteStateType)   :: xd
   type(BD_ConstraintStateType) :: z
   type(BD_OtherStateType)      :: OtherState
   type(BD_OutputType)          :: y
   type(BD_MiscVarType)         :: m

   real(R8Ki) :: R_glb_0(3,3)
   real(R8Ki), allocatable :: x_B_op(:), x_B_pos(:), x_B_neg(:), u_B_op(:), u_B_pos(:), u_B_neg(:)
   real(R8Ki), allocatable :: dx_B_op_fd(:)
   real(R8Ki), allocatable :: dx_pos(:), dx_neg(:), y_pos(:), y_neg(:), y_op_fd(:), col_y(:)
   real(R8Ki), allocatable :: dXdx_an(:,:), dYdx_an(:,:), dXdx_fd(:,:), dYdx_fd(:,:)
   real(R8Ki), allocatable :: dXdx_raw(:,:), dYdx_raw(:,:), dXdu_an(:,:), dYdu_an(:,:), dXdu_fd(:,:), dYdu_fd(:,:)
   integer(IntKi) :: errstat, errstat_d, i, j, col, nx, ny, nu, nq
   character(ErrMsgLen) :: errmsg, errmsg_d
   real(R8Ki) :: err_top, err_p1_abs, err_p1_rel, err_p2t, err_p2r, err_y_rel, dY_delta
   real(R8Ki) :: dX_p1_delta, dX_p2t_delta, dX_p2r_delta, err_xdu_rel, err_ydu_rel, dXdu_load_mag
   real(R8Ki) :: val_ref, val_err, row_rel
   real(R8Ki) :: tol_top, tol_p1_rel, tol_p2t, tol_p2r, tol_y_rel, tol_xdu, tol_ydu
   logical, allocatable :: mask_q(:), mask_v(:), mask_ivt(:), mask_ivr(:), mask_uload(:)

   if (QK_RAW < 0) then
      call skip_test(error, 'Quad precision (selected_real_kind(33)) not available on this platform')
      return
   end if

   call setup_general_3d_bd_state(InitOut, u, p, x, xd, z, OtherState, y, m, R_glb_0, x_B_op, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   nx = m%Jac%Nx
   ny = m%Jac%Ny
   nu = m%Jac%Nu
   nq = nx / 2

   ! 1. Activate VF_Linearize (as ModGlue_Init does) and compute analytical patch matrices + OP
   do i = 1, size(InitOut%Vars%x)
      call MV_SetFlags(InitOut%Vars%x(i), VF_Linearize)
   end do

   allocate(dx_B_op_fd(nx), y_op_fd(ny))
   allocate(x_B_pos(nx), x_B_neg(nx), dx_pos(nx), dx_neg(nx), y_pos(ny), y_neg(ny), col_y(ny))
   allocate(dXdx_fd(nx, nx), dYdx_fd(ny, nx), dXdu_fd(nx, nu), dYdu_fd(ny, nu))
   allocate(u_B_op(nu), u_B_pos(nu), u_B_neg(nu))
   allocate(mask_q(nx), mask_v(nx), mask_ivt(nx), mask_ivr(nx), mask_uload(nu))

   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_an, dXdx=dXdx_an)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   call BD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                          dYdu=dYdu_an, dXdu=dXdu_an)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   ! 2. Outermost black-box evaluation & central FD directly in rotating frame B (states & inputs)
   call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                           x_B_op, dx_B_op_fd, y_op_fd, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   do i = 1, size(InitOut%Vars%x)
      do j = 1, InitOut%Vars%x(i)%Num
         col = InitOut%Vars%x(i)%iLoc(1) + j - 1
         call MV_Perturb(InitOut%Vars%x(i), j,  1, x_B_op, x_B_pos)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_pos, dx_pos, y_pos, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

         call MV_Perturb(InitOut%Vars%x(i), j, -1, x_B_op, x_B_neg)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_neg, dx_neg, y_neg, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

         dXdx_fd(:, col) = (dx_pos - dx_neg) / (2.0_R8Ki * InitOut%Vars%x(i)%Perturb)
         call MV_ComputeCentralDiff(InitOut%Vars%y, InitOut%Vars%x(i)%Perturb, y_pos, y_neg, col_y)
         dYdx_fd(:, col) = col_y
      end do
   end do

   call BD_VarsPackInput(InitOut%Vars, u, u_B_op)
   call BD_CopyInput(u, u_pert, MESH_NEWCOPY, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   mask_uload = .false.
   do i = 1, size(InitOut%Vars%u)
      if (InitOut%Vars%u(i)%Field == FieldForce .or. InitOut%Vars%u(i)%Field == FieldMoment) then
         mask_uload(InitOut%Vars%u(i)%iLoc(1):InitOut%Vars%u(i)%iLoc(2)) = .true.
      end if
      do j = 1, InitOut%Vars%u(i)%Num
         col = InitOut%Vars%u(i)%iLoc(1) + j - 1
         call MV_Perturb(InitOut%Vars%u(i), j,  1, u_B_op, u_B_pos)
         call BD_VarsUnpackInput(InitOut%Vars, u_B_pos, u_pert)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_op, dx_pos, y_pos, errstat, errmsg, u_phys_in=u_pert)
         call check(error, errstat < AbortErrLev, trim(errmsg))
         if (allocated(error)) then
            call BD_DestroyInput(u_pert, errstat_d, errmsg_d); return
         end if

         call MV_Perturb(InitOut%Vars%u(i), j, -1, u_B_op, u_B_neg)
         call BD_VarsUnpackInput(InitOut%Vars, u_B_neg, u_pert)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_op, dx_neg, y_neg, errstat, errmsg, u_phys_in=u_pert)
         call check(error, errstat < AbortErrLev, trim(errmsg))
         if (allocated(error)) then
            call BD_DestroyInput(u_pert, errstat_d, errmsg_d); return
         end if

         dXdu_fd(:, col) = (dx_pos - dx_neg) / (2.0_R8Ki * InitOut%Vars%u(i)%Perturb)
         call MV_ComputeCentralDiff(InitOut%Vars%y, InitOut%Vars%u(i)%Perturb, y_pos, y_neg, col_y)
         dYdu_fd(:, col) = col_y
      end do
   end do
   call BD_DestroyInput(u_pert, errstat_d, errmsg_d)

   ! Also get untransformed Jacobian to confirm C_vt*W and Pass1/Pass2 effects are genuinely non-zero
   do i = 1, size(InitOut%Vars%x)
      call MV_ClearFlags(InitOut%Vars%x(i), VF_Linearize)
   end do
   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_raw, dXdx=dXdx_raw)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   mask_q = .false.; mask_v = .false.; mask_ivt = .false.; mask_ivr = .false.
   do i = 1, size(InitOut%Vars%x)
      if (InitOut%Vars%x(i)%Field == FieldTransDisp .or. InitOut%Vars%x(i)%Field == FieldOrientation) then
         mask_q(InitOut%Vars%x(i)%iLoc(1):InitOut%Vars%x(i)%iLoc(2)) = .true.
      end if
      if (InitOut%Vars%x(i)%Field == FieldTransVel) then
         mask_ivt(InitOut%Vars%x(i)%iLoc(1):InitOut%Vars%x(i)%iLoc(2)) = .true.
      end if
      if (InitOut%Vars%x(i)%Field == FieldAngularVel) then
         mask_ivr(InitOut%Vars%x(i)%iLoc(1):InitOut%Vars%x(i)%iLoc(2)) = .true.
      end if
   end do
   mask_v = mask_ivt .or. mask_ivr

   err_top  = maxval(abs(pack(dXdx_an - dXdx_fd, spread(mask_q, 2, nx))))

   err_p1_abs = 0.0_R8Ki
   err_p1_rel = 0.0_R8Ki
   do col = 1, nx
      if (.not. mask_q(col)) cycle
      do i = 1, nx
         if (.not. mask_v(i)) cycle
         val_err = abs(dXdx_an(i, col) - dXdx_fd(i, col))
         val_ref = max(1.0_R8Ki, abs(dXdx_fd(i, col)))
         err_p1_abs = max(err_p1_abs, val_err)
         err_p1_rel = max(err_p1_rel, val_err / val_ref)
      end do
   end do

   err_p2t = 0.0_R8Ki; err_p2r = 0.0_R8Ki
   do col = 1, nx
      if (.not. mask_v(col)) cycle
      do i = 1, nx
         if (.not. mask_v(i)) cycle
         val_err = abs(dXdx_an(i, col) - dXdx_fd(i, col))
         row_rel = val_err / max(1.0_R8Ki, abs(dXdx_fd(i, col)))
         if (mask_ivt(col)) err_p2t = max(err_p2t, row_rel)
         if (mask_ivr(col)) err_p2r = max(err_p2r, row_rel)
      end do
   end do

   err_y_rel     = maxval(abs(dYdx_an - dYdx_fd) / max(1.0_R8Ki, abs(dYdx_fd)))
   dY_delta      = maxval(abs(dYdx_an - dYdx_raw))
   dX_p1_delta   = maxval(abs(pack(dXdx_an - dXdx_raw, spread(mask_v, 2, nx) .and. spread(mask_q, 1, nx))))
   dX_p2t_delta  = maxval(abs(pack(dXdx_an - dXdx_raw, spread(mask_v, 2, nx) .and. spread(mask_ivt, 1, nx))))
   dX_p2r_delta  = maxval(abs(pack(dXdx_an - dXdx_raw, spread(mask_v, 2, nx) .and. spread(mask_ivr, 1, nx))))
   err_xdu_rel   = maxval(abs(dXdu_an - dXdu_fd) / max(1.0_R8Ki, abs(dXdu_fd)))
   err_ydu_rel   = maxval(abs(dYdu_an - dYdu_fd) / max(1.0_R8Ki, abs(dYdu_fd)))
   dXdu_load_mag = maxval(abs(pack(dXdu_an, spread(mask_v, 2, nu) .and. spread(mask_uload, 1, nx))))

   if (verbose) then
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdx top(q_rows,:) max_abs   = ', err_top
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdx Pass1(q) max_rel_err    = ', err_p1_rel
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdx Pass1(q) max_abs_err    = ', err_p1_abs
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdx Pass2(vt) max_rel_err   = ', err_p2t
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdx Pass2(vr) max_rel_err   = ', err_p2r
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dYdx max_rel_err             = ', err_y_rel
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dXdu max_rel_err             = ', err_xdu_rel
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] dYdu max_rel_err             = ', err_ydu_rel
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] ||dYdx_an - dYdx_raw||_max   = ', dY_delta
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] ||dXdu_an(load)||_max        = ', dXdu_load_mag
   end if

   ! Double precision gives ~8.3e-9 floor on dYdx; single-precision ReKi mesh fields (~1.2e-7 eps) round FD near ~1.5e-5
   if (ReKi == R8Ki) then
      tol_top    = 1.0e-8_R8Ki
      tol_p1_rel = 1.0e-8_R8Ki
      tol_p2t    = 1.0e-8_R8Ki
      tol_p2r    = 1.0e-7_R8Ki
      tol_y_rel  = 1.0e-7_R8Ki
      tol_xdu    = 1.0e-7_R8Ki
      tol_ydu    = 1.0e-7_R8Ki
   else
      tol_top    = 1.0e-4_R8Ki
      tol_p1_rel = 5.0e-4_R8Ki
      tol_p2t    = 1.0e-4_R8Ki
      tol_p2r    = 1.0e-4_R8Ki
      tol_y_rel  = 1.0e-3_R8Ki
      tol_xdu    = 5.0e-4_R8Ki
      tol_ydu    = 5.0e-4_R8Ki
   end if

   call check(error, count(mask_q) == nq .and. count(mask_v) == nx - nq, 'Unexpected Vars%x partition')
   if (allocated(error)) return
   call check(error, err_top       < tol_top,      'dXdx kinematic top block mismatch'); if (allocated(error)) return
   call check(error, err_p1_rel    < tol_p1_rel,   'dXdx Pass 1 (q) mismatch vs FD'); if (allocated(error)) return
   call check(error, err_p1_abs    < 1.0e-1_R8Ki,  'dXdx Pass 1 (q) abs mismatch vs FD'); if (allocated(error)) return
   call check(error, err_p2t       < tol_p2t,      'dXdx Pass 2 (vt) mismatch vs FD'); if (allocated(error)) return
   call check(error, err_p2r       < tol_p2r,      'dXdx Pass 2 (vr) mismatch vs FD'); if (allocated(error)) return
   call check(error, err_y_rel     < tol_y_rel,    'dYdx mismatch vs outer FD'); if (allocated(error)) return
   call check(error, err_xdu_rel   < tol_xdu,      'dXdu mismatch vs outer FD'); if (allocated(error)) return
   call check(error, err_ydu_rel   < tol_ydu,      'dYdu mismatch vs outer FD'); if (allocated(error)) return
   call check(error, dY_delta      > 1.0e-1_R8Ki,  'dYdx C_vt*W change too small'); if (allocated(error)) return
   call check(error, dX_p1_delta   > 1.0e2_R8Ki,   'dXdx Pass 1 (q) change too small'); if (allocated(error)) return
   call check(error, dX_p2t_delta  > 1.0_R8Ki,     'dXdx Pass 2 (vt) change too small'); if (allocated(error)) return
   call check(error, dX_p2r_delta  > 1.0_R8Ki,     'dXdx Pass 2 (vr) change too small'); if (allocated(error)) return
   call check(error, dXdu_load_mag > 1.0e-3_R8Ki,  'dXdu load sensitivity too small'); if (allocated(error)) return

   call BD_DestroyInitOutput(InitOut, errstat, errmsg)
   call BD_End(u, p, x, xd, z, OtherState, y, m, errstat, errmsg)
end subroutine

subroutine test_BD_NonRotFrame_OuterFD(error)
   type(error_type), allocatable, intent(out) :: error

   type(BD_InitOutputType)      :: InitOut
   type(BD_InputType)           :: u, u_pert
   type(BD_ParameterType)       :: p
   type(BD_ContinuousStateType) :: x
   type(BD_DiscreteStateType)   :: xd
   type(BD_ConstraintStateType) :: z
   type(BD_OtherStateType)      :: OtherState
   type(BD_OutputType)          :: y
   type(BD_MiscVarType)         :: m

   real(R8Ki) :: R_glb_0(3,3), R_rel(3,3), R_node_g(3,3), crv_g(3)
   real(R8Ki), allocatable :: x_B_op(:), x_G_op(:), x_G_pos(:), x_G_neg(:)
   real(R8Ki), allocatable :: u_G_op(:), u_G_pos(:), u_G_neg(:)
   real(R8Ki), allocatable :: dx_G_op_fd(:), dx_pos(:), dx_neg(:), y_op_fd(:), y_pos(:), y_neg(:), col_y(:)
   real(R8Ki), allocatable :: dXdx_an(:,:), dYdx_an(:,:), dXdx_fd(:,:), dYdx_fd(:,:)
   real(R8Ki), allocatable :: dXdu_an(:,:), dYdu_an(:,:), dXdu_fd(:,:), dYdu_fd(:,:)
   real(R8Ki), allocatable :: dXdx_raw(:,:), dYdx_raw(:,:), dXdu_raw(:,:), dYdu_raw(:,:)
   real(R8Ki) :: err_xdx, err_ydx, err_xdu, err_ydu, dx_delta, dy_delta, ddu_delta, tol_rel
   integer(IntKi) :: errstat, errstat_d, i, j, col, nx, ny, nu, i1, i2, node_id
   character(ErrMsgLen) :: errmsg, errmsg_d

   call setup_general_3d_bd_state(InitOut, u, p, x, xd, z, OtherState, y, m, R_glb_0, x_B_op, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   nx = m%Jac%Nx; ny = m%Jac%Ny; nu = m%Jac%Nu
   allocate(x_G_op(nx), x_G_pos(nx), x_G_neg(nx), dx_G_op_fd(nx), dx_pos(nx), dx_neg(nx))
   allocate(y_op_fd(ny), y_pos(ny), y_neg(ny), col_y(ny))
   allocate(dXdx_fd(nx, nx), dYdx_fd(ny, nx), dXdu_fd(nx, nu), dYdu_fd(ny, nu))
   allocate(u_G_op(nu), u_G_pos(nu), u_G_neg(nu))

   ! Pack global-frame continuous state vector x_G_op corresponding to native x in held frame r0
   do i = 1, size(InitOut%Vars%x)
      node_id = InitOut%Vars%x(i)%j
      i1 = InitOut%Vars%x(i)%iLoc(1); i2 = InitOut%Vars%x(i)%iLoc(2)
      if (InitOut%Vars%x(i)%Field == FieldTransDisp) then
         x_G_op(i1:i2) = matmul(R_glb_0, x%q(1:3, node_id))
      else if (InitOut%Vars%x(i)%Field == FieldOrientation) then
         call BD_CrvMatrixR(x%q(4:6, node_id), R_rel)
         R_node_g = matmul(R_glb_0, R_rel)
         call BD_CrvExtractCrv(R_node_g, crv_g, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
         x_G_op(i1:i2) = wm_to_quat(wm_inv(crv_g))
      else if (InitOut%Vars%x(i)%Field == FieldTransVel) then
         x_G_op(i1:i2) = matmul(R_glb_0, x%dqdt(1:3, node_id))
      else if (InitOut%Vars%x(i)%Field == FieldAngularVel) then
         x_G_op(i1:i2) = matmul(R_glb_0, x%dqdt(4:6, node_id))
      end if
   end do

   ! Enable VF_Linearize and clear VF_RotFrame (RotStates = False system linearization)
   do i = 1, size(InitOut%Vars%x)
      call MV_SetFlags(InitOut%Vars%x(i), VF_Linearize)
      call MV_ClearFlags(InitOut%Vars%x(i), VF_RotFrame)
      if (InitOut%Vars%x(i)%Field == FieldOrientation) then
         ! Use a smaller step than default 0.2 deg so rotated-axis FD isolates the tangent derivative from O(h^2) truncation.
         InitOut%Vars%x(i)%Perturb = InitOut%Vars%x(i)%Perturb * merge(5.0e-3_R8Ki, 5.0e-1_R8Ki, ReKi == R8Ki)
      end if
   end do

   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_an, dXdx=dXdx_an)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   call BD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                          dYdu=dYdu_an, dXdu=dXdu_an)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   ! Independent black-box central FD directly in global inertial frame g
   call eval_glb_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                           x_G_op, dx_G_op_fd, y_op_fd, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   do i = 1, size(InitOut%Vars%x)
      do j = 1, InitOut%Vars%x(i)%Num
         col = InitOut%Vars%x(i)%iLoc(1) + j - 1
         call MV_Perturb(InitOut%Vars%x(i), j,  1, x_G_op, x_G_pos)
         call eval_glb_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_G_pos, dx_pos, y_pos, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

         call MV_Perturb(InitOut%Vars%x(i), j, -1, x_G_op, x_G_neg)
         call eval_glb_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_G_neg, dx_neg, y_neg, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

         dXdx_fd(:, col) = (dx_pos - dx_neg) / (2.0_R8Ki * InitOut%Vars%x(i)%Perturb)
         call MV_ComputeCentralDiff(InitOut%Vars%y, InitOut%Vars%x(i)%Perturb, y_pos, y_neg, col_y)
         dYdx_fd(:, col) = col_y
      end do
   end do

   call BD_VarsPackInput(InitOut%Vars, u, u_G_op)
   call BD_CopyInput(u, u_pert, MESH_NEWCOPY, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   do i = 1, size(InitOut%Vars%u)
      do j = 1, InitOut%Vars%u(i)%Num
         col = InitOut%Vars%u(i)%iLoc(1) + j - 1
         call MV_Perturb(InitOut%Vars%u(i), j,  1, u_G_op, u_G_pos)
         call BD_VarsUnpackInput(InitOut%Vars, u_G_pos, u_pert)
         call eval_glb_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_G_op, dx_pos, y_pos, errstat, errmsg, u_phys_in=u_pert)
         call check(error, errstat < AbortErrLev, trim(errmsg))
         if (allocated(error)) then
            call BD_DestroyInput(u_pert, errstat_d, errmsg_d); return
         end if

         call MV_Perturb(InitOut%Vars%u(i), j, -1, u_G_op, u_G_neg)
         call BD_VarsUnpackInput(InitOut%Vars, u_G_neg, u_pert)
         call eval_glb_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_G_op, dx_neg, y_neg, errstat, errmsg, u_phys_in=u_pert)
         call check(error, errstat < AbortErrLev, trim(errmsg))
         if (allocated(error)) then
            call BD_DestroyInput(u_pert, errstat_d, errmsg_d); return
         end if

         dXdu_fd(:, col) = (dx_pos - dx_neg) / (2.0_R8Ki * InitOut%Vars%u(i)%Perturb)
         call MV_ComputeCentralDiff(InitOut%Vars%y, InitOut%Vars%u(i)%Perturb, y_pos, y_neg, col_y)
         dYdu_fd(:, col) = col_y
      end do
   end do
   call BD_DestroyInput(u_pert, errstat_d, errmsg_d)

   ! Capture untransformed r0 Jacobians to confirm non-trivial global-frame change
   do i = 1, size(InitOut%Vars%x)
      call MV_ClearFlags(InitOut%Vars%x(i), VF_Linearize)
   end do
   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_raw, dXdx=dXdx_raw)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
   call BD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                          dYdu=dYdu_raw, dXdu=dXdu_raw)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   err_xdx   = maxval(abs(dXdx_an - dXdx_fd) / max(1.0_R8Ki, abs(dXdx_fd)))
   ! Normalize dYdx by output-row scale so 32-bit ReKi ULP noise on ~1e8 rows does not skew near-zero entries.
   err_ydx   = 0.0_R8Ki
   do i = 1, ny
      err_ydx = max(err_ydx, maxval(abs(dYdx_an(i,:) - dYdx_fd(i,:))) / max(1.0_R8Ki, maxval(abs(dYdx_fd(i,:)))))
   end do
   err_xdu   = maxval(abs(dXdu_an - dXdu_fd) / max(1.0_R8Ki, abs(dXdu_fd)))
   err_ydu   = maxval(abs(dYdu_an - dYdu_fd) / max(1.0_R8Ki, abs(dYdu_fd)))
   dx_delta  = maxval(abs(dXdx_an - dXdx_raw))
   dy_delta  = maxval(abs(dYdx_an - dYdx_raw))
   ddu_delta = maxval(abs(dXdu_an - dXdu_raw))

   if (verbose) then
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   dXdx max_rel_err             = ', err_xdx
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   dYdx max_rel_err             = ', err_ydx
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   dXdu max_rel_err             = ', err_xdu
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   dYdu max_rel_err             = ', err_ydu
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   ||dXdx_an - dXdx_raw||_max   = ', dx_delta
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   ||dYdx_an - dYdx_raw||_max   = ', dy_delta
      write(output_unit, '(a,es11.4)') '  [NonRotLin]   ||dXdu_an - dXdu_raw||_max   = ', ddu_delta
   end if

   tol_rel = merge(1.0e-6_R8Ki, 2.0e-3_R8Ki, ReKi == R8Ki)
   call check(error, err_xdx   < tol_rel,     'RotStates=F dXdx mismatch vs global FD'); if (allocated(error)) return
   call check(error, err_ydx   < tol_rel,     'RotStates=F dYdx mismatch vs global FD'); if (allocated(error)) return
   call check(error, err_xdu   < tol_rel,     'RotStates=F dXdu mismatch vs global FD'); if (allocated(error)) return
   call check(error, err_ydu   < tol_rel,     'RotStates=F dYdu mismatch vs global FD'); if (allocated(error)) return
   call check(error, dx_delta  > 1.0_R8Ki,    'RotStates=F dXdx transform delta too small'); if (allocated(error)) return
   call check(error, dy_delta  > 1.0_R8Ki,    'RotStates=F dYdx transform delta too small'); if (allocated(error)) return
   call check(error, ddu_delta > 1.0e-3_R8Ki, 'RotStates=F dXdu transform delta too small'); if (allocated(error)) return

   call BD_DestroyInitOutput(InitOut, errstat, errmsg)
   call BD_End(u, p, x, xd, z, OtherState, y, m, errstat, errmsg)
end subroutine

subroutine test_BD_RotFrame_GateAndNegControl(error)
   type(error_type), allocatable, intent(out) :: error

   type(BD_InitOutputType)      :: InitOut
   type(BD_InputType)           :: u
   type(BD_ParameterType)       :: p
   type(BD_ContinuousStateType) :: x
   type(BD_DiscreteStateType)   :: xd
   type(BD_ConstraintStateType) :: z
   type(BD_OtherStateType)      :: OtherState
   type(BD_OutputType)          :: y
   type(BD_MiscVarType)         :: m

   real(R8Ki) :: R_glb_0(3,3), raw_diff_max
   real(R8Ki), allocatable :: x_B_op(:), x_B_pos(:), x_B_neg(:), dx_pos(:), dx_neg(:), y_pos(:), y_neg(:)
   real(R8Ki), allocatable :: dXdx_raw(:,:), dYdx_raw(:,:), dXdu_raw(:,:), dYdu_raw(:,:)
   real(R8Ki), allocatable :: dXdx_chk(:,:), dYdx_chk(:,:), dXdu_chk(:,:), dYdu_chk(:,:), dXdx_fd(:,:)
   integer(IntKi) :: errstat, i, j, col, nx, ny
   character(ErrMsgLen) :: errmsg

   if (QK_RAW < 0) then
      call skip_test(error, 'Quad precision (selected_real_kind(33)) not available on this platform')
      return
   end if

   call setup_general_3d_bd_state(InitOut, u, p, x, xd, z, OtherState, y, m, R_glb_0, x_B_op, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   nx = m%Jac%Nx; ny = m%Jac%Ny
   allocate(x_B_pos(nx), x_B_neg(nx), dx_pos(nx), dx_neg(nx), y_pos(ny), y_neg(ny), dXdx_fd(nx, nx))

   ! Case A: VF_Linearize cleared, VF_RotFrame set (tight-coupling solver mode with RotStates=True)
   do i = 1, size(InitOut%Vars%x)
      call MV_ClearFlags(InitOut%Vars%x(i), VF_Linearize)
   end do
   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_raw, dXdx=dXdx_raw)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
   call BD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                          dYdu=dYdu_raw, dXdu=dXdu_raw)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   ! Negative control: raw dXdx MUST fail outer rotating-frame FD by O(|omega|)
   do i = 1, size(InitOut%Vars%x)
      do j = 1, InitOut%Vars%x(i)%Num
         col = InitOut%Vars%x(i)%iLoc(1) + j - 1
         call MV_Perturb(InitOut%Vars%x(i), j,  1, x_B_op, x_B_pos)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_pos, dx_pos, y_pos, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
         call MV_Perturb(InitOut%Vars%x(i), j, -1, x_B_op, x_B_neg)
         call eval_rot_frame_rhs(InitOut%Vars, 0.0_DbKi, u, p, xd, z, OtherState, y, m, R_glb_0, &
                                 x_B_neg, dx_neg, y_neg, errstat, errmsg)
         call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
         dXdx_fd(:, col) = (dx_pos - dx_neg) / (2.0_R8Ki * InitOut%Vars%x(i)%Perturb)
      end do
   end do
   raw_diff_max = maxval(abs(dXdx_raw - dXdx_fd))
   if (verbose) then
      write(output_unit, '(a,es11.4)') '  [RotFrameLin] Negative-control ||dXdx_raw - dXdx_fd||_max = ', raw_diff_max
   end if
   call check(error, raw_diff_max > 1.5_R8Ki * norm2(real(u%RootMotion%RotationVel(:,1), R8Ki)), &
              'Negative control failed: raw dXdx matched rotating FD'); if (allocated(error)) return

   ! Case B: VF_Linearize cleared, VF_RotFrame cleared (tight-coupling solver mode with RotStates=False)
   do i = 1, size(InitOut%Vars%x)
      call MV_ClearFlags(InitOut%Vars%x(i), VF_RotFrame)
   end do
   call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                              dYdx=dYdx_chk, dXdx=dXdx_chk)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
   call BD_JacobianPInput(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, &
                          dYdu=dYdu_chk, dXdu=dXdu_chk)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   call check(error, maxval(abs(dXdx_chk - dXdx_raw)) == 0.0_R8Ki, 'Solver gate leaked dXdx (RotStates=F)'); if (allocated(error)) return
   call check(error, maxval(abs(dYdx_chk - dYdx_raw)) == 0.0_R8Ki, 'Solver gate leaked dYdx (RotStates=F)'); if (allocated(error)) return
   call check(error, maxval(abs(dXdu_chk - dXdu_raw)) == 0.0_R8Ki, 'Solver gate leaked dXdu (RotStates=F)'); if (allocated(error)) return
   call check(error, maxval(abs(dYdu_chk - dYdu_raw)) == 0.0_R8Ki, 'Solver gate leaked dYdu (RotStates=F)'); if (allocated(error)) return

   call BD_DestroyInitOutput(InitOut, errstat, errmsg)
   call BD_End(u, p, x, xd, z, OtherState, y, m, errstat, errmsg)
end subroutine

subroutine test_BD_InvTransformLinPerturb(error)
   type(error_type), allocatable, intent(out) :: error

   type(BD_InitOutputType)      :: InitOut
   type(BD_InputType)           :: u
   type(BD_ParameterType)       :: p
   type(BD_ContinuousStateType) :: x, x_pert
   type(BD_DiscreteStateType)   :: xd
   type(BD_ConstraintStateType) :: z
   type(BD_OtherStateType)      :: OtherState
   type(BD_OutputType)          :: y, y_pert
   type(BD_MiscVarType)         :: m

   real(R8Ki) :: R_glb_0(3,3), eps, tol_rel, err_rot, err_glb, err_raw_rot, err_raw_glb
   real(R8Ki), allocatable :: x_B_op(:), x_op(:), x_pos(:), x_neg(:), y_pos(:), y_neg(:)
   real(R8Ki), allocatable :: delta_lin(:), delta_bd(:), dy_an(:), dy_fd(:), dy_raw(:), dYdx_lin(:,:)
   integer(IntKi) :: errstat, errstat_d, i, i1, i2, nx, ny, mode_idx
   character(ErrMsgLen) :: errmsg, errmsg_d

   if (QK_RAW < 0) then
      call skip_test(error, 'Quad precision (selected_real_kind(33)) not available on this platform')
      return
   end if

   call setup_general_3d_bd_state(InitOut, u, p, x, xd, z, OtherState, y, m, R_glb_0, x_B_op, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return

   nx = m%Jac%Nx; ny = m%Jac%Ny
   allocate(x_op(nx), x_pos(nx), x_neg(nx), y_pos(ny), y_neg(ny))
   allocate(delta_lin(nx), delta_bd(nx), dy_an(ny), dy_fd(ny), dy_raw(ny))

   call BD_CopyContState(x, x_pert, MESH_NEWCOPY, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg)); if (allocated(error)) return
   call BD_CopyOutput(y, y_pert, MESH_NEWCOPY, errstat, errmsg)
   call check(error, errstat < AbortErrLev, trim(errmsg))
   if (allocated(error)) then
      call BD_DestroyContState(x_pert, errstat_d, errmsg_d)
      return
   end if

   ! Native BD continuous-state operating point (as returned by FAST_GetOP in CalcOutputModeShapeVTK)
   call BD_VarsPackContState(InitOut%Vars, x, x_op)

   ! Arbitrary unit-scale eigenvector perturbation across all four continuous-state fields
   do i = 1, size(InitOut%Vars%x)
      i1 = InitOut%Vars%x(i)%iLoc(1); i2 = InitOut%Vars%x(i)%iLoc(2)
      select case (InitOut%Vars%x(i)%Field)
      case (FieldTransDisp)
         delta_lin(i1:i2) = [ 0.31_R8Ki, -0.24_R8Ki,  0.19_R8Ki] * real(InitOut%Vars%x(i)%j, R8Ki)
      case (FieldOrientation)
         delta_lin(i1:i2) = [-0.14_R8Ki,  0.27_R8Ki, -0.21_R8Ki] * real(InitOut%Vars%x(i)%j, R8Ki)
      case (FieldTransVel)
         delta_lin(i1:i2) = [ 0.55_R8Ki, -0.43_R8Ki,  0.37_R8Ki] * real(InitOut%Vars%x(i)%j, R8Ki)
      case (FieldAngularVel)
         delta_lin(i1:i2) = [-0.18_R8Ki,  0.29_R8Ki, -0.33_R8Ki] * real(InitOut%Vars%x(i)%j, R8Ki)
      end select
   end do

   eps     = merge(1.0e-5_R8Ki, 1.0e-2_R8Ki, ReKi == R8Ki)
   tol_rel = merge(1.0e-6_R8Ki, 2.0e-3_R8Ki, ReKi == R8Ki)

   do i = 1, size(InitOut%Vars%x)
      if (InitOut%Vars%x(i)%Field == FieldOrientation) then
         InitOut%Vars%x(i)%Perturb = InitOut%Vars%x(i)%Perturb * merge(5.0e-3_R8Ki, 5.0e-1_R8Ki, ReKi == R8Ki)
      end if
   end do

   ! Test mode_idx=1: RotStates=True (VF_RotFrame set); mode_idx=2: RotStates=False (VF_RotFrame cleared)
   do mode_idx = 1, 2
      do i = 1, size(InitOut%Vars%x)
         call MV_SetFlags(InitOut%Vars%x(i), VF_Linearize)
         if (mode_idx == 1) then
            call MV_SetFlags(InitOut%Vars%x(i), VF_RotFrame)
         else
            call MV_ClearFlags(InitOut%Vars%x(i), VF_RotFrame)
         end if
      end do

      call BD_JacobianPContState(InitOut%Vars, 0.0_DbKi, u, p, x, xd, z, OtherState, y, m, errstat, errmsg, dYdx=dYdx_lin)
      call check(error, errstat < AbortErrLev, trim(errmsg))
      if (allocated(error)) exit

      dy_an = matmul(dYdx_lin, delta_lin)

      ! Replay CalcOutputModeShapeVTK with BD_InvTransformLinPerturb
      delta_bd = delta_lin
      call BD_InvTransformLinPerturb(InitOut%Vars, u, OtherState, delta_bd)
      call eval_replay_dir(delta_bd, dy_fd, errstat, errmsg)
      call check(error, errstat < AbortErrLev, trim(errmsg))
      if (allocated(error)) exit

      ! Negative control: replay raw delta_lin directly without BD_InvTransformLinPerturb
      call eval_replay_dir(delta_lin, dy_raw, errstat, errmsg)
      call check(error, errstat < AbortErrLev, trim(errmsg))
      if (allocated(error)) exit

      if (mode_idx == 1) then
         err_rot     = max_row_norm_err(dy_fd,  dy_an, dYdx_lin, delta_lin)
         err_raw_rot = max_row_norm_err(dy_raw, dy_an, dYdx_lin, delta_lin)
      else
         err_glb     = max_row_norm_err(dy_fd,  dy_an, dYdx_lin, delta_lin)
         err_raw_glb = max_row_norm_err(dy_raw, dy_an, dYdx_lin, delta_lin)
      end if
   end do

   call BD_DestroyContState(x_pert, errstat_d, errmsg_d)
   call BD_DestroyOutput(y_pert, errstat_d, errmsg_d)
   if (allocated(error)) return

   if (verbose) then
      write(output_unit, '(a,es11.4)') '  [InvPerturb]  RotStates=T replay rel_err  = ', err_rot
      write(output_unit, '(a,es11.4)') '  [InvPerturb]  RotStates=T raw neg_ctrl    = ', err_raw_rot
      write(output_unit, '(a,es11.4)') '  [InvPerturb]  RotStates=F replay rel_err  = ', err_glb
      write(output_unit, '(a,es11.4)') '  [InvPerturb]  RotStates=F raw neg_ctrl    = ', err_raw_glb
   end if

   call check(error, err_rot     < tol_rel,    'RotStates=T BD_InvTransformLinPerturb replay mismatch')
   if (allocated(error)) return
   call check(error, err_glb     < tol_rel,    'RotStates=F BD_InvTransformLinPerturb replay mismatch')
   if (allocated(error)) return
   call check(error, err_raw_rot > 1.0e-3_R8Ki, 'RotStates=T negative control failed: raw replay unexpectedly matched')
   if (allocated(error)) return
   call check(error, err_raw_glb > 1.0e-2_R8Ki, 'RotStates=F negative control failed: raw replay unexpectedly matched')
   if (allocated(error)) return

   call BD_DestroyInitOutput(InitOut, errstat, errmsg)
   call BD_End(u, p, x, xd, z, OtherState, y, m, errstat, errmsg)

contains
   subroutine eval_replay_dir(delta_vec, dy_out, estat, emsg)
      real(R8Ki),     intent(in)  :: delta_vec(:)
      real(R8Ki),     intent(out) :: dy_out(:)
      integer(IntKi), intent(out) :: estat
      character(*),   intent(out) :: emsg

      x_pos = x_op
      call MV_AddDelta(InitOut%Vars%x,  eps * delta_vec, x_pos)
      call BD_VarsUnpackContState(InitOut%Vars, x_pos, x_pert)
      call BD_CalcOutput(0.0_DbKi, u, p, x_pert, xd, z, OtherState, y_pert, m, estat, emsg, NeedWriteOutput=.true.)
      if (estat >= AbortErrLev) return
      call BD_VarsPackOutput(InitOut%Vars, y_pert, y_pos)

      x_neg = x_op
      call MV_AddDelta(InitOut%Vars%x, -eps * delta_vec, x_neg)
      call BD_VarsUnpackContState(InitOut%Vars, x_neg, x_pert)
      call BD_CalcOutput(0.0_DbKi, u, p, x_pert, xd, z, OtherState, y_pert, m, estat, emsg, NeedWriteOutput=.true.)
      if (estat >= AbortErrLev) return
      call BD_VarsPackOutput(InitOut%Vars, y_pert, y_neg)

      call MV_ComputeCentralDiff(InitOut%Vars%y, eps, y_pos, y_neg, dy_out)
   end subroutine

   real(R8Ki) function max_row_norm_err(v_fd, v_an, mat_row, vec)
      real(R8Ki), intent(in) :: v_fd(:), v_an(:), mat_row(:,:), vec(:)
      integer(IntKi) :: r
      real(R8Ki) :: vec_norm, denom
      vec_norm = norm2(vec)
      max_row_norm_err = 0.0_R8Ki
      do r = 1, size(v_fd)
         denom = max(1.0_R8Ki, maxval(abs(mat_row(r,:))) * vec_norm)
         max_row_norm_err = max(max_row_norm_err, abs(v_fd(r) - v_an(r)) / denom)
      end do
   end function
end subroutine

end module test_BD_RotFrameLin
