module test_SD_Buckling
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use NWTC_Library
   use SubDyn_Types
   use SD_FEM, only: idMemberBeamCirc
   use FEM, only: ElemK_Beam, FEKi
   use SD_Buckling

   implicit none
   private

   public :: test_SD_Buckling_suite

   real(R8Ki), parameter :: PI_TEST = acos(-1.0_R8Ki)
   real(ReKi), parameter :: COL_L = 10.0_ReKi
   real(ReKi), parameter :: COL_E = 2.1e11_ReKi
   real(ReKi), parameter :: COL_G = 8.1e10_ReKi
   real(ReKi), parameter :: COL_A = 0.05_ReKi
   real(ReKi), parameter :: COL_I = 1.0e-2_ReKi
   real(ReKi), parameter :: COL_J = 2.0e-2_ReKi

contains

   subroutine test_SD_Buckling_suite(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("cantilever_euler_column", test_cantilever_euler_column), &
         new_unittest("pinned_pinned_column", test_pinned_pinned_column), &
         new_unittest("pure_tension_and_zero_load", test_pure_tension_and_zero_load), &
         new_unittest("multi_member_energy_share", test_multi_member_energy_share), &
         new_unittest("tight_coupling_and_perturbation_guard", test_tight_coupling_and_perturbation_guard), &
         new_unittest("init_guards_error_paths", test_init_guards_error_paths), &
         new_unittest("json_output_write", test_json_output_write) &
      ]
   end subroutine test_SD_Buckling_suite

   subroutine build_column_fixture(nElem, MemberID, FixedDOFs, Init, p, m, ErrStat, ErrMsg)
      integer(IntKi),         intent(in   ) :: nElem
      integer(IntKi),         intent(in   ) :: MemberID
      integer(IntKi),         intent(in   ) :: FixedDOFs(:)
      type(SD_InitType),      intent(inout) :: Init
      type(SD_ParameterType), intent(inout) :: p
      type(SD_MiscVarType),   intent(inout) :: m
      integer(IntKi),         intent(  out) :: ErrStat
      character(ErrMsgLen),   intent(  out) :: ErrMsg

      integer(IntKi) :: nNodes, nDOF, i, e, k, n1, n2, d(12)
      real(ReKi)     :: Le
      real(FEKi)     :: dc(3, 3), Ke(12, 12)

      ErrStat = ErrID_None
      ErrMsg  = ''
      nNodes  = nElem + 1
      nDOF    = 6 * nNodes
      Le      = COL_L / real(nElem, ReKi)

      dc = 0.0_FEKi
      dc(1, 1) = 1.0_FEKi
      dc(2, 2) = 1.0_FEKi
      dc(3, 3) = 1.0_FEKi

      p%BucklMod      = 1_IntKi
      p%OutBucklModes = 0_IntKi
      p%Floating      = .false.
      p%SlDNonLinear  = .false.
      p%SttcSolve     = 1_IntKi
      p%reduced       = .false.
      p%nNodes        = nNodes
      p%nDOF          = nDOF
      p%nDOF_red      = nDOF
      p%nDOFM         = 0_IntKi
      p%nDOF__L       = nDOF
      p%NMembers      = 1_IntKi

      allocate(p%ID__F(size(FixedDOFs)))
      p%ID__F = FixedDOFs
      allocate(p%NodesDOF(nNodes))
      do i = 1, nNodes
         allocate(p%NodesDOF(i)%List(6))
         do k = 1, 6
            p%NodesDOF(i)%List(k) = (i - 1) * 6 + k
         end do
      end do
      allocate(p%ElemsDOF(12, nElem))
      allocate(p%ElemProps(nElem))

      allocate(Init%Nodes(nNodes, 4))
      do i = 1, nNodes
         Init%Nodes(i, 1) = real(i, ReKi)
         Init%Nodes(i, 2) = 0.0_ReKi
         Init%Nodes(i, 3) = 0.0_ReKi
         Init%Nodes(i, 4) = real(i - 1, ReKi) * Le
      end do
      allocate(Init%Members(1, 3))
      Init%Members(1, 1) = MemberID
      Init%Members(1, 2) = 1
      Init%Members(1, 3) = nNodes
      allocate(Init%MemberElemStart(1), Init%MemberNDiv(1))
      Init%MemberElemStart(1) = 1
      Init%MemberNDiv(1)      = nElem
      allocate(Init%K(nDOF, nDOF))
      Init%K = 0.0_R8Ki

      call ElemK_Beam(COL_A, Le, COL_I, COL_I, COL_J, .false., 1.0_ReKi, 1.0_ReKi, COL_E, COL_G, dc, Ke)
      do e = 1, nElem
         n1 = e
         n2 = e + 1
         d(1:6)  = p%NodesDOF(n1)%List(1:6)
         d(7:12) = p%NodesDOF(n2)%List(1:6)
         p%ElemsDOF(1:12, e) = d

         p%ElemProps(e)%eType  = idMemberBeamCirc
         p%ElemProps(e)%Length = Le
         p%ElemProps(e)%Area   = COL_A
         p%ElemProps(e)%YoungE = COL_E
         p%ElemProps(e)%ShearG = COL_G
         p%ElemProps(e)%Ixx    = COL_I
         p%ElemProps(e)%Iyy    = COL_I
         p%ElemProps(e)%Jzz    = COL_J
         p%ElemProps(e)%DirCos = real(dc, R8Ki)

         Init%K(d, d) = Init%K(d, d) + real(Ke, R8Ki)
      end do

      allocate(m%U_full_elast(nDOF))
      m%U_full_elast = 0.0_R8Ki

      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
   end subroutine build_column_fixture

   subroutine set_column_axial_load(nNodes, P_comp, Init, p, m)
      integer(IntKi),         intent(in   ) :: nNodes
      real(R8Ki),             intent(in   ) :: P_comp
      type(SD_InitType),      intent(in   ) :: Init
      type(SD_ParameterType), intent(in   ) :: p
      type(SD_MiscVarType),   intent(inout) :: m

      integer(IntKi) :: i
      real(R8Ki)     :: ea, z

      ea = real(COL_E, R8Ki) * real(COL_A, R8Ki)
      m%U_full_elast = 0.0_R8Ki
      do i = 1, nNodes
         z = real(Init%Nodes(i, 4), R8Ki)
         m%U_full_elast(p%NodesDOF(i)%List(3)) = -P_comp * z / ea
      end do
   end subroutine set_column_axial_load

   subroutine cleanup_fixture(Init, p, m)
      type(SD_InitType),      intent(inout) :: Init
      type(SD_ParameterType), intent(inout) :: p
      type(SD_MiscVarType),   intent(inout) :: m
      integer(IntKi) :: ErrStat
      character(ErrMsgLen) :: ErrMsg

      call SD_DestroyInitType(Init, ErrStat, ErrMsg)
      call SD_DestroyParam(p, ErrStat, ErrMsg)
      call SD_DestroyMisc(m, ErrStat, ErrMsg)
   end subroutine cleanup_fixture

   subroutine test_cantilever_euler_column(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat
      character(ErrMsgLen)   :: ErrMsg
      real(R8Ki)             :: Pcr, relErr

      call build_column_fixture(4, 42, [1, 2, 3, 4, 5, 6], Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Init failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (4.0_R8Ki * real(COL_L, R8Ki)**2)

      call set_column_axial_load(5, 0.5_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Step(0.5 Pcr) failed: "//trim(ErrMsg))
      relErr = abs(m%BucklLastU - 0.5_R8Ki) / 0.5_R8Ki
      call check(error, relErr < 2.0e-3_R8Ki, "Cantilever BucklU1 at 0.5 Pcr mismatch")
      call check(error, m%BucklLastMem == 42_IntKi, "Cantilever BucklMem1 should equal user MemberID 42")
      call check(error, abs(m%BucklLastShr - 1.0_R8Ki) < 1.0e-12_R8Ki, "Cantilever BucklShr1 should be 1.0")

      call set_column_axial_load(5, 1.25_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.1_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Step(1.25 Pcr) failed: "//trim(ErrMsg))
      relErr = abs(m%BucklLastU - 1.25_R8Ki) / 1.25_R8Ki
      call check(error, relErr < 2.0e-3_R8Ki, "Cantilever BucklU1 at 1.25 Pcr mismatch")

      call cleanup_fixture(Init, p, m)
   end subroutine test_cantilever_euler_column

   subroutine test_pinned_pinned_column(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat, nTop
      character(ErrMsgLen)   :: ErrMsg
      real(R8Ki)             :: Pcr, relErr

      nTop = 5
      call build_column_fixture(4, 7, [1, 2, 3, 6, (nTop - 1)*6 + 1, (nTop - 1)*6 + 2], Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Init pinned-pinned failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (real(COL_L, R8Ki)**2)

      call set_column_axial_load(nTop, 0.8_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Step pinned-pinned failed: "//trim(ErrMsg))
      relErr = abs(m%BucklLastU - 0.8_R8Ki) / 0.8_R8Ki
      call check(error, relErr < 2.0e-3_R8Ki, "Pinned-pinned BucklU1 at 0.8 Pcr mismatch")
      call check(error, m%BucklLastMem == 7_IntKi, "Pinned-pinned BucklMem1 should be 7")

      call cleanup_fixture(Init, p, m)
   end subroutine test_pinned_pinned_column

   subroutine test_pure_tension_and_zero_load(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat
      character(ErrMsgLen)   :: ErrMsg
      real(R8Ki)             :: Pcr

      call build_column_fixture(4, 1, [1, 2, 3, 4, 5, 6], Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Init failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (4.0_R8Ki * real(COL_L, R8Ki)**2)

      call set_column_axial_load(5, 0.0_R8Ki, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Step(0) failed")
      call check(error, m%BucklLastU == 0.0_R8Ki, "Zero load BucklU1 should be 0")
      call check(error, m%BucklLastMem == 0_IntKi, "Zero load BucklMem1 should be 0")
      call check(error, m%BucklLastShr == 0.0_R8Ki, "Zero load BucklShr1 should be 0")

      call set_column_axial_load(5, -2.0_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.1_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Step(tension) failed")
      call check(error, m%BucklLastU == 0.0_R8Ki, "Tension BucklU1 should be 0")
      call check(error, m%BucklLastMem == 0_IntKi, "Tension BucklMem1 should be 0")
      call check(error, m%BucklLastShr == 0.0_R8Ki, "Tension BucklShr1 should be 0")

      call cleanup_fixture(Init, p, m)
   end subroutine test_pure_tension_and_zero_load

   subroutine test_multi_member_energy_share(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi), parameter :: nElemPerCol = 2, nNodes = 6, nElem = 5
      integer(IntKi) :: i, e, k, n1, n2, d(12), ErrStat
      character(ErrMsgLen) :: ErrMsg
      real(ReKi) :: Le, Ltie, E_tie
      real(FEKi) :: dc_v(3, 3), dc_h(3, 3), Ke(12, 12)
      real(R8Ki) :: ea, Pcr, z

      Le   = COL_L / real(nElemPerCol, ReKi)
      Ltie = 5.0_ReKi
      dc_v = 0.0_FEKi; dc_v(1,1) = 1.0_FEKi; dc_v(2,2) = 1.0_FEKi; dc_v(3,3) = 1.0_FEKi
      dc_h = 0.0_FEKi; dc_h(3,1) = -1.0_FEKi; dc_h(2,2) = 1.0_FEKi; dc_h(1,3) = 1.0_FEKi

      p%BucklMod      = 1_IntKi
      p%OutBucklModes = 0_IntKi
      p%Floating      = .false.
      p%SlDNonLinear  = .false.
      p%SttcSolve     = 1_IntKi
      p%reduced       = .false.
      p%nNodes        = nNodes
      p%nDOF          = 6 * nNodes
      p%nDOF_red      = 6 * nNodes
      p%nDOFM         = 0_IntKi
      p%nDOF__L       = 6 * nNodes
      p%NMembers      = 3_IntKi

      allocate(p%ID__F(12))
      p%ID__F = [1, 2, 3, 4, 5, 6, 19, 20, 21, 22, 23, 24]
      allocate(p%NodesDOF(nNodes))
      do i = 1, nNodes
         allocate(p%NodesDOF(i)%List(6))
         do k = 1, 6
            p%NodesDOF(i)%List(k) = (i - 1) * 6 + k
         end do
      end do
      allocate(p%ElemsDOF(12, nElem))
      allocate(p%ElemProps(nElem))

      allocate(Init%Nodes(nNodes, 4))
      Init%Nodes(1, :) = [1.0_ReKi, 0.0_ReKi, 0.0_ReKi, 0.0_ReKi]
      Init%Nodes(2, :) = [2.0_ReKi, 0.0_ReKi, 0.0_ReKi, Le]
      Init%Nodes(3, :) = [3.0_ReKi, 0.0_ReKi, 0.0_ReKi, COL_L]
      Init%Nodes(4, :) = [4.0_ReKi, Ltie,     0.0_ReKi, 0.0_ReKi]
      Init%Nodes(5, :) = [5.0_ReKi, Ltie,     0.0_ReKi, Le]
      Init%Nodes(6, :) = [6.0_ReKi, Ltie,     0.0_ReKi, COL_L]

      allocate(Init%Members(3, 3))
      Init%Members(1, :) = [10, 1, 3]
      Init%Members(2, :) = [20, 4, 6]
      Init%Members(3, :) = [30, 3, 6]
      allocate(Init%MemberElemStart(3), Init%MemberNDiv(3))
      Init%MemberElemStart = [1, 3, 5]
      Init%MemberNDiv      = [2, 2, 1]
      allocate(Init%K(6*nNodes, 6*nNodes))
      Init%K = 0.0_R8Ki

      call ElemK_Beam(COL_A, Le, COL_I, COL_I, COL_J, .false., 1.0_ReKi, 1.0_ReKi, COL_E, COL_G, dc_v, Ke)
      do e = 1, 4
         if (e <= 2) then
            n1 = e; n2 = e + 1
         else
            n1 = e + 1; n2 = e + 2
         end if
         d(1:6)  = p%NodesDOF(n1)%List(1:6)
         d(7:12) = p%NodesDOF(n2)%List(1:6)
         p%ElemsDOF(1:12, e) = d
         p%ElemProps(e)%eType  = idMemberBeamCirc
         p%ElemProps(e)%Length = Le
         p%ElemProps(e)%Area   = COL_A
         p%ElemProps(e)%YoungE = COL_E
         p%ElemProps(e)%ShearG = COL_G
         p%ElemProps(e)%Ixx    = COL_I
         p%ElemProps(e)%Iyy    = COL_I
         p%ElemProps(e)%Jzz    = COL_J
         p%ElemProps(e)%DirCos = real(dc_v, R8Ki)
         Init%K(d, d) = Init%K(d, d) + real(Ke, R8Ki)
      end do

      E_tie = COL_E * 1.0e-2_ReKi
      call ElemK_Beam(COL_A, Ltie, COL_I, COL_I, COL_J, .false., 1.0_ReKi, 1.0_ReKi, E_tie, COL_G*1.0e-2_ReKi, dc_h, Ke)
      d(1:6)  = p%NodesDOF(3)%List(1:6)
      d(7:12) = p%NodesDOF(6)%List(1:6)
      p%ElemsDOF(1:12, 5) = d
      p%ElemProps(5)%eType  = idMemberBeamCirc
      p%ElemProps(5)%Length = Ltie
      p%ElemProps(5)%Area   = COL_A
      p%ElemProps(5)%YoungE = E_tie
      p%ElemProps(5)%ShearG = COL_G * 1.0e-2_ReKi
      p%ElemProps(5)%Ixx    = COL_I
      p%ElemProps(5)%Iyy    = COL_I
      p%ElemProps(5)%Jzz    = COL_J
      p%ElemProps(5)%DirCos = real(dc_h, R8Ki)
      Init%K(d, d) = Init%K(d, d) + real(Ke, R8Ki)

      allocate(m%U_full_elast(6*nNodes))
      m%U_full_elast = 0.0_R8Ki
      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "Multi-member init failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      ea  = real(COL_E, R8Ki) * real(COL_A, R8Ki)
      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (4.0_R8Ki * real(COL_L, R8Ki)**2)
      do i = 1, 3
         z = real(Init%Nodes(i, 4), R8Ki)
         m%U_full_elast(p%NodesDOF(i)%List(3)) = -0.8_R8Ki * Pcr * z / ea
      end do
      do i = 4, 6
         z = real(Init%Nodes(i, 4), R8Ki)
         m%U_full_elast(p%NodesDOF(i)%List(3)) = -0.5_R8Ki * Pcr * z / ea
      end do

      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "Multi-member step failed: "//trim(ErrMsg))
      call check(error, m%BucklLastU > 0.0_R8Ki, "Multi-member BucklU1 should be > 0")
      call check(error, abs(sum(m%BucklLastShare) - 1.0_R8Ki) < 1.0e-12_R8Ki, "Energy shares must sum to 1.0")
      call check(error, all(m%BucklLastShare >= 0.0_R8Ki), "Energy shares must be non-negative")
      call check(error, m%BucklLastMem == 10_IntKi, "Governing member should be user MemberID 10")
      call check(error, m%BucklLastShr > 0.5_R8Ki .and. m%BucklLastShr < 1.0_R8Ki, "Governing share should be strictly in (0.5, 1.0)")
      call check(error, m%BucklLastShare(2) > 0.0_R8Ki, "Coupled column 20 should carry positive share")

      call cleanup_fixture(Init, p, m)
   end subroutine test_multi_member_energy_share

   subroutine test_tight_coupling_and_perturbation_guard(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat
      character(ErrMsgLen)   :: ErrMsg
      real(R8Ki)             :: Pcr

      call build_column_fixture(4, 99, [1, 2, 3, 4, 5, 6], Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_Init failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (4.0_R8Ki * real(COL_L, R8Ki)**2)

      call set_column_axial_load(5, 1.5_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "iter 0 failed")
      call check(error, abs(m%BucklLastU - 1.5_R8Ki) < 0.01_R8Ki, "iter 0 BucklLastU should be ~1.5")
      call check(error, .not. m%BucklWarned, "iter 0 must not trigger BucklWarned before commit")
      call check(error, m%BucklMaxU == 0.0_R8Ki, "iter 0 must not update BucklMaxU before commit")

      m%BucklInPerturb = .true.
      call set_column_axial_load(5, 10.0_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      m%BucklInPerturb = .false.
      call check(error, ErrStat == ErrID_None, "perturb step failed")
      call check(error, abs(m%BucklLastU - 1.5_R8Ki) < 0.01_R8Ki, "FD perturbation must be a no-op")
      call check(error, .not. m%BucklWarned, "FD perturbation must not trigger warning")
      call check(error, m%BucklMaxU == 0.0_R8Ki, "FD perturbation must not update BucklMaxU")

      call set_column_axial_load(5, 0.4_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "iter 1 failed")
      call check(error, abs(m%BucklLastU - 0.4_R8Ki) < 0.005_R8Ki, "converged iter 1 must overwrite predictor to ~0.4")

      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, abs(m%BucklLastU - 0.4_R8Ki) < 0.005_R8Ki, "repeat identical call must keep ~0.4")

      call set_column_axial_load(5, 1.2_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.1_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "t=0.1 step failed")
      call check(error, abs(m%BucklMaxU - 0.4_R8Ki) < 0.005_R8Ki, "committed BucklMaxU from t=0.0 must be ~0.4, not predictor 1.5")
      call check(error, m%BucklMaxTime == 0.0_DbKi, "BucklMaxTime should be 0.0")
      call check(error, .not. m%BucklWarned, "t=0.0 converged 0.4 must not trip warning")
      call check(error, abs(m%BucklLastU - 1.2_R8Ki) < 0.01_R8Ki, "t=0.1 BucklLastU should be ~1.2")

      call set_column_axial_load(5, 5.0_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.05_DbKi, p, m, ErrStat, ErrMsg)
      call check(error, m%BucklLastT == 0.1_DbKi, "backward-in-time call must not change BucklLastT")
      call check(error, abs(m%BucklLastU - 1.2_R8Ki) < 0.01_R8Ki, "backward-in-time call must not change BucklLastU")

      call SD_Buckl_Commit(p, m)
      call check(error, abs(m%BucklMaxU - 1.2_R8Ki) < 0.01_R8Ki, "final commit BucklMaxU should be ~1.2")
      call check(error, m%BucklMaxTime == 0.1_DbKi, "final commit BucklMaxTime should be 0.1")
      call check(error, m%BucklWarned, "final commit of 1.2 should trip BucklWarned")

      call cleanup_fixture(Init, p, m)
   end subroutine test_tight_coupling_and_perturbation_guard

   subroutine test_init_guards_error_paths(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat
      character(ErrMsgLen)   :: ErrMsg

      call build_column_fixture(2, 1, [1, 2, 3, 4, 5, 6], Init, p, m, ErrStat, ErrMsg)
      p%Floating = .true.
      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat >= AbortErrLev, "Floating=true must return fatal error")
      p%Floating = .false.

      p%SlDNonLinear = .true.
      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat >= AbortErrLev, "SlDNonLinear=true must return fatal error")
      p%SlDNonLinear = .false.

      p%SttcSolve = 0_IntKi
      p%nDOFM     = 1_IntKi
      p%nDOF__L   = 10_IntKi
      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat >= AbortErrLev, "SttcSolve=0 with nDOFM<nDOF__L must return fatal error")
      p%SttcSolve = 1_IntKi
      p%nDOFM     = 0_IntKi

      call cleanup_fixture(Init, p, m)
      p%BucklMod      = 1_IntKi
      p%OutBucklModes = 0_IntKi
      p%Floating      = .false.
      p%SlDNonLinear  = .false.
      p%SttcSolve     = 1_IntKi
      p%nDOF_red      = 12_IntKi
      p%NMembers      = 1_IntKi
      allocate(p%ID__F(6))
      p%ID__F = [1, 2, 3, 4, 5, 6]
      allocate(Init%K(12, 12))
      Init%K = 0.0_R8Ki
      call SD_Buckl_Init(Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat >= AbortErrLev, "Singular KE=0 must return fatal error")

      call cleanup_fixture(Init, p, m)
   end subroutine test_init_guards_error_paths

   subroutine test_json_output_write(error)
      type(error_type), allocatable, intent(out) :: error
      type(SD_InitType)      :: Init
      type(SD_ParameterType) :: p
      type(SD_MiscVarType)   :: m
      integer(IntKi)         :: ErrStat, Un, ios
      character(ErrMsgLen)   :: ErrMsg
      character(len=256)     :: line
      logical                :: foundModes, foundBuckl1
      real(R8Ki)             :: Pcr

      call build_column_fixture(2, 5, [1, 2, 3, 4, 5, 6], Init, p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "Init failed: "//trim(ErrMsg))
      if (allocated(error)) then
         call cleanup_fixture(Init, p, m)
         return
      end if

      p%OutBucklModes = 1_IntKi
      Pcr = PI_TEST**2 * real(COL_E, R8Ki) * real(COL_I, R8Ki) / (4.0_R8Ki * real(COL_L, R8Ki)**2)

      call set_column_axial_load(3, 0.7_R8Ki * Pcr, Init, p, m)
      call SD_Buckl_Step(0.0_DbKi, p, m, ErrStat, ErrMsg)
      call SD_Buckl_Commit(p, m)

      call GetNewUnit(Un, ErrStat, ErrMsg)
      open(unit=Un, status='scratch', form='formatted', action='readwrite', iostat=ios)
      call check(error, ios == 0, "Failed to open scratch JSON unit")
      write(Un, '(A)', advance='no') '{"type":"BucklingModes"'
      m%BucklUnSum = Un
      call SD_Buckl_WriteJSON(p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_WriteJSON (active) failed: "//trim(ErrMsg))
      call check(error, m%BucklUnSum == -1_IntKi, "BucklUnSum must be reset to -1 after close")

      m%BucklMaxU = 0.0_R8Ki
      call GetNewUnit(Un, ErrStat, ErrMsg)
      open(unit=Un, status='scratch', form='formatted', action='readwrite', iostat=ios)
      call check(error, ios == 0, "Failed to open second scratch JSON unit")
      write(Un, '(A)', advance='no') '{"type":"BucklingModes"'
      m%BucklUnSum = Un
      call SD_Buckl_WriteJSON(p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_WriteJSON (empty) failed: "//trim(ErrMsg))
      call check(error, m%BucklUnSum == -1_IntKi, "BucklUnSum must be reset to -1 after empty close")

      call GetNewUnit(Un, ErrStat, ErrMsg)
      open(unit=Un, file='test_buckl_modes_tmp.json', status='replace', form='formatted', action='write', iostat=ios)
      write(Un, '(A)', advance='no') '{"type":"BucklingModes"'
      m%BucklMaxU = 0.7_R8Ki
      m%BucklUnSum = Un
      call SD_Buckl_WriteJSON(p, m, ErrStat, ErrMsg)
      call check(error, ErrStat == ErrID_None, "SD_Buckl_WriteJSON (file) failed")

      foundModes  = .false.
      foundBuckl1 = .false.
      call GetNewUnit(Un, ErrStat, ErrMsg)
      open(unit=Un, file='test_buckl_modes_tmp.json', status='old', form='formatted', action='read', iostat=ios)
      do
         read(Un, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, '"Modes"') > 0) foundModes = .true.
         if (index(line, '"Buckl1"') > 0) foundBuckl1 = .true.
      end do
      close(Un, status='delete')
      call check(error, foundModes, "JSON must contain Modes key")
      call check(error, foundBuckl1, "JSON must contain Buckl1 entry")

      call cleanup_fixture(Init, p, m)
   end subroutine test_json_output_write

end module test_SD_Buckling
