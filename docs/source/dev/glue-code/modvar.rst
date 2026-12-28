.. _glue-code-modvar:

Module Variables (``ModVar``)
=============================

The ``ModVar`` module (``modules/nwtc-library/src/ModVar.f90``) provides the data
structures and subroutines that allow each physics module to declare its
continuous states, inputs, and outputs in a way that the glue code can
manipulate generically—without knowing the internals of any particular module.

The complete type hierarchy—from ``DatLoc`` and ``ModVarType`` through
``ModVarsType`` and ``ModDataType`` up to the top-level ``ModGlueType``—is
illustrated in :numref:`fig-modvar-types`.

.. contents::
   :local:
   :depth: 2

Data structures
---------------

``DatLoc``
~~~~~~~~~~

A ``DatLoc`` (data location) is a small structure used to uniquely identify
where a particular variable lives inside a module's derived-type hierarchy:

.. code-block:: fortran

   TYPE :: DatLoc
     INTEGER(IntKi) :: Num   ! Field number in the module's input, output, or state type
     INTEGER(IntKi) :: i1    ! Index 1
     INTEGER(IntKi) :: i2    ! Index 2
     INTEGER(IntKi) :: i3    ! Index 3
     INTEGER(IntKi) :: i4    ! Index 4
     INTEGER(IntKi) :: i5    ! Index 5
   END TYPE DatLoc

A ``DatLoc`` value is created once per variable inside each module's
``InitVars`` subroutine, using the Fortran structure constructor with a
registry-generated field number (e.g. ``DatLoc(ED_y_BladeRootMotion, i)``),
and passed to ``MV_AddVar`` / ``MV_AddMeshVar``.  The glue code stores this
value inside each ``ModVarType`` and uses ``MV_EqualDL`` to match variables
across source and destination modules when setting up mappings.
``MV_EqualDL`` compares only ``Num``, ``i1``, ``i2``, and ``i3`` (``i4`` and
``i5`` are ignored) and returns false if either ``Num`` is zero.

``ModVarType``
~~~~~~~~~~~~~~

Describes a single variable (or group of variables for a mesh field):

.. code-block:: fortran

   TYPE :: ModVarType
     INTEGER(IntKi)        :: Field       ! Field type (FieldForce, FieldTransDisp, ...)
     INTEGER(IntKi)        :: Nodes       ! Number of nodes (mesh variables only)
     INTEGER(IntKi)        :: Num         ! Total number of scalar values
     INTEGER(IntKi)        :: Flags       ! Bit-mask of VF_* flags
     INTEGER(IntKi)        :: DerivOrder  ! 0=disp/orientation, 1=velocity, 2=acceleration, -1=other
     INTEGER(IntKi)        :: iLoc(2)     ! [start, end] in module-local array
     INTEGER(IntKi)        :: iGlu(2)     ! [start, end] in glue-level array
     INTEGER(IntKi)        :: iq(2)       ! [start, end] in solver state (q) array
     INTEGER(IntKi)        :: iLB, iUB    ! User array bounds (for array-valued scalars)
     INTEGER(IntKi)        :: j, k, m, n  ! Additional user-defined indices
     REAL(R8Ki)            :: Perturb     ! Perturbation size for Jacobian finite differences
     TYPE(DatLoc)          :: DL          ! Data location
     CHARACTER(VarNameLen) :: Name        ! Human-readable variable name
     CHARACTER(LinChanLen), ALLOCATABLE :: LinNames(:)  ! Per-value linearization labels
   END TYPE ModVarType

``ModVarsType``
~~~~~~~~~~~~~~~

Holds all variables for one module, partitioned into three groups:

.. code-block:: fortran

   TYPE :: ModVarsType
     INTEGER(IntKi)                :: Nx, Nu, Ny
     TYPE(ModVarType), ALLOCATABLE :: x(:)   ! Continuous states
     TYPE(ModVarType), ALLOCATABLE :: u(:)   ! Inputs
     TYPE(ModVarType), ALLOCATABLE :: y(:)   ! Outputs
   END TYPE ModVarsType

Discrete states, constraint states, miscellaneous variables, and parameters
are not included in ``ModVarsType`` because the glue code never manipulates
them directly; they are managed internally by each module.

``ModDataType``
~~~~~~~~~~~~~~~

Top-level container that the glue code holds for each module instance:

.. code-block:: fortran

   TYPE :: ModDataType
     CHARACTER(ChanLen) :: Abbr      ! Module abbreviation ("ED", "BD", ...)
     INTEGER(IntKi)     :: iMod      ! Index in glue module array
     INTEGER(IntKi)     :: ID        ! Module_ED, Module_BD, ...
     INTEGER(IntKi)     :: Ins       ! Instance number
     INTEGER(IntKi)     :: iRotor    ! Rotor index (0 = all rotors)
     INTEGER(IntKi)     :: SubSteps  ! Module sub-steps per solver step
     INTEGER(IntKi)     :: Category  ! Bit-mask of MC_* coupling flags
     REAL(R8Ki)         :: DT        ! Module time step
     TYPE(ModVarsType)  :: Vars
     TYPE(ModLinType)   :: Lin
   END TYPE ModDataType

Variable flags (``VF_*``)
-------------------------

Flags are combined via ``IOR`` and tested with ``MV_HasFlagsAll`` /
``MV_HasFlagsAny``.

.. list-table::
   :header-rows: 1
   :widths: 25 10 65

   * - Flag
     - Value
     - Meaning
   * - ``VF_None``
     - 0
     - No flags set; used as a wildcard that matches any variable.
   * - ``VF_Mesh``
     - 1
     - Variable is a mesh field (set automatically by ``MV_AddMeshVar``).
   * - ``VF_Line``
     - 2
     - Mesh is a *line* mesh (loads per unit length); linearization labels get
       ``/m`` suffix.
   * - ``VF_RotFrame``
     - 4
     - Variable lives in the rotating reference frame.
   * - ``VF_Linearize``
     - 8
     - Variable is included in the full-system linearization.  For inputs,
       the module's setting defines the *standard* set; the glue code then
       overrides the flag in ``ModGlue_Init`` according to ``LinInputs`` and
       ``LinOutputs`` (see :ref:`dev-glue-code-linearization`).
   * - ``VF_ExtLin``
     - 16
     - Variable is an extended linearization input or output (e.g. wave
       elevation, horizontal wind speed, shear exponent).
   * - ``VF_2PI``
     - 32
     - Scalar angle with range [0, 2π] (e.g. generator azimuth).
   * - ``VF_WM_Rot``
     - 64
     - Variable is a Wiener-Milenkovic rotation (used by BeamDyn).
   * - ``VF_WriteOut``
     - 128
     - Output variable associated with a ``WriteOutput`` channel.
   * - ``VF_Solve``
     - 256
     - Variable participates in the tight-coupling Jacobian or input-output
       convergence solve.  Normally set by ``FAST_SolverInit`` (see
       :ref:`dev-glue-code-solver`); a module may also set it on variables
       that need solver coupling not derived from the mappings (e.g. the
       HydroDyn additional-DOF inputs and outputs, and the ExtPtfm states).
   * - ``VF_AeroMap``
     - 512
     - Variable used in aeromap computation.
   * - ``VF_DerivOrder1``
     - 1024
     - Variable is written with derivative order 1 in the linearization
       file.  The derivative-order column of the ``.lin`` file is set only
       from ``VF_DerivOrder1`` / ``VF_DerivOrder2`` (otherwise 0), not from
       the variable's ``Field`` or ``DerivOrder``, so modules set these flags
       on their states explicitly.
   * - ``VF_DerivOrder2``
     - 2048
     - Variable is written with derivative order 2 in the linearization
       file.
   * - ``VF_Mapping``
     - 4096
     - Variable participates in a module-to-module transfer mapping.
   * - ``VF_NoLin``
     - 8192
     - Excludes an input or output from linearization and from the solver
       (clears ``VF_Linearize`` and ``VF_Solve`` on inputs and outputs; it has
       no effect on states).

Field types (``Field*``)
------------------------

Used in the ``Field`` member of ``ModVarType`` and in ``MV_AddMeshVar``'s
``Fields`` argument:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Constant
     - Meaning
   * - ``FieldForce``
     - Nodal force (N)
   * - ``FieldMoment``
     - Nodal moment (N·m)
   * - ``FieldTransDisp``
     - Translational displacement (m)
   * - ``FieldOrientation``
     - Orientation, stored internally as unit-quaternion parameters (rad)
   * - ``FieldTransVel``
     - Translational velocity (m/s)
   * - ``FieldAngularVel``
     - Angular velocity (rad/s)
   * - ``FieldTransAcc``
     - Translational acceleration (m/s²)
   * - ``FieldAngularAcc``
     - Angular acceleration (rad/s²)
   * - ``FieldAngularDisp``
     - Angular displacement (rad) relative to the reference orientation.  Each
       value is treated as an independent scalar angle (e.g. ElastoDyn platform
       roll/pitch/yaw, SED generator azimuth); unlike ``FieldOrientation``,
       the values are never composed as a 3-D rotation.
   * - ``FieldScalar``
     - Generic scalar values

Convenience arrays defined in ``ModVar.f90``:

* ``LoadFields``   = ``[FieldForce, FieldMoment]``
* ``TransFields``  = ``[FieldTransDisp, FieldTransVel, FieldTransAcc]``
* ``AngularFields``= ``[FieldOrientation, FieldAngularVel, FieldAngularAcc, FieldAngularDisp]``
* ``MotionFields`` = ``[FieldTransDisp, FieldOrientation, FieldTransVel, FieldAngularVel, FieldTransAcc, FieldAngularAcc]``
  (``FieldAngularDisp`` is not included)

Mesh variables may only use the force, moment, and motion fields above;
``FieldScalar`` and ``FieldAngularDisp`` cause an "Invalid mesh field type"
error.  A mesh variable has ``Num = 3 × Nodes``.

Adding module variables
-----------------------

Each module that participates in the glue code must implement an
``InitVars`` (or equivalent) subroutine that populates a ``ModVarsType``
structure by calling the ``MV_Add*`` subroutines documented below.  This
subroutine is called during the module's ``_Init`` routine and the resulting
``Vars`` is passed immediately to ``MV_AddModule``.

``MV_AddVar``
~~~~~~~~~~~~~

Adds a single (possibly multi-element) scalar variable to a variable array.

.. code-block:: fortran

   subroutine MV_AddVar(VarAry, Name, Field, DL, &
                        Num, iAry, jAry, kAry, &
                        Flags, DerivOrder, Perturb, LinNames, Active)

.. list-table::
   :header-rows: 1
   :widths: 20 10 70

   * - Argument
     - Intent
     - Description
   * - ``VarAry``
     - ``INOUT``
     - Allocatable array of ``ModVarType``; the new variable is appended.
   * - ``Name``
     - ``IN``
     - Human-readable name used in debug output and linearization labels.
   * - ``Field``
     - ``IN``
     - Field type constant (``FieldScalar``, ``FieldTransDisp``, etc).
   * - ``DL``
     - ``IN``
     - ``DatLoc`` identifying where the data live in the module's derived type.
   * - ``Num``
     - ``IN`` (optional)
     - Number of scalar values.  Defaults to 1.  If 0, the call is a no-op.
   * - ``iAry``
     - ``IN`` (optional)
     - Starting lower-bound index if the data are stored in an array.
   * - ``jAry``, ``kAry``
     - ``IN`` (optional)
     - Second and third array indices (for 2-D or 3-D arrays).
   * - ``Flags``
     - ``IN`` (optional)
     - Initial ``VF_*`` flag bit-mask.  Defaults to ``VF_None``.
   * - ``DerivOrder``
     - ``IN`` (optional)
     - Override the derivative order inferred from ``Field``: 0 for
       displacements and orientations, 1 for velocities, 2 for accelerations,
       and -1 for loads and scalars.
   * - ``Perturb``
     - ``IN`` (optional)
     - Finite-difference perturbation magnitude.  Defaults to zero, so it must
       be given for any variable that is perturbed (see
       :ref:`glue-code-perturbation-values`).
   * - ``LinNames``
     - ``IN`` (optional)
     - Array of per-value linearization channel labels.  **Required** for all
       non-mesh variables, including scalars; its length must equal ``Num``,
       or initialization fails.  Mesh variables get their labels generated
       automatically.
   * - ``Active``
     - ``IN`` (optional)
     - Set to ``.false.`` to conditionally skip adding the variable.

**Example** – registering ServoDyn's high-speed shaft speed input:

.. code-block:: fortran

   call MV_AddVar(InitOut%Vars%u, "HSS_Spd", FieldScalar, &
                  DatLoc(SrvD_u_HSS_Spd), &
                  Perturb=0.1_R8Ki, &
                  LinNames=['HSS_Spd, rad/s'])

``MV_AddMeshVar``
~~~~~~~~~~~~~~~~~

Adds all requested mesh fields for a single ``MeshType`` to a variable array.
It is a convenience wrapper around ``MV_AddVar`` that iterates over the
``Fields`` argument and skips fields that are absent from the committed mesh.

.. code-block:: fortran

   subroutine MV_AddMeshVar(VarAry, Name, Fields, DL, Mesh, &
                            Flags, Perturbs, Active, iVar)

.. list-table::
   :header-rows: 1
   :widths: 20 10 70

   * - Argument
     - Intent
     - Description
   * - ``VarAry``
     - ``INOUT``
     - Allocatable array to append the new variable(s) to.
   * - ``Name``
     - ``IN``
     - Base name for all fields on this mesh.
   * - ``Fields``
     - ``IN``
     - Integer array of field-type constants; use the ``LoadFields``,
       ``MotionFields``, etc. convenience parameters where appropriate.
   * - ``DL``
     - ``IN``
     - ``DatLoc`` for this mesh within the module's data type.
   * - ``Mesh``
     - ``INOUT``
     - The committed ``MeshType``.  Its ``ID`` field is set to identify it in
       mesh-mapping operations.  The subroutine returns without adding anything
       if the mesh has not been committed.
   * - ``Flags``
     - ``IN`` (optional)
     - Extra ``VF_*`` flags added on top of ``VF_Mesh``.
   * - ``Perturbs``
     - ``IN`` (optional)
     - Array of perturbation values, one per entry in ``Fields``.
   * - ``Active``
     - ``IN`` (optional)
     - Conditionally disable the entire mesh variable registration.
   * - ``iVar``
     - ``OUT`` (optional)
     - Returns the assigned mesh ``ID`` so the caller can store it for later
       field look-ups.

**Example** – registering ElastoDyn's blade-root output motion mesh:

.. code-block:: fortran

   do i = 1, p%NumBl
      call MV_AddMeshVar(Vars%y, 'Blade root '//Num2LStr(i), MotionFields, &
                         DatLoc(ED_y_BladeRootMotion, i), &
                         Mesh=y%BladeRootMotion(i))
   end do

``MV_AddModule``
~~~~~~~~~~~~~~~~

After a module's ``InitVars`` subroutine is complete, the caller registers the
module with the glue code using ``MV_AddModule``.

.. code-block:: fortran

   subroutine MV_AddModule(ModDataAry, ModID, ModAbbr, Instance, &
                           ModDT, SolverDT, Vars, Linearize, &
                           ErrStat, ErrMsg, iRotor)

.. list-table::
   :header-rows: 1
   :widths: 20 10 70

   * - Argument
     - Intent
     - Description
   * - ``ModDataAry``
     - ``INOUT``
     - Allocatable array of ``ModDataType``; the new entry is appended.
   * - ``ModID``
     - ``IN``
     - Module identifier constant (``Module_ED``, ``Module_BD``, etc.).
   * - ``ModAbbr``
     - ``IN``
     - Short abbreviation string used in output labels (``"ED"``, ``"BD"``).
   * - ``Instance``
     - ``IN``
     - Instance number (1-based).  Most modules have a single instance.
   * - ``ModDT``
     - ``IN``
     - Module time step (seconds).  Must be an exact integer divisor of
       ``SolverDT``.
   * - ``SolverDT``
     - ``IN``
     - Solver (global) time step.
   * - ``Vars``
     - ``IN``
     - Populated ``ModVarsType`` from the module's ``InitVars`` call.
   * - ``Linearize``
     - ``IN``
     - Whether linearization is enabled.  Currently unused.
   * - ``ErrStat`` / ``ErrMsg``
     - ``OUT``
     - Error status and message.
   * - ``iRotor``
     - ``IN`` (optional)
     - Rotor number for multi-rotor turbines (0 = all rotors).

**Sub-stepping logic**: if ``ModDT < SolverDT``, ``MV_AddModule`` calculates
``ModData%SubSteps = NINT(SolverDT/ModDT)`` and validates that the module DT
divides the solver DT exactly.  An error is returned if ``ModDT > SolverDT``.

**Typical call sequence inside FAST_Subs.f90**:

.. code-block:: fortran

   ! Module computes its own Vars in Init (and may change dt_module)
   dt_module = p_FAST%DT
   call ED_Init(Init%InData_ED, ED%Input(INPUT_CURR, iRot), ED%p(iRot), ..., &
                dt_module, Init%OutData_ED(iRot), ErrStat2, ErrMsg2)
   ! Register with glue code
   call MV_AddModule(m_Glue%ModData, Module_ED, 'ED', iRot, dt_module, p_FAST%DT, &
                     Init%OutData_ED(iRot)%Vars, p_FAST%Linearize, ErrStat2, ErrMsg2, &
                     iRotor=iRot)

``MV_InitVarsJac``
~~~~~~~~~~~~~~~~~~

Called inside each module's ``InitVars`` after all ``MV_AddVar`` /
``MV_AddMeshVar`` calls are complete, and before ``MV_AddModule`` copies the
``Vars``.  For each variable it:

* sets ``Num`` for mesh variables (3 × ``Nodes``),
* assigns the module-local ``iLoc`` index ranges,
* generates the ``LinNames`` labels for mesh variables and checks that
  non-mesh variables supplied exactly ``Num`` labels,

and it then sets ``Vars%Nx / Nu / Ny`` and allocates the ``ModJacType``
working arrays used during Jacobian calculations.  The ``Linearize`` argument
does not currently change this behavior: the arrays are allocated and the
labels are kept either way.

.. code-block:: fortran

   subroutine MV_InitVarsJac(Vars, Jac, Linearize, ErrStat, ErrMsg)

.. _glue-code-perturbation-values:

Perturbation values
-------------------

Every variable carries a ``Perturb`` value used for central-difference
finite-differencing when building module-level Jacobians.  ``Perturb``
defaults to zero, so it must be set through the ``Perturb`` /
``Perturbs`` argument of ``MV_AddVar`` / ``MV_AddMeshVar`` for any variable
that is perturbed.  The value should be large enough that the resulting
change is distinguishable from numerical noise, but small enough to stay in
the linear regime.

Rather than fixed absolute values, perturbations should be based on
characteristic lengths, masses, or loads of the system, usually derived from
user inputs, so that they scale with the size of the model.  The modules
follow these patterns:

* **Translational displacements** are a small angle times a characteristic
  length: for example 0.2° × ``TowerHt`` for the ElastoDyn platform
  translations, 0.2° × ``BldFlexL`` (or 0.02° × ``BldFlexL``) for the
  ElastoDyn blade modes, 0.02° × ``TwrFlexL`` (or 0.002° × ``TwrFlexL``)
  for the tower modes, 0.2° × blade length in BeamDyn and AeroDyn, and
  0.2° × water depth in MAP++.
* **Rotations** are a small fixed angle, typically 0.2° or 2° (e.g. 2° for
  the ElastoDyn platform rotations and drivetrain degrees of freedom).
* **Velocities and accelerations** usually use the same perturbation as the
  corresponding displacement.
* **Forces and moments** are a fraction of a characteristic maximum thrust
  and torque, divided among the nodes the load is applied to.  ElastoDyn,
  SED, ExtPtfm, and BeamDyn estimate these from a scale length *L* as
  MaxThrust ≈ 170 *L*\ :sup:`2` N and MaxTorque ≈ 14 *L*\ :sup:`3` N·m,
  where *L* is max(``TipRad``, ``TowerHt``, 1 m) in ElastoDyn and SED, the
  blade length in BeamDyn, and a fixed 100 m in ExtPtfm.  The load
  perturbation is then 1 % of the maximum, divided by the number of nodes
  the load is applied to.
* **Module-specific scales** are used where a module has a better
  characteristic size, e.g. MoorDyn bases its translational perturbations on
  half of the smallest line slack.

ElastoDyn also enforces a lower bound of :math:`\sqrt{\epsilon}` (machine
epsilon) on its state perturbations.

The ``UJacSclFact`` input parameter (see :ref:`glue-code-solver-inputs`) is a
global conditioning factor that the solver applies to load variables in the
Jacobian to improve matrix conditioning when force/moment magnitudes are very
different from state magnitudes.

Orientation representation
--------------------------

Orientations are **not** stored or manipulated as direction cosine matrices
(DCMs) inside the glue-variable arrays.  Instead, a compact three-component
unit-quaternion parameterization is used:

.. math::

   \mathbf{q}_p = [q_1, q_2, q_3] \quad \text{where } q_0 = \sqrt{1 - q_1^2 - q_2^2 - q_3^2}

Because :math:`[q_0, q_1, q_2, q_3]` is a unit quaternion
(:math:`q_0^2 + q_1^2 + q_2^2 + q_3^2 = 1`) and :math:`q_0` is taken as the
non-negative root, the components are bounded by :math:`0 \le q_0 \le 1` and
:math:`-1 \le q_1, q_2, q_3 \le 1`.

This parameterization avoids the redundancy in a full DCM and enables
straightforward finite-differencing via quaternion composition
(``quat_compose``).  Conversion utilities exported from ``ModVar`` include
``dcm_to_quat``, ``quat_to_dcm``, ``quat_compose``, ``quat_inv``,
``quat_to_rvec``, ``rvec_to_quat``, ``wm_to_quat``, and ``quat_to_wm``.

When computing orientation differences for Jacobian rows, ``MV_ComputeDiff``
computes the relative rotation between the negative and positive-perturbation
quaternions and converts it to a rotation vector.
