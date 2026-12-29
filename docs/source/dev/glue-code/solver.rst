.. _dev-glue-code-solver:

Solver Implementation
=====================

This page describes the implementation of the tight-coupling solver in
``modules/openfast-library/src/FAST_Solver.f90``.  The solver inputs, the
generalized-alpha scheme, the Jacobian update strategy, and the convergence
check are described in :ref:`glue-code-solver`.

.. contents::
   :local:
   :depth: 2

Module ordering
---------------

During ``FAST_SolverInit`` each module is categorised based on ``ModCoupling``
and its own physics type, and added to the ordered index arrays in the
``Glue_TCParam`` structure.  A module may appear in more than one array, and
its coupling category flags are the combination of the arrays it is in:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Array
     - Modules (in order)
   * - ``iModTC``
     - ElastoDyn, BeamDyn, SubDyn, ExtPtfm (when ``ModCoupling ≥ 2``)
   * - ``iModOpt1``
     - ServoDyn (when structural controllers are present); ElastoDyn,
       BeamDyn, SubDyn, ExtPtfm (when ``ModCoupling = 1``); SED, AeroDyn
       (MHK), HydroDyn, OrcaFlex, MoorDyn
   * - ``iModOpt2``
     - ServoDyn, SED, ElastoDyn, BeamDyn, SubDyn, ExtPtfm, InflowWind,
       SeaState, AeroDyn (land), AeroDisk, ExtLoads, FEAMooring, IceDyn,
       IceFloe, MAP++, SoilDyn
   * - ``iModPost``
     - ServoDyn, ExternalInflow
   * - ``iModInit``
     - SED, ElastoDyn, BeamDyn, SubDyn, ExtPtfm, InflowWind, ExtLoads
       (Step 0 initialisation only)

``iModInit`` is used only at the initial time, in ``FAST_SolverStep0``.  Before
the first full input-output solve, each module in this list gets an input solve
and a ``CalcOutput``, in the order listed.  Running the structural and inflow
modules first, in this order, makes the outputs that ServoDyn's inputs depend on
available at the initial time.

``iModOpt2`` intentionally includes the tight-coupling modules (and the
structural modules that are Option 1 when ``ModCoupling = 1``).  In the
Option 2 step, every module in ``iModOpt2`` gets an input solve and a
``CalcOutput``, but states are only advanced for modules that are not
tight-coupling modules.  The tight-coupling modules are included so that their
outputs are calculated from the *predicted* states before the explicitly coupled
modules (AeroDyn, InflowWind, etc.) do their input solves.  A module that is in
both ``iModOpt1`` and ``iModOpt2`` (e.g. ServoDyn with structural controllers,
or SED) has its states advanced in the Option 2 step and not again in the
Option 1 step.

ExternalInflow is only in ``iModPost``: its input solve is done after the
convergence iterations, alongside ServoDyn, because the external CFD code gets
the final structural positions from OpenFAST through pointers.

Jacobian construction
---------------------

Two separate Jacobians are assembled:

1. **TC/Option-1 Jacobian** (``BuildJacobianTC``, stored in ``m%Mod%Lin%J``)
   — for the Newton iterations of each time step.
2. **IO Jacobian** (``BuildJacobianIO``, stored in ``m%IO_Jac``) — for the
   input-output solve in ``FAST_CalcOutputsAndSolveForInputs``, which is used
   for the initial-time solve (``FAST_SolverStep0``) and for the mode-shape
   VTK output (``CalcOutputModeShapeVTK``).  It is not used for
   linearization.  It is :math:`\mathbf{J}_{IO} = dUdu + dUdy \cdot dYdu`
   over all tight-coupling and Option 1 inputs.

Variable selection (``VF_Solve`` flag)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

During ``FAST_SolverInit → SetVarSolveFlags``, the ``VF_Solve`` flag is set on
the variables that must appear in the Jacobian.  Only mappings whose source
and destination modules are both tight-coupling or Option 1 modules are
considered:

* **Continuous states** of all tight-coupling modules.
* **Motion mesh mappings**:

  * between two tight-coupling modules: all fields of the source output and
    destination input meshes;
  * otherwise (a tight-coupling and an Option 1 module): the translational
    and angular accelerations of both the source output and the destination
    input.

* **Load mesh mappings**: the forces and moments of the source output and
  destination input.  Between two tight-coupling modules, if the destination
  mesh has moments, also the destination module's displacement and
  orientation outputs and the source module's translational displacement
  input used for the moment-arm terms.
* **Variable-to-variable mappings**: only source and destination variables
  that are forces, moments, or scalars with ``DerivOrder = 2``.

Modules may also set ``VF_Solve`` themselves (e.g. the HydroDyn
additional-DOF inputs and outputs).  Finally, ``VF_Solve`` is cleared from any
input or output that has ``VF_NoLin``.

Jacobian structure (TC Jacobian)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The unknowns of the Newton iteration are the acceleration increments
:math:`\Delta\dot{v}` of the tight-coupling states and the input increments
:math:`\Delta u`.  The assembled TC Jacobian **J** has size
``NumJ × NumJ``, where

.. math::

   N_J = \underbrace{N_Q}_{\text{TC states}} +
         \underbrace{N_{U_T}}_{\text{TC inputs}} +
         \underbrace{N_{U_1}}_{\text{Option-1 inputs}}

:math:`N_Q` is the number of ``iq`` rows (one per displacement scalar;
displacement and velocity variables of the same quantity share a row).  The
rows and columns are partitioned as

.. math::

   \mathbf{J} = \begin{bmatrix}
     J_{11} & J_{12} \\
     J_{21} & J_{22}
   \end{bmatrix}

with (``x1`` the displacement states, ``x2`` the velocity states, ``T`` the
tight-coupling inputs and outputs, and ``Tan`` the tangent matrix of the
orientation states):

* **J₁₁** (``NumQ × NumQ``):
  :math:`I - \gamma' \, \partial X_2/\partial x_2 - \beta' \, (\partial X_2/\partial x_1) \, \mathrm{Tan}`.
* **J₁₂** (``NumQ × NumU_T``): :math:`-\partial X_2/\partial u_T`.
* **J₂₁** (``NumU × NumQ``, all tight-coupling and Option 1 inputs):
  :math:`\gamma' \, dU/dy_T \cdot \partial Y_T/\partial x_2 + \beta' \, dU/dy_T \cdot (\partial Y_T/\partial x_1) \, \mathrm{Tan}`.
* **J₂₂** (``NumU × NumU``, all tight-coupling and Option 1 inputs):
  :math:`dUdu + dUdy \cdot dYdu`.

The states depend only on the tight-coupling inputs, so the state rows are zero
in the Option 1 input columns. The inputs depend on the states only through the
tight-coupling outputs, so J₂₁ uses the tight-coupling output columns
(:math:`y_T`) of ``dUdy``, for every input row. The Option 1 inputs (e.g.
HydroDyn and MoorDyn inputs, which come from the ElastoDyn platform motion) are
coupled to the states this way, not only the tight-coupling inputs.

Load conditioning (preconditioning) is applied to all Jacobian rows and columns
corresponding to load variables (forces and moments), not only to J₂₂.  The
load rows of J are divided by ``UJacSclFact`` and the load columns are
multiplied by ``UJacSclFact``, affecting entries in J₁₂ and J₂₁ as well.

The right-hand side (XB) contains the residuals:

* **State residual** (rows ``iJX``): difference between the module-computed
  accelerations and the predicted accelerations.
* **Input residual** (rows ``iJU``): difference between the inputs computed
  from mesh mappings (``FAST_InputSolve``) and the current iterate.

The loads portion of the right-hand side (rows ``iJL``) is also divided by
``UJacSclFact`` before the solve and multiplied back afterwards.

Per-module Jacobian contributions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``BuildJacobianTC`` and ``BuildJacobianIO`` do not differentiate the modules
themselves.  They call the ``FAST_JacobianPContState`` and
``FAST_JacobianPInput`` wrappers in ``FAST_Funcs.f90``, which dispatch to each
module's ``<Mod>_JacobianPContState`` and ``<Mod>_JacobianPInput`` routines
and place the results into the glue matrices using the variables' ``iGlu``
ranges.  ``BuildJacobianTC`` requests ``dXdx``, ``dYdx``, ``dXdu``, and
``dYdu`` from the tight-coupling modules and only ``dYdu`` from the Option 1
modules; ``BuildJacobianIO`` requests ``dYdu`` from both.  Both then call
``FAST_LinearizeMappings`` to form ``dUdu`` and ``dUdy``.

Most modules compute their Jacobians by central finite differences over the
variables passed in (the variables of the filtered ``ModData``), using the
``ModVar`` utilities:

1. Perturb the variable by ``+Var%Perturb`` (``MV_Perturb``).
2. Call the module's ``CalcOutput`` (or ``CalcContStateDeriv``).
3. Perturb by ``-Var%Perturb`` and call again.
4. Form the central difference (``MV_ComputeCentralDiff``).

For orientation variables (``FieldOrientation``), perturbations are applied by
quaternion composition rather than direct addition (``MV_Perturb``), and
differences are extracted as rotation vectors (``MV_ComputeDiff``).

Linear solve
~~~~~~~~~~~~

The LU factorisation of **J** is computed with ``LAPACK_getrf`` and the system
is solved with ``LAPACK_getrs`` (packed in ``NWTC_LAPACK``).  The
factorisation is done in place, overwriting ``J``.  The factored matrix is
reused across convergence iterations until the update strategy triggers a
rebuild.
