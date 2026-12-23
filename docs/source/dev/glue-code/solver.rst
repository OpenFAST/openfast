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

1. **TC/Option-1 Jacobian** (``BuildJacobianTC``) — for the main time-stepping
   convergence loop.
2. **IO Jacobian** (``BuildJacobianIO``) — for the initial and linearization
   input-output solve.

Variable selection (``VF_Solve`` flag)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

During ``FAST_SolverInit → SetVarSolveFlags``, the ``VF_Solve`` flag is set on
the variables that must appear in the Jacobian:

* **Continuous states** of all TC modules (automatically).
* **Motion mesh** inputs/outputs of TC-to-TC mappings (all fields).
* **Motion mesh** input accelerations of TC-to-Option1 or
  Option1-to-TC mappings.
* **Load mesh** inputs and outputs involved in any TC/Option1 mapping.
* **Load mesh** displacement outputs of the destination module when the mapping
  carries moments (needed for moment-arm Jacobian terms).
* **Variable-to-variable** mapped inputs/outputs of TC/Option1 modules.

Any variable with ``VF_NoLin`` is excluded from ``VF_Solve`` regardless
of the above criteria.

Jacobian structure (TC Jacobian)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The assembled TC Jacobian **J** has size ``NumJ × NumJ``, where:

.. math::

   N_J = \underbrace{N_Q}_{\text{TC states}} +
         \underbrace{N_{U_T}}_{\text{TC inputs}} +
         \underbrace{N_{U_1}}_{\text{Option-1 inputs}}

The columns and rows are partitioned as:

.. math::

   \mathbf{J} = \begin{bmatrix}
     J_{11} & J_{12} \\
     J_{21} & J_{22}
   \end{bmatrix}

where

* **J₁₁** (``NumQ × NumQ``) — derivative of the acceleration residual with
  respect to TC displacement/velocity states (formed from the module
  ``dXdx`` sub-Jacobians plus the generalized-alpha tangent).
* **J₁₂** (``NumQ × NumU_T``) — derivative of the acceleration residual with
  respect to TC inputs (from ``dXdu``).
* **J₂₁** (``NumU_T × NumQ``) — derivative of the input residual with
  respect to TC states (from ``dUdx = dUdy · dYdx``).
* **J₂₂** (``NumU × NumU``) — derivative of the input residual with
  respect to inputs.

Load conditioning (preconditioning) is applied to all Jacobian rows and columns
corresponding to load variables (forces and moments), not only to J₂₂.  The
load rows of J are divided by ``UJacSclFact`` and the load columns are
multiplied by ``UJacSclFact``, affecting entries in J₁₂ and J₂₁ as well.

The right-hand side (XB) contains the residuals:

* **State residual** (rows ``iJX``): difference between the predicted
  velocity derivative and the module-computed accelerations.
* **Input residual** (rows ``iJU``): difference between the inputs computed
  from mesh mappings (``FAST_InputSolve``) and the current iterate.

The loads portion of the right-hand side (rows ``iJL``) is also divided by
``UJacSclFact`` before the solve and multiplied back afterwards.

Per-module Jacobian contributions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The module-level Jacobian sub-matrices are computed by finite differencing
inside ``BuildJacobianTC`` and ``BuildJacobianIO`` using the ``MV_Perturb`` /
``MV_ComputeDiff`` / ``MV_ComputeCentralDiff`` utilities from ``ModVar``.  For
each variable flagged ``VF_Solve``:

1. Apply a positive perturbation of magnitude ``Var%Perturb`` to the working
   state/input array.
2. Call ``FAST_CalcOutput`` (or ``FAST_GetContStateDeriv``).
3. Apply an equal negative perturbation.
4. Call again.
5. Compute the central difference: ``(y_plus - y_minus) / (2·Perturb)``.

For orientation variables (``FieldOrientation``), perturbations are applied by
quaternion composition rather than direct addition (``MV_Perturb``), and
differences are extracted as rotation vectors (``MV_ComputeDiff``).

Linear solve
~~~~~~~~~~~~

The LU factorisation of **J** is computed with ``LAPACK_getrf`` and the system
is solved with ``LAPACK_getrs`` (packed in ``NWTC_LAPACK``).  The same
factored matrix is reused across convergence iterations until the update
strategy triggers a rebuild.
