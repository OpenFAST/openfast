.. _glue-code-solver:

Solver
======

The OpenFAST tight-coupling solver is implemented in
``modules/openfast-library/src/FAST_Solver.f90``.  It integrates the continuous
states and resolves the input-output coupling between modules using a
generalized-alpha scheme with Newton-Raphson convergence iterations.

.. contents::
   :local:
   :depth: 2

.. _glue-code-solver-inputs:

User input parameters
---------------------

All solver parameters are set in the main OpenFAST input file
(``*.fst``) under the **Feature Switches and Flags** and
**Tight-Coupling / Solver** sections.

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Parameter
     - Type
     - Description
   * - ``DT``
     - real
     - Global (solver) time step in seconds.  All module time steps must be
       equal to or an integer sub-divisor of ``DT``.
   * - ``ModCoupling``
     - integer
     - Coupling method.

       * ``1`` – Loose coupling: structural modules (ED/BD/SD) are treated as
         Option 1 and do **not** participate in the tight Newton loop.
       * ``2`` – Tight coupling with fixed Jacobian updates (``DT_UJac``
         controls update frequency).
       * ``3`` – Tight coupling with adaptive Jacobian updates (the Jacobian is
         rebuilt whenever the Newton loop fails to converge within the
         iteration budget).
   * - ``RhoInf``
     - real
     - Numerical damping parameter ρ∞ for the generalized-alpha integrator.
       Range [0, 1]; 1 = no numerical damping (second-order accurate), 0 =
       maximum damping (first-order accurate).  Typical value: **0.9**.
       Reducing ``RhoInf`` below 1 damps high-frequency numerical noise at the
       cost of slightly reduced accuracy and period elongation, especially
       of the higher-frequency modes.
   * - ``MaxConvIter``
     - integer
     - Maximum number of Newton convergence iterations per time step before the
       solver declares convergence failure.  Typical value: **20**.
       With ``ModCoupling=2`` or ``1``, a fatal error is issued on failure;
       with ``ModCoupling=3`` the step is first restarted with a new Jacobian,
       unless the Jacobian was already built at the start of the step, before
       a warning is emitted.
   * - ``ConvTol``
     - real
     - Convergence tolerance.  The iteration stops when the root-mean-square
       of the Newton update vector (its `L2`-norm divided by the square root
       of the number of values) falls below this value.  The state part of
       the update vector contains acceleration increments (m/s², rad/s²), not
       displacements, so ``ConvTol`` should be chosen on that scale.
       Typical value: ``1.0e-4``.  Tighter tolerances increase
       computational cost but may be needed for stiff problems.
   * - ``NumCrctn``
     - integer
     - Number of correction passes per time step (0 = prediction only).
       Each correction keeps the converged states and inputs of the previous
       pass, advances the loosely coupled modules again using those results,
       and continues the Newton iterations from the converged solution.
       See :ref:`glue-repeated-time-step` for the module time steps this
       requires.
   * - ``DT_UJac``
     - real
     - Time interval (seconds) between scheduled Jacobian rebuilds.  Applies
       for all values of ``ModCoupling``; with ``ModCoupling=3`` the Jacobian
       is additionally rebuilt when convergence fails.

       * If ``DT_UJac < DT``: the Jacobian is rebuilt at a fraction of the
         convergence-iteration budget.
       * If ``DT_UJac ≥ DT``: the Jacobian is rebuilt every
         ``CEILING(DT_UJac/DT)`` time steps.
       * Setting ``DT_UJac`` very large (e.g. ``9999``) freezes the Jacobian
         for the entire simulation; useful for profiling or when the system
         is nearly linear and the Jacobian is expensive.
   * - ``UJacSclFact``
     - real
     - Conditioning scale factor applied to load rows and columns of the
       Jacobian.  Force and moment variables are divided by this factor before
       the linear solve and multiplied back afterwards, equalising the magnitude
       of load entries relative to acceleration entries.  A good starting value
       is the full-system mass (total mass of rotor + nacelle + tower +
       substructure), e.g. **1.0e6** kg, which is used in most of the
       regression tests; may need adjustment for very large or very small
       turbines.
   * - ``CompElast``
     - integer
     - Select the structural dynamics module: ``1`` = ElastoDyn,
       ``2`` = BeamDyn (blades only, ElastoDyn still handles the tower/platform),
       ``3`` = Simplified ElastoDyn.  ElastoDyn and BeamDyn become TC members
       when ``ModCoupling ≥ 2``.  Simplified ElastoDyn is never a TC member;
       it is an Option 1 module.
   * - ``CompSub``
     - integer
     - Sub-structural module: ``0`` = none, ``1`` = SubDyn, ``2`` = ExtPtfm.
       SubDyn and ExtPtfm join the TC set when ``ModCoupling ≥ 2``.
   * - ``CompSoil``
     - integer
     - Soil-structure interaction module: ``0`` = none, ``1`` = SoilDyn.
       SoilDyn requires SubDyn (``CompSub = 1``) and is an Option 2 module.
   * - ``CompHydro``
     - integer
     - ``0`` = none, ``1`` = HydroDyn.  HydroDyn is always Option 1.
   * - ``CompMooring``
     - integer
     - ``0`` = none, ``1`` = MAP++, ``2`` = FEAMooring, ``3`` = MoorDyn,
       ``4`` = OrcaFlex.  MoorDyn and OrcaFlex are Option 1; MAP++ and
       FEAMooring are Option 2 (explicit loose coupling).
   * - ``CompAero``
     - integer
     - Aerodynamics module: ``0`` = none, ``1`` = AeroDisk, ``2`` = AeroDyn.
       AeroDyn is Option 2 for land-based turbines and Option 1 for MHK.
   * - ``CompServo``
     - integer
     - Controller module: ``0`` = none, ``1`` = ServoDyn.  ServoDyn is
       Post-solve by default but becomes Option 1 when structural controllers
       (tower, blade, nacelle StC) are active.

Generalized-alpha integration
------------------------------

The tight-coupling solver integrates second-order ODEs of the form

.. math::

   \mathbf{M}\,\ddot{\mathbf{q}} = \mathbf{f}(\mathbf{q}, \dot{\mathbf{q}}, t)

using the **generalized-alpha method** (Chung & Hulbert, 1993).  Given the
spectral radius ρ∞ specified by ``RhoInf``, the method parameters are:

.. math::

   \alpha_m &= \frac{2\rho_\infty - 1}{\rho_\infty + 1} \\
   \alpha_f &= \frac{\rho_\infty}{\rho_\infty + 1} \\
   \gamma   &= \tfrac{1}{2} - \alpha_m + \alpha_f \\
   \beta    &= \tfrac{1}{4}(1 - \alpha_m + \alpha_f)^2

Two derived coefficients used throughout the convergence loop are:

.. math::

   \beta'   &= h^2 \beta \frac{1 - \alpha_f}{1 - \alpha_m} \\
   \gamma'  &= h \gamma  \frac{1 - \alpha_f}{1 - \alpha_m}

where *h* = ``DT``.

**State vector layout** – the solver maintains a per-module *generalized
coordinate* (q) vector with four columns:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Column
     - Meaning
   * - ``q``
     - Displacement / orientation states (``DerivOrder = 0``)
   * - ``v``
     - Velocity states (``DerivOrder = 1``)
   * - ``vd``
     - Acceleration (physical, from module ``CalcContStateDeriv``)
   * - ``a``
     - Algorithmic acceleration (generalized-alpha internal variable)

State prediction at the start of each step.  The initial guess of the
acceleration at the next step is the converged acceleration of the current
step, and the algorithmic acceleration follows from the generalized-alpha
recurrence
:math:`(1-\alpha_m)a_{n+1} + \alpha_m a_n = (1-\alpha_f)\dot{v}_{n+1} + \alpha_f \dot{v}_n`:

.. math::

   \dot{v}_{n+1}^{\rm pred} &= \dot{v}_n \\
   a_{n+1}^{\rm pred}  &= \frac{\dot{v}_n - \alpha_m a_n}{1 - \alpha_m} \\
   q_{n+1}^{\rm pred}  &= q_n + h v_n + h^2[(\tfrac{1}{2} - \beta)a_n + \beta\, a_{n+1}^{\rm pred}] \\
   v_{n+1}^{\rm pred}  &= v_n + h[(1-\gamma)a_n + \gamma\, a_{n+1}^{\rm pred}]

Each Newton iteration then solves for an acceleration increment
:math:`\Delta\dot{v}` and updates the states by
:math:`\dot{v} \mathrel{+}= \Delta\dot{v}`,
:math:`a \mathrel{+}= \tfrac{1-\alpha_f}{1-\alpha_m}\Delta\dot{v}`,
:math:`v \mathrel{+}= \gamma'\Delta\dot{v}` and
:math:`q \mathrel{+}= \beta'\Delta\dot{v}`.

The loosely coupled modules are advanced using the predicted states, before
the Newton iterations, so the accuracy of the prediction sets the accuracy of
that coupling when no correction passes are used.

At the initial time, after the initial input-output solve, the accelerations
:math:`\dot{v}_0` of the tight-coupling modules are calculated from their
continuous state derivatives and the algorithmic accelerations are set to
:math:`a_0 = \dot{v}_0`.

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

Jacobian update strategy
~~~~~~~~~~~~~~~~~~~~~~~~

``ModCoupling = 2`` (fixed updates)
   The Jacobian is rebuilt if either of these counters reaches zero:

   * ``UJacStepsRemain`` — steps remaining; initialised to
     ``CEILING(DT_UJac/DT)`` each time the Jacobian is rebuilt.
   * ``UJacIterRemain`` — iteration budget; initialised to
     ``CEILING(DT_UJac/DT · MaxConvIter)`` when ``DT_UJac < DT``.

   On convergence failure the solver returns a fatal error immediately.

``ModCoupling = 3`` (adaptive updates)
   If the convergence loop fails, the step is restarted with a new Jacobian:
   the tight-coupling states are predicted again from the current step, the
   inputs of all modules are restored to the values extrapolated to the next
   step (saved at the start of the step), and the Jacobian is rebuilt on the
   first iteration.  A restart is not a correction pass and does not count
   towards ``NumCrctn``.

   A restart starts from the same states and inputs as the failed attempt, so
   it only helps when the Jacobian was out of date.  The step is therefore not
   restarted if its Jacobian was already built on the first iteration of the
   step (on the first time step, on a scheduled update, or by a restart),
   which also limits each step to one restart.  In that case, or if the
   restarted step still does not converge, a non-fatal warning is issued and
   the simulation proceeds.  The first time step is not treated differently
   from any other step.

.. _glue-repeated-time-step:

Module time steps when a time step can be repeated
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A correction pass (``NumCrctn > 0``) and a restart (``ModCoupling = 3``) both
repeat a time step: the module states are reset to the start of the step and
the loosely coupled modules are advanced again.  Two modules keep a record of
their last call outside of their states, and that record is only consistent
with a repeated step if the module acts at most once per glue-code time step,
at the start of the step.  When ``NumCrctn > 0`` or ``ModCoupling = 3``, the
solver therefore requires at initialization that:

* ``DTfvw`` in OLAF is a whole multiple of the glue-code time step ``DT``, so
  that the wake update of a repeated step can be undone, and
* ``DLL_DT`` in ServoDyn is a whole multiple of ``DT`` when a Bladed-style DLL
  controller is used.  The DLL is called once per ``DLL_DT`` and is not called
  again when a step is repeated.

Both conditions hold when these time steps are left at their default values
and the modules use the glue-code time step.  ``DTAero`` and the ServoDyn
``DT`` may still be smaller than ``DT``.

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

Convergence check
~~~~~~~~~~~~~~~~~

After each Newton step the convergence error is the root-mean-square of the
update vector:

.. math::

   e = \frac{\|\Delta \mathbf{z}\|_2}{\sqrt{N_J}}

where :math:`\Delta \mathbf{z}` combines the state updates, which are
acceleration increments :math:`\Delta\dot{v}` of the tight-coupling states,
and the input updates (with the load updates divided by ``UJacSclFact``).  Dividing by :math:`\sqrt{N_J}`
makes the error independent of the size of the model.  The loop
exits if ``e < ConvTol`` (``ErrID_None``) or the iteration count reaches
``MaxConvIter`` (``ErrID_Fatal`` or ``ErrID_Warn`` depending on
``ModCoupling``).

Output channels from the solver
--------------------------------

Three output channels are written to ``DriverWriteOutput`` each step and
appear in the output file when enabled:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Index
     - Content
   * - 1
     - Total convergence iterations in the step (``TotalIter``)
   * - 2
     - Final convergence error (``ConvError``)
   * - 3
     - Number of Jacobian rebuilds in the step (``NumUJac``)
