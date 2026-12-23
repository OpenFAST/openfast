.. _glue-code-overview:

Glue Code Overview
==================

The OpenFAST glue code is the software layer that connects individual physics modules
(ElastoDyn, AeroDyn, HydroDyn, ServoDyn, etc.) into a coupled simulation.  It lives
primarily in ``modules/openfast-library/src/`` and relies on the ``ModVar`` module in
``modules/nwtc-library/src/ModVar.f90`` for an abstract description of every
variable exchanged between modules.

High-level responsibilities include:

* Initialising each module and registering its variables with the glue code
* Managing multi-rate sub-stepping (modules whose time step is a divisor of the
  global time step)
* Mapping outputs of one module to inputs of another (motion meshes, load meshes,
  and scalar variables)
* Running the time-stepping loop under either loose coupling or tight
  generalized-alpha coupling
* Linearising the assembled system to produce state-space matrices

Source files
------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - File
     - Purpose
   * - ``FAST_Subs.f90``
     - Top-level initialisation: reads input file, calls each module's ``_Init``,
       and calls ``MV_AddModule`` to register every module with the glue code.
   * - ``FAST_ModGlue.f90``
     - Combines per-module variable descriptions into a monolithic ``ModGlueType``
       structure via ``ModGlue_CombineModules``; performs linearization
       (``ModGlue_Linearize_OP``) and steady-state trimming
       (``ModGlue_CalcSteady``).
   * - ``FAST_Solver.f90``
     - Implements the generalized-alpha tight-coupling solver
       (``FAST_SolverStep``), the input-output convergence loop
       (``FAST_CalcOutputsAndSolveForInputs``), and Jacobian assembly.
   * - ``FAST_Mapping.f90``
     - Mesh-to-mesh and variable-to-variable transfer mappings.
   * - ``FAST_Funcs.f90``
     - Wrappers around module-level ``CalcOutput``, ``UpdateStates``,
       ``CalcContStateDeriv``, ``GetOperatingPoint``, and ``SetOperatingPoint``
       that dispatch to the correct module instance.
   * - ``ModVar.f90`` (nwtc-library)
     - The ``ModVar`` module: data structures (``ModVarType``, ``ModVarsType``,
       ``ModDataType``, ``DatLoc``) and all ``MV_*`` subroutines.

Module coupling categories
--------------------------

Coupling categories are assigned to each module during initialisation in
``FAST_SolverInit``.  The categories are bit flags, so a module can belong to
more than one; for example, the tight-coupling modules are also flagged as
Option 2 (see :ref:`glue-code-solver`), and ServoDyn is always Option 2 and Post,
and also Option 1 when structural controllers are present.

.. list-table::
   :header-rows: 1
   :widths: 20 15 65

   * - Category
     - Flag
     - Description
   * - Tight Coupling (TC)
     - ``MC_Tight``
     - States and accelerations are solved simultaneously via the generalized-alpha
       Newton iteration.  ElastoDyn, BeamDyn, SubDyn, and ExtPtfm are
       tight-coupling modules when ``ModCoupling`` ≥ 2.
   * - Option 1
     - ``MC_Option1``
     - Modules that are implicitly coupled and converged in the same
       Newton loop: HydroDyn, MoorDyn, OrcaFlex, Simplified ElastoDyn (SED),
       AeroDyn for MHK, and ServoDyn with structural controllers (plus
       ElastoDyn, BeamDyn, SubDyn, and ExtPtfm when ``ModCoupling`` = 1).
   * - Option 2
     - ``MC_Option2``
     - Loosely coupled modules that are called once per step before the convergence
       loop (InflowWind, SeaState, AeroDyn, etc.).
   * - Post
     - ``MC_Post``
     - Explicitly coupled modules whose inputs depend on the outputs of
       implicitly coupled modules; input solve is deferred until after the
       convergence loop (ServoDyn, ExternalInflow).

Time-stepping loop (overview)
------------------------------

Each time step advances the solution from :math:`t_n` to :math:`t_{n+1}`
following the tight-coupling algorithm shown below.

.. code-block:: text

    Time advancement (from t_n):
        1) Extrapolate inputs of all modules to t_n+1
        2) Predict states and algorithmic accelerations of
           tight-coupling modules at t_n+1 (generalized-alpha)
    ┌──▶3) Advance loosely coupled modules and solve explicit IO
    │      at t_n+1
    │ ┌▶4) Newton iteration at t_n+1 to jointly:
    │ │       a) Calculate outputs of tight-coupling and Option 1
    │ │          modules
    │ │       b) Correct states and algorithmic accelerations of
    │ │          tight-coupling modules from acceleration increments
    │ └────── c) Correct inputs of tight-coupling and Option 1
    │            modules from input increments
    │   5) Solve remaining explicit IO at t_n+1
    │      (ServoDyn, ExternalInflow)
    └── 6) Correct t_n+1 solution (NumCrctn times; go back to 3)
        7) Advance time to t_n+1

The steps are:

1. **Extrapolate inputs** of all modules to :math:`t_{n+1}`
   (``FAST_ExtrapInterp``, called before ``FAST_SolverStep``).
2. **Predict tight-coupling states** – use the generalized-alpha (Newmark)
   predictor to predict the states and algorithmic accelerations of the
   tight-coupling modules at :math:`t_{n+1}` (see :ref:`glue-code-solver`).
3. **Advance loosely coupled modules and solve explicit IO** at
   :math:`t_{n+1}`, in module order:

   a. Option 2 modules – input solve, state update (except tight-coupling
      modules), and ``CalcOutput``.  Tight-coupling module outputs are
      calculated from the predicted states.
   b. Option 1 modules – input solve, and state update unless already
      advanced in step 3a.
   c. Tight-coupling modules – input solve.

4. **Newton iteration** at :math:`t_{n+1}` (inner loop, at most
   ``MaxConvIter`` iterations) to jointly:

   a. calculate the outputs of the tight-coupling and Option 1 modules,
   b. correct the states and algorithmic accelerations of the tight-coupling
      modules from the acceleration increments, and
   c. correct the inputs of the tight-coupling and Option 1 modules from the
      input increments,

   until the update norm falls below ``ConvTol``.
5. **Solve remaining explicit IO** – post-solve input solves for ServoDyn and
   ExternalInflow.
6. **Correct the** :math:`t_{n+1}` **solution** – repeat from step 3
   ``NumCrctn`` times, keeping the converged states and inputs of the previous
   pass.  With ``ModCoupling = 3``, a convergence failure with an out-of-date
   Jacobian instead restarts the step from step 2 with a new Jacobian.
7. **Advance time** to :math:`t_{n+1}` – the predicted states become the
   current states (``FAST_AdvanceToNextTimeStep_T``).

Module registration and variable ordering are described in detail in
:ref:`glue-code-modvar`.  How the per-module variables are assembled into
global arrays and Jacobian matrices is covered in :ref:`glue-code-modglue`.
The solver algorithm and Jacobian construction are covered in
:ref:`glue-code-solver`.
