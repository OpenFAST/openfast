.. _dev-glue-code:

Glue Code Implementation
========================

This section describes the implementation of the OpenFAST glue code for module
and glue-code developers: how modules describe their variables to the glue
code, how those variables are combined into global arrays, how the
tight-coupling solver builds and solves its Jacobian, and how linearization is
assembled.  The coupling approach, the solver and linearization inputs, and
the time-stepping algorithm are described in the user documentation
(:ref:`glue-code`).

The glue code lives primarily in ``modules/openfast-library/src/`` and relies
on the ``ModVar`` module in ``modules/nwtc-library/src/ModVar.f90``.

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

.. toctree::
   :maxdepth: 2

   modvar
   modglue
   solver
   linearization
