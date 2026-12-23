.. _dev-glue-code-linearization:

Linearization Implementation
============================

This page describes how the linearization in
``modules/openfast-library/src/FAST_ModGlue.f90`` is implemented.  The
linearization inputs, steady-state trimming, and output files are
described in :ref:`glue-code-linearization`.

.. contents::
   :local:
   :depth: 2

Variable selection
------------------

During ``ModGlue_Init``, the ``VF_Linearize`` flag is applied to variables
according to the ``LinInputs`` and ``LinOutputs`` settings:

* **States (x)**: the ``VF_Linearize`` flag is always set on all continuous
  state variables of every participating module.
* **Inputs (u)**:

  * ``LIN_NONE`` → flag cleared on all input variables.
  * ``LIN_STANDARD`` → keeps whatever ``VF_Linearize`` flag was set in the
    module's ``InitVars``; module developers choose the *standard* input set.
  * ``LIN_ALL`` → flag set on all input variables.
  * Variables with ``VF_NoLin`` always have ``VF_Linearize`` cleared,
    regardless of the above setting.

* **Outputs (y)**:

  * ``LIN_NONE`` → flag cleared on all output variables.
  * ``LIN_STANDARD`` → flag set only on outputs that also carry ``VF_WriteOut``.
  * ``LIN_ALL`` → flag set on all output variables.
  * Variables with ``VF_NoLin`` are always excluded.

The combined variable set is assembled into a ``ModGlueType`` named ``Lin``
via ``ModGlue_CombineModules``.

Linearization at an operating point
-------------------------------------

``ModGlue_Linearize_OP`` assembles the full-system matrices at a single
operating point (time / azimuth):

1. **Module Jacobians**: for each module,
   ``FAST_JacobianPInput`` and ``FAST_JacobianPContState`` are called to
   compute the per-module sub-matrices *dYdu*, *dXdu*, *dYdx*, *dXdx* by
   central-difference finite differentiation.  The perturbation magnitudes are
   taken from each variable's ``Perturb`` field (see :ref:`glue-code-modvar`).

2. **Operating point extraction**: ``FAST_GetOP`` packs the current states,
   inputs, and outputs into the linearization arrays
   (``ModGlue%Lin%x``, ``%u``, ``%y``).

3. **Coupling matrices**: the input-output coupling matrices *dUdu* and *dUdy*
   are assembled from the mesh-mapping Jacobians to account for the fact that
   some module inputs are functions of other modules' outputs.

4. **Full-system assembly**: the per-module sub-matrices are placed into the
   combined glue-level matrices using the ``iGlu`` index ranges stored in
   each ``ModVarType``.

5. **Output**: ``ModGlue_CalcWriteLinearMatrices`` writes the ``.lin`` file
   containing:

   * Operating point values (**x_op**, **u_op**, **y_op**)
   * linearization channel names (from ``LinNames``)
   * Derivative order indicators (``VF_DerivOrder1``, ``VF_DerivOrder2``)
   * Rotating-frame flags (``VF_RotFrame``)
   * Full-system matrices **A**, **B**, **C**, **D**, **dUdu**, **dUdy**
   * Per-module matrices (if ``LinOutMod=True``)
   * Full Jacobians (if ``LinOutJac=True``)

Module developer responsibilities
-----------------------------------

To participate in linearization a module must:

1. Call ``MV_AddVar`` / ``MV_AddMeshVar`` with appropriate ``VF_Linearize``
   flags and supply ``LinNames`` for all variables that may appear in the
   standard linearization set.

2. Implement ``<Mod>_JacobianPInput`` and ``<Mod>_JacobianPContState``
   subroutines (or supply analytical Jacobians through the registry).  The
   glue code calls these via the ``FAST_JacobianPInput`` /
   ``FAST_JacobianPContState`` wrappers in ``FAST_Funcs.f90``.

3. Implement ``<Mod>_GetOP`` (via the registry) to extract the operating-point
   values of states, inputs, and outputs.

4. Mark variables that should **not** participate in linearization with
   ``VF_NoLin``.

5. Mark variables in the rotating reference frame with ``VF_RotFrame`` so that
   multi-blade coordinate (MBC) transformations applied by post-processing
   tools are aware of these variables.

The ``Name`` argument to ``MV_AddVar`` / ``MV_AddMeshVar`` and the entries in
``LinNames`` should follow the conventions in :ref:`glue-code-lin-naming` for
consistency with post-processing tools.
