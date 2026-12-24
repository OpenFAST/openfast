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

Only modules in the linearization module order ``p%Lin%iMod`` (InflowWind,
SeaState, ServoDyn, ElastoDyn, BeamDyn, AeroDyn, HydroDyn, SubDyn, ExtPtfm,
MAP++, MoorDyn, set in ``ModGlue_Init``) can be linearized; if
``Linearize = True`` and any other module is used, ``ModGlue_Init`` returns a
fatal "not supported in linearization" error.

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
via ``ModGlue_CombineModules``, using the filter
``VF_Linearize + VF_Mapping + VF_Mesh``: variables involved in mappings are
included even when they are not linearization inputs or outputs, so that
``dUdu`` and ``dUdy`` can be formed (see :ref:`glue-code-modglue`).

Linearization at an operating point
-------------------------------------

``ModGlue_Linearize_OP`` assembles the full-system matrices at a single
operating point (time / azimuth):

1. **Module Jacobians and operating points**: for each module in
   ``p%Lin%iMod``, ``FAST_JacobianPInput`` and ``FAST_JacobianPContState``
   compute the module Jacobians *dYdu*, *dXdu*, *dYdx*, and *dXdx* and place
   them into the glue-level matrices using the variables' ``iGlu`` ranges.
   ``FAST_GetOP`` then extracts the module's operating-point inputs,
   outputs, states, and state derivatives into ``ModGlue%Lin%u``, ``%y``,
   ``%x``, and ``%dx``.  It is called after the Jacobian routines because some
   modules (MoorDyn) set their operating point in those routines.  If
   ``LinOutMod = True``, the module's own matrices are written to a separate
   file at this point.

2. **Coupling matrices**: ``FAST_LinearizeMappings`` forms *dUdu* and *dUdy*
   from the mappings between the modules.

3. **Output**: ``ModGlue_CalcWriteLinearMatrices`` writes the glue-level
   ``.lin`` file and computes the state-space matrices **A**, **B**, **C**,
   and **D** of the coupled system from the module Jacobians, *dUdu*, and
   *dUdy* (``CalcGlueStateMatrices``, with loads conditioned by
   ``UJacSclFact``).

If operating points are being saved for mode-shape visualization, the
operating point is also saved at the start (``ModGlue_SaveOperatingPoint``).

The glue-level file ``<RootName>.<N>.lin`` contains:

* the simulation time, rotor speed (rad/s), azimuth (rad), and wind speed
  (m/s) at the linearization time,
* the operating-point values (**x_op**, **dx_op**, **u_op**, **y_op**) with
  the channel names (from ``LinNames``), the rotating-frame flags
  (``VF_RotFrame``), and the derivative order of each state (from
  ``VF_DerivOrder1`` / ``VF_DerivOrder2``),
* the state-space matrices **A**, **B**, **C**, and **D**, and
* only if ``LinOutJac = True``: **dUdu**, **dUdy**, and **J** (where
  allocated).

With ``LinOutMod = True``, each module's matrices are written to a separate
file ``<RootName>.<N>.<Abbr>.lin`` containing the module Jacobians *dXdx*,
*dXdu*, *dYdx*, and *dYdu* (written as **A**, **B**, **C**, **D**, and, with
``LinOutJac = True``, also under their own names).

Module developer responsibilities
-----------------------------------

To participate in linearization a module must:

1. Call ``MV_AddVar`` / ``MV_AddMeshVar`` with appropriate ``VF_Linearize``
   flags and supply ``LinNames`` for all variables that may appear in the
   standard linearization set.

2. Implement ``<Mod>_JacobianPInput`` and ``<Mod>_JacobianPContState``.
   They receive the module's filtered ``ModData%Vars`` as their first
   argument and must compute the Jacobians for those variables, either
   analytically or by finite differences (see
   :ref:`glue-code-perturbation-values`).  The glue code calls them via the
   ``FAST_JacobianPInput`` / ``FAST_JacobianPContState`` wrappers in
   ``FAST_Funcs.f90``.

3. Support extraction of the operating point.  ``FAST_GetOP`` uses the
   registry-generated ``<Mod>_VarsPackInput``, ``<Mod>_VarsPackOutput``, and
   ``<Mod>_VarsPackContState`` routines; modules with extended inputs also
   provide a hand-written routine to pack them (e.g.
   ``ED_PackExtInputAry``).  State derivatives are obtained from
   ``<Mod>_CalcContStateDeriv``.

4. Be added to the ``select case`` dispatch of each wrapper in
   ``FAST_Funcs.f90`` (an unlisted module gives an "Unsupported module ID"
   error) and to the linearization module order ``p%Lin%iMod`` in
   ``ModGlue_Init``.

5. Mark variables that should **not** participate in linearization with
   ``VF_NoLin``.

6. Mark variables in the rotating reference frame with ``VF_RotFrame`` so that
   multi-blade coordinate (MBC) transformations applied by post-processing
   tools are aware of these variables.

The ``Name`` argument to ``MV_AddVar`` / ``MV_AddMeshVar`` and the entries in
``LinNames`` should follow the conventions in :ref:`glue-code-lin-naming` for
consistency with post-processing tools.
