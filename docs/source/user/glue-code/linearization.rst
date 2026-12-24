.. _glue-code-linearization:

Linearization
=============

OpenFAST can linearise the full multi-physics system about a periodic (or
static) operating point to produce continuous-time, first-order state-space
matrices of the form

.. math::

   \dot{\mathbf{x}} &= A\,\mathbf{x} + B\,\mathbf{u} \\
   \mathbf{y}       &= C\,\mathbf{x} + D\,\mathbf{u}

together with the coupling matrices *dUdu* (input-to-input feed-through) and
*dUdy* (output-to-input coupling).  The linearization engine lives in
``modules/openfast-library/src/FAST_ModGlue.f90``.

.. contents::
   :local:
   :depth: 2

User inputs for linearization
------------------------------

The following parameters appear in the main OpenFAST input file (``*.fst``)
under the **Linearization** section.

.. list-table::
   :header-rows: 1
   :widths: 25 12 63

   * - Parameter
     - Type
     - Description
   * - ``Linearize``
     - logical
     - Master switch.  Set to ``True`` to enable all linearization
       functionality.  When ``False`` all other linearization parameters are
       ignored.
   * - ``CalcSteady``
     - logical
     - When ``True``, OpenFAST first runs the simulation forward until the
       outputs at each target azimuth converge from one rotor revolution to the
       next (steady-state trimming), then performs linearization at each
       azimuth.  When ``False``, linearization is performed at user-specified
       absolute simulation times (``LinTimes``).
   * - ``TrimCase``
     - integer
     - Controller degree of freedom trimmed during ``CalcSteady`` to achieve
       periodic steady state.

       * ``1`` – yaw
       * ``2`` – generator torque
       * ``3`` – collective blade pitch
   * - ``TrimTol``
     - real
     - RMS convergence tolerance on normalised output error across one
       rotor revolution.  Trimming stops when the error falls below this
       value.   Typical value: ``1.0e-5``.
   * - ``TrimGain``
     - real
     - Proportional gain used by the built-in trim controller.
       Units are rad/(rad/s) for yaw/pitch cases and N·m/(rad/s) for
       the torque case.
   * - ``Twr_Kdmp``
     - real
     - Artificial tower damping coefficient (N/(m/s)) added during the
       ``CalcSteady`` run to help damp transients and reach steady state
       faster.  Set to 0 to disable.
   * - ``Bld_Kdmp``
     - real
     - Artificial blade damping coefficient (N/(m/s)) during ``CalcSteady``.
   * - ``NLinTimes``
     - integer
     - Number of linearization time points per rotor revolution (or number of
       equally spaced absolute time instants when ``CalcSteady=False``).
       Must be ≥ 1.  For a periodic model at least 12 azimuths are typically
       needed to resolve the per-revolution variation.
   * - ``LinTimes``
     - real array
     - Absolute simulation times (seconds) at which to linearise when
       ``CalcSteady=False``.  Length must equal ``NLinTimes``.  Ignored when
       ``CalcSteady=True``.
   * - ``LinInputs``
     - integer
     - Controls which input variables appear in the **B** and **D** matrices.

       * ``0`` (``LIN_NONE``) – no inputs; produces state matrix only.
       * ``1`` (``LIN_STANDARD``) – inputs flagged ``VF_Linearize`` by the
         module (default set by each module's ``InitVars``).
       * ``2`` (``LIN_ALL``) – all module inputs including debug ones.
   * - ``LinOutputs``
     - integer
     - Controls which output variables appear in the **C** and **D** matrices.

       * ``0`` (``LIN_NONE``) – no outputs.
       * ``1`` (``LIN_STANDARD``) – ``WriteOutput`` channels only
         (``VF_WriteOut`` flag).
       * ``2`` (``LIN_ALL``) – all module outputs.
   * - ``LinOutJac``
     - logical
     - When ``True`` (requires ``LinInputs=LinOutputs=2``), the full module
       Jacobian matrices are written to the linearization output file for
       debugging.
   * - ``LinOutMod``
     - logical
     - When ``True``, per-module ``.lin`` files are written in addition to the
       full-system file.

Module support for linearization
----------------------------------

Modules that appear in the linearization variable ordering (set in
``ModGlue_Init``) are:

InflowWind → SeaState → ServoDyn → ElastoDyn → BeamDyn → AeroDyn →
HydroDyn → SubDyn → ExtPtfm → MAP++ → MoorDyn

A module that is not in this ordered list causes a fatal error if
``Linearize=True``.

Steady-state trimming (``CalcSteady``)
---------------------------------------

When ``CalcSteady=True``, ``ModGlue_CalcSteady`` is called at each time step
to detect periodicity:

1. The module outputs tagged ``VF_Linearize`` (excluding ``VF_WriteOut``) are
   collected into a buffer indexed by azimuth angle.
2. After each complete revolution the outputs at each of the ``NLinTimes``
   azimuth targets are compared against the previous revolution via the
   normalised RMS error:

   .. math::

      \varepsilon = \sqrt{\frac{1}{N} \sum_{i=1}^{N}
        \left(\frac{y_i^{\rm current} - y_i^{\rm previous}}{r_i}\right)^2}

   where :math:`r_i = \max(y_{i,\rm max} - y_{i,\rm min},\, 0.01)` is the
   output range from the current revolution (with a floor to avoid division 
   by near-zero).

3. When :math:`\varepsilon < \texttt{TrimTol}`, ``FoundSteady=True`` and
   linearization at all ``NLinTimes`` azimuths proceeds automatically.

4. If the simulation reaches within approximately two revolutions of ``TMax``
   without converging, a warning is issued and linearization is forced.

The azimuth interpolation between buffer samples uses the extrapolation
routines from ``MV_ExtrapInterp`` (supports constant, linear, and quadratic
schemes depending on the number of available samples).

Output file format
-------------------

Each linearization call produces a file named
``<RootName>.<N>.lin`` where *N* is the linearization index (1 … ``NLinTimes``).
The file is a plain-text ASCII file that can be read by the
`openfast_io <https://github.com/OpenFAST/openfast_io>`_ Python library or the
`pyFAST <https://github.com/OpenFAST/pyFAST>`_ post-processing tools.

The file header gives the simulation time, rotor speed (rad/s), blade-1
azimuth (rad), and wind speed (m/s) at the linearization time.  It is followed
by the operating point and the state-space matrices **A**, **B**, **C**, and
**D**.  When ``LinOutJac = True`` the coupling matrices **dUdu** and **dUdy**
are also written, and when ``LinOutMod = True`` each module's matrices are
written to a separate file ``<RootName>.<N>.<Abbr>.lin``.

.. _glue-code-lin-naming:

Variable naming conventions
----------------------------

In linearization output files each channel label follows the pattern:

``<ModAbbr> <MeshName> <Field> [, component [, node [, unit]]]``

Examples:

* ``ED BlPitch1, rad`` – ElastoDyn individual blade-1 pitch state
* ``AD B1N001Fx force, node 1, N`` – AeroDyn blade 1 node 1 X-force input
* ``BD_1 B1TipTDxr translation displacement, node 10, m`` – BeamDyn instance 1

Implementation details
----------------------

How the linearization variables are selected, how the full-system matrices
are assembled, and what a module must provide to support linearization are
described in :ref:`dev-glue-code-linearization`.
