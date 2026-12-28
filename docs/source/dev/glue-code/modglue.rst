.. _glue-code-modglue:

ModGlue – Combining Modules into Global Arrays
===============================================

``ModGlue_CombineModules`` is the single routine that transforms the
per-module variable descriptions registered by ``MV_AddVar`` /
``MV_AddMeshVar`` / ``MV_AddModule`` (see :ref:`glue-code-modvar`) into a
*monolithic* view of the coupled system.  The output of the routine is a
``ModGlueType`` structure whose ``Vars`` member holds globally indexed
arrays for every state, input, and output variable that belongs to a
specified set of modules.  These global arrays underpin both the solver
Jacobian construction (:ref:`dev-glue-code-solver`) and the linearization
procedure (:ref:`dev-glue-code-linearization`).

.. _fig-modvar-types:

.. figure:: ModVar.svg
   :alt: ModVar data structure hierarchy
   :align: center
   :width: 100%

   Complete data-structure hierarchy used by the glue code.  Types shown on
   the left (``DatLoc``, ``Field ID``, ``Variable Flag``) are referenced from
   each ``ModVarType``.  ``ModDataType`` (centre, per module) is collected into
   the top-level ``ModGlueType`` (right) by ``ModGlue_CombineModules``.

.. contents::
   :local:
   :depth: 2

The ``ModGlueType`` structure
------------------------------

``ModGlueType`` is defined in ``modules/openfast-library/src/Glue_Types.f90``:

.. code-block:: fortran

   type ModGlueType
      character(ChanLen)                    :: Name     ! Label (e.g. 'Solver', 'Lin')
      type(ModDataType), allocatable        :: ModData(:) ! Per-module view
      type(ModVarsType)                     :: Vars       ! Combined variable arrays
      type(ModLinType)                      :: Lin        ! Linearization matrices
      type(VarMapType),  allocatable        :: VarMaps(:) ! Relevant mappings
   end type ModGlueType

Key members:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Member
     - Description
   * - ``ModData(:)``
     - One entry per module included in this glue instance.  Each entry is a
       filtered copy of the original ``ModDataType``, containing only the
       variable subset selected by ``FlagFilter``.  Index ordering matches the
       ``iModAry`` argument passed to ``ModGlue_CombineModules``.
   * - ``Vars%x(:)``
     - Concatenated array of ``ModVarType`` descriptors for all *continuous-state*
       variables across the selected modules.
   * - ``Vars%u(:)``
     - Concatenated array of ``ModVarType`` descriptors for all *input* variables.
   * - ``Vars%y(:)``
     - Concatenated array of ``ModVarType`` descriptors for all *output* variables.
   * - ``Vars%Nx / %Nu / %Ny``
     - Total number of scalar values in each group (sum of ``Var%Num`` across
       all variables in ``Vars%x / %u / %y`` respectively).  These are the
       row/column dimensions of the global data arrays and Jacobian matrices.
   * - ``Lin``
     - Operating-point arrays and Jacobian matrices for the combined modules.
       See :ref:`glue-code-modlintype`.
   * - ``VarMaps(:)``
     - One entry for each mapping whose source **and** destination modules
       both appear in ``iModAry``, giving the variables the mapping connects.
       See :ref:`glue-code-varmaptype`.

.. _glue-code-modlintype:

The ``ModLinType`` structure
-----------------------------

``ModLinType`` is defined in the NWTC Library registry
(``Registry_NWTC_Library.txt``).  It is used in two places:

* ``ModDataType%Lin`` holds one module's operating point and Jacobians.
* ``ModGlueType%Lin`` holds the same quantities combined over all modules in
  the glue instance, in the order of the combined ``Vars`` arrays.

For a glue instance, ``ModGlue_CombineModules`` allocates these arrays only
when its ``Linearize`` argument is true.  That is always the case for the
solver (``Solver``) and AeroMap (``AeroMap``) instances, and for the
linearization instance (``Lin``) only when ``Linearize = True`` in the
OpenFAST input file.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Member
     - Description
   * - ``x``, ``dx``, ``u``, ``y``
     - Operating point: continuous states, their time derivatives, inputs,
       and outputs, packed in variable order (lengths ``Nx``, ``Nx``, ``Nu``,
       ``Ny``).
   * - ``dXdx``, ``dXdu``
     - Jacobians of the continuous-state equations with respect to the states
       and the inputs.
   * - ``dYdx``, ``dYdu``
     - Jacobians of the output equations with respect to the states and the
       inputs.
   * - ``dUdu``, ``dUdy``
     - Jacobians of the input-output relationships defined by the mappings
       between modules, with respect to the inputs and the outputs.  These
       are only used at the glue level: ``FAST_LinearizeMappings`` builds them
       from ``VarMaps``, starting from ``dUdu`` as the identity matrix.
   * - ``J``
     - Jacobian factored and solved by a nonlinear solver: the tight-coupling
       Jacobian in the solver instance (see :ref:`dev-glue-code-solver`) and the
       steady-state Jacobian in the AeroMap instance.  Not used for
       linearization.
   * - ``dXdy``
     - Jacobian of the continuous-state equations with respect to the outputs.
       Used only by the AeroMap steady-state solver; not used by the
       time-domain solver or by full-system linearization.

.. _glue-code-varmaptype:

The ``VarMapType`` structure
-----------------------------

``VarMapType`` is defined in the glue-code registry (``Glue_Registry.txt``).
Each entry links one mapping in the global ``Mappings`` array to the
variables it connects within a glue instance, so that mapping-derived
quantities can be indexed by variable:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Member
     - Description
   * - ``iMapping``
     - Index of the mapping in the global ``Mappings`` array.
   * - ``iModSrc``, ``iModDst``
     - Indices of the source and destination modules in ``ModGlue%ModData``.
   * - ``iVarSrc(:)``
     - Indices of the source module's output variables (``Vars%y``) connected
       by the mapping.  For a variable-to-variable mapping only element 1 is
       used; for a mesh mapping the array is indexed by field ID (e.g.
       ``iVarSrc(FieldForce)``).
   * - ``iVarDst(:)``
     - Indices of the destination module's input variables (``Vars%u``),
       indexed the same way as ``iVarSrc``.
   * - ``iVarSrcDisp(:)``
     - Load mesh mappings only: indices of the source module's displacement
       *input* variables (``Vars%u``), needed for the moment-arm terms.
   * - ``iVarDstDisp(:)``
     - Load mesh mappings only: indices of the destination module's
       displacement *output* variables (``Vars%y``), needed for the moment-arm
       terms.

``ModGlue_CombineModules`` adds an entry for each mapping whose source and
destination modules are both in the glue instance and whose variables were
found; a load mesh mapping also needs its displacement variables.
``VarMaps`` is then used by ``FAST_LinearizeMappings`` to build ``dUdu`` and
``dUdy``, and by the AeroMap solver to limit its input solves to the
mappings between its own modules.

The ``iLoc`` and ``iGlu`` index ranges
--------------------------------------

Each ``ModVarType`` carries two index ranges, ``iLoc(1:2)`` and ``iGlu(1:2)``,
whose meaning depends on which array the descriptor is in:

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - Descriptor in
     - ``iLoc``
     - ``iGlu``
   * - A module's own ``ModData%Vars``
     - Position in the module's own value arrays (set by ``MV_AddVar`` /
       ``MV_InitVarsJac``)
     - Not used
   * - ``ModGlue%ModData(i)%Vars``
     - Position in the module's own value arrays (unchanged)
     - Position in the glue-level arrays (length ``ModGlue%Vars%Nx / Nu / Ny``)
   * - ``ModGlue%Vars`` (combined)
     - Position in the glue-level arrays (copied from ``iGlu``)
     - Set to 0

The per-module copies in ``ModGlue%ModData`` therefore map between the two
layouts: ``iLoc`` indexes the module's arrays and ``iGlu`` indexes the glue
arrays.  ``ModGlue%ModData(i)%Vars%Nx / Nu / Ny`` keep the module's original
totals, so ``iLoc`` stays valid even though only the filtered variables are
copied.  The combined ``ModGlue%Vars`` arrays describe the glue-level vectors
directly, so their ``iLoc`` is the glue position.

The solver instance ``m%Mod`` is then re-indexed by ``CalcVarGlobalIndices``
(see :ref:`glue-code-modglue-solver`), so its glue-level layout differs from
the one produced by ``ModGlue_CombineModules``.

What ``ModGlue_CombineModules`` does
--------------------------------------

The subroutine signature is:

.. code-block:: fortran

   subroutine ModGlue_CombineModules(ModGlue, ModDataAry, Mappings, &
                                      iModAry, FlagFilter, Linearize, &
                                      ErrStat, ErrMsg, Name)

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Argument
     - Intent
     - Description
   * - ``ModGlue``
     - ``out``
     - The ``ModGlueType`` structure to populate.
   * - ``ModDataAry(:)``
     - ``in``
     - Full array of per-module data registered by the glue code.
   * - ``Mappings(:)``
     - ``in``
     - Full array of mesh and variable mappings.
   * - ``iModAry(:)``
     - ``in``
     - Ordered list of indices into ``ModDataAry`` specifying *which* modules
       to include and in *what order*.  The order determines the row/column
       layout of the global vectors and Jacobians.
   * - ``FlagFilter``
     - ``in``
     - Bitmask of ``VF_*`` flags.  Only variables that have **at least one** of
       these flags set (i.e. ``MV_HasFlagsAny(Var, FlagFilter)`` is true) are
       copied into the glue ``Vars`` arrays.
   * - ``Linearize``
     - ``in``
     - When ``.true.``, allocates the ``Lin`` operating-point arrays and the
       full-system Jacobian matrices.
   * - ``Name``
     - ``in`` (optional)
     - Human-readable label stored in ``ModGlue%Name`` (e.g. ``'Solver'``,
       ``'Lin'``).

The main steps performed internally are:

1. **Copy and index the filtered variables**.  For each module in ``iModAry``,
   copy the variable descriptors that pass the ``FlagFilter`` test into
   ``ModGlue%ModData(i)%Vars``, keeping their module ``iLoc`` and assigning
   ``iGlu`` ranges that are consecutive across all modules.  The totals of
   these ranges give ``ModGlue%Vars%Nx / Nu / Ny``.  When ``Linearize`` is
   false, ``LinNames`` are deallocated from the copies.

2. **Build the combined arrays**.  Copy each module's filtered descriptors
   into ``ModGlue%Vars%x / %u / %y``, setting ``iLoc`` to the glue position
   and ``iGlu`` to 0, and prepend a module prefix to each ``LinNames`` entry
   so that channel labels are unique.  The prefix is the module abbreviation
   (e.g. ``"ED"``), or the abbreviation and instance number (e.g. ``"BD_1"``)
   for BeamDyn and for any module with more than one instance; in that case
   ``ModGlue%ModData(i)%Abbr`` also becomes e.g. ``BD1``.

3. **Filter mappings**.  Iterate over the full ``Mappings`` array and retain
   only those where both ``iModSrc`` and ``iModDst`` appear in ``iModAry``.
   Re-index the retained entries against the local ``ModData`` position (not
   the global ``ModDataAry`` position) and store them in
   ``ModGlue%VarMaps``.

4. **Allocate linearization storage** (only when ``Linearize=.true.``).
   Allocate the ``Lin`` operating-point vectors (``x``, ``dx``, ``u``, ``y``)
   and the six Jacobian matrices (``dXdx``, ``dXdu``, ``dYdx``, ``dYdu``,
   ``dUdu``, ``dUdy``) dimensioned by ``Vars%Nx``, ``Vars%Nu``, and
   ``Vars%Ny``.  Each array is only allocated if all of its dimensions are
   greater than zero.  ``Lin%J`` and ``Lin%dXdy`` are not allocated here;
   the solver and AeroMap allocate them themselves.

Where ``ModGlue_CombineModules`` is called
------------------------------------------

The routine is called three times during OpenFAST initialisation, producing
distinct ``ModGlueType`` instances with different variable selections.

.. _glue-code-modglue-solver:

``m%Mod`` – the Solver glue module (in ``FAST_SolverInit``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: fortran

   iMod = [p%iModTC, p%iModOpt1]   ! TC + Option-1 indices

   call ModGlue_CombineModules(m%Mod, GlueModData, GlueModMaps, iMod, &
                               VF_Solve, .true., ErrStat2, ErrMsg2, &
                               Name='Solver')

* **Modules included**: tight-coupling (TC) modules plus Option-1 modules.
* **Variable filter**: ``VF_Solve``.  This flag is set by
  ``FAST_SolverInit → SetVarSolveFlags`` on the variables that must appear
  in the Newton iteration (see :ref:`dev-glue-code-solver` for the
  selection criteria).
* **Linearize**: ``.true.``, so that the module Jacobians and operating-point
  arrays used to assemble the solver Jacobian are allocated.  The solver
  Jacobian ``m%Mod%Lin%J`` itself is allocated by ``FAST_SolverInit``.
* **Re-indexing**: after the call, ``CalcVarGlobalIndices`` re-orders the
  solver variables and reassigns their ``iGlu`` (and the combined ``iLoc``)
  ranges.  States are ordered as all displacements followed by all
  velocities; inputs as tight-coupling non-load, tight-coupling load,
  Option 1 load, then Option 1 non-load; and outputs as tight-coupling then
  Option 1.  It also assigns each state's ``iq`` row and sets the
  ``p%iX1 / iX2 / iUT / iUL / iU1 / iyT / iy1`` and ``p%iJ*`` index ranges.
* **Result**: displacement and velocity variables of the same quantity share
  one ``iq`` row, so ``p%NumQ`` (the number of rows of the state part of
  the Jacobian) is the number of displacement scalars, about half of
  ``m%Mod%Vars%Nx``.  The Jacobian dimension is
  ``p%NumJ = p%NumQ + m%Mod%Vars%Nu``.

``m%ModGlue`` – the Linearization glue module (in ``ModGlue_Init``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: fortran

   LinFlags = VF_Linearize + VF_Mapping + VF_Mesh

   call ModGlue_CombineModules(m%ModGlue, m%ModData, m%Mappings, &
                               p%Lin%iMod, LinFlags, &
                               p_FAST%Linearize, ErrStat2, ErrMsg2, &
                               Name="Lin")

* **Modules included**: all modules participating in linearization, in the
  canonical order set by ``p%Lin%iMod`` (InflowWind → SeaState → ServoDyn →
  ElastoDyn → BeamDyn → AeroDyn → HydroDyn → SubDyn → ExtPtfm → MAP++ →
  MoorDyn).
* **Variable filter**: ``VF_Linearize + VF_Mapping + VF_Mesh``.  The
  ``VF_Linearize`` flag is applied per variable according to the
  ``LinInputs`` / ``LinOutputs`` settings in the input file;
  ``VF_Mapping`` / ``VF_Mesh`` ensure that mesh-coupled variables are always
  included so that coupling Jacobians can be assembled even when a variable
  is not a formal linearization output.
* **Linearize**: ``p_FAST%Linearize`` — only allocates the full full-system
  matrices when linearization is requested.
* **Result**: ``m%ModGlue%Vars%Nx / %Nu / %Ny`` give the dimensions of the
  **A**, **B**, **C**, **D**, **dUdu**, **dUdy** matrices written to the
  ``.lin`` file.

``AM%Mod`` – the AeroMap glue module (in ``FAST_AeroMap.f90``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: fortran

   call ModGlue_CombineModules(AM%Mod, m%ModData, m%Mappings, iModOrder, &
                               VF_AeroMap, .true., ErrStat2, ErrMsg2, &
                               Name="AeroMap")

* **Modules included**: the first BeamDyn instance if BeamDyn is used,
  otherwise the first ElastoDyn instance, followed by the first AeroDyn
  instance.
* **Variable filter**: ``VF_AeroMap``.
* **Linearize**: ``.true.``; the AeroMap solver also allocates ``Lin%J`` and
  ``Lin%dXdy`` for its steady-state Jacobian.

How the global index enables matrix assembly
--------------------------------------------

Because each per-module descriptor in ``ModGlue%ModData(i)%Vars`` carries both
its module position (``iLoc``) and its glue position (``iGlu``), transfers
between module and glue arrays are plain index-range assignments.  For
example, ``XfrLocToGluAry`` in ``FAST_Funcs.f90`` packs a module array into a
glue array:

.. code-block:: fortran

   do i = 1, size(VarAry)          ! VarAry = ModGlue%ModData(iMod)%Vars%x, %u, or %y
      GluAry(VarAry(i)%iGlu(1):VarAry(i)%iGlu(2)) = &
         ModAry(VarAry(i)%iLoc(1):VarAry(i)%iLoc(2))
   end do

``XfrGluToModAry`` does the reverse, and ``XfrModToGlueMatrix`` places a
module Jacobian into the glue-level matrix using ``iGlu`` for both rows and
columns.  No offset arithmetic is needed.

The coupling between modules enters through ``FAST_LinearizeMappings`` (in
``FAST_Mapping.f90``), which loops over ``ModGlue%VarMaps`` and fills
``ModGlue%Lin%dUdu`` and ``ModGlue%Lin%dUdy`` from the linearization of each
mapping, using the ``iGlu`` ranges of the source and destination variables.
No perturbation is involved.  ``BuildJacobianTC``, ``BuildJacobianIO``, and
``ModGlue_Linearize_OP`` all obtain the coupling terms by calling this
routine, so no module-specific knowledge is needed at this level.
