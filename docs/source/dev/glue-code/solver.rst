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

Each convergence iteration solves the linear system

.. math::

   \mathbf{J}\,\Delta\mathbf{z} = \mathbf{r}

for the update :math:`\Delta\mathbf{z}` of the states and inputs, where
:math:`\mathbf{r}` is the residual (``XB``).  **J** is factored once, when it is
built in ``BuildJacobianTC``.  The factors are reused in every convergence
iteration until the update strategy triggers a rebuild, so the cost of each
iteration is the cost of applying the factors.

The factorization and solve are performed by the ``BlockTriSolve`` module of the
NWTC Library (``modules/nwtc-library/src/BlockTriSolve.f90``):

* ``BTS_Factor`` is called in ``BuildJacobianTC``;
* ``BTS_Solve`` is called in ``FAST_SolverStep``.

The method is a direct solver that exploits the structure of **J**: most solver
variables depend directly on only a few others, and much of the coupling runs in
one direction.  The solution agrees with a dense LU solve to round-off.  The
linear solver has no user inputs.  The IO Jacobian (``BuildJacobianIO``), used
for the initial and linearization input-output solve, is still factored and
solved with dense ``LAPACK_getrf``/``LAPACK_getrs``.

Block triangular ordering
^^^^^^^^^^^^^^^^^^^^^^^^^

Unknown *j* is a dependency of equation *i* when :math:`J_{ij} \neq 0` for
:math:`i \neq j`.  ``BTS_Factor`` builds this dependency graph from the exact
nonzero pattern of **J** and finds its strongly connected components with
Tarjan's algorithm.  Ordering the components so that each one comes after the
components it depends on gives a symmetric permutation **P** such that
:math:`\mathbf{P}\mathbf{J}\mathbf{P}^T` is **block lower triangular**.  Here
:math:`n = N_J` is the number of unknowns and *K* is the number of diagonal
blocks, one per strongly connected component:

.. code-block:: none

               block 1   block 2   block 3            block K
             +---------+---------+---------+-------+---------+
     block 1 |  J_11   |    0    |    0    |  ...  |    0    |
             +---------+---------+---------+-------+---------+
     block 2 |  J_21   |  J_22   |    0    |  ...  |    0    |
             +---------+---------+---------+-------+---------+
     block 3 |  J_31   |  J_32   |  J_33   |  ...  |    0    |
             +---------+---------+---------+-------+---------+
       ...   |  ...    |  ...    |  ...    |  ...  |   ...   |
             +---------+---------+---------+-------+---------+
     block K |  J_K1   |  J_K2   |  J_K3   |  ...  |  J_KK   |
             +---------+---------+---------+-------+---------+

* **Diagonal blocks** :math:`J_{bb}` are either:

  * a single unknown, whose diagonal entry can have any nonzero value; or
  * a group of unknowns that are mutually coupled, i.e. each depends directly or
    indirectly on all the others.  Such a group cannot be split further by
    reordering.

* **Blocks below the diagonal**, :math:`J_{bc}` with :math:`c < b`, contain
  arbitrary coupling to earlier blocks.  They are often sparse and may be
  empty.
* **Blocks above the diagonal** are exactly zero.  No entries are dropped.

Every square matrix has such an ordering, because the strongly connected
components always form an acyclic dependency graph.  The two extremes are:

* *K* = *n*: every block is a single unknown, the reordered matrix is lower
  triangular, and the solve is pure forward substitution;
* *K* = 1: all unknowns are coupled, and the method reduces to a dense LU
  factorization.

The load scaling by ``UJacSclFact`` is applied to matching rows and columns and
does not change the nonzero pattern, so it does not affect the block structure.

Structure of the TC Jacobian
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The reordered TC Jacobian typically has three regions:

.. code-block:: none

            upstream U    core C                   downstream D
          +------------+------------------------+--------------+
          | \          |                        |              |
      U   |   \  J_UU  |           0            |       0      |
          |     \      |                        |              |
          +------------+------------------------+--------------+
          |            | [C1]                   |              |
          |            |  *   [C2]              |              |
      C   |    J_CU    |  *    *   ...          |       0      |
          |            |  *    *    *   [Cm]    |              |
          +------------+------------------------+--------------+
          |                                     | \            |
      D   |          [ J_DU    J_DC ]           |   \  J_DD    |
          |                                     |     \        |
          +-------------------------------------+--------------+

The diagonal ``\`` marks the lower-triangular regions, ``[Ck]`` the coupled
diagonal blocks, and ``*`` the coupling between them.  The regions are:

* **Upstream (U):** unknowns that do not depend on any core or downstream
  unknown.  Each is a single-unknown diagonal block, so :math:`J_{UU}` is lower
  triangular; it may be diagonal, or even the identity.
* **Core (C):** one or more coupled diagonal blocks :math:`[C_1], \dots, [C_m]`,
  separated by any single unknowns that fall between them, with coupling
  ``*`` between them.  The core typically contains the structural states of the
  TC modules together with the interface loads and motions that couple them.
  It is the only part of **J** that needs an LU factorization.
* **Downstream (D):** unknowns that depend on upstream or core unknowns, but on
  which no upstream or core unknown depends.  Each is a single-unknown diagonal
  block, so :math:`J_{DD}` is lower triangular; it is diagonal when the
  downstream unknowns do not depend on each other.

The sizes of the regions depend on the model.  The structure is detected
automatically from the nonzero pattern; nothing in the solver is specific to a
module or configuration.

Factorization
^^^^^^^^^^^^^

Once per Jacobian update, ``BTS_Factor``:

* factors each coupled block (:math:`[C_1], \dots, [C_m]`) with LAPACK
  ``getrf``, using partial pivoting within the block;
* stores each single unknown's diagonal value;
* stores the coupling of each row to earlier blocks.  It is kept either as exact
  nonzeros in compressed sparse row (CSR) form or, for large coupling panels,
  in compressed low-rank form (see :ref:`below <glue-code-solver-lowrank>`).

Solve: block forward substitution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With the residual :math:`\mathbf{r}` permuted into the same order, ``BTS_Solve``
computes, for :math:`b = 1, \dots, K`:

.. math::

   \mathbf{x}_b = J_{bb}^{-1}\Big(\mathbf{r}_b - \sum_{c < b} J_{bc}\,\mathbf{x}_c\Big)

Here, :math:`\mathbf{x} = \mathbf{P}\,\Delta\mathbf{z}` and :math:`\mathbf{P}\,\mathbf{r}`
are partitioned conformally with the blocks: :math:`\mathbf{x}_b` and
:math:`\mathbf{r}_b` are their entries for block :math:`b`, and :math:`J_{bc}`
denotes block :math:`(b, c)` of :math:`\mathbf{P}\mathbf{J}\mathbf{P}^T`.

No inverse is formed; :math:`J_{bb}^{-1}` denotes a solve with the diagonal
block.  The solve works at two levels:

* **Across blocks:** a single forward sweep from block 1 to block *K*.  Each
  block uses only the solutions of earlier blocks, because the blocks above the
  diagonal are exactly zero.  No backward sweep across blocks is needed.
* **Within a diagonal block:**

  * for a single unknown, a division by its diagonal entry;
  * for a coupled block, a solve with the block's LU factors (LAPACK
    ``getrs``).  This is a forward substitution through *L* followed by a
    backward substitution through *U*, both limited to the unknowns of that
    block.

In terms of the three regions above, the sweep is:

.. math::

   \mathbf{x}_U &= J_{UU}^{-1}\,\mathbf{r}_U \\
   \mathbf{x}_C &= J_{CC}^{-1}\big(\mathbf{r}_C - J_{CU}\,\mathbf{x}_U\big) \\
   \mathbf{x}_D &= J_{DD}^{-1}\big(\mathbf{r}_D - J_{DU}\,\mathbf{x}_U
                   - J_{DC}\,\mathbf{x}_C\big)

* :math:`J_{UU}` and :math:`J_{DD}` consist only of single-unknown blocks, so
  applying :math:`J_{UU}^{-1}` and :math:`J_{DD}^{-1}` is ordinary forward
  substitution, one unknown at a time.
* Applying :math:`J_{CC}^{-1}` continues the same forward sweep through the
  blocks of the core.  For each coupled block :math:`[C_k]`, the coupling ``*``
  to earlier core blocks is subtracted and the block is then solved with its LU
  factors, forward and backward.  Any single unknowns between coupled blocks
  are divisions.

Backward substitution therefore occurs only inside coupled blocks, never across
blocks.  The solution is finally permuted back to the original order.

Numerical properties:

* The blocks above the diagonal are exactly zero, so no pivoting across blocks
  is needed and no Schur complement is formed.  Block forward substitution is
  backward stable when each diagonal-block solve is.
* The upstream and downstream unknowns never enter an LU factorization.  If the
  coupled blocks :math:`[C_1], \dots, [C_m]` contain :math:`n_1, \dots, n_m`
  unknowns, the factorization cost is proportional to
  :math:`\sum_k n_k^3`, instead of :math:`n^3` for a dense factorization of all
  :math:`n` unknowns.  Likewise, the cost of the LU solves in each iteration is
  proportional to :math:`\sum_k n_k^2` instead of :math:`n^2`.
* Diagonal entries do not affect the block structure.  A zero diagonal entry
  inside a coupled block is handled by pivoting within the block.  The finest
  block structure is obtained when the diagonal of **J** has no zeros, as is the
  case for the TC Jacobian.
* ``BTS_Solve`` does not modify the factorization.

.. _glue-code-solver-lowrank:

Coupling panels and low-rank compression
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Once the LU factorization is limited to the coupled blocks, most of the
remaining work in each solve is applying the coupling to earlier unknowns:
:math:`J_{CU}`, the ``*`` entries in the core, and :math:`[J_{DU}\; J_{DC}]`.
This coupling is applied panel by panel:

* **Run:** a sequence of consecutive single-unknown blocks, in solve order,
  whose rows do not reference each other.  Every row in a run depends only on
  unknowns solved before the run starts.
* **Panel:** a group of rows whose coupling to earlier unknowns is applied
  together, as one matrix-vector product, before their diagonal blocks are
  solved.  A panel is either a run or the rows of one coupled block.  The
  coupling inside a coupled block belongs to its diagonal block and is handled
  by its LU factors.
* **Panel coupling matrix:** the horizontal strip of the matrix to the left
  of the panel's diagonal block(s).  It contains the panel's rows and only the
  earlier columns those rows reference.  It can be applied in one step because
  every unknown it references is solved before any row of the panel.

In the matrix above:

* each coupled block :math:`[C_k]` is a panel.  Its coupling matrix is its rows
  of :math:`J_{CU}` together with the ``*`` entries to the left of
  :math:`[C_k]`;
* the downstream region forms one or more runs.  When the downstream unknowns do
  not depend on each other (:math:`J_{DD}` diagonal), the entire region is a
  single run, with panel coupling matrix :math:`[J_{DU}\; J_{DC}]`.  Otherwise a
  new run starts at each row that references an earlier row of the current run.

Coupling matrices between modules are often nearly full but of low numerical
rank.  The coupling between the substructure and the hydrodynamic mesh
variables is one example.  Each panel coupling matrix :math:`\mathbf{G}` that
meets all of the following:

* at least 4096 nonzeros;
* at least 16 rows;
* at least 16 columns

is gathered into a dense matrix.  It is compressed with a truncated QR
factorization with column pivoting, :math:`\mathbf{G} \approx \mathbf{Q}\mathbf{W}`:

* **Q** has orthonormal columns (rows × rank);
* **W** is rank × columns;
* the factorization stops at the smallest rank whose discarded part meets the
  tolerance.

The panel is then applied with two matrix-vector products (BLAS ``gemv``):
first :math:`\mathbf{W}\mathbf{x}`, then the product with **Q**.  The compressed
form is used only if all of the following hold:

* :math:`\|\mathbf{G} - \mathbf{Q}\mathbf{W}\|_F \le 10^{-13}\,\|\mathbf{G}\|_F`,
  verified after compression by rebuilding **G** from **Q** and **W**;
* the rank is at most one eighth of the smaller dimension of **G**;
* the estimated solve cost is at least halved.

Otherwise the exact nonzeros are kept.  The tolerance is a fixed internal
constant.  It is several orders of magnitude below the accuracy of the
finite-difference Jacobian entries, and below the rounding error that a dense LU
factorization introduces for systems of this size.  Compression is therefore not
expected to affect convergence behavior.

Fallback to dense LU
^^^^^^^^^^^^^^^^^^^^

``BTS_Factor`` uses a dense LU factorization of the full **J**
(``LAPACK_getrf``/``LAPACK_getrs``) in the following cases:

* the system is small (fewer than 64 unknowns);
* the block form is not expected to be at least 25% cheaper per solve, e.g.
  when **J** is nearly full or consists of a single coupled block;
* a single-unknown diagonal entry is numerically zero relative to the largest
  entry in its row;
* a coupled diagonal block is exactly singular.

A singular **J** is reported by the dense factorization.  When the fallback is
triggered by a numerically zero pivot or a singular block, a one-time ``Info``
message is printed.  The parameter ``LinSolveMethod`` in ``FAST_Solver.f90`` can
be set to ``BTS_Method_Dense`` at compile time to always use the dense
factorization, for example for comparison.
