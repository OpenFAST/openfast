.. _rd-theory:

Theory
======

This chapter explains how RigidDyn computes the motion of a set of connected
rigid bodies. It starts from the equations of motion of a single body, adds the
joints, and shows how the resulting equations are solved inside OpenFAST.

Overview
--------

RigidDyn describes every body by its full position and orientation in space.
Each body therefore has six degrees of freedom of its own, however it is
connected. This is called a *maximal-coordinate* (or Cartesian) formulation.

A joint is written as a set of equations that the body positions and
orientations must satisfy, for example "this point on Body1 coincides with
that point on Body2". These equations are called *constraints*. To keep them
satisfied, each joint applies reaction loads to the two bodies it connects.
The reaction loads are unknown in advance, so they are solved for together with
the body accelerations. In the equations they appear as *Lagrange multipliers*,
one per constraint equation.

ElastoDyn uses the opposite approach. It describes a turbine by joint
coordinates (*minimal coordinates*), such as the platform DOFs, the yaw angle,
and the rotor azimuth, along a fixed chain of bodies. Minimal coordinates need
no constraint equations, but each chain needs its own kinematics. Maximal
coordinates handle any arrangement of bodies and joints in the same way,
including closed loops such as a four-bar linkage, and a new joint type only
needs new constraint equations. The price is more unknowns, and the joint
equations must be actively held, as explained in
:ref:`rd-theory-stabilization`.

Notation
--------

All vectors are in global (inertial) axes unless marked with an overbar, which
denotes body axes. Body 0 is the ground.

====================================  ==================================================================================================================
Symbol                                Meaning
====================================  ==================================================================================================================
:math:`N`                             Number of bodies
:math:`m_i`                           Mass of body :math:`i`
:math:`\bar{\mathbf J}_i`             Inertia tensor about the center of gravity (CoG), body axes
:math:`\mathbf r_i`                   Position of the CoG
:math:`\mathbf R_i`                   Rotation matrix from body to global axes
:math:`\boldsymbol\epsilon_i`         Unit quaternion of :math:`\mathbf R_i`, :math:`(\epsilon_{0,i},\ \boldsymbol\epsilon_{v,i})`, scalar part first
:math:`\mathbf v_i`                   Velocity of the CoG
:math:`\boldsymbol\omega_i`           Angular velocity
:math:`\mathbf f_i,\ \mathbf n_i`     Applied force and moment about the CoG
:math:`\mathbf V`                     Velocities of all bodies, :math:`[\mathbf v_1;\ \boldsymbol\omega_1;\ \dots;\ \mathbf v_N;\ \boldsymbol\omega_N]`
:math:`\tilde{\mathbf a}`             Skew-symmetric matrix with :math:`\tilde{\mathbf a}\mathbf b = \mathbf a\times\mathbf b`
====================================  ==================================================================================================================

States
------

Each body has 12 states, so the model has :math:`12N` states in total:

* the displacement of its CoG from the reference configuration, :math:`\mathbf u_i = \mathbf r_i - \mathbf r_i^{ref}`;
* its orientation :math:`\mathbf R_i`, stored as a unit quaternion, the form the
  OpenFAST solver uses for orientation states, so there are no Euler-angle
  singularities;
* the velocity of its CoG, :math:`\mathbf v_i`;
* its angular velocity, :math:`\boldsymbol\omega_i`.

The states are placed at the CoG because the equations of motion are simplest
there, as shown below. Outputs are reported at the body reference point and at
any other point on a body, using rigid-body kinematics. A point with a constant
offset :math:`\bar{\mathbf s}` from the CoG, in body axes, is at

.. math::
   :label: rd-point

   \mathbf p = \mathbf r_i + \mathbf R_i\bar{\mathbf s}, \qquad
   \dot{\mathbf p} = \mathbf v_i + \boldsymbol\omega_i\times(\mathbf R_i\bar{\mathbf s}).

Equations of motion of a body
-----------------------------

Without joints, each body follows the Newton–Euler equations at its CoG:

.. math::
   :label: rd-newton-euler

   m_i\,\dot{\mathbf v}_i = \mathbf f_i, \qquad
   \mathbf J_i\,\dot{\boldsymbol\omega}_i + \boldsymbol\omega_i\times\mathbf J_i\boldsymbol\omega_i = \mathbf n_i, \qquad
   \mathbf J_i = \mathbf R_i\bar{\mathbf J}_i\mathbf R_i^T .

The first equation is Newton's second law. The second is its rotational
counterpart. Its term :math:`\boldsymbol\omega_i\times\mathbf J_i\boldsymbol\omega_i`
is the gyroscopic moment, which matters for spinning bodies. The applied loads
:math:`\mathbf f_i` and :math:`\mathbf n_i` are the sum of:

* gravity;
* the loads from other OpenFAST modules, such as HydroDyn and MoorDyn. Each
  load acts at a coupling point on the body and is moved to the CoG with its
  moment arm;
* bushings, axial springs, and joint spring-dampers;
* body damping.

Written for all bodies at once, the equations of motion are

.. math::
   :label: rd-unconstrained

   \mathbf M\,\dot{\mathbf V} = \mathbf Q, \qquad
   \mathbf M = \operatorname{diag}(m_1\mathbf I,\ \mathbf J_1,\ \dots,\ m_N\mathbf I,\ \mathbf J_N), \qquad
   \mathbf Q_i = \begin{bmatrix}\mathbf f_i\\ \mathbf n_i - \boldsymbol\omega_i\times\mathbf J_i\boldsymbol\omega_i\end{bmatrix}.

Because the states are at the CoG, the mass matrix :math:`\mathbf M` is block
diagonal: there is one :math:`3\times3` block for each body's mass and one for
its inertia. Each body can therefore be inverted on its own, which keeps the
solution cheap.

The constrained equations of motion
-----------------------------------

All joints, DOF locks, and drives together give :math:`m` constraint equations

.. math::
   :label: rd-constraints

   \boldsymbol\Phi(\mathbf r, \boldsymbol\epsilon, t) = \mathbf 0 ,

where :math:`\mathbf r` and :math:`\boldsymbol\epsilon` collect the CoG positions
:math:`\mathbf r_i` and orientation quaternions
:math:`\boldsymbol\epsilon_i = (\epsilon_{0,i}, \boldsymbol\epsilon_{v,i})` of all bodies.

Each joint type is a fixed combination of a few basic equations. For example,
three equations for "two points coincide" and one equation for "two directions
stay perpendicular" together make a universal joint (see
:ref:`rd-theory-joints`): the joint points on the two bodies coincide, and the
pin axis on Body1 stays perpendicular to the pin axis on Body2.
Differentiating :eq:`rd-constraints` in time gives the velocity form

.. math::
   :label: rd-constraint-velocity

   \dot{\boldsymbol\Phi} = \mathbf G\,\mathbf V - \boldsymbol\nu = \mathbf 0 .

Applying the chain rule to :eq:`rd-constraints`, with the quaternion rate
:math:`\dot{\boldsymbol\epsilon}_i = \tfrac12\,\mathbf E(\boldsymbol\epsilon_i)\,\boldsymbol\omega_i`,
:math:`\mathbf E = \begin{bmatrix} -\boldsymbol\epsilon_v^T \\ \epsilon_0\mathbf I - \tilde{\boldsymbol\epsilon}_v \end{bmatrix}`
(:math:`\boldsymbol\omega_i` in global axes), gives the block of the constraint
Jacobian :math:`\mathbf G` (:math:`m\times6N`) for body :math:`i` and the term
:math:`\boldsymbol\nu`:

.. math::
   :label: rd-constraint-jacobian

   \mathbf G_i = \left[\,\frac{\partial\boldsymbol\Phi}{\partial\mathbf r_i},\;
   \tfrac12\,\frac{\partial\boldsymbol\Phi}{\partial\boldsymbol\epsilon_i}\,
   \mathbf E(\boldsymbol\epsilon_i)\right], \qquad
   \boldsymbol\nu = -\frac{\partial\boldsymbol\Phi}{\partial t} .

So :math:`\mathbf G` is the gradient of :math:`\boldsymbol\Phi` in the
translational columns. In the rotational columns, the factor
:math:`\tfrac12\mathbf E` turns the four quaternion columns into three columns
that multiply the angular velocity. Equivalently, the rotational columns are
the derivatives at :math:`\boldsymbol\psi_i = \mathbf 0` with respect to a small
additional rotation :math:`\boldsymbol\psi_i` (global axes) of body :math:`i`
from its current orientation,
:math:`\mathbf R_i(\boldsymbol\psi_i) = \exp(\tilde{\boldsymbol\psi}_i)\,\mathbf R_i`.
To first order, this changes a vector fixed in body :math:`i`,
:math:`\mathbf a = \mathbf R_i\bar{\mathbf a}`, by
:math:`\delta\mathbf a = \boldsymbol\psi_i\times\mathbf a` (the
usual small-rotation formula). Since every
constraint equation is written in terms of such vectors (see
:ref:`rd-theory-joints`), RigidDyn obtains these columns directly from this
rule and never differentiates with respect to the quaternion. For example,
:math:`\Phi = \mathbf u\cdot\mathbf w`, with :math:`\mathbf u` fixed in body
:math:`i` and :math:`\mathbf w` in body :math:`j`, gives
:math:`\delta\Phi = \boldsymbol\psi_i\cdot(\mathbf u\times\mathbf w) - \boldsymbol\psi_j\cdot(\mathbf u\times\mathbf w)`,
so its rotational columns corresponding to bodies :math:`i` and :math:`j` are
:math:`\pm(\mathbf u\times\mathbf w)^T`, respectively.

Each row of :math:`\mathbf G` is one
combination of body velocities that the joints do not allow; for a point
coincidence, for example, it is the relative velocity of the two points. The
term :math:`\boldsymbol\nu` is zero for ordinary joints. It is nonzero only
for drives, whose prescribed joint speed makes the constraint depend on time.

Differentiating once more gives the acceleration form

.. math::
   :label: rd-constraint-acceleration

   \ddot{\boldsymbol\Phi} = \mathbf G\,\dot{\mathbf V} + \dot{\mathbf G}\,\mathbf V - \dot{\boldsymbol\nu} = \mathbf 0
   \quad\Longrightarrow\quad
   \mathbf G\,\dot{\mathbf V} = \boldsymbol\gamma, \qquad
   \boldsymbol\gamma = -\dot{\mathbf G}\,\mathbf V + \dot{\boldsymbol\nu},

where :math:`\dot{\mathbf G}` and :math:`\dot{\boldsymbol\nu}` are total time
derivatives along the motion, for example
:math:`\dot{\mathbf G} = \sum_i \big(\tfrac{\partial\mathbf G}{\partial\mathbf r_i}\mathbf v_i
+ \tfrac{\partial\mathbf G}{\partial\boldsymbol\epsilon_i}\dot{\boldsymbol\epsilon_i}\big)
+ \tfrac{\partial\mathbf G}{\partial t}`. Since :math:`\mathbf G` and
:math:`\boldsymbol\nu` are themselves partial derivatives of
:math:`\boldsymbol\Phi` (:eq:`rd-constraint-jacobian`), :math:`\boldsymbol\gamma`
contains second partial derivatives of :math:`\boldsymbol\Phi`. It holds the
terms that do not depend on the accelerations: terms quadratic in the body
velocities, such as the centripetal acceleration of a joint point on a rotating
body, and, for drives, the terms from the prescribed joint speed and
acceleration. RigidDyn evaluates :math:`\boldsymbol\gamma` analytically for each
basic constraint equation. In the equations of motion below,
:math:`\boldsymbol\gamma` is replaced by :math:`\hat{\boldsymbol\gamma}`, which
adds two stabilization terms (see :ref:`rd-theory-stabilization`).

The reaction loads that the constraints apply to the bodies are
:math:`-\mathbf G^T\boldsymbol\lambda`, where :math:`\boldsymbol\lambda` holds
one Lagrange multiplier per constraint equation. Adding these loads to
:eq:`rd-unconstrained`, and requiring the accelerations to keep
:eq:`rd-constraints` satisfied, gives the core equation of RigidDyn:

.. math::
   :label: rd-kkt

   \begin{bmatrix}\mathbf M & \mathbf G^T\\ \mathbf G & \mathbf 0\end{bmatrix}
   \begin{bmatrix}\dot{\mathbf V}\\ \boldsymbol\lambda\end{bmatrix}
   =
   \begin{bmatrix}\mathbf Q\\ \hat{\boldsymbol\gamma}\end{bmatrix}.

Its two rows read as follows.

* **First row**, :math:`\mathbf M\dot{\mathbf V} + \mathbf G^T\boldsymbol\lambda = \mathbf Q`:
  the Newton–Euler equations :eq:`rd-unconstrained`, with the joint reaction
  loads added to the applied loads.
* **Second row**, :math:`\mathbf G\dot{\mathbf V} = \hat{\boldsymbol\gamma}`:
  the acceleration form :eq:`rd-constraint-acceleration` of the constraints.
  The accelerations must be such that the joints stay assembled. The
  right-hand side is :math:`\boldsymbol\gamma` plus two stabilization terms
  described in :ref:`rd-theory-stabilization`.

The unknowns are the body accelerations :math:`\dot{\mathbf V}` and the
multipliers :math:`\boldsymbol\lambda`. The multipliers are the joint reaction
loads: the joint output channels ``RDJ<n>Fx`` to ``RDJ<n>Mz`` and the drive load
``RDJ<n>DrvLd`` are computed from them.

As an example, consider a pendulum hanging from the ground on a spherical
joint. The joint gives three equations: the pendulum's joint point stays at the
fixed pivot. The three multipliers are the components of the pivot force.
Solving :eq:`rd-kkt` gives the pendulum's angular acceleration and the pivot
force at the same time.

Solving the core equation
-------------------------

Because :math:`\mathbf M` is block diagonal and easy to invert,
:eq:`rd-kkt` is solved in three steps:

.. math::
   :label: rd-schur

   \dot{\mathbf V}_{free} = \mathbf M^{-1}\mathbf Q, \qquad
   \mathbf S\,\boldsymbol\lambda = \mathbf G\,\dot{\mathbf V}_{free} - \hat{\boldsymbol\gamma}, \qquad
   \dot{\mathbf V} = \dot{\mathbf V}_{free} - \mathbf M^{-1}\mathbf G^T\boldsymbol\lambda,

with :math:`\mathbf S = \mathbf G\mathbf M^{-1}\mathbf G^T`, a small
:math:`m\times m` matrix. :math:`\mathbf S` is the Schur complement of
:math:`\mathbf M` in :eq:`rd-kkt` (up to sign). Eliminating an easily inverted
block in this way is a standard method for block-structured systems such as
:eq:`rd-kkt`. It replaces the solution of the full
:math:`(6N+m)\times(6N+m)` system by that of the much smaller system for
:math:`\boldsymbol\lambda`. In words:

1. Compute how each body would accelerate if it were free,
   :math:`\dot{\mathbf V}_{free}`.
2. Find the joint loads :math:`\boldsymbol\lambda` that correct those
   accelerations just enough for the joints to hold.
3. Add the effect of the joint loads.

The multipliers are thus eliminated inside RigidDyn. To the rest of OpenFAST,
RigidDyn is an ordinary set of first-order equations
:math:`\dot{\mathbf x} = \mathbf f(\mathbf x, \mathbf u)` with :math:`12N`
states, like any other structural module. No extra unknowns are passed to the
OpenFAST solver, and tight coupling, loose coupling, and linearization all work
in the usual way. The one addition is the once-per-step projection described
in :ref:`rd-theory-stabilization`, which, with tight coupling, the solver
calls at the start of each time step, before the state prediction.

If some joints are redundant (see :ref:`rd-redundant`), :math:`\mathbf S` is
singular. The accelerations are still unique, but the multipliers are not. At
initialization, RigidDyn finds an independent subset of the constraint
equations and solves only those. The resulting reaction loads are one valid
split among the redundant joints.

.. _rd-theory-stabilization:

Keeping the joints together
---------------------------

The second row of :eq:`rd-kkt` holds the joints at the acceleration level only.
During a simulation, small numerical errors in each time step accumulate, and
the joints would slowly drift apart. RigidDyn prevents this in two ways. Both
are always on and need no input.

**Baumgarte stabilization.** The right-hand side of the second row is

.. math::
   :label: rd-baumgarte

   \hat{\boldsymbol\gamma} = \boldsymbol\gamma - 2\alpha\,\dot{\boldsymbol\Phi} - \beta^2\boldsymbol\Phi,

where :math:`\boldsymbol\gamma` is defined in :eq:`rd-constraint-acceleration`. The two
extra terms make each constraint error behave like a critically damped
oscillator, :math:`\ddot\Phi + 2\alpha\dot\Phi + \beta^2\Phi = 0`, which
returns to zero instead of growing. The gains are tied to the time step,
:math:`\alpha = \beta = c_B/\Delta t`. RigidDyn uses :math:`c_B = 0.05` with
tight coupling and :math:`c_B = 0` (no Baumgarte term) with loose coupling and
the standalone driver. The constant depends on the integrator. With the
fourth-order RK4 integrator of loose coupling, the projection described below
is sufficient on its own, and a Baumgarte term would only reduce accuracy.
With the second-order integrator of tight coupling, a light Baumgarte term adds
a margin of robustness.

**Projection.** Between time steps, RigidDyn moves the body positions and
orientations back onto the constraints, and then removes the velocity
components that the joints do not allow. The position correction is iterative.
Each iteration computes

.. math::
   :label: rd-projection-position

   \Delta\mathbf q = -\mathbf M^{-1}\mathbf G^T\mathbf S^{-1}\boldsymbol\Phi,

where :math:`\Delta\mathbf q` holds a small translation :math:`\Delta\mathbf r_i`
and a small rotation :math:`\Delta\boldsymbol\psi_i` for each body. The bodies
are updated as :math:`\mathbf r_i \leftarrow \mathbf r_i + \Delta\mathbf r_i` and
:math:`\mathbf R_i \leftarrow \exp(\widetilde{\Delta\boldsymbol\psi}_i)\,\mathbf R_i`,
a rotation by :math:`\Delta\boldsymbol\psi_i`. The constraints are then
evaluated again. The iterations stop when the largest constraint error is below
:math:`10^{-10}` (the equations are dimensionless; see
:ref:`rd-theory-joints`). In a well-resolved simulation, one iteration is
normally enough, and often none is needed because the error after the step is
already below the tolerance. The velocities are then corrected once:

.. math::
   :label: rd-projection-velocity

   \mathbf V \leftarrow \mathbf V - \mathbf M^{-1}\mathbf G^T\mathbf S^{-1}\left(\mathbf G\mathbf V - \boldsymbol\nu\right).

Both corrections come from the same small optimization problem. For the
positions, a correction :math:`\Delta\mathbf q` changes the constraints by
:math:`\mathbf G\,\Delta\mathbf q` to first order (the definition of
:math:`\mathbf G` in :eq:`rd-constraint-jacobian`), so it removes the error if
:math:`\boldsymbol\Phi + \mathbf G\,\Delta\mathbf q = \mathbf 0`. There are
fewer independent constraint equations than body coordinates, so many corrections satisfy
this. RigidDyn picks the one with the smallest mass-weighted size:

.. math::
   :label: rd-projection-problem

   \min_{\Delta\mathbf q}\ \tfrac12\,\Delta\mathbf q^T\mathbf M\,\Delta\mathbf q
   \quad\text{subject to}\quad
   \boldsymbol\Phi + \mathbf G\,\Delta\mathbf q = \mathbf 0 .

Its solution, found with Lagrange multipliers, is
:math:`\Delta\mathbf q = -\mathbf M^{-1}\mathbf G^T\mathbf S^{-1}\boldsymbol\Phi`
(:eq:`rd-projection-position`), with
:math:`\mathbf S = \mathbf G\mathbf M^{-1}\mathbf G^T` as in :eq:`rd-schur`.
Because :math:`\boldsymbol\Phi` is nonlinear in the positions and orientations,
one correction removes the error only to first
order. RigidDyn therefore repeats it, re-evaluating :math:`\boldsymbol\Phi` and
:math:`\mathbf G` at the corrected pose each time (a Gauss–Newton iteration).

For the velocities, the same problem with
:math:`\min\tfrac12\,\Delta\mathbf V^T\mathbf M\,\Delta\mathbf V` subject to
:math:`\mathbf G(\mathbf V + \Delta\mathbf V) - \boldsymbol\nu = \mathbf 0` gives
:eq:`rd-projection-velocity` in the same way. The velocity constraint
:eq:`rd-constraint-velocity` is linear in :math:`\mathbf V`, so one correction is
exact and no iteration is needed. The velocity correction has a physical
meaning: it is the velocity change caused by a set of joint impulses, and
:math:`\tfrac12\,\Delta\mathbf V^T\mathbf M\,\Delta\mathbf V` is the kinetic
energy of the correction, which is as small as possible.

Both corrections use the same matrices as :eq:`rd-schur`, including the same
independent subset of the constraint equations when some joints are
redundant. The mass weighting makes light bodies move more than heavy ones.
The corrections are of the size of the error made in one step, so they are
tiny in a well-resolved simulation.

The same projection makes the initial conditions consistent. The initial
positions, orientations, and velocities in the input file need not satisfy the
joints exactly. At initialization, RigidDyn projects them onto the constraints
with a tighter tolerance (:math:`10^{-12}`) and more iterations allowed, since
the initial correction can be much larger than the error of one time step. The
velocity correction then acts like an instantaneous, perfectly inelastic
"click" of the joints: it keeps the motion the joints allow and removes the
rest. RigidDyn warns when the initial correction is noticeable (see
:ref:`rd-initial-conditions`).

With loose coupling and in the standalone driver, the projection is applied at
the end of each step, before the outputs are computed, as part of RigidDyn's
state update. With tight coupling, the OpenFAST solver integrates the states
and never calls that update, so the projection is triggered through a
dedicated call from the solver, in the same way as ElastoDyn's rotor-azimuth
wrapping and BeamDyn's reference-frame update. It is applied at the start of
the next step, to the converged state of the previous one, before the state
prediction. It is not applied between the convergence iterations or in a
correction pass. If the solver restarts a step after a convergence failure, the
projection is repeated from the same converged state, which gives the same
result as a single projection. The
state derivatives RigidDyn returns to the solver never include it; within a
step, the Baumgarte terms keep the constraint error small. Because the
projection happens only between steps, the loads that HydroDyn, MoorDyn, and
the other modules computed during a step stay consistent with the body motion
they were computed for, and no extra solve is needed. The written outputs therefore include the
constraint error accumulated in one step, which is very small in a
well-resolved simulation. The output channels ``RDCnstrPos`` and
``RDCnstrVel`` report this error (see :ref:`rd-constraint-monitoring`).

.. _rd-theory-joints:

Joint constraint equations
--------------------------

Every joint is built from three elementary constraints. In each of them,
Body1 is body :math:`i` and Body2 is body :math:`j`. A point on a body is given
by its constant offset :math:`\bar{\mathbf s}` from the CoG, and a direction by a
constant unit vector :math:`\bar{\mathbf e}`, both in body axes. In the
reference configuration all body axes are aligned with the global axes, so these
body vectors are simply the joint location and axes given in the input file,
relative to each CoG. All three constraints are therefore exactly satisfied in
the reference configuration.

**Point coincidence** (3 equations). The joint point on Body1 and the joint
point on Body2 stay together:

.. math::
   :label: rd-p1

   \boldsymbol\Phi = \frac{1}{L_c}\Big[\big(\mathbf r_i + \mathbf R_i\bar{\mathbf s}_i\big) - \big(\mathbf r_j + \mathbf R_j\bar{\mathbf s}_j\big)\Big].

**Fixed angle between two directions** (1 equation). A direction fixed in Body1
and a direction fixed in Body2 keep the angle they have in the reference
configuration:

.. math::
   :label: rd-p2

   \Phi = \big(\mathbf R_i\bar{\mathbf e}_i\big)\cdot\big(\mathbf R_j\bar{\mathbf e}_j\big) - c,

where :math:`c` is the value of the dot product in the reference configuration.
All joints use pairs of perpendicular directions, for which :math:`c = 0`.

**Direction perpendicular to a separation** (1 equation). The separation of the
two joint points has no component along a direction fixed in Body1:

.. math::
   :label: rd-p3

   \Phi = \frac{1}{L_c}\big(\mathbf R_i\bar{\mathbf e}_i\big)\cdot\mathbf d, \qquad
   \mathbf d = \big(\mathbf r_j + \mathbf R_j\bar{\mathbf s}_j\big) - \big(\mathbf r_i + \mathbf R_i\bar{\mathbf s}_i\big).

In other words, the Body2 joint point stays in a plane fixed in Body1. Two such
equations with different directions keep it on a line fixed in Body1.

The equations with units of length, :eq:`rd-p1` and :eq:`rd-p3`, are divided
by a characteristic length :math:`L_c` of the model, taken from the body
inertias and joint offsets. All constraint equations are then dimensionless, so
one Baumgarte constant and one projection tolerance apply to all of them.

The joint types combine these constraints as follows. :math:`\mathbf h` is the
joint axis Ax1, and :math:`\mathbf e_1`, :math:`\mathbf e_2` are two unit
vectors perpendicular to :math:`\mathbf h` and to each other. Each direction is
fixed in the body named in parentheses.

============  =========  =========  ===================================================================
Joint         Equations  Free DOFs  Composition
============  =========  =========  ===================================================================
SPHERICAL     3          3          Point coincidence
REVOLUTE      5          1          Point coincidence; :math:`\mathbf h` (Body1) :math:`\perp` :math:`\mathbf e_1` (Body2);
                                    :math:`\mathbf h` (Body1) :math:`\perp` :math:`\mathbf e_2` (Body2)
UNIVERSAL     4          2          Point coincidence; Ax1 (Body1) :math:`\perp` Ax2 (Body2)
FIXED         6          0          Point coincidence; :math:`\mathbf x` (Body1) :math:`\perp` :math:`\mathbf y` (Body2);
                                    :math:`\mathbf y` (Body1) :math:`\perp` :math:`\mathbf z` (Body2);
                                    :math:`\mathbf z` (Body1) :math:`\perp` :math:`\mathbf x` (Body2)
CYLINDRICAL   4          2          :math:`\mathbf h` (Body1) :math:`\perp` :math:`\mathbf e_1` and :math:`\mathbf e_2` (Body2);
                                    :math:`\mathbf e_1` and :math:`\mathbf e_2` (Body1) :math:`\perp` separation
PRISMATIC     5          1          CYLINDRICAL; :math:`\mathbf e_1` (Body1) :math:`\perp` :math:`\mathbf e_2` (Body2)
============  =========  =========  ===================================================================

In words:

* **REVOLUTE.** Body2's :math:`\mathbf e_1` and :math:`\mathbf e_2` stay
  perpendicular to Body1's axis :math:`\mathbf h`, so the axis stays the same
  in both bodies. Together with the point coincidence, only rotation about
  :math:`\mathbf h` is left.
* **UNIVERSAL.** The two pin axes of the cross stay perpendicular. Rotation
  about each pin is left.
* **FIXED.** Three pairs of body axes stay perpendicular, which keeps the
  two bodies' axes aligned. With the point coincidence, no relative motion is
  left.
* **CYLINDRICAL.** The axis stays the same in both bodies, as for the
  revolute joint, and the Body2 joint point stays on the axis line through the
  Body1 joint point. Rotation about and sliding along the axis are left. There
  is no point coincidence, because the two joint points separate as the joint
  slides.
* **PRISMATIC.** A cylindrical joint whose rotation about the axis is also
  locked, by keeping :math:`\mathbf e_1` of Body1 perpendicular to
  :math:`\mathbf e_2` of Body2. Only sliding is left.

.. _rd-theory-loads:

Applied loads
-------------

This section gives the exact form of each load in :math:`\mathbf Q`
(:eq:`rd-unconstrained`). For elements between two bodies, Body1 is body
:math:`i` and Body2 is body :math:`j`, as for the joints. Either may be the
ground. The element's attachment points are

.. math::
   :label: rd-element-points

   \mathbf p_A = \mathbf r_i + \mathbf R_i\bar{\mathbf s}_i \ \text{(on Body1)}, \qquad
   \mathbf p_B = \mathbf r_j + \mathbf R_j\bar{\mathbf s}_j \ \text{(on Body2)}, \qquad
   \mathbf d = \mathbf p_B - \mathbf p_A ,

and :math:`\dot{\mathbf d}` is the rate of change of :math:`\mathbf d`, from
:eq:`rd-point`. A force :math:`\mathbf F` applied at a point :math:`\mathbf p`
of body :math:`k` adds :math:`\mathbf F` to :math:`\mathbf f_k` and
:math:`(\mathbf p - \mathbf r_k)\times\mathbf F` to :math:`\mathbf n_k`.
Angles are in radians.

**Gravity.** :math:`\mathbf f_k = -m_k\,g\,\mathbf e_z` at the CoG, where
:math:`\mathbf e_z` is the global vertical.

**Loads from other modules.** A force :math:`\mathbf F` and moment
:math:`\mathbf M` delivered at a coupling point :math:`\mathbf p` of body
:math:`k` add :math:`\mathbf F` to :math:`\mathbf f_k` and
:math:`\mathbf M + (\mathbf p - \mathbf r_k)\times\mathbf F` to
:math:`\mathbf n_k`.

**Body damping.** With the diagonal matrices
:math:`\bar{\mathbf C}_t = \operatorname{diag}(C_{tx}, C_{ty}, C_{tz})` and
:math:`\bar{\mathbf C}_r = \operatorname{diag}(C_{rx}, C_{ry}, C_{rz})` in body
axes,

.. math::
   :label: rd-body-damping

   \mathbf f_k = -\mathbf R_k\bar{\mathbf C}_t\mathbf R_k^T\mathbf v_k, \qquad
   \mathbf n_k = -\mathbf R_k\bar{\mathbf C}_r\mathbf R_k^T\boldsymbol\omega_k ,

acting on the absolute velocity of the CoG and the absolute angular velocity.

**Linear bushing.** The separation and its rate are measured in Body1 axes,

.. math::
   :label: rd-bushing

   \bar{\mathbf d} = \mathbf R_i^T\mathbf d, \qquad
   \dot{\bar{\mathbf d}} = \mathbf R_i^T\big(\dot{\mathbf d} - \boldsymbol\omega_i\times\mathbf d\big), \qquad
   \mathbf F = \mathbf R_i\Big[\bar{\mathbf K}\big(\bar{\mathbf d} - \bar{\mathbf d}^{ref}\big) + \bar{\mathbf C}\,\dot{\bar{\mathbf d}}\Big],

with :math:`\bar{\mathbf K} = \operatorname{diag}(K_x, K_y, K_z)`,
:math:`\bar{\mathbf C} = \operatorname{diag}(C_x, C_y, C_z)`, and
:math:`\bar{\mathbf d}^{ref}` the separation of the two points in the reference
configuration. Body2 receives :math:`-\mathbf F` and Body1 receives
:math:`+\mathbf F`, both applied at :math:`\mathbf p_B`.
:math:`\dot{\bar{\mathbf d}}` is the rate seen by an observer moving with
Body1, so two bodies that move together as one rigid body feel no force.

**Axial spring.** With the length :math:`L = |\mathbf d|`, the unit vector
:math:`\mathbf e = \mathbf d/L` from :math:`\mathbf p_A` to :math:`\mathbf p_B`,
and :math:`\dot L = \dot{\mathbf d}\cdot\mathbf e`, the tension is

.. math::
   :label: rd-axial

   T = K\,(L - L_0) + C\,\dot L, \qquad
   T \leftarrow \max(T, 0) \ \text{with TensOnly}.

Body1 receives :math:`+T\,\mathbf e` at :math:`\mathbf p_A` and Body2 receives
:math:`-T\,\mathbf e` at :math:`\mathbf p_B`, so a positive tension pulls the
two points together. The force is zero while :math:`L` is below
:math:`10^{-9}L_c`, where its direction is undefined.

**Revolute joint spring-damper.** With the joint axis
:math:`\mathbf h = \mathbf R_i\bar{\mathbf h}` carried by Body1, the joint
angle :math:`\theta` (the rotation of Body2 relative to Body1, right-handed
about :math:`\mathbf h`, zero in the reference configuration, and continuous
over any number of turns), and its rate
:math:`\dot\theta = \mathbf h\cdot(\boldsymbol\omega_j - \boldsymbol\omega_i)`,

.. math::
   :label: rd-revolute-spring

   M = -\big[K(\theta - X_0) + C\,\dot\theta\big],

Body2 receives the moment :math:`M\,\mathbf h` and Body1 the moment
:math:`-M\,\mathbf h`. :math:`M` is the ``RDJ<n>SpLd`` output.

**Prismatic joint spring-damper.** With the slide
:math:`s = \mathbf h\cdot\mathbf d` (zero in the reference configuration) and
its rate :math:`\dot s`,

.. math::
   :label: rd-prismatic-spring

   F = -\big[K(s - X_0) + C\,\dot s\big],

Body2 receives the force :math:`F\,\mathbf h` and Body1 the force
:math:`-F\,\mathbf h`, both applied at :math:`\mathbf p_B`. :math:`F` is the
``RDJ<n>SpLd`` output.

Building blocks
---------------

The remaining parts of the model plug into the framework above:

* **DOF locks** are constraint equations between a body and the ground.
* **Drives** are constraint equations that depend explicitly on time, which
  makes :math:`\boldsymbol\nu` nonzero. Their multiplier is the load the
  actuator needs to apply.
* **Linearization** adds two eigenvalues at :math:`-c_B/\Delta t` for each
  independent constraint equation, separate from the physical modes (see
  :ref:`rd-linearization`).
