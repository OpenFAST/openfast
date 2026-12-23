.. _rd-modeling:

Modeling Considerations
=======================

This section explains how RigidDyn treats joints, initial conditions, and
coupling, and what that means for building a model and interpreting its
results.

How joints are modeled
----------------------

Every body has all six DOFs, and each joint removes DOFs by adding constraint
equations between the two bodies. A revolute joint, for example, adds five
equations: three keep the joint points together and two keep the hinge axes
aligned. The joint loads are the forces needed to satisfy these equations.

The equations are solved for the accelerations at every time step, so small
errors in the joint positions and velocities ("drift") can build up over
time. RigidDyn removes this drift at every time step by moving the bodies back
onto the joints (a projection). With tight coupling, it also adds a light
internal stabilization within the step. This needs no user settings. The remaining error is reported by the
``RDCnstrPos`` and ``RDCnstrVel`` outputs (:ref:`rd-constraint-monitoring`).

Bodies must have mass
~~~~~~~~~~~~~~~~~~~~~

Every body needs a positive mass and a positive-definite inertia, so massless
connector bodies are not possible. Use the joint type that gives the motion
directly instead. For example, use a UNIVERSAL joint rather than two revolute
joints with a massless cross between them, and a CYLINDRICAL joint rather than
a revolute and a prismatic joint in series. If an intermediate body is needed,
give it a small but realistic mass and inertia. Very small values relative to
the other bodies make the system stiff and need a smaller time step.

.. _rd-initial-conditions:

Initial conditions
------------------

The initial conditions in the input file need not satisfy the joints exactly.
At initialization RigidDyn:

1. places each body at its initial position and orientation, and gives it its
   initial velocity;
2. sets each driven joint to its drive speed at *t* = 0
   (:ref:`rd-drive-input`);
3. moves the bodies by the smallest mass-weighted amount that satisfies all
   joints, DOF locks, and drives;
4. removes the part of the velocities that violates the joints. This is the
   same as an instantaneous, perfectly inelastic "click" of the joints: it
   keeps the motion the joints allow and removes the rest.

RigidDyn warns if step 3 moves a body by more than :math:`10^{-3} L_c` or
rotates it by more than 0.1 degrees, and if step 4 changes the kinetic energy by
more than 2%. The change for each body is listed in the summary file
(:ref:`rd-summary-file`). It stops with an error if the joints cannot be
satisfied, or if the initial conditions turn Body2 of a joint by about 180
degrees from its reference orientation relative to Body1 (for example, with
**Ax1** reversed). The joint equations are also satisfied in such a flipped
pose, but the joint would no longer match its definition.

The easiest way to give a consistent start is to displace the whole system as
one rigid body: give all bodies the same rotation and corresponding
displacements, or start from the reference configuration and rotate only the
parts that the joints allow to move. For a mechanism with a closed loop, give
the initial conditions for the loop with care, or let the correction find the
nearest consistent pose and check it in the summary file.

The DOF locks are part of step 3, with the initial values as their targets, so
the correction never changes a locked DOF. If the joints cannot be satisfied
without changing it, the initial conditions are inconsistent and RigidDyn stops
with an error.

.. _rd-redundant:

Redundant joints
----------------

A set of joints is redundant if some of its constraint equations repeat what
the others already enforce. Common examples are a hinge built from two
spherical joints on the hinge line, a body held by two coaxial revolute joints,
and a planar four-bar linkage built from four revolute joints. RigidDyn
detects redundant equations at initialization, leaves them out of the
solution, and keeps checking them during the simulation. Body motions are
correct and unique.

The joint loads of a redundant system are statically indeterminate: a rigid
model cannot tell how the load is shared between the redundant joints. RigidDyn
reports one valid distribution, in which the redundant equations carry no
load. This distribution depends on which equations were left out, and it can
differ from the real distribution, which depends on the joints' flexibility.
The total constraint load on each body is correct; only its split among the
redundant joints is not. RigidDyn writes an information message when it finds
redundant equations, and the summary file lists them for each joint. If the
individual joint loads matter, remove the redundancy (for example, use one
REVOLUTE joint instead of two SPHERICAL joints) or replace one of the joints
with stiff bushings.

.. _rd-coupling:

Coupling to HydroDyn and MoorDyn
--------------------------------

RigidDyn exchanges motions and loads with other modules through ports. A port
is a set of points fixed to the bodies, entered in the port-point table
(:ref:`rd-coupling-input`). OpenFAST connects **port 1 to HydroDyn** and
**port 2 to MoorDyn**. No module is assigned to further ports yet, and
OpenFAST stops with an error if the file has more than two ports, or if a port
is present while its module is not enabled.

To couple a body to a module, give that module's port at least one point on
the body, for example the body's reference point. Nothing else is needed: the
HydroDyn and MoorDyn nodes do not have to coincide with any port point.
OpenFAST's mesh mapping passes the motion of the body to each node, including
the effect of rotation on a node away from the port point, and passes the node
loads back to the body, including their moments. For a single body, or for
bodies that are far apart compared with their size, one point per body is all
there is to it.

Which body a node belongs to
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When a port has points on several bodies, OpenFAST assigns each HydroDyn or
MoorDyn node to one body. It connects the node to the **nearest** point of
that module's port. The node then moves with the body that owns that point,
and its loads go to that body. The nearest point is found once, in the
reference configuration, from the reference positions in the RigidDyn,
HydroDyn, and MoorDyn input files. So the HydroDyn and MoorDyn geometry must
be given in the same reference configuration as the RigidDyn geometry.

One point per body can give the wrong assignment for long or articulated
bodies. A node near the end of one body may be closer to the point of its
neighbor. More port points fix this: they add nodes to the port without
changing anything else. Place them so that every node of a body is closer to a
point on that body than to any point on another body, for example near both
ends of each body and on both sides of each joint. RigidDyn does not yet
report which body each node was assigned to, so check the placement against
the geometry.

Two points of the same port at the same location on different bodies would
make the assignment ambiguous, and RigidDyn stops with an error. This happens,
for example, when two hinged bodies both have their reference point at the
hinge and both reference points are entered in the same port. Move one of the
two points elsewhere on its body.

The three-rod example in :ref:`rd-appendix` shows a typical layout. Port 1
holds the reference point of each rod and a point near both ends of each rod,
slightly away from the joints. Only the outer rods carry mooring lines, so
port 2 holds one point at the outer end of each.

.. _rd-coupling-hd:

HydroDyn
~~~~~~~~

**Strip theory (Morison) members.** Every Morison node is assigned to the
nearest HydroDyn coupling point as described above. A member that spans two
bodies is split between them at the point where the nearest coupling point
changes. Model each body with its own members, ending at or near the joint.

**Potential flow (WAMIT) bodies.** HydroDyn has one node per potential-flow
body, at its reference point (**PtfmRefxt**, **PtfmRefyt**, **PtfmRefzt**).
Like any other node, it is assigned to the nearest coupling point and does not
have to coincide with it. Placing the RigidDyn body reference point at the
HydroDyn body reference point makes the assignment obvious and the outputs of
both modules refer to the same point. For several potential-flow bodies, set
HydroDyn's **NBody** and **NBodyMod** as for any multi-body HydroDyn model.

**Platform reference point.** HydroDyn also takes the motion of a single
platform reference point (PRP), which lies at the global origin in the
reference configuration. OpenFAST connects it to port 1 like any other
HydroDyn node. The PRP therefore moves with the body that owns the port-1
point **nearest the origin**. To choose the body, give it a port-1 point at or
near the origin, nearer than any port-1 point of another body. OpenFAST does
not check this choice: if points of two bodies are equally near the origin,
one of them is used without a message. HydroDyn uses the PRP for its load
outputs about the PRP and for its large-yaw options (**PtfmYMod**). The
initial pose of the same body is passed to HydroDyn as the initial platform
position. With several bodies that yaw relative to each other, a single
platform yaw is not defined; use **PtfmYMod** = 0.

.. _rd-coupling-md:

MoorDyn
~~~~~~~

Each coupled MoorDyn object (a coupled point, body, or rod, for example a
fairlead) is attached to the nearest point of port 2, as described above. It need not sit at that point. MoorDyn computes its initial line
shapes from the initial pose of the RigidDyn bodies, so lines attached to
different bodies start correctly even when the bodies are displaced or
rotated relative to each other.

Drives
------

A drive holds a joint to the prescribed speed exactly, whatever load that
takes. A table with a sudden change in speed needs a large drive load for a
short time. Ramp the speed over a few time steps to avoid load spikes.

A drive must act on a motion that the other joints, drives, and DOF locks leave
free. Otherwise it is redundant, for example two driven revolute joints on the
same axis between the same two bodies, or a drive on a joint whose rotation a
second joint already prevents. If the redundant drives prescribe the same
motion, the simulation runs normally, but the drive load is not unique: one
drive carries all of it and the other reports zero. The summary file marks
the redundant drive row. If they prescribe different motions, no motion can
satisfy both, and RigidDyn stops at the first time step with an error that the
joints could not be reassembled. A smaller time step does not help in this
case; remove the conflicting drive.

Drives make the system gain or lose energy. Use ``RDJ<n>DrvPwr`` to track the
power the drive delivers. The time step must resolve the rotation of a driven
rotor (:ref:`rd-usage-openfast`). For a small, fast rotor whose only effect is
gyroscopic, a separate driven body can force a very small time step.

.. _rd-constraint-monitoring:

Constraint monitoring
---------------------

``RDCnstrPos`` and ``RDCnstrVel`` report the largest error in any joint, DOF
lock, or drive equation, including redundant ones, at the end of each time
step. Position errors are divided by the characteristic length :math:`L_c`,
which is the largest body radius of gyration or joint offset from a CoG. It is
listed in the summary file. ``RDCnstrPos`` = :math:`10^{-6}` means that the
joints are apart by :math:`10^{-6} L_c`. Values stay small in a healthy
simulation, because RigidDyn corrects them at every step. Steadily growing
values, or a warning that the projection did not converge, point to a time
step that is too large for the motion or to a kinematic singularity, such as a
mechanism that locks up.

.. _rd-linearization:

Linearization
-------------

Each body contributes 12 states. The linear model therefore also contains
the motions that the joints forbid, and these give extra eigenvalues that are
not physical modes. For a model with :math:`N` bodies and :math:`m`
independent constraint equations (from joints, DOF locks, and drives), there
are:

- :math:`12N - 2m` eigenvalues of the physical system, and
- :math:`2m` constraint eigenvalues, from the internal stabilization.

The constraint eigenvalues are at :math:`s \approx -c_B/DT`, where *DT* is the
OpenFAST global time step and :math:`c_B = 0.05` an internal constant. For
*DT* = 0.01 s they are at -5 rad/s. In a frequency and damping listing they
appear as critically damped modes (damping ratio 1) with a natural frequency
of :math:`c_B/(2\pi DT)`, 0.80 Hz for *DT* = 0.01 s.

A joint on a spinning body, such as the bearing of a rotor that spins at
:math:`\Omega`, is a special case. The directions in which the joint could
come apart turn with the body. The linear model uses global, non-rotating
axes, so in these axes a decaying joint error also rotates at :math:`\Omega`.
Its eigenvalues then appear as a pair :math:`-c_B/DT \pm i\Omega`, which
looks like an oscillation at the spin speed. Identify constraint eigenvalues
by their real part, :math:`-c_B/DT`, rather than by their damping ratio.
Because the eigenvalues are repeated, the eigensolver may also return them as a
complex pair with a tiny imaginary part.

The constraint eigenvalues do not affect the physical eigenvalues, also when
HydroDyn and MoorDyn are coupled. Their location depends only on *DT*. If they
fall close to a physical mode of interest, change *DT* to move them.

The number of independent constraint equations is listed in the summary file.
Motions without restoring force, such as the surge of an unmoored floating
body, give zero eigenvalues, as in any linear model.

The linear model is in global, non-rotating axes. The states of a spinning
body are not transformed to a rotating frame, and no multi-blade coordinate
transformation is applied.

Use tight coupling for linearization. With loose coupling
(**ModCoupling** = 1) the internal stabilization is off, all constraint
eigenvalues move to zero, and they cannot be separated from the zero
eigenvalues of rigid-body modes.
