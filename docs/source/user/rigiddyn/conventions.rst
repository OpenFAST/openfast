.. _rd-conventions:

Conventions
===========

This section defines the coordinate systems, the geometry input convention, and
the sign conventions that RigidDyn uses for its inputs and outputs. Reading it
before building a model avoids most input errors.

Units
-----

RigidDyn uses SI units (kg, m, s, N). In the input and output files, angles
are in degrees and angular rates in deg/s. Joint stiffness and damping are per
radian (N-m/rad, N-m-s/rad). Linearization output uses radians.

Coordinate systems
------------------

**Global (inertial) coordinate system.** This is the OpenFAST global
coordinate system: *z* points up, opposite to gravity, and for offshore models
*z* = 0 is the mean sea level. All input geometry and most outputs use it.
Outputs in global axes end in ``i`` (for example ``RDB1TDxi``).

**Ground.** Body 0 is the ground. It is fixed in the global coordinate system,
and any table that connects two bodies accepts 0 for either of them.

**Body coordinate systems.** Each body carries a body-fixed coordinate system.
In the reference configuration (below) it is aligned with the global axes, and
it rotates with the body. Outputs in body axes end in ``b`` (for example
``RDB1RVxb``). The body inertia, body damping, and bushing axes are given in
body axes.

Reference configuration
-----------------------

All geometry is given in the **reference configuration**: the undisplaced
configuration in which every body's axes are aligned with the global axes. In
this configuration, every point is entered by its global coordinates. This
applies to the body reference points and centers of gravity, joint locations
and axes, bushing and spring end points, coupling markers, and sensors.

Each body has a **reference point** (**RefX**, **RefY**, **RefZ**). It is the
point whose motion is reported by the body output channels, the point about
which the initial rotation is applied, the point at which DOF locks act, and a
default coupling point. It need not be the center of gravity (CoG). For a body
coupled to a HydroDyn potential-flow body, it should be the HydroDyn body
reference point (:ref:`rd-coupling-hd`).

Each joint is defined by one global point and global axis directions. The joint
point is attached to both connected bodies, so all joints are satisfied
exactly in the reference configuration. It follows that, in the reference
configuration:

- every joint angle and joint slide is zero;
- every bushing has zero deflection;
- an axial spring's length is the distance between its two end points.

A preload therefore comes only from the unstretched value: a nonzero **X0** of
a joint spring-damper, or an unstretched length **L0** of an axial spring that
differs from the distance between its end points.

Initial conditions
------------------

The initial position of each body is given relative to its reference
configuration. **dX**, **dY**, **dZ** are the displacement of the body
reference point, in global axes. **Roll**, **Pitch**, **Yaw** are the body's
rotation, applied about the body reference point, following the Euler-angle
convention (:ref:`rd-euler-angles`). **VX**, **VY**, **VZ** are the velocity
of the reference point and **WX**, **WY**, **WZ** the angular velocity of the
body, both in global axes.

If the initial conditions do not satisfy the joints, RigidDyn moves the bodies
to the nearest configuration that does (:ref:`rd-initial-conditions`). Only the
DOF locks and drives take the initial pose as their target. Joint and bushing
geometry always refers to the reference configuration.

.. _rd-euler-angles:

Euler angles
------------

Body orientations in the input and output files are given by three Euler
angles: roll :math:`\phi`, pitch :math:`\theta` and yaw :math:`\psi`. They are
applied in the order yaw about *z*, then pitch about the new *y*, then roll
about the newest *x* (an intrinsic *z-y-x* sequence). The rotation from body to
global axes is

.. math::

   \mathbf R = \mathbf R_z(\psi)\,\mathbf R_y(\theta)\,\mathbf R_x(\phi),

so that a vector with body components :math:`\bar{\mathbf x}` has global
components :math:`\mathbf R\,\bar{\mathbf x}`. This is the same convention as
ElastoDyn's **PtfmRoll**, **PtfmPitch**, and **PtfmYaw**. A single nonzero angle is a
right-handed rotation about the corresponding global axis.

The Euler angles are only used for input and output. They are singular at a
pitch of :math:`\pm 90^\circ` and wrap at :math:`\pm 180^\circ`. For bodies
that tumble or spin, the quaternion outputs ``RDB<n>Q0`` to ``Q3`` are
nonsingular at every orientation (:ref:`rd-output-channels`).

.. _rd-joint-conventions:

Joints and the leading body
---------------------------

Joints, bushings, and axial springs connect **Body1** and **Body2**. Body1 is
the leading body:

- A joint's axis **Ax1** is fixed in Body1 and moves with it. For a universal
  joint, **Ax1** is fixed in Body1 and **Ax2** in Body2.
- The **joint coordinate** is the motion of Body2 relative to Body1. The joint
  angle is the rotation of Body2 relative to Body1, right-handed about **Ax1**.
  The joint slide is the displacement of Body2's joint point relative to
  Body1's joint point, along **Ax1**. Both are zero in the reference
  configuration.
- The axes of a linear bushing are Body1's axes, or the global axes if Body1 is
  the ground.

So the sign of a joint angle or slide changes if Body1 and Body2 are swapped or
if **Ax1** is reversed. The same coordinate is used by the joint spring-damper
(**X0**), the drive speed, and the ``Ang``, ``AngVel``, ``Disp``, and ``Vel``
outputs. The revolute joint angle is unwrapped: it keeps counting through
:math:`\pm 180^\circ`, so a joint that turns twice reports 720 degrees.

Load sign conventions
---------------------

- **Joint reaction loads** (``RDJ<n>Fx`` to ``Mz``) are the load that Body1
  exerts on Body2 through the joint, reduced to Body2's joint point and given
  in Body1 axes (global axes if Body1 is the ground). The load on Body1 is equal
  and opposite. The reaction does not include the spring-damper or drive load,
  which are output separately.
- **Spring-damper and drive loads** (``RDJ<n>SpLd``, ``RDJ<n>DrvLd``) are the
  moment about **Ax1** (revolute) or force along **Ax1** (prismatic) acting on
  Body2. Positive values push the joint coordinate in the positive direction.
  The opposite load acts on Body1.
- **DOF lock loads** (``RDB<n>LockFxi`` to ``LockMzi``) are the total load the
  locks apply to the body, a force and a moment about the body reference
  point, in global axes.

Inertia
-------

The inertia of each body is given in body axes, which coincide with the global
axes in the reference configuration, either about the CoG or about the body
reference point. The off-diagonal entries are components of the inertia
tensor:

.. math::

   I_{xy} = -\int x\,y\;dm, \qquad I_{xz} = -\int x\,z\;dm, \qquad
   I_{yz} = -\int y\,z\;dm,

with :math:`x, y, z` measured from the CoG (or the reference point). This is
the same convention as ElastoDyn's **PtfmXYIner**, **PtfmXZIner**, and
**PtfmYZIner**. Note the minus sign: a body whose mass lies mainly in the
quadrants where :math:`x y > 0` has a negative :math:`I_{xy}`.
