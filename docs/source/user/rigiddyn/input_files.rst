.. _rd-input:

Input Files
===========

A RigidDyn model is defined by one primary input file. Drives with a speed
table read an additional speed file per driven joint. The standalone driver
also needs a driver input file (:ref:`rd-usage-driver`).

Complete examples are given in :ref:`rd-appendix`. All geometry is given in
the reference (zero displacement) configuration, in global coordinates
(:ref:`rd-conventions`).

.. _rd-primary-input:

Primary input file
------------------

The file is read line by line. Do not add or remove lines, except table rows,
whose number is set by the count above each table. Every table has two header
lines (column names and units) before its rows. Tables with one row per body
(BODIES, INERTIA, INITIAL CONDITIONS, BODY DOFS, BODY DAMPING, and MODULE
COUPLING) must list the bodies in order, 1 to **NBody**. Body 0 is the ground.

Bushings, axial springs, joints, coupling markers, and sensors each have an
**ID** of their own, which can be any positive integer but must be unique among
elements of the same kind. Output channels and other tables refer to these
elements by their ID. An ID of 0 is reserved, like body 0 for the ground.

The first line of the file is a header and the second a free-text
description. Both are ignored.

Simulation control
~~~~~~~~~~~~~~~~~~

**Echo** (flag) echoes the input file as it is read to ``<RootName>.RD.ech``.
This helps to locate an input error: the error is usually on the line after
the last line in the echo file.

**DT** (s) is RigidDyn's own integration time step with loose coupling
(:ref:`rd-usage-openfast`). "default" uses the OpenFAST global time step. A
numeric value must divide the global time step into an integer number of
substeps. With tight coupling, OpenFAST integrates the RigidDyn states at the
global time step, and **DT** is not used. In the standalone driver, the time
step is set in the driver input file (:ref:`rd-usage-driver`); **DT** must
then be "default" or equal to the driver time step.

There are no solver or stabilization settings. The constraint stabilization is
internal and needs no tuning.

Bodies
~~~~~~

**NBody** is the number of rigid bodies (at least 1). Each row of the BODIES
table has:

==============  ======  ==============================================================
Column          Units   Description
==============  ======  ==============================================================
BodyID          (-)     Body number, 1 to **NBody** in order
Name            (-)     Body name in quotes, used in the summary file
RefX/Y/Z        (m)     Body reference point
Mass            (kg)    Body mass, positive
CoGX/Y/Z        (m)     Center of gravity
InertiaRef      (-)     Point about which the inertia is given: 0 = CoG, 1 = reference
                        point
==============  ======  ==============================================================

The INERTIA table gives, for each body, **Ixx**, **Iyy**, **Izz**, **Ixy**,
**Ixz**, and **Iyz** (kg-m\ :sup:`2`) in body axes, about the point selected by
**InertiaRef**. The off-diagonal entries are inertia tensor components,
:math:`I_{xy} = -\int x y\,dm`, as in ElastoDyn (see :ref:`rd-conventions`).
Inertia about the reference point is moved to the CoG with the parallel-axis
theorem. RigidDyn stops with an error if the inertia about the CoG is not
positive definite. It warns if the principal moments violate the triangle
inequality (:math:`I_1 + I_2 \ge I_3`), which no physical mass distribution
can do. Massless bodies are not allowed.

Initial conditions
~~~~~~~~~~~~~~~~~~

Each row of the INITIAL CONDITIONS table has:

====================  =========  ==================================================
Column                Units      Description
====================  =========  ==================================================
BodyID                (-)        Body number
dX, dY, dZ            (m)        Displacement of the body reference point
Roll, Pitch, Yaw      (deg)      Euler angles of the body (:ref:`rd-euler-angles`),
                                 applied about the reference point
VX, VY, VZ            (m/s)      Velocity of the body reference point
WX, WY, WZ            (deg/s)    Angular velocity of the body
====================  =========  ==================================================

All components are in global axes. If the initial conditions do not satisfy
the joints, they are corrected at initialization
(:ref:`rd-initial-conditions`).

Body DOFs
~~~~~~~~~

Each row of the BODY DOFS table has six flags, **SurgeDOF**, **SwayDOF**,
**HeaveDOF**, **RollDOF**, **PitchDOF**, and **YawDOF**. As in ElastoDyn, TRUE
means the DOF is free and FALSE locks it at its initial value. Surge, sway, and
heave are the displacements of the body reference point along the global *x*,
*y*, and *z* axes. Roll, pitch, and yaw are the body's Euler angles. For example,
locking roll and pitch keeps the body's *z* axis vertical while it can still
yaw. A locked DOF acts like a joint to the ground. Its load is available from
the ``RDB<n>LockFxi`` to ``LockMzi`` outputs.

Body damping
~~~~~~~~~~~~

Each row of the BODY DAMPING table gives linear damping coefficients for the
body: **C_tx**, **C_ty**, **C_tz** (N-s/m) for translation and **C_rx**,
**C_ry**, **C_rz** (N-m-s/rad) for rotation. The coefficients act in body axes
on the absolute velocity of the CoG and the absolute angular velocity. This is
a simple damping to the ground, meant for numerical or empirical damping. Use a
bushing or joint damper for damping between bodies. All values must be zero or
positive.

Linear bushings
~~~~~~~~~~~~~~~

A linear bushing is a translational spring-damper between a point on Body1
and a point on Body2. **NBushing** is the number of bushings. Each row has:

==============  ==========  =============================================================
Column          Units       Description
==============  ==========  =============================================================
ID              (-)         Bushing ID (positive, unique)
Body1           (-)         First body (0 = ground)
X1, Y1, Z1      (m)         Attachment point on Body1
Body2           (-)         Second body (0 = ground), different from Body1
X2, Y2, Z2      (m)         Attachment point on Body2
Kx, Ky, Kz      (N/m)       Stiffness along Body1's *x*, *y*, *z* axes
Cx, Cy, Cz      (N-s/m)     Damping along Body1's *x*, *y*, *z* axes
==============  ==========  =============================================================

The bushing deflection is the position of Body2's point relative to Body1's
point, in Body1 axes (global axes if Body1 is the ground), minus its value in
the reference configuration. The deflection rate is measured in the same
rotating axes. The two points need not coincide. The bushing carries
translational stiffness only. Two bodies that rotate together without relative
motion feel no force. A rotational restraint comes from several bushings
acting through lever arms, or from joints.

Axial springs
~~~~~~~~~~~~~

An axial spring acts along the line between a point on Body1 and a point on
Body2, like a tether or a link. **NAxial** is the number of axial springs. The
columns **ID**, **Body1**, **X1** to **Z1**, **Body2**, and **X2** to **Z2** are
as for bushings, followed by:

==========  =========  ===============================================================
Column      Units      Description
==========  =========  ===============================================================
K           (N/m)      Axial stiffness
C           (N-s/m)    Axial damping, on the rate of change of length
L0          (m)        Unstretched length. A negative value uses the distance between
                       the two points in the reference configuration. Zero is a
                       valid unstretched length for an idealized zero-length spring
TensOnly    (flag)     TRUE: the line carries tension only (no compression)
==========  =========  ===============================================================

The tension is :math:`K(L - L_0) + C\,\dot L`, where :math:`L` is the current
distance between the points. The two points must not coincide in the
reference configuration. With **TensOnly**, a negative tension is set to zero,
so the force switches off when the line goes slack. This kink can slow the
convergence of the tight-coupling solver.

.. _rd-joints-input:

Joints
~~~~~~

**NJoint** is the number of joints. Each row has:

==============  =====  ==================================================================
Column          Units  Description
==============  =====  ==================================================================
ID              (-)    Joint ID (positive, unique). Output channels and the
                       spring-damper and drive tables refer to joints by this ID
Type            (-)    Joint type (table below)
Body1           (-)    First (leading) body (0 = ground)
Body2           (-)    Second body (0 = ground), different from Body1
PX, PY, PZ      (m)    Joint point
Ax1X/Y/Z        (-)    First axis direction, fixed in Body1
Ax2X/Y/Z        (-)    Second axis direction, fixed in Body2 (UNIVERSAL only)
==============  =====  ==================================================================

All 13 columns must be present for every joint type. Unused axes can be zeros.
Axis directions need not be unit vectors.

==============  ==========  =================================================================
Type            Free DOFs   Definition
==============  ==========  =================================================================
SPHERICAL       3           Ball joint: the joint point is shared, all rotations are free.
                            Axes unused
REVOLUTE        1           Hinge: rotation about **Ax1** only
UNIVERSAL       2           Cardan joint: **Ax1** and **Ax2** are the pin axes of the cross,
                            fixed in Body1 and Body2, and must be perpendicular. Rotation
                            about each pin is free; rotation about the direction
                            perpendicular to both (about the shafts) is blocked. See below
FIXED           0           Weld: no relative motion. Axes unused
CYLINDRICAL     2           Rotation about and sliding along **Ax1**
PRISMATIC       1           Sliding along **Ax1** only, no rotation
==============  ==========  =================================================================

For the sliding joints (CYLINDRICAL, PRISMATIC), the slide axis is the line
through the joint point along **Ax1**, carried by Body1.

For a UNIVERSAL joint, **Ax1** and **Ax2** are not the shaft directions. Each
pin must be perpendicular to its own shaft and to the other pin. For example,
for two shafts that lie end to end along the global *x* axis and meet at the
origin, with Body1 the driving shaft and Body2 the driven shaft:

.. code-block:: none

   ID  Type        Body1 Body2  PX   PY   PZ    Ax1X Ax1Y Ax1Z  Ax2X Ax2Y Ax2Z
    1  UNIVERSAL   1     2      0.0  0.0  0.0   0.0  1.0  0.0   0.0  0.0  1.0

Body2 can tilt relative to Body1 about *y* (**Ax1**) and *z* (**Ax2**), so the
shafts can be angled in any direction. Body2 cannot spin relative to Body1
about *x*: turning Body1 turns Body2. As in a real Cardan joint, the output
speed changes during each revolution when the shafts are angled. The shafts are
collinear in the reference configuration. To start them angled, give the
bodies the corresponding initial rotations. Swapping the two pin directions
gives the same joint, with the cross turned by 90 degrees.

The joint angle and slide follow the conventions in
:ref:`rd-joint-conventions`. Joints can form closed loops. Redundant joints,
such as a hinge built from two spherical joints on the hinge line, are allowed.
The motion is unaffected, but the split of the load among the redundant joints
is not unique, so their individual reaction loads must be interpreted with care
(:ref:`rd-redundant`).

.. _rd-spring-input:

Joint spring-dampers
~~~~~~~~~~~~~~~~~~~~

A spring-damper can be added to the free DOF of a REVOLUTE or PRISMATIC joint,
for example to model a power take-off (PTO) or hinge stiffness.
**NJntSpr** is the number of spring-dampers, at most one per joint. Each row
has:

========  ======================  ================================================================
Column    Units                   Description
========  ======================  ================================================================
JointID   (-)                     ID of a REVOLUTE or PRISMATIC joint
K         (N-m/rad) or (N/m)      Stiffness (zero or positive)
C         (N-m-s/rad) or (N-s/m)  Damping (zero or positive)
X0        (deg) or (m)            Joint angle or slide at which the spring is unstretched
========  ======================  ================================================================

The load on Body2 is :math:`-K(x - X_0) - C\dot x` about (revolute) or along
(prismatic) **Ax1**, where :math:`x` is the joint angle or slide, and the
opposite load acts on Body1. A spring with :math:`X_0 \ne 0` is preloaded in
the reference configuration. For multi-DOF joints, use bushings, axial springs,
or a chain of single-DOF joints instead.

.. _rd-drive-input:

Joint drives
~~~~~~~~~~~~

A drive prescribes the speed of a REVOLUTE or PRISMATIC joint, for example a
motor that spins a rotor or moves a carriage. The drive applies whatever
torque or force is needed to follow the speed, and this load is an output.
**NJntDrv** is the number of drives, at most one per joint. The table is
required; **NJntDrv** may be 0. Each row has:

========  =====  ==========================================================================
Column    Units  Description
========  =====  ==========================================================================
JointID   (-)    ID of a REVOLUTE or PRISMATIC joint
Mode      (-)    Source of the speed: CONSTANT or TABLE
Value     (-)    CONSTANT: the joint speed, in deg/s (revolute) or m/s (prismatic).
                 TABLE: the name of a speed file in quotes, relative to the primary input
                 file
========  =====  ==========================================================================

Drives prescribe speed only. The joint starts from the joint angle or slide
given by the initial conditions and then follows the integral of the speed.
At initialization, RigidDyn replaces the joint's relative speed, as given by
the initial velocities, with the drive speed at *t* = 0. It does this by
adding the difference as a spin of Body2 about **Ax1** (or a slide along
**Ax1**), or of Body1 if Body2 is the ground. All other initial velocities are
kept. The initial conditions are then corrected for the joints
(:ref:`rd-initial-conditions`). Bodies attached to Body2 are not carried along
by this step; the correction makes them consistent, so give them matching
initial velocities if their initial motion matters.

A spring-damper on a driven joint is allowed. Its load is then carried by the
drive.

**Speed file.** A speed file has two columns, time (s) and speed (deg/s or
m/s). Lines before the first numeric row are treated as header lines. Blank
lines and lines starting with ``!`` or ``#`` are skipped. The times must be
strictly increasing. The speed varies linearly between rows and is held at
the first or last value outside the table. For example:

.. literalinclude:: examples/rotor_speed.dat
   :language: none

.. _rd-coupling-input:

Module coupling
~~~~~~~~~~~~~~~

These inputs select the points at which HydroDyn and MoorDyn exchange motions
and loads with the bodies. See :ref:`rd-coupling` for how to choose them.

**HDPRPBody** is the body whose reference point drives the HydroDyn platform
reference point (PRP). It is required, between 1 and **NBody**, when any body
or marker is coupled to HydroDyn. Otherwise it may be 0.

The table that follows has one row per body, with the flags **HD** and **MD**
and the integer **ED**. A TRUE flag makes the body's reference point a coupling
point for HydroDyn (**HD**) or MoorDyn (**MD**). **ED** is reserved for
coupling to ElastoDyn, which is planned next: 0 means not coupled, and *k*
will couple the point to ElastoDyn rotor *k*. It must be 0 for now.

Coupling markers
~~~~~~~~~~~~~~~~

Coupling markers are extra coupling points rigidly attached to a body.
**NMarker** is the number of markers. Each row has a **MarkerID** (positive, unique),
the **BodyID** (1 to **NBody**), the marker location **X**, **Y**, **Z** (m),
and **HD**, **MD**, and **ED** as in the module coupling table. A body may
couple to a module through markers only, with its reference point flag set to
FALSE.

Sensors
~~~~~~~

Sensors are body-fixed points at which motions are output. **NSensor** is the
number of sensors. Each row has an **ID**, the **BodyID** (1 to **NBody**), and
the sensor location **X**, **Y**, **Z** (m). Sensor output channels refer to the
sensor by its ID: ``RDS7TVzi`` is a channel of the sensor with ID 7. IDs must be
positive and unique.

Output
~~~~~~

**SumPrint** (flag) writes the summary file ``<RootName>.RD.sum``
(:ref:`rd-summary-file`).

**OutList** lists the output channels, ended by a line ``END of OutList``.
Channels can be given one per line or several per line, separated by commas
or spaces, in quotes. The available channels are listed in
:ref:`rd-output-channels`.
