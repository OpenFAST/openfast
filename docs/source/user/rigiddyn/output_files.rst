.. _rd-output:

Output Files
============

RigidDyn writes an echo file, a summary file, and time-series output channels.
Within OpenFAST it also contributes to the VTK visualization and linearization
output. In OpenFAST, ``<RootName>`` below is the OpenFAST output root name; for
the standalone driver it is **OutRootName**.

Echo file
---------

If **Echo** is TRUE, the primary input file is echoed to
``<RootName>.RD.ech`` as it is read. If RigidDyn stops with an input error, the
error is usually on the line after the last line in the echo file.

.. _rd-summary-file:

Summary file
------------

If **SumPrint** is TRUE, RigidDyn writes ``<RootName>.RD.sum`` at
initialization. It is the main check that the model was read and set up as
intended. It contains:

- The time step, gravity, the characteristic length :math:`L_c` used to scale
  the constraint residuals (:ref:`rd-constraint-monitoring`), and whether tight
  coupling is used.
- For each body: mass, reference point, CoG, the inertia matrix about the CoG,
  the initial CoG position and velocity, and the initial angular velocity (in
  rad/s). The line "IC projection" gives the change that the initial-condition
  correction made to the body's position, orientation, velocity, and angular
  velocity (:ref:`rd-initial-conditions`). Locked DOFs are listed.
- For each joint: type, bodies, point and axes, the spring-damper and drive
  parameters, and the starting joint coordinate **X0** and initial speed of a
  driven joint. The total number of constraint rows and the number of
  independent and redundant rows are given, and each redundant (inactive) row
  is listed (:ref:`rd-redundant`).
- Bushings and axial springs.
- For each coupled module: the coupling points (mesh nodes), each with its
  body, marker ID, and position. The HydroDyn PRP body is also listed.
- The list of output channels with their units.

.. _rd-output-channels:

Output channels
---------------

RigidDyn has no fixed list of channel names. A channel name is built from the
object (body, sensor, or joint), its ID, and a quantity:

.. code-block:: none

   RDB<n><quantity>     body n (BodyID)
   RDS<n><quantity>     sensor with ID n
   RDJ<n><quantity>     joint with ID n
   RD<quantity>         system quantities

Examples: ``RDB2Roll``, ``RDJ1Ang``, ``RDS1FSPzb``, ``RDKinEnergy``.

- Every RigidDyn channel starts with ``RD``, so the names do not clash with
  those of other modules (for example HydroDyn's ``B1Roll``). A name without
  the prefix is an error, and the error message suggests the prefixed name.
- Names are not case sensitive.
- A leading ``-``, ``_``, or ``M`` reverses the sign of the channel, as in
  other OpenFAST modules.
- A name that does not exist, refers to a missing body, sensor, or joint, or
  asks for a quantity the object does not have (for example ``Ang`` of a
  spherical joint) is an error.
- In quantity names, ``i`` at the end means global (inertial) axes and ``b``
  means the axes of the body.

Body channels
~~~~~~~~~~~~~

The translational quantities refer to the body reference point unless they
start with ``CG``.

=====================================  =========  =====================================================
Quantity                               Units      Description
=====================================  =========  =====================================================
``TDxi``, ``TDyi``, ``TDzi``           (m)        Displacement of the reference point from its
                                                  reference position
``Roll``, ``Pitch``, ``Yaw``           (deg)      Euler angles (:ref:`rd-euler-angles`)
``Q0``, ``Q1``, ``Q2``, ``Q3``         (-)        Unit quaternion of the body rotation (below)
``TVxi``, ``TVyi``, ``TVzi``           (m/s)      Velocity of the reference point
``RVxi``, ``RVyi``, ``RVzi``           (deg/s)    Angular velocity, global axes
``RVxb``, ``RVyb``, ``RVzb``           (deg/s)    Angular velocity, body axes
``TAxi``, ``TAyi``, ``TAzi``           (m/s^2)    Acceleration of the reference point
``RAxi``, ``RAyi``, ``RAzi``           (deg/s^2)  Angular acceleration, global axes
``CGTDxi``, ``CGTDyi``, ``CGTDzi``     (m)        Displacement of the CoG from its reference position
``CGTVxi``, ``CGTVyi``, ``CGTVzi``     (m/s)      Velocity of the CoG
``CGTAxi``, ``CGTAyi``, ``CGTAzi``     (m/s^2)    Acceleration of the CoG
``LockFxi``, ``LockFyi``, ``LockFzi``  (N)        Force of the DOF locks on the body, global axes
``LockMxi``, ``LockMyi``, ``LockMzi``  (N-m)      Moment of the DOF locks on the body, about the
                                                  reference point, global axes
=====================================  =========  =====================================================

The lock loads are available only for bodies with at least one locked DOF.

The quaternion :math:`(Q_0, Q_1, Q_2, Q_3)` describes the rotation of the body
from its reference orientation: a rotation by the angle :math:`\alpha` about
the unit axis :math:`\mathbf n` (global axes) gives
:math:`Q_0 = \cos(\alpha/2)` and :math:`(Q_1, Q_2, Q_3) = \sin(\alpha/2)\,\mathbf n`.
Unlike the Euler angles, it has no singular orientation. RigidDyn reports the
quaternion with :math:`Q_0 \ge 0` (:math:`\alpha \le 180^\circ`). Because
:math:`\mathbf q` and :math:`-\mathbf q` describe the same rotation, the signs
of :math:`Q_1` to :math:`Q_3` jump when the rotation angle passes
:math:`180^\circ`, for example once per revolution of a spinning body.

Sensor channels
~~~~~~~~~~~~~~~

Sensor channels use the sensor ID from the SENSORS table, not the row number.

=====================================  =========  =====================================================
Quantity                               Units      Description
=====================================  =========  =====================================================
``TDxi``, ``TDyi``, ``TDzi``           (m)        Displacement of the sensor from its reference position
``TVxi``, ``TVyi``, ``TVzi``           (m/s)      Velocity, global axes
``TAxi``, ``TAyi``, ``TAzi``           (m/s^2)    Acceleration, global axes
``TVxb``, ``TVyb``, ``TVzb``           (m/s)      Velocity, body axes
``TAxb``, ``TAyb``, ``TAzb``           (m/s^2)    Acceleration, body axes
``FSPxb``, ``FSPyb``, ``FSPzb``        (m/s^2)    Specific force in body axes: the acceleration minus
                                                  gravity, as an accelerometer measures it.
                                                  A body at rest in its reference orientation reads
                                                  +*g* in ``FSPzb``
``RVxb``, ``RVyb``, ``RVzb``           (deg/s)    Angular velocity of the sensor's body, body axes,
                                                  as a rate gyro measures it
=====================================  =========  =====================================================

Joint channels
~~~~~~~~~~~~~~

Joint channels use the joint ID from the JOINTS table, not the row number.
For the signs, see :ref:`rd-joint-conventions`.

===============================  ===========  ======================  ===================================================
Quantity                         Units        Available for           Description
===============================  ===========  ======================  ===================================================
``Fx``, ``Fy``, ``Fz``           (N)          all joints              Reaction force of Body1 on Body2, in Body1 axes
                                                                      (global axes if Body1 is the ground)
``Mx``, ``My``, ``Mz``           (N-m)        all joints              Reaction moment of Body1 on Body2 about Body2's
                                                                      joint point, in Body1 axes
``Ang``                          (deg)        revolute, cylindrical   Rotation of Body2 relative to Body1 about
                                                                      **Ax1**, unwrapped
``AngVel``                       (deg/s)      revolute, cylindrical   Rate of ``Ang``
``Disp``                         (m)          cylindrical, prismatic  Slide of Body2 relative to Body1 along **Ax1**
``Vel``                          (m/s)        cylindrical, prismatic  Rate of ``Disp``
``SpLd``                         (N-m) or     joints with a           Spring-damper moment about **Ax1** (revolute) or
                                 (N)          spring-damper           force along **Ax1** (prismatic) on Body2
``DrvLd``                        (N-m) or     driven joints           Drive moment about **Ax1** (revolute) or force
                                 (N)                                  along **Ax1** (prismatic) on Body2
``DrvPwr``                       (W)          driven joints           Drive power, ``DrvLd`` times the joint rate
===============================  ===========  ======================  ===================================================

The reaction loads (``Fx`` to ``Mz``) contain only the constraint loads of the
joint. The spring-damper and drive loads are reported separately, in
``SpLd`` and ``DrvLd``. So the reaction of a driven revolute joint has no
moment about **Ax1**, and that of a driven prismatic joint no force along
**Ax1**. On sliding joints, Body1's and Body2's joint points separate as the
joint slides, and the reaction is given at Body2's point. If a joint has
redundant constraint rows, its reaction loads are one admissible distribution
and not unique (:ref:`rd-redundant`).

A positive ``DrvPwr`` means the drive puts energy into the system (motoring).
A negative value means it absorbs energy (braking or generating).

System channels
~~~~~~~~~~~~~~~

=================  =======  ===================================================================
Quantity           Units    Description
=================  =======  ===================================================================
``KinEnergy``      (J)      Total kinetic energy of all bodies
``PotEnergy``      (J)      Total potential energy: gravity (relative to *z* = 0), bushings,
                            axial springs, and joint springs
``CnstrPos``       (-)      Largest constraint position error, scaled
                            (:ref:`rd-constraint-monitoring`)
``CnstrVel``       (1/s)    Largest constraint velocity error, scaled
=================  =======  ===================================================================

The energies include only the bodies and RigidDyn's own force elements.
Loads from other modules, body damping, and drives do work on the system, so
the sum ``KinEnergy`` + ``PotEnergy`` is constant only for a model without
them.

Visualization
-------------

With **WrVTK** > 0 in the OpenFAST input file, RigidDyn writes point meshes to
the VTK output: ``<RootName>.RD_Body``, with one node per body at the
reference point, and ``<RootName>.RD_Cpl1`` (HydroDyn) and
``<RootName>.RD_Cpl2`` (MoorDyn), with one node per coupling point. Each node
carries the orientation of its body, and the loads applied at it. RigidDyn has
no surface geometry; the HydroDyn and MoorDyn visualization shows the shape of
the structure. The legacy VTK format (**VTK_type** = 4) is not supported.

Linearization
-------------

With **Linearize** = TRUE in the OpenFAST input file, RigidDyn contributes 12
continuous states per body to the linearized model, in global axes:

- the displacement of the CoG (m),
- the rotation (rad),
- the velocity of the CoG (m/s),
- the angular velocity (rad/s).

They are listed in the ``.lin`` file as "Body <n> CoG translational
displacement X", ..., "Body <n> angular velocity Z". The states are the full
six DOFs of every body, so the state matrix includes the directions that the
joints constrain. Their eigenvalues are not physical modes and must be
separated from the physical ones (:ref:`rd-linearization`).

The linearized inputs are the loads at the coupling points, and the outputs are
the motions of the coupling points, the HydroDyn PRP motion, and the requested
output channels.
