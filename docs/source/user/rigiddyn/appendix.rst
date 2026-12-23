.. _rd-appendix:

Appendix: Example Input Files
=============================

The examples below are taken from the OpenFAST regression tests, where the
complete cases can be found.

.. _rd-example-driven:

Driven joints (standalone driver)
---------------------------------

A free base carries a rotor on a tilted revolute joint whose speed follows a
table, and a cart slides along a prismatic joint to the ground with a
spring-damper and a speed table. A pendulum hangs from the cart on a revolute
joint. The model is run with the standalone driver
(regression test ``rd_driven_joint``).

Primary input file:

.. literalinclude:: examples/rd_primary.dat
   :language: none

Speed files ``rotor_speed.dat`` and ``cart_speed.dat``:

.. literalinclude:: examples/rotor_speed.dat
   :language: none

.. literalinclude:: examples/cart_speed.dat
   :language: none

.. _rd-example-driver:

Driver input file:

.. literalinclude:: examples/rd_driver.dvr
   :language: none

.. _rd-example-three-rods:

Articulated floating cylinder (OpenFAST)
----------------------------------------

A horizontal floating cylinder is split into three rods, joined by a spherical
joint and a revolute joint. HydroDyn applies strip-theory loads, and the outer
ends hang on guide ropes modeled in MoorDyn (regression test
``Floating_Cylinder_RigidDyn_3Rods``). Port 1, which OpenFAST connects to
HydroDyn, holds the reference point of each rod and a point near both ends of
each rod, so every Morison node is assigned to its own rod
(:ref:`rd-coupling`). The HydroDyn platform reference point follows the middle
rod, whose reference point is at the origin. Port 2, which OpenFAST connects
to MoorDyn, holds the two fairleads. The
model is selected in the OpenFAST input file with **CompElast** = 4,
**NRotors** = 0, and **EDFile** set to this file.

.. literalinclude:: examples/three_rods_RigidDyn.dat
   :language: none
