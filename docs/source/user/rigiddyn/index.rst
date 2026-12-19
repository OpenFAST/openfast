.. _RigidDyn:

RigidDyn User Guide
===================

RigidDyn (RD) models a system of rigid bodies connected by kinematic joints and
passive force elements. It is intended for rigid or articulated structures whose
structural dynamics do not need ElastoDyn's flexible turbine model, such as
hinged barges, multi-body wave energy converters, and test rigs. In OpenFAST,
RigidDyn takes the place of ElastoDyn as the structural module when
**CompElast** = 4. Other modules, at present HydroDyn and MoorDyn, can be
coupled to any of the bodies: OpenFAST passes the body motions to their nodes
and their loads back to the bodies, through the standard mesh mapping. RigidDyn
also has a standalone driver for models without other modules.

Features
--------

- Any number of rigid bodies, each with six degrees of freedom (DOFs). Large
  rotations are handled exactly; the states have no Euler-angle singularity.
- Joints between two bodies or between a body and the ground: spherical,
  revolute, universal, fixed, cylindrical, and prismatic. Closed kinematic loops
  and redundant joints are allowed.
- DOF locks that hold any of a body's six DOFs at its initial value, like the
  ElastoDyn platform DOF switches.
- Passive force elements: spring-dampers on revolute and prismatic joints,
  linear bushings, axial springs (optionally tension only), and body damping.
- Driven joints: a revolute or prismatic joint can be driven at a prescribed
  speed, either constant or from a time table. The required drive torque or
  force and the drive power are output.
- Load and motion coupling to HydroDyn (strip theory and potential flow) and
  MoorDyn.
- Output channels for body, point (sensor) and joint motions, joint reaction
  loads, energies, and constraint residuals.
- Tight (recommended) and loose coupling with the OpenFAST glue code
  (**ModCoupling**).
- Linearization within OpenFAST.

Current limitations
-------------------

- RigidDyn does not yet couple to a rotor model, so it cannot be used to model
  a turbine or propeller rotor. Coupling to ElastoDyn is planned next: an
  ElastoDyn turbine mounted on a RigidDyn body would bring its existing rotor,
  drivetrain, aerodynamics (AeroDyn), and control (ServoDyn) coupling. At
  present, RigidDyn cannot be used with AeroDyn, AeroDisk, ExtLoads, ServoDyn,
  SubDyn, ExtPtfm, the ice modules, MAP++, FEAMooring, OrcaFlex, ExtInflow, the
  MHK options, FAST.Farm, or CalcSteady. OpenFAST stops with an error if any of
  these is selected.
- Drives prescribe the joint speed only. Control of a drive from a controller
  is not yet available.
- There is no friction, contact, end stop, or body flexibility.

.. toctree::
   :maxdepth: 2

   usage.rst
   conventions.rst
   input_files.rst
   output_files.rst
   modeling_considerations.rst
   theory.rst
   appendix.rst
