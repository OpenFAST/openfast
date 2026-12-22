.. _rd-usage:

Running RigidDyn
================

RigidDyn can be run within OpenFAST or with its standalone driver,
``rigiddyn_driver``. Both read the same RigidDyn primary input file
(:ref:`rd-primary-input`).

.. _rd-usage-openfast:

Within OpenFAST
---------------

Set the following in the OpenFAST primary input file (``.fst``):

====================  ===========================================================
Input                 Setting
====================  ===========================================================
**CompElast**         4 (RigidDyn)
**NRotors**           0 (RigidDyn has no rotor)
**EDFile**            Name of the RigidDyn primary input file. RigidDyn reuses
                      the ElastoDyn input file slot.
**CompAero**          0
**CompServo**         0
**CompSub**           0
**CompIce**           0
**CompMooring**       0 (none) or 3 (MoorDyn)
**CompHydro**         0 (none) or 1 (HydroDyn)
**CompSeaSt**         1 (SeaState) if HydroDyn is used, otherwise 0 or 1
**MHK**               0
====================  ===========================================================

The other BDBldFile, InflowFile, AeroFile, ServoFile, and SubFile entries are
not used.

A body exchanges loads with HydroDyn or MoorDyn only through the port points of
the RigidDyn input file (:ref:`rd-coupling-input`): port 1 connects to HydroDyn
and port 2 to MoorDyn (:ref:`rd-coupling`). OpenFAST stops with an error if a
port is present while its module is disabled in the ``.fst`` file, or if the
file has more than two ports. It writes a warning if HydroDyn or MoorDyn is
enabled but its port is absent.

Coupling method and time step
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Tight coupling (**ModCoupling** = 2 or 3) is recommended. RigidDyn then returns
its accelerations to the OpenFAST tight-coupling solver, which integrates all
structural states with the generalized-:math:`\alpha` method using the global
time step **DT**. RigidDyn's own **DT** input is not used for time integration
in this mode. The implicit solver handles stiff springs, stiff HydroDyn or
MoorDyn coupling, and the constraint stabilization robustly. Under-relaxation of
the solver (**AutoRelax**, **RelaxFactor**) helps when there is large added
mass relative to the body mass, as with other tight-coupling modules.

With loose coupling (**ModCoupling** = 1), RigidDyn integrates its own states
with a fourth-order Runge-Kutta (RK4) method at its own time step **DT**. As for
other OpenFAST modules, **DT** must divide the global time step into an integer
number of substeps. "default" uses the global time step. The explicit method is
subject to stability limits from stiff springs and stiff coupling, so loose
coupling is mainly useful for simple models.

The time step must resolve the fastest body rotation. As a guide, keep
:math:`\Omega\,DT \lesssim 0.1` to 0.25 rad, where :math:`\Omega` is the
largest angular speed of any body in rad/s. For a body that spins at 600 rpm
(63 rad/s), this means DT of about 0.002 to 0.004 s.

Output files
~~~~~~~~~~~~

The requested RigidDyn output channels are written to the OpenFAST time-series
output file (``<RootName>.out`` or ``.outb``). If **SumPrint** is TRUE in the
RigidDyn input file, a summary is written to ``<RootName>.RD.sum``. With
**Echo** TRUE, the parsed input is echoed to ``<RootName>.RD.ech``. See
:ref:`rd-output` for details.

.. _rd-usage-driver:

Standalone driver
-----------------

The standalone driver runs a RigidDyn model without other modules:

.. code-block:: bash

   rigiddyn_driver rd_driver.dvr

The driver integrates with RK4 at the time step given in the driver file.
After every step, it corrects any small joint constraint violations due to
numerical drift, as with loose coupling in OpenFAST. It is useful for checking
the mechanism, the joint conventions, and the initial conditions of a model
before coupling it to other modules.

The driver ignores the :ref:`port points <rd-coupling-input>`
(except for **JacCheck**, below), so a model set up for OpenFAST can be run as
is. No port loads are applied in the
driver. The only loads come from gravity, springs,
drives, and the driver's LOADS table.

Driver input file
~~~~~~~~~~~~~~~~~

An example is given in the :ref:`appendix <rd-example-driver>`. Relative file names are
taken relative to the driver input file.

**RDInputFile** is the RigidDyn primary input file. **OutRootName** is the root
name of the output files. **Gravity** is the magnitude of the gravitational
acceleration (m/s\ :sup:`2`), acting in the negative global *z* direction.

**TMax** is the simulation length (s). **DT** is the time step (s), which
must be a number. It governs the run: set **DT** in the RigidDyn primary input
file to "default" to use it. If the RigidDyn **DT** is a number, it must equal
the driver **DT**. **OutDec** writes every **OutDec**-th time step to the
output file.

The LOADS table applies constant loads to the bodies. **NLoads** is the number
of rows. Each row gives a **BodyID** and a force (**Fx**, **Fy**, **Fz**, N)
and moment (**Mx**, **My**, **Mz**, N-m) in global axes, applied at the body's
reference point (**RefX**, **RefY**, **RefZ**). The force stays in the global
directions as the body moves.

**JacCheck** is a developer check of RigidDyn's analytical input Jacobians
against finite differences at *t* = 0. The result is written to
``<OutRootName>.jac``. It needs at least one port point, because the
Jacobians are taken with respect to the port loads.
Leave it FALSE for normal use.

Driver output files
~~~~~~~~~~~~~~~~~~~

The driver writes the requested channels to the text file
``<OutRootName>.out``, in the standard OpenFAST layout. The summary and echo
files are ``<OutRootName>.RD.sum`` and ``<OutRootName>.RD.ech``.
