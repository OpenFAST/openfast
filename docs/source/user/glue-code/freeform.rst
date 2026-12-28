.. _glue-code-freeform:

Free-form primary input file
============================

The primary OpenFAST input file (``*.fst``) comes in two formats, selected on
line 3 of the file:

- The ``Standard`` format is the format of the earlier versions of OpenFAST,
  up to 5.0.x.  It is designed primarily for wind and marine turbines: the
  modules are selected with the ``Comp*`` switches, and which meshes are
  connected follows from a fixed set of rules in the glue code.
- The ``FreeForm`` format lists the module instances of the model in a
  **module table** and the mesh connections between them in a **connection
  table**.  The topology is then whatever the two tables describe.  This
  makes it possible to assemble a model that the turbine rules do not cover,
  such as several structures in one model, a mast or sail on a floating
  hull, one mooring system shared by several bodies, or, combined with the
  RigidDyn module (:ref:`RigidDyn`), various types of wave energy
  converters, without writing new glue code and recompiling.

This page describes the ``FreeForm`` format.  Everything else on the model is
unchanged: the module input files, the solver, linearization, restart and
visualization work as in the ``Standard`` format, and a model written in both
formats gives the same results.

.. note::

   The ``FreeForm`` format is an advanced feature for users who understand how
   the OpenFAST modules exchange motions and loads.  It makes the coupling of
   the modules a matter of the input file, without new glue code, but it
   checks only part of what the user writes.  Ease of use and further checks
   will follow; see :ref:`glue-code-freeform-limits`.

.. contents::
   :local:
   :depth: 2

.. _glue-code-freeform-format-line:

The ``InputFormat`` line
------------------------

Line 3 of every primary input file states its format:

.. code-block:: text

   Standard      InputFormat     - Format of this file (switch) {Standard: module switches and input files; FreeForm: module and connection tables}

A file without this line stops with an error that says what to add.  With
``Standard`` the rest of the file is the file of earlier versions.

.. _glue-code-freeform-file:

Layout of a free-form file
--------------------------

A free-form file keeps these sections of the ``Standard`` file as they are:
*Simulation Control*, *Environmental Conditions*, *Output*, *Linearization* and
*Visualization*.  Two parts differ:

- *Feature Switches and Flags* holds only ``MHK``.  There is no ``NRotors``,
  no ``MirrorRotor`` and no ``Comp*`` switch.
- *Input Files* is replaced by the two tables, ``MODULES`` and
  ``CONNECTIONS``.

The tables of a land-based turbine with BeamDyn blades are:

.. code-block:: text

   ---------------------- MODULES --------------------------------------------------
            7   NumModules      - Number of module instances (-)
   Name      Type          InputFile                                              Options
   (-)       (-)           (-)                                                    (-)
   ED1       ElastoDyn     "NRELOffshrBsline5MW_Onshore_ElastoDyn_BDoutputs.dat"
   BD1       BeamDyn       "../5MW_Baseline/NRELOffshrBsline5MW_BeamDyn.dat"
   BD2       BeamDyn       "../5MW_Baseline/NRELOffshrBsline5MW_BeamDyn.dat"
   BD3       BeamDyn       "../5MW_Baseline/NRELOffshrBsline5MW_BeamDyn.dat"
   IfW1      InflowWind    "../5MW_Baseline/NRELOffshrBsline5MW_InflowWind_12mps.dat"
   AD1       AeroDyn       "NRELOffshrBsline5MW_Onshore_AeroDyn.dat"
   SrvD1     ServoDyn      "NRELOffshrBsline5MW_Onshore_ServoDyn.dat"             ED1   ! controller of the turbine of ED1
   ---------------------- CONNECTIONS ----------------------------------------------
           12   NumConnections  - Number of mesh connections (-)
   ED1.BladeRoot(1)   <->  BD1.Root            ! blade root motion to BeamDyn, root reaction back to ElastoDyn
   ED1.BladeRoot(2)   <->  BD2.Root
   ED1.BladeRoot(3)   <->  BD3.Root
   ED1.Hub            <->  AD1.Hub             ! hub motion to AeroDyn, hub loads back
   ED1.Nacelle        <->  AD1.Nacelle         ! nacelle motion to AeroDyn, nacelle loads back
   ED1.Tower          <->  AD1.Tower           ! tower motion to AeroDyn, tower loads back
   BD1.Beam           <->  AD1.Blade(1)        ! blade motion to AeroDyn, aerodynamic loads back to the blade
   BD2.Beam           <->  AD1.Blade(2)
   BD3.Beam           <->  AD1.Blade(3)
   ED1.BladeRoot(1)   ->   AD1.BladeRoot(1)    ! blade root motion to AeroDyn (motion only)
   ED1.BladeRoot(2)   ->   AD1.BladeRoot(2)
   ED1.BladeRoot(3)   ->   AD1.BladeRoot(3)

In both tables, everything after a ``!`` on a row is a comment.  A line that
holds only a comment, or a blank line, is not allowed inside a table: every
line counts as a row.

.. _glue-code-freeform-modules:

Module table
------------

``NumModules`` gives the number of rows.  Two header lines follow,
then one row per module instance:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Column
     - Meaning
   * - ``Name``
     - Name of the instance, chosen by the user, of at most 64 characters and
       unique in the table (upper and lower case are not distinguished).  The
       connection table and the
       ServoDyn options refer to instances by this name.
   * - ``Type``
     - Module type: ``ElastoDyn``, ``RigidDyn``, ``BeamDyn``, ``SubDyn``,
       ``ExtPtfm``, ``AeroDyn``, ``AeroDisk``, ``InflowWind``, ``ServoDyn``,
       ``SeaState``, ``HydroDyn``, ``MoorDyn``, ``MAP``, ``IceFloe``,
       ``IceDyn`` or ``SoilDyn``.  Simplified-ElastoDyn, FEAMooring and
       OrcaFlex are available in the ``Standard`` format only.
   * - ``InputFile``
     - Input file of the instance, in quotes; the path can contain blanks.  A
       relative path is relative to the primary input file.
   * - ``Options``
     - Up to 64 words whose meaning depends on the module type; see
       :ref:`glue-code-freeform-options`.  A word that is not an option of the
       module type is an error.

The instances of one type are numbered in the order of their rows.  That number
is the one used in output channel names and file names when a type has several
instances (:ref:`glue-code-freeform-instances`).

A convenient choice of names is the abbreviation of the module followed by the
instance number, such as ``ED1``, ``BD2`` or ``SrvD1``.  The exported wiring
table (:ref:`glue-code-freeform-wiring`) uses these names: ``ED``, ``RD``,
``BD``, ``SD``, ``ExtPtfm``, ``AD``, ``ADsk``, ``IfW``, ``SrvD``, ``SEA``,
``HD``, ``MD``, ``MAP``, ``IceF``, ``IceD`` and ``SlD``.  They are a
convention only: a connection refers to an instance by the name given in the
module table and by no other name.

.. _glue-code-freeform-connections:

Connection table
----------------

``NumConnections`` gives the number of rows.  There are no header lines.  Each
row connects two ports:

.. code-block:: text

   LeftInstance.Port   <arrow>   RightInstance.Port

**Port.**  A port is a named pair of meshes that a module already has: a mesh
that carries motion and, where the module has one, the mesh that carries the
loads of the same points.  Each port has a fixed side:

- a **left** port supplies motion and receives loads, for example
  ``ED1.Platform``, ``BD1.Beam`` or ``SD1.StructNodes``;
- a **right** port receives motion and returns loads, for example
  ``BD1.Root``, ``SD1.TP(1)``, ``HD1.Morison`` or ``MD1.Port(1)``.

The port that supplies the motion is always written on the left.

**Arrow.**  Three arrows say what a row carries:

.. list-table::
   :header-rows: 1
   :widths: 15 45 40

   * - Row
     - Meaning
     - Check
   * - ``A <-> B``
     - Motion from A to B, and the loads of B back onto A
     - Error if either port carries no loads
   * - ``A -> B``
     - Motion from A to B only
     - Warning if both ports carry loads, since the loads of B are then not
       applied to A
   * - ``A <- B``
     - The loads of B onto A only
     - Error if either port carries no loads

**Rules.**

- *The table holds every mesh connection of the model.*  The rule-based mesh
  connections of the ``Standard`` format are not made in this format, so a
  connection that is not written does not exist.
- *One row per right-hand port.*  A left port can be on any number of rows,
  since one motion can drive many things and loads from different sources
  can be summed.  A right port receives motion on one
  row only and returns its loads on one row only.  ``A -> B`` together with
  ``A <- B`` is the same as ``A <-> B``.
- *Numbered ports.*  Some ports exist several times in one module, such as
  ``ED1.BladeRoot(k)``, ``SD1.TP(k)`` or ``MD1.Port(k)``.  Such a port is
  always written with its number, also when there is only one
  (``SD1.TP(1)``).  Any other port is written without a number.
- *Pairing by position.*  Where a connection joins meshes with several nodes,
  the nodes are paired by position, as for the mesh mappings of the
  ``Standard`` format.  The user does not name a node.

**Checks.**  The table is checked when the file is read, before any module
starts:

- every instance name is a name of the module table;
- every port is a port of that module type; an unknown port name is answered
  with the list of the module's ports and their sides;
- a numbered port is written with a whole number from 1, and any other port
  without a number;
- the one-row rule for the right-hand ports, whichever way the port numbers
  are written (``TP(1)`` and ``TP(01)`` are the same port).

Three more checks are made while the model is built.  A port number is
compared with the number of ports that the instance has as soon as its module
is initialized (:ref:`glue-code-freeform-instances`).  A row written the
wrong way round is answered with the corrected row.  A row that names a mesh
the model does not have is an error.

**What is not checked.**  The checks concern the form of the table only.
Whether the connections describe a physically meaningful model is left to the
user.  For example, the ``Hub`` port of an AeroDyn rotor can be connected to
one structure and the ``Blade(k)`` ports of the same rotor to the blades of an
unrelated structure.  Such a table is accepted and the model runs, but the
results are meaningless.  The :ref:`exported wiring table <glue-code-freeform-wiring>` and
the VTK output show what a model actually connects.

.. _glue-code-freeform-ports:

Ports of the modules
--------------------

``(k)`` marks a numbered port.  A port marked *motion only* has no load mesh
and is used with ``->``.

.. list-table::
   :header-rows: 1
   :widths: 18 18 10 54

   * - Module
     - Port
     - Side
     - Meshes
   * - ElastoDyn
     - ``BladeRoot(k)``
     - left
     - Root of blade k.  It takes loads only when the blades of the instance
       are BeamDyn instances; otherwise it is motion only
   * -
     - ``Blade(k)``
     - left
     - Blade k along its span, when ElastoDyn models the blades
   * -
     - ``Hub``, ``Nacelle``
     - left
     - Hub and nacelle reference points
   * -
     - ``Tower``
     - left
     - Tower along its height
   * -
     - ``TailFin``
     - left
     - Tail fin
   * -
     - ``Platform``
     - left
     - Platform reference point
   * - RigidDyn
     - ``Port(k)``
     - left
     - Port k of the port table of the RigidDyn input file
       (:ref:`rd-coupling-input`)
   * - BeamDyn
     - ``Root``
     - right
     - Root of the beam; returns the root reaction
   * -
     - ``Beam``
     - left
     - The beam along its length, as a line; takes line loads, such as the
       aerodynamic loads of an AeroDyn blade
   * -
     - ``PointLoad``
     - left
     - The finite-element nodes of the beam, as points; takes point loads,
       such as the reaction of a SubDyn transition piece
   * - SubDyn
     - ``TP(k)``
     - right
     - Transition piece k; returns its reaction
   * -
     - ``StructNodes``
     - left
     - The structure with its full elastic motion, for moorings, soil, ice,
       aerodynamic loads and other structural modules
   * -
     - ``HydroNodes``
     - left
     - The structure as HydroDyn sees it; for HydroDyn only
   * -
     - ``RBRef``
     - left
     - Rigid-body reference point, for ``PRP`` of HydroDyn; motion only
   * - ExtPtfm
     - ``Platform``
     - right
     - Reference point at which the superelement is driven; returns its
       reaction
   * -
     - ``HydroBody``
     - left
     - Rigid-body motion of the platform; for HydroDyn only
   * -
     - ``ConnPoints``
     - left
     - Connection points on the flexible structure, for moorings
   * - AeroDyn (each rotor)
     - ``Blade(k)``
     - right
     - Blade k along its span
   * -
     - ``BladeRoot(k)``
     - right
     - Root of blade k; motion only
   * -
     - ``Hub``, ``Nacelle``, ``Tower``, ``TailFin``
     - right
     - Hub, nacelle, tower and tail fin
   * -
     - ``GS``
     - right
     - General support structure
   * - AeroDisk
     - ``Hub``
     - right
     - Hub reference point
   * - HydroDyn
     - ``Morison``
     - right
     - Strip-theory members
   * -
     - ``WAMIT``
     - right
     - Potential-flow bodies
   * -
     - ``PRP``
     - right
     - Platform reference point; motion only
   * - MoorDyn
     - ``Port(k)``
     - right
     - Coupled points, rods and bodies of port k
   * - MAP
     - ``Fairleads``
     - right
     - Fairleads
   * - IceDyn
     - ``Leg(k)``
     - right
     - Leg k of the IceDyn input file
   * - IceFloe
     - ``Legs``
     - right
     - All legs
   * - SoilDyn
     - ``Soil``
     - right
     - Soil reaction points

InflowWind, SeaState and ServoDyn have no ports.  InflowWind and SeaState
provide data to the other modules as in the ``Standard`` format, and ServoDyn
is attached through its options.

Only the ports of this table can be connected.  A mesh that has no port name
cannot be written in the connection table.

**The two left ports of BeamDyn.**  A BeamDyn instance takes loads in two
ways, and each has its own port.  Both can be used on the same instance, for
example AeroDyn on ``Beam`` and a SubDyn transition piece on ``PointLoad``.

- ``Beam`` is a line along the beam and takes loads per unit length.  It is
  for a right port whose loads are on a line, such as ``Blade(k)`` of AeroDyn.
  A right port that returns point loads cannot be connected to ``Beam``; the
  run stops with an error that names ``PointLoad``.
- ``PointLoad`` is the set of finite-element nodes of the beam, as points.
  Each point of the right port is tied rigidly to the nearest node: it
  receives the motion of that node, and its load is applied at that node
  together with the moment of the offset between the two.  Force and moment
  are therefore passed on in full, and motion and loads use the same node.

A point connected to ``PointLoad`` should lie on a node, or close to one,
because the beam between the point and the node is treated as rigid.  The
root and the tip are nodes, and so are the ends of every member of the
BeamDyn input file; a beam of several members has a node at each member
boundary (several members require Gaussian quadrature in BeamDyn).  The number
of nodes is the order of the elements times the number of members, plus one.
With many points on the right port, the loads are collected on the nearest
nodes, so the beam needs enough nodes along the connected length.

The loads of both ports are included in BeamDyn's output channels of the
applied loads at the root (``RootAppliedFxr`` and the other ``RootApplied``
channels), which can be compared with the root reaction to check a connection.

.. _glue-code-freeform-options:

Options of the module rows
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 24 54

   * - Row type
     - Option
     - Meaning
   * - ElastoDyn
     - ``Mirror``
     - Mirrored rotor (:ref:`glue-code-mirror-rotor`); takes the place of this
       rotor's entry of ``MirrorRotor``.  The flag is set on this row only and
       is passed on to the modules of the same rotor: the BeamDyn instances
       connected to its blade roots, the AeroDyn rotor or AeroDisk connected
       to its hub, and the signals of the ServoDyn row that names it
   * - BeamDyn
     - ``at x y z`` (m)
     - Global reference position of the beam root.  The beam stands along
       global Z unless ``rot`` is given.  A root with no connection into its
       ``Root`` port is clamped at this position
   * - BeamDyn
     - ``rot roll pitch yaw`` (deg)
     - Reference orientation of the beam root: yaw about global Z, then pitch
       about the rotated y-axis, then roll about the twice-rotated x-axis
       (body-fixed axes).  Needs ``at``
   * - AeroDyn
     - ``at x y z`` (m)
     - Hub, nacelle and all blade roots of this rotor are placed at this global
       position with identity orientation; see
       :ref:`glue-code-freeform-lifting`
   * - AeroDyn
     - ``LiftingLine``
     - The angle of attack of each blade section is taken from the flow in the
       section's own orientation, with no rotor plane; see
       :ref:`glue-code-freeform-lifting`
   * - SubDyn
     - ``at(k) x y z`` (m)
     - Global reference position of transition piece ``k``, the point to which
       SubDyn links the interface joints of that transition piece.  It takes
       precedence over the position of the port connected to ``TP(k)`` and is
       required when that port cannot supply one; see
       :ref:`glue-code-freeform-init`
   * - ServoDyn
     - Name of an ElastoDyn row (required)
     - The instance this controller is attached to.  Its blades and its AeroDyn
       rotor follow from the connections of that instance
   * - ServoDyn
     - Name of a SubDyn row (optional)
     - The SubDyn instance that takes this controller's substructure structural
       control and cable control.  Without it, the substructure structural
       control acts on the platform of the named ElastoDyn instance
   * - ServoDyn
     - Name of a MoorDyn row (optional)
     - MoorDyn takes its cable control from this controller.  Without it, no
       controller commands go to MoorDyn

A ServoDyn row has no assumed defaults: the controller acts only on the
instances it names, every word under its options must be the name of such a
row, and no instance can be named by two ServoDyn rows.  The other module types
have no options.

The options are checked when the file is read.  A word that is not an option
of the row's module type is an error, and so is an ``at``, ``at(k)`` or
``rot`` that is not followed by three numbers, each written out in full.  On a
SubDyn row the position is always written with the number of the transition
piece, each number once, and only for a transition piece that has a
connection.  A SubDyn instance can have at most nine transition pieces that
are connected to other modules, a limit set by its interface output channels;
a row of the module table (at most 64 option words and 4095 characters) has
room for the reference positions of all nine.  A longer row, in the module
table or in the connection table, is an error, and so is an option word of
more than 128 characters; nothing is cut off silently.

.. _glue-code-freeform-signals:

Controllers and other data that are not meshes
----------------------------------------------

The connection table holds mesh connections only.  The other exchanges between
modules are made by the rules of the ``Standard`` format, between the instances
the tables point to:

- **ServoDyn** exchanges its signals with the instances named on its row, and
  with what belongs to the rotor of its ElastoDyn instance.  It takes the
  root moments of the BeamDyn instances connected to the blade roots of that
  instance, and it sends its airfoil commands to the AeroDyn rotor whose hub
  is connected to the hub of that instance.  A BeamDyn instance that is not a
  blade of a rotor, and an AeroDyn rotor that is not on the hub of an
  ElastoDyn instance, exchange nothing with a controller.
- **SoilDyn and SubDyn.**  SubDyn takes the soil stiffness from the SoilDyn
  instance whose ``Soil`` port it drives.
- **ExtPtfm and HydroDyn** exchange the motion of, and the loads on, the extra
  modes of the superelement with the instance they are connected to.  The
  motion of the modes goes with a row that carries motion (``<->`` or ``->``)
  and the loads on them with a row that carries loads (``<->`` or ``<-``).
- **InflowWind and SeaState** serve every module that uses wind or waves.

The pairing of SoilDyn with SubDyn and of ExtPtfm with HydroDyn is one to one;
a second partner is an error.  For ExtPtfm and HydroDyn this is checked when
the table is read, whether or not the two modules have extra modes.

.. _glue-code-freeform-instances:

Several instances and numbered ports
------------------------------------

A model with several separate structures needs more than one instance of some
module types.  One mooring system or one multibody model that spans several
structures needs one instance with several ports.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Module type
     - In the free-form format
   * - ElastoDyn, BeamDyn, ServoDyn
     - Several instances
   * - SubDyn, HydroDyn, ExtPtfm, SoilDyn
     - Several instances
   * - AeroDyn
     - One instance; each row is one of its rotors
   * - MoorDyn, RigidDyn
     - One instance with numbered ports
   * - IceDyn
     - One row; each leg is a numbered port
   * - InflowWind, SeaState, MAP, IceFloe, AeroDisk
     - One instance

**Output channels and files.**  With several instances of SubDyn, HydroDyn,
ExtPtfm or SoilDyn, each output channel of the type gets a letter and the
instance number in front of its name: ``S<k>`` for SubDyn, ``H<k>`` for
HydroDyn, ``P<k>`` for ExtPtfm and ``G<k>`` for SoilDyn.  The output and
summary files that these modules write themselves are numbered the same way,
for example ``<RootName>.SD1.sum.yaml`` and ``<RootName>.SD2.sum.yaml``.  With
one instance of a type, the names are those of the ``Standard`` format.

**Files of ElastoDyn and ServoDyn.**  With several ElastoDyn instances, the
files that each ElastoDyn and ServoDyn instance writes itself carry the number
of its rotor, for example ``<RootName>.ED1.sum`` and ``<RootName>.SrvD2.sum``.
A ServoDyn instance hands this root name to its controller, and a Bladed-style
controller gets a checkpoint file of its own (``.dll<r>.chkp``), so that
several controllers do not overwrite each other's files.  The same holds for
multi-rotor models of the ``Standard`` format.  With one rotor the names are
unchanged (``<RootName>.ED.sum``, ``<RootName>.SrvD.sum``, ``.dll.chkp``).

**Output names of BeamDyn instances.**  How a BeamDyn instance is named in the
output depends on what its ``Root`` port is connected to.

- *A blade of a rotor* is an instance whose ``Root`` is connected to a
  ``BladeRoot(b)`` port of an ElastoDyn instance.  It is named by its rotor
  and blade, as in the ``Standard`` format: its channels carry ``B<b>`` with
  one ElastoDyn instance and ``R<r>B<b>`` with several, where r is the number
  of the ElastoDyn instance and b the number of the blade root.  The order of
  the BeamDyn rows plays no part.
- *Any other instance*, such as a mast or a sail, has no rotor and no blade
  number.  Its channels carry ``X<k>``, where k is the number of its row among
  all BeamDyn rows of the module table, the blades included.  The numbers
  after ``X`` can therefore have gaps: with three blades followed by a mast,
  the mast is ``X4``, not ``X1``.

The files follow the same rule.  The table shows a model with two ElastoDyn
instances, three BeamDyn blades on each, and a mast on the last BeamDyn row:

.. list-table::
   :header-rows: 1
   :widths: 14 26 18 22 20

   * - BeamDyn rows
     - ``Root`` connected to
     - Channels
     - Files of BeamDyn
     - VTK mesh files
   * - 1 to 3
     - ``ED1.BladeRoot(1)`` to ``(3)``
     - ``R1B1`` to ``R1B3``
     - ``<RootName>.BD.R1.B1.*`` to ``.BD.R1.B3.*``
     - ``_R1B1`` to ``_R1B3``
   * - 4 to 6
     - ``ED2.BladeRoot(1)`` to ``(3)``
     - ``R2B1`` to ``R2B3``
     - ``<RootName>.BD.R2.B1.*`` to ``.BD.R2.B3.*``
     - ``_R2B1`` to ``_R2B3``
   * - 7
     - Any other port
     - ``X7``
     - ``<RootName>.BD7.*``
     - ``_X7``

The exported wiring table refers to every BeamDyn instance by its row number
(``BD1`` to ``BD7`` here).  The VTK mesh files are those of ``VTK_type`` 2
and 3.  The VTK mesh files of AeroDyn carry the number of the AeroDyn rotor
and are written for every rotor, with its own number of blades.  With several
rotors, the tower mesh of AeroDyn and the structural-control meshes of
ServoDyn also carry the rotor number (``_R<r>``), and with several MoorDyn
ports each port has its own fairlead mesh (``_Port<k>``).  In the basic meshes
(``VTK_type = 2``), the blades of a rotor are shown by AeroDyn if an AeroDyn
rotor is on its hub, and by ElastoDyn or BeamDyn otherwise.  With all meshes
(``VTK_type = 3``), the tower, hub, nacelle, tail-fin, platform and blade-root
meshes of ElastoDyn are written for every ElastoDyn instance.  The
``Standard`` format writes them only when the blades are modeled by
ElastoDyn, so a free-form model with BeamDyn blades writes more files than
the same model in the ``Standard`` format.

**HydroDyn instances** share the one SeaState instance and do not interact
hydrodynamically.  The intended use is separate structures that are far enough
apart.

**MoorDyn ports.**  In the MoorDyn input file, the attachment ``Port<N>`` puts
a coupled point, rod or body on port N, and ``Port<N>Pinned`` a rod or body
that is free to rotate about its attachment (MoorDyn has no pinned points).
``Coupled``, ``Vessel`` and their pinned forms mean port 1.  The ports are
numbered from 1 without gaps.  Each port is connected on a row
of its own, so one mooring system can hold several structures that different
modules drive:

.. code-block:: text

   ED1.Platform   <->  MD1.Port(1)     ! lines of the turbine platform
   RD1.Port(2)    <->  MD1.Port(2)     ! lines of a buoy that RigidDyn moves

The ``Standard`` format connects port 1 only; a ``Standard`` model whose
MoorDyn file uses a port above 1 stops with an error.

**RigidDyn ports** are those of the port table of its input file
(:ref:`rd-coupling-input`).  Each can be connected to any module with a
matching port.

**IceDyn legs.**  ``IceD1.Leg(k)`` is the k-th leg of the IceDyn input file.

**Number of ports.**  The number of ports of a numbered port comes from the
module, not from the connection table:

- MoorDyn, RigidDyn and IceDyn: from the module's own input file.  A port
  without a connection gives a warning.
- ElastoDyn: one ``BladeRoot(k)`` for each blade of the instance, and one
  ``Blade(k)`` for each blade unless the blades are modelled by BeamDyn
  instances, in which case the instance has no ``Blade`` port.
- AeroDyn and SubDyn are the exception: the number of blades of an AeroDyn
  rotor and the number of transition pieces of a SubDyn instance are the
  highest ``BladeRoot(k)`` and ``TP(k)`` that the table connects, and every
  number up to it must be connected.  A SubDyn instance with no ``TP``
  connection has no transition piece.

A connection to a port number that the instance does not have is an error.

**AeroDisk** acts on the hub of a rotor: its ``Hub`` port is connected to the
``Hub`` port of an ElastoDyn instance whose blades are modelled by ElastoDyn.
It takes the ``Mirror`` flag and the rotor radius of that instance.  A model
has AeroDyn or AeroDisk, not both.

**AeroDyn rotors.**  AeroDyn is one instance, and each AeroDyn row is one of
its rotors:

- All AeroDyn rows should name the same input file; the file of the first
  AeroDyn row is used.
- The k-th AeroDyn row is rotor k of AeroDyn: this is its number in the
  AeroDyn input file, in the output channels of AeroDyn and in its summary
  files.
- A rotor belongs to the ElastoDyn instance whose
  hub its ``Hub`` port is connected to.  It takes the ``Mirror`` flag of that
  instance and the airfoil commands of the ServoDyn row that names that
  instance.  The AeroDyn rows can be in any order; the outputs are easier to
  read if they follow the order of the ElastoDyn instances, so that rotor k
  of AeroDyn is the rotor of the k-th ElastoDyn instance.
- A rotor whose hub is connected to any other port, such as a RigidDyn port
  or the platform of ElastoDyn, belongs to no ElastoDyn instance: it is never
  mirrored and receives no controller commands.
- The number of rotors is the number of AeroDyn rows.  The number of blades
  of a rotor is the highest ``BladeRoot(k)`` of its row that has a
  connection, and every blade root up to that number must be connected.
  A rotor has one to three blades, which is the range AeroDyn supports.
  Rotors can have different numbers of blades, but a rotor on the hub of an
  ElastoDyn instance must have as many blades as that instance.
- The AeroDyn input file must describe that many rotors and blades, as in a
  multi-rotor model of the ``Standard`` format:

  - under *Rotor/Blade Properties*, one ``ADBlFile`` line per blade, rotor by
    rotor: the blades of the first rotor, then those of the second, and so
    on, with at least three lines in total;
  - the sections *Hub Properties*, *Nacelle Properties*, *Tail Fin
    Aerodynamics* and *Tower Influence and Aerodynamics* once for each
    rotor, in the order of the rotors.

  The other sections are given once and apply to all rotors.  A file that
  does not match the tables stops with a read error in AeroDyn.
- The general support structure is shared by all rotors, and its aerodynamic
  loads are computed by the first rotor.  They are returned through the ``GS``
  port of the first AeroDyn row (``SD1.StructNodes <-> AD1.GS``); the other
  rotors take the motion only (``SD1.StructNodes -> AD2.GS``).

.. _glue-code-freeform-init:

Initialization
--------------

A free-form model is initialized in two passes:

1. **Data and reference geometry.**  The modules are initialized in a fixed
   order by module type.  A module that takes its reference position from
   another module, such as the root of a BeamDyn beam, a transition piece of
   SubDyn or the hub and blade roots of an AeroDyn rotor, reads it from the
   port it is connected to, unless the position is given under the options of
   its row.
2. **Initial motion.**  The initial motion is passed through the model along
   the connections, from the instances that nothing drives to those that drive
   nothing, and the states that depend on it are set: the initial line shapes
   of MoorDyn, the initial velocities of BeamDyn and the position filters of
   HydroDyn.

Two things follow for the user:

- **Reference position.**  The port that a BeamDyn root, an AeroDyn rotor or a
  SubDyn transition piece is connected to may not be able to supply a
  reference position in the first pass.  Examples are a BeamDyn root on a
  structural node of SubDyn, and a SubDyn transition piece on the
  ``PointLoad`` port of a BeamDyn instance that is not a rotor blade: the port
  has many nodes, and that BeamDyn instance is initialized after SubDyn.  The run then stops with
  an error that asks for a reference position, which is given under the
  options of the row: ``at`` (and ``rot``) for BeamDyn and AeroDyn, ``at(k)``
  for transition piece ``k`` of SubDyn.  A given position always takes
  precedence over that of the connected port.  The two meshes of the
  connection are still matched by the mesh mapping: a point is tied to the
  nearest point of a port made of points, and is projected onto the line of
  a port made of line elements, where it takes the motion interpolated along
  that line.  The given position should therefore lie on the connected port,
  for example at the tip of the beam.
- **No closed chain of motion.**  A chain of connections in which the motion
  comes back to the instance it started from has no starting point and is an
  error; the message names the instances on the chain, or one port on it.  A
  mooring line between two bodies is not such a chain, since both bodies
  drive MoorDyn.

Initial conditions are set in the module input files as in the ``Standard``
format.

.. _glue-code-freeform-lifting:

Lifting surfaces that are not rotors
------------------------------------

The two AeroDyn options are for a lifting surface that is not a rotor, such as
a sail or a wing, modelled as an AeroDyn rotor with one blade.

``at`` gives the blade an upright reference pose at a chosen point, in place of
the pose of a rotor blade on its hub:

- The blade axis runs along global Z from that point.
- At zero twist the chord lies along global Y, with the trailing edge toward +Y
  and the suction side facing +X.  A wind along +X then hits the pressure side,
  at an angle of attack of +90 deg.
- Positive twist turns the leading edge toward -X, so with a wind along +X the
  angle of attack is 90 deg minus the twist.  A twist of 90 deg puts the chord
  along global X with the leading edge into the wind.
- Hub, nacelle and blade root still move with the left-hand ports they are
  connected to, as if rigidly attached to them.  The blade itself follows
  whatever is connected to its ``Blade(k)`` port, for example a BeamDyn beam.

``LiftingLine`` replaces AeroDyn's rotor projection, which resolves the flow
relative to a rotor plane that such a surface does not have.  Each section then
sees the relative flow in its own orientation, which is the projection AeroDyn
uses with OLAF.

.. _glue-code-freeform-flags:

Rotor membership, linearization flags and damping
-------------------------------------------------

Some properties of an instance depend on whether it is part of a rotor.  The
tables decide part of this, and the rest stays with the module.

**What the tables decide.**  An instance belongs to the rotor of an ElastoDyn
instance when the tables tie it to that instance:

- a BeamDyn instance whose ``Root`` is connected to a ``BladeRoot(k)`` port of
  the instance;
- an AeroDyn rotor or an AeroDisk instance whose ``Hub`` is connected to the
  ``Hub`` port of the instance;
- the ServoDyn row that names the instance.

Every other instance belongs to no rotor.  Rotor membership passes on the
``Mirror`` flag, pairs the controller signals
(:ref:`glue-code-freeform-signals`) and selects the blades that receive the
steady-state damping described below.

The glue code also marks the meshes that have a connection.  The solver and
the linearization take the inputs and outputs they couple from these marks,
so a connection of the table is treated like a connection made by the rules
of the ``Standard`` format, and nothing needs to be set by the user.

**What stays with the module.**  The *Rotating Frame?* column of a
linearization file, which the multi-blade coordinate transformation in
post-processing relies on, is filled from a flag that each module sets on its
own variables.  The glue code writes the flag as the module set it and does
not derive it from the tables:

- ElastoDyn, AeroDyn and ServoDyn mark their blade quantities as rotating,
  whatever the instance or the rotor is connected to;
- BeamDyn marks its states as rotating when ``RotStates`` is ``True`` in its
  input file, and its output channels as rotating unless the channel is given
  in the global frame.

For a BeamDyn instance that is not a blade of a rotor, such as a mast or a
clamped beam, set ``RotStates`` to ``False``.  Its output channels in the
frames of the beam, and the blade quantities of an AeroDyn rotor used as a
lifting surface, are still marked as rotating although they are not.  They
should be left out of the multi-blade coordinate transformation.

**Damping of a BeamDyn instance.**  Two kinds of damping can act on a beam,
and neither depends on ElastoDyn being the module at its root:

- *Structural damping*, set in the BeamDyn blade file, is internal to the
  beam and works the same for any root connection, a clamped root included.
  Stiffness-proportional damping (``damp_type = 1``) acts on the strain rates
  of the beam, which a rigid-body motion of the root does not produce.  Modal
  damping (``damp_type = 2``) uses the modes of the beam with its root held
  and acts on the velocities of the nodes relative to the rigid-body motion
  of the root.  The instance that drives the root must therefore supply a
  root velocity, angular velocity included, that is consistent with the root
  displacement it supplies.  The modes are computed once, when the module is
  initialized, and are not computed again when the initial motion of the
  root is set in the second initialization pass.
- *Steady-state damping* (``Bld_Kdmp``, used with ``CalcSteady``) is added by
  the glue code to help a rotor settle to a periodic operating point.  It is
  applied to the BeamDyn instances that are blades of a rotor, after the
  rotation of that rotor, taken from the hub of its ElastoDyn instance, is
  removed from the node velocities.  A BeamDyn instance that is not a blade
  of a rotor receives none, and ``Twr_Kdmp`` acts on the tower of ElastoDyn
  only.  Such an instance settles through its own structural damping and the
  damping of the loads on it.

.. _glue-code-freeform-wiring:

Exported wiring table
---------------------

With ``SumPrint = True``, a run in either format writes
``<RootName>.wiring.flex``: the mesh connections that were actually made,
written as a connection table with the arrows and port names of this page.  It
shows how a ``Standard`` model is wired and is the practical starting point for
a free-form file:

1. Run the ``Standard`` model with ``SumPrint = True``; a short ``TMax`` is
   enough.
2. Copy the primary input file and set line 3 to ``FreeForm``.
3. Remove ``NRotors``, ``MirrorRotor`` and the ``Comp*`` switches, so that
   *Feature Switches and Flags* holds only ``MHK``.
4. Replace the *Input Files* section by the module table, with one row per
   module instance and the instance names of the wiring file (``ED1``,
   ``BD1``, ``AD1``, ...): one BeamDyn row per blade, one AeroDyn row per
   rotor, and on each ServoDyn row the name of its ElastoDyn instance.
5. Copy the connection rows of the wiring file, that is the lines with an
   arrow, into the connection table and set ``NumConnections`` to their
   number.  Leave out the comment lines (those that start with ``!``) and the
   blank lines of the wiring file.

The wiring file also lists, as comment lines at its end, every mapping of the
model in the order in which the glue code applies them, which helps when two
runs are compared.  These lines, like the other comment lines of the wiring
file, are for reference only and must not be copied into a free-form input
file: the connection table reads every line as a row and stops with an error
at a line without an arrow.

.. _glue-code-freeform-rules:

Which modules can be combined
-----------------------------

The rules of the ``Standard`` format on module combinations assume the topology
of a wind or marine turbine and do not apply.  The free-form format checks only what a
module or a feature itself needs:

- HydroDyn, IceFloe and IceDyn need SeaState, and SoilDyn needs SubDyn;
- MHK models, ``CalcSteady`` and AeroDisk need an ElastoDyn instance;
- the blades of an ElastoDyn instance are either all BeamDyn instances or all
  modeled by ElastoDyn: with a BeamDyn instance on one ``BladeRoot(k)`` port,
  every blade root of that instance must carry one;
- a model uses one module type of each of these pairs, with as many instances
  of it as the type allows: SubDyn or ExtPtfm, MoorDyn or MAP, IceDyn or
  IceFloe, AeroDyn or AeroDisk;
- Simplified-ElastoDyn, FEAMooring, OrcaFlex, the calculation of aero maps
  and the old VTK format (``VTK_type = 4``) are not supported; they remain
  available in the ``Standard`` format.

No particular structural module is required.  Any instance whose motion no
other instance drives is a starting point of the model:

- an ElastoDyn or RigidDyn instance;
- a SubDyn instance with no connection into a ``TP(k)`` port.  The structure
  is held at its reaction joints, or, without reaction joints, floats on its
  own rigid-body motion.  Its input file must agree with the table: no
  interface joints for a structure held at its reaction joints, and for a
  floating structure only the interface joint that is the reference point of
  the rigid-body motion (``TPID`` = 0).  SubDyn stops with an error otherwise;
- a BeamDyn instance with no connection into its ``Root`` port.  Its root is
  clamped at the reference position of its row (``at``, with ``rot`` for an
  orientation other than upright), which is required in this case.

The meshes of such an instance drive other modules like those of any other
instance.  An instance that nothing is connected to is an independent part of
the model.

The model needs at least one instance of ElastoDyn, RigidDyn, BeamDyn,
SubDyn, ExtPtfm, HydroDyn or MoorDyn.  These are the module types that the
solver advances in time; the other module types supply data or loads to them
and cannot be simulated on their own, so a model of SeaState or InflowWind
alone is an error.

.. _glue-code-freeform-limits:

Limitations
-----------

- **The modules keep their present roles.**  Only the glue code is general.
  ElastoDyn cannot be driven by a prescribed platform motion from another
  structural module, and a model that is not a turbine still carries a hub and
  a nacelle where the module has them.
- **No FAST.Farm.**  The free-form format is not supported in FAST.Farm.
- **Checks of the tables are partial.**

  - A connection that a module needs in order to initialize is required: the
    ``Hub``, ``Nacelle`` and ``BladeRoot(k)`` of an AeroDyn rotor, the ``Hub``
    of AeroDisk, the ``Platform`` of an ExtPtfm instance and the ``Soil`` of a
    SoilDyn instance.  The ``Root`` of a BeamDyn instance needs a connection
    or a reference position (``at``).
  - Any other port left without a connection is not reported, apart from the
    numbered ports of MoorDyn, RigidDyn and IceDyn.  That part of the model
    then receives no motion and returns no loads.

- **Reference position.**  BeamDyn, AeroDyn and SubDyn rows have an option for
  the reference position.  The reference point of ExtPtfm cannot be set in
  the module table.
- **Wind signals of the controllers.**  InflowWind has one hub point and one
  lidar.  With several rotors, every controller receives the same hub-height
  wind and lidar signals, as in multi-rotor models of the ``Standard``
  format.  The wind on the blades is not affected: AeroDyn samples the flow
  at each blade node.
- **VTK surface output of blades** (``VTK_type = 1``).  Blade surfaces are
  written for the rotors of the ElastoDyn instances only.  Their shapes are
  prepared from the blades of the first rotor and reused for every rotor, in
  both input formats.  The surfaces are correct when the k-th AeroDyn row is
  the rotor of the k-th ElastoDyn instance and these rotors all have the same
  blades.  Each blade is drawn from the module that models it, the BeamDyn
  instance on its blade root or ElastoDyn.  A BeamDyn instance that is not a
  blade, such as a mast, does not disturb the blades wherever its row stands
  in the module table, and neither does a sail listed after these rotors;
  neither has a surface of its own.  Otherwise, for example with a sail
  on the first AeroDyn row, the surfaces are wrong or the run can fail; use
  the mesh output (``VTK_type`` 2 or 3) for such a model.
- **Controller links to SubDyn and MoorDyn** (substructure structural control
  on SubDyn, cable control) are not covered by the regression tests.
- **Blade structural control with BeamDyn blades.**  ServoDyn's blade
  structural control returns point loads, and they are passed to BeamDyn
  through its line-load mesh, as in the ``Standard`` format.  These loads are
  not transferred accurately, least of all with Gaussian quadrature in
  BeamDyn.  This is an existing limitation of both formats.
- **openfast_io** reads and writes the ``Standard`` format only.

.. _glue-code-freeform-examples:

Examples
--------

Two cases of the regression tests are written in the free-form format.  Each
describes the model of an existing case and gives the same results:

- ``5MW_Land_BD_DLL_WTurb_FreeForm``: one rotor with ElastoDyn, three BeamDyn
  blades, AeroDyn and ServoDyn;
- ``5MW_Land_QuadRotor_DLL_WSt_OLAF_FreeForm``: four ElastoDyn instances on one
  SubDyn structure, four AeroDyn rotors and four controllers.

Every other OpenFAST regression case can serve as a reference through its
exported wiring table (:ref:`glue-code-freeform-wiring`).
