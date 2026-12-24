.. _FF:Output:

Output Files
============

FAST.Farm produces five types of output files: an echo file, a summary
file, visualization output files, a time-series results file, and
OpenFAST-related files. The following sections detail the purpose and
contents of these files.

Echo File
---------

If **Echo** = TRUE in the FAST.Farm primary input file, the contents of
the file will be echoed to a file with the naming convention
<*RootName.ech*, where <*RootName*> is as defined in
:numref:`FF:AmbWindVTK`. The echo file is helpful for
debugging the primary input file. The contents of an echo file will be
truncated if FAST.Farm encounters an error while parsing the primary
input file. The error usually corresponds to the line after the last
successfully echoed line.

.. _FF:Output:Sum:

Summary File
------------

If **SumPrint** = TRUE in the FAST.Farm primary input file, FAST.Farm
will generate a summary file with the naming convention of
<*RootName.sum*>. This file summarizes key information about the wind
farm model, including the ambient wind model; the low-resolution domain
and the high-resolution domain of each turbine (origin, number of grid
points, spacing, and size); the low-resolution grid chunks and
high-resolution search volumes used to find which grid points each wake
affects; the wind turbine locations and OpenFAST primary input files;
wake dynamics finite-difference grid and parameters; time steps of the
various model components; and the name units and order of the outputs
that have been selected. For AMReX precursor data (**Mod_AmbWind** = 4),
it also lists the start directory index, the number of low- and
high-resolution time steps with their first and last directory indices,
and a line stating that partial reading of the low-resolution domain is on
(it is always on for **Mod_AmbWind** = 4; see :numref:`FF:AmbWindAMReX`).

.. _FF:Output:Vis:

Visualization Output Files
--------------------------

If **WrDisWind** = TRUE in the FAST.Farm primary input file, FAST.Farm
will generate full 3D low- and high-resolution disturbed wind data
output files, i.e., the ambient wind and wake interactions across the
wind farm for visualization. The VTK data format and spatial resolutions
(number of grid points, origin, and spacing) of these output files
matches those of the corresponding low- and high-resolution ambient wind
data used by the FAST.Farm simulation. The VTK files are written to a
directory named *vtk_ff* where the FAST.Farm primary file is stored. The
naming conventions of these output files are
*<RootName>.Low.Dis.<n*\ :sub:`low`\ *>.vtk* and
*<RootName>.HighT<n*\ :sub:`t`\ *>.Dis.<n*\ :sub:`high`\ *>.vtk* for
the low- and high-resolution disturbed wind data files, respectively,
where *<n*\ :sub:`t`\ *>*, *<n*\ :sub:`low`\ *>*, and
*<n*\ :sub:`high` are as defined in
:numref:`FF:AmbWindVTK`, but with leading zeros. At the end of the
simulation, FAST.Farm also writes the ParaView series files
*<RootName>.Low.Dis.vtk.series* and, for each turbine,
*<RootName>.HighT<n*\ :sub:`t`\ *>.Dis.vtk.series*, which list these
files with their times so that ParaView loads each set as one time series.

- Likewise, if **NOutDisWindXY**, **NOutDisWindYZ**, or
  **NOutDisWindXZ** are set to be greater than zero in the FAST.Farm
  primary input file, FAST.Farm will generate low-resolution disturbed
  wind data (including wakes) output files that are 2D slices of the
  full low-resolution domain. The 2D slices are parallel to the *X-Y*,
  *Y-Z*, and/or *X-Z* planes of the global inertial-frame coordinate
  system, respectively. The VTK files are written to a directory named
  *vtk_ff* where the FAST.Farm primary file is stored. The naming
  conventions of these output files are
  *<RootName>.Low.DisXY<n*\ :sub:`Out`\ *>.<n*\ :sub:`low`\ *>.vtk*,
  *<RootName>.Low.DisYZ<n*\ :sub:`Out`\ *>.<n*\ :sub:`low`\ *>.vtk*,
  and
- *<RootName>.Low.DisXZ<n*\ :sub:`Out`\ *>.<n*\ :sub:`low`\ *>.vtk*
  for the *X-Y*, *Y-Z*, and *X-Z* slices, respectively, where
  *<n*\ :sub:`Out`\ *>* is as defined in
  :numref:`FF:AmbWindVTK`, but with leading zeros.

The time step (inverse of the frame rate) of all disturbed wind data
files is set by input parameter **WrDisDT** in the FAST.Farm primary
input file. Note that the full high-resolution disturbed wind data
output files are not output at a frame rate of :math:`1/`\ **DT_High**,
but are only output every **WrDisDT** seconds.

With AMReX precursor data (**Mod_AmbWind** = 4), FAST.Farm reads only the
parts of the low-resolution domain that the wakes need (see
:numref:`FF:AmbWindAMReX`). Low-resolution disturbed wind values in parts that
were not read are written as NaN.

In these simulations (**Mod_AmbWind** = 4), all of the disturbed wind files
described above (the low- and high-resolution volumes and the 2D slices) are
written as legacy VTK *binary* files, and their names end in *.bin.vtk*
instead of *.vtk* (for example,
*<RootName>.Low.DisXY<n*\ :sub:`Out`\ *>.<n*\ :sub:`low`\ *>.bin.vtk*). ParaView
and other VTK-based readers cannot read NaN from a legacy VTK text file, but
read it correctly from a binary one. The grid and the data layout are the same
as in the text files; the values are stored as 32-bit floats with full single
precision. The ParaView series files keep their names and list
the *.bin.vtk* files. FAST.Farm cannot read these binary files back in as
ambient wind. For all other values of **Mod_AmbWind**, the files are text
files named as described above.

With AMReX precursor data (**Mod_AmbWind** = 4), whenever any visualization
output is requested (**WrDisWind** = TRUE, **NOutDisWindXY**,
**NOutDisWindYZ**, or **NOutDisWindXZ** greater than zero, or
**OutAllPlanes** = TRUE), FAST.Farm also writes
*<RootName>.Low.AMReXBoxes.<n*\ :sub:`low`\ *>.vtk* to the *vtk_ff* directory
every **WrDisDT** seconds. At the end of the simulation, it writes the
ParaView series file *<RootName>.Low.AMReXBoxes.vtk.series*, which lists
these files. Each file is a wireframe that outlines, at the cell faces, the AMReX boxes of
the low-resolution plotfile that were read for that step. The cell data
*BoxIndex* on the outline of each box is the index of the box in
*Level_0/Cell_H* of the plotfile (counting from zero); the *FabOnDisk* lines of
*Cell_H*, in the same order, name the *Level_0/Cell_D_** file that holds each
box. On steps where the full domain is read, all
boxes are shown. Parts of the low-resolution domain outside the outlined boxes
are the NaN values described above.

For any ambient wind source, whenever any of the same visualization outputs
is requested, FAST.Farm also writes
*<RootName>.Low.kdtreeChunks.<n*\ :sub:`low`\ *>.vtk* to the *vtk_ff* directory
every **WrDisDT** seconds. At the end of the simulation, it writes the
ParaView series file *<RootName>.Low.kdtreeChunks.vtk.series*, which lists
these files. FAST.Farm divides the low-resolution domain into
chunks in X and Y, each spanning the full height, and computes the wake effects
only in the chunks that a wake plane can reach at that step. Each file is a
wireframe that outlines, at the cell faces, the chunks in use for that step.
The cell data *ChunkIndex* is the chunk number (counting from one), and
*ChunkIX* and *ChunkIY* are the chunk's position in X and Y (counting from one).
At steps with no chunk in use, the file contains no points. With AMReX
precursor data, the low-resolution data read always includes the chunks in use.

Each visualization output file follows the same VTK format used for the
ambient wind data files for the high-fidelity precursor simulations. See
:numref:`FF:AmbWindIfW` for details on the file format.

Visualizing the ambient wind and wake interactions can be useful for
interpreting results and debugging problems. However, FAST.Farm will
generate many files per output option when **WrDisWind** = TRUE and/or
when **NOutDisWindXY**, **NOutDisWindYZ**, and/or **NOutDisWindXZ** are
set greater than zero. This file generation will slow down FAST.Farm and
take up a lot of disk space, especially when generating full low- and
high-resolution disturbed wind data files. Therefore, disabling
visualization is recommended when running many FAST.Farm simulations.


.. _FF:Output:Planes:

Wake dynamics Plane Files
-------------------------

Setting the option **OutAllPlanes** to true in the main FAST.Farm input file
will result in two sets of wake-plane files to be written, both in VTK format:
one by the Wake Dynamics module and one by the ambient wind and array effects
module.
This option requires intensive writing to disk and will drastically slow down the simulation.

The ambient wind and array effects module writes its files to the ``wakes``
subfolder of ``vtk_ff`` every **WrDisDT** seconds. For each turbine, these are
a wireframe file per output step that outlines all of its wake planes
(*<RootName>.T<n*\ :sub:`t`\ *>.WakePlanesWireFrame.<n*\ :sub:`low`\ *>.vtk*)
and a file per wake plane and output step with the wake velocity deficit on
the plane. ParaView series files that list each set are written at the end of
the simulation.

The Wake Dynamics module writes its files to the folder `vtk_ff_planes` at the root
of the simulation directory. The rest of this section describes these files.
A VTK file is written for each plane, time step and turbine. 
The number of planes written will increase with each **DT_Low** time step, until 
the wake reaches the end of the buffer region set by **NumDFull** and
**NumDBuff** (see :numref:`FF:Input:WD`), where the planes are removed.
The coordinates of the planes are in the meandering frame of reference (not global coordinates)
and using Cartesian coordinates.
The following field are always written: 
x,y,z components of the wake deficit velocity (in the meandering frame),
ambient, shear, and  total eddy viscosity. 
When **Mod_Wake=1`** (polar wake), the fields are converted from polar to Cartesian.
Additional velocity gradients are provided in the VTK file when **Mod_Wake/=1`**.



.. _FF:Output:Time:

Time-Series Results File
------------------------

The FAST.Farm time-series results are written to an ASCII text-based
file with the naming convention <*RootName.out*. The results are in
table format, where each column is a data channel with the first column
always being the simulation time; each row corresponds to a simulation
output time step. The data channels are specified in the **OutList**
section of the *OUTPUT* section of the FAST.Farm primary input file. The
column format of the FAST.Farm-generated file is specified using the
**OutFmt** parameter of the FAST.Farm primary input file.

OpenFAST Output Files
---------------------

In addition to the FAST.Farm-generated output files, the OpenFAST model
of each wind turbine may also generate output files. The various output
files that OpenFAST may generate (at both the driver/glue code and
module levels, as specified within the OpenFAST input files) are
described in the OpenFAST documentation and include summary (*.sum*)
files, time-series results (ASCI *.out* or binary *.outb*) files,
visualization (*.vtk*) files, etc. FAST.Farm simulations will generate
these same files, but with the path/rootname changed to *<RootName
of WT_FASTInFile>.T<n*\ :sub:`t`\ *>*.
