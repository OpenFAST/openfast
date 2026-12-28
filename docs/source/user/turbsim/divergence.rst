.. _TurbSim_divergence:

Full-field divergence correction
================================

To enable correction, insert a labeled ``DivFree`` record immediately
after ``ScaleIEC``. Keep the existing blank line and turbine/model heading
below the new records. Files without ``DivFree`` retain the original behavior.

Synthetic wind fields can have nonzero divergence, which can introduce spurious pressure fluctuations in incompressible flow simulations. This PR lets users reduce divergence directly in TurbSim and compare the original and corrected fields from the same turbulent realization.

Enabling the divergence-free correction ensures that the TurbSim flow field output satisfies incompressible mass continuity. This is more physically correct than when not enabled, but can change features of the wind field (spectra, spatial coherence) from what the user may expect. Enabling the divergence-free correction is especially useful when TurbSim output is used as a precursor for CFD simulations with turbulent inflow because not enabling it can often result in turbulence that quickly dissipates in the CFD.


=============  ========================  ============================
``DivFree``    Solver                    Component limits
=============  ========================  ============================
0              Off (default)             None
1              Consistent FFT            None
2              Consistent FFT            ``DivFreeMax``
3              Consistent matrix         None
4              Consistent matrix         ``DivFreeMax``
=============  ========================  ============================

For example, ``1 DivFree`` alone selects the unconstrained FFT solver
with default settings. The following example uses the constrained matrix
solver.

.. code-block:: text

   4                DivFree
   True             WrDivFreeOrig
   0.35 0.35 0.35   DivFreeMax
   25               DivFreeMaxIter
   1.0E-6           DivFreeTol

Each record after ``DivFree`` is optional. Include each label at most once.

* ``WrDivFreeOrig`` defaults to ``True``. Save the original field and the
  corrected field from the same realization. Set it to ``False`` to save
  just the corrected field and reduce disk use.
* ``DivFreeMax`` bounds the cumulative change from the original field at
  every point and time in modes 2 and 4. Specify three nonnegative values
  in u, v, w order, each defaulting to 0.35 m/s. A zero fixes that component.
* ``DivFreeMaxIter`` is an integer from 1 to 30, default 25. Each update
  solves one Poisson equation, corrects the velocities and applies any
  limits. All four modes stop after at most 30 updates.
* ``DivFreeTol`` sets the target mean absolute divergence in inverse seconds.
  The default is ``1.0E-6``. Values down to ``1.0E-12`` are accepted.
  Use ``0`` to disable early stopping and run exactly ``DivFreeMaxIter`` updates.

Convergence and output
----------------------

For an input named ``MyWind.inp`` with TurbSim binary output enabled,
the full-field filenames depend on the correction and output settings.

.. list-table::
   :header-rows: 1

   * - DivFree
     - WrDivFreeOrig
     - Files
   * - 0 or omitted
     - Either
     - ``MyWind.bts`` (original)
   * - 1 to 4
     - True or omitted
     - ``MyWind_Original.bts`` and ``MyWind_Corrected.bts``
   * - 1 to 4
     - False
     - ``MyWind.bts`` (corrected)

The same naming applies to Bladed files and their tower data, HAWC
files and formatted full fields. Only enabled formats are written.
Keep the matching ``.sum`` with each ``.wnd`` for InflowWind. The main
run summary remains ``MyWind.sum``. Separate hub-height and coherent
event files are written once. Saving both fields roughly doubles the
disk space for full-field files.

When correction is enabled, ``MyWind.sum`` compares the original and
corrected regular grids, even if ``WrDivFreeOrig`` is false. Changes are
corrected minus original. Turbulence intensity (TI) changes are given
in percentage points. The earlier simulation statistics describe the
uncorrected simulation and can include a separately simulated hub point.

With ``WrDivFreeOrig`` true, each field also has its own report,
``MyWind_Original.sum`` or ``MyWind_Corrected.sum``. Both include the
run settings, wind profile, measured hub statistics, Reynolds stresses,
kinetic energy peaks, grid standard deviations and the minimum, mean,
median and maximum of absolute divergence in inverse seconds. The
corrected report also gives the stopping reason.
The normalizing parameters for Bladed files are encoding scales and
may be identical even when the measured TIs differ.

The field reports and comparison use the corrected time interval before
encoding. They interpolate the inertial velocities at the hub from the
regular grid, then use the hub flow angles to recover wind-aligned
components. Standard deviations and stresses use the population mean
of each series. TI uses the absolute mean longitudinal speed for
wind-aligned components and the absolute mean X speed for inertial
components. Grid standard deviations use inertial components.

For timing comparisons, use elapsed wall time. CPU seconds can include
time spent simultaneously by multiple threads.

TurbSim tests the mean of the absolute divergence over all regular grid
points and time samples before the first update and after each update.
The main summary retains the mean in the ``DivFreeStep`` records.
A separate table shows all four statistics at update zero and after
each update. The median uses the pooled absolute values across space
and time. For an even number of values it averages the two central
values. Only the mean determines whether the tolerance is reached.

The summary also records the update count and stopping reason. If the
iteration limit is reached above the target, TurbSim reports this and
writes the last field. Tight component bounds can prevent convergence.
Use double precision for small tolerances.

The target applies **before output encoding**. Quantization in BTS and
Bladed files can raise the residual when velocities are read back.
Use the same signed spacing and derivative stencil when checking a saved field.
Interpolation and wrapping the last time sample to the first can also
change the result.

Enable at least one full-field output. Each axis needs at least five
samples. TurbSim corrects the regular grid after IEC scaling, addition
of the mean and rotation to inertial coordinates. It uses the output
interval, or the full analysis when HAWC output is requested. Separate
hub-height files, coherent events and off-grid points remain unchanged.
A user-specified or tower point on the grid participates in correction.
Turbulence intensity, spectra, coherence and Reynolds stresses can change.

Discrete projection
-------------------

TurbSim evaluates divergence on the output grid before and after every
update using fourth-order centered differences. InflowWind samples at
``t + (x0 - x)/UHub``, so at a fixed simulation time, later file samples
lie upstream. Both solvers use ``dx = -UHub * TimeStep`` for the divergence
and velocity correction. Use this same negative step for post-processing.
The time step in the file remains positive and the sample order is unchanged.

The lateral axis is periodic. On the outer two planes at each end of the
streamwise and vertical axes, TurbSim omits only the derivative normal to
that boundary. Both methods use a relaxation factor of 0.9 and apply any
component limits before rechecking divergence.

Mirrored FFT (modes 1 and 2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In this mode, TurbSim is set to reflect the **divergence** in x and z. A line of samples
:math:`(a,b,c)` extends to :math:`(a,b,c,c,b,a)`. This puts the symmetry
planes half a grid spacing outside the first and last samples, giving an
even potential and an odd normal gradient across each plane. This does
not force the wind velocity to vanish at a boundary. The y direction
is assumed to be suitably periodic for FFT.

The solver uses the same fourth-order symbol for the Poisson operator
and gradient on the :math:`2N_x \times N_y \times 2N_z` box,

.. math::

   \widetilde{k}_d =
   \frac{8\sin(\theta_d)-\sin(2\theta_d)}{6h_d}, \qquad
   \theta_d=2\pi j_d/M_d, \qquad
   \widehat{p} = -\frac{\widehat{\mathrm{div}}}{\sum_d \widetilde{k}_d^2},
   \qquad \widehat{g}_d = \mathrm{i}\widetilde{k}_d \widehat{p} .

Here :math:`M_d` is the extended length along each axis. Frequencies
with zero denominator have zero correction. The implementation mirrors
one line at a time and stores the independent real amplitudes of each
reflected line. The NWTC FFT routines use single precision.

TurbSim crops the gradient to the original grid and subtracts
:math:`0.9\,\mathbf{g}` from the velocity. The reported residual uses the
physical edge stencil described above, which differs from differentiating
the correction on the reflected box. Even an unconstrained run can reach
the iteration limit above tolerance. Check the stopping reason and final
residual in the summary.

Matrix (modes 3 and 4)
~~~~~~~~~~~~~~~~~~~~~~

The matrix solver uses the physical divergence matrix :math:`D` and
its transpose, including the omitted normal rows, with no reflection.

.. math::

   (D D^\mathsf{T})\phi = D\mathbf{v}, \qquad
   \mathbf{v} \leftarrow \mathbf{v} - 0.9 D^\mathsf{T}\phi .

It diagonalizes the lateral and vertical operators and solves a symmetric
banded system along the streamwise axis. Different edge treatments can
give different corrected fields even when both solvers reach tolerance.

Automated test
--------------

With ``BUILD_TESTING=ON``, the regression data submodule initialized and
Python and NumPy available, build ``turbsim`` and run the focused test.

.. code-block:: console

   ctest --test-dir build/reg_tests -R "^turbsim_divergence$" --output-on-failure

The test generates its own small wind fields in a temporary directory.

References
----------

The implementation builds on the Helmholtz–Hodge approach described in
the following work.

* N. S. Dangi, J. Sodja and W. Yu (2025).
  `Divergence-Free Correction for Synthetic Wind Fields
  <https://doi.org/10.1002/we.70062>`_. *Wind Energy*.
* N. S. Dangi (2026).
  `Swift Wind field synthesis: Characterisation and modelling for
  aeroservoelastic simulations of large wind turbines
  <https://doi.org/10.4233/uuid:9c0ff8ee-d445-4398-9884-51df51b0b425>`_.
  PhD dissertation, Delft University of Technology.
