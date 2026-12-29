.. _glue-code:

Glue Code
=========

The OpenFAST *glue code* is the layer of software that initializes each physics
module, manages the flow of data between them, orchestrates the time-stepping
loop, and—optionally—linearizes the assembled system.  This section documents
the glue code from a user perspective: the coupling approach, the solver and
linearization inputs, and how they affect a simulation.  The implementation,
for module and glue-code developers, is described in :ref:`dev-glue-code`.

.. toctree::
   :maxdepth: 2

   overview
   solver
   mirror_rotor
   mirror_rotor_implementation
   linearization
