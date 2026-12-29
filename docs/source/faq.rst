.. _faq:

Frequently Asked Questions
==========================

.. _faq_32bit_controller:

Can I use a 32-bit controller DLL with OpenFAST?
------------------------------------------------

Not directly. A 64-bit program cannot load a 32-bit shared library, so a
64-bit OpenFAST cannot load a 32-bit Bladed-style controller DLL
(``DLL_FileName`` in the :ref:`ServoDyn input file <SrvD-Input>`).

OpenFAST no longer provides 32-bit Windows executables. They were built with
the Intel ``ifort`` compiler, which Intel has discontinued. Its replacement,
``ifx``, cannot compile 32-bit programs. All executables on the GitHub
`Releases <https://github.com/openfast/openfast/releases/latest>`_ page are
64-bit.

If you can recompile the controller, build it as a 64-bit DLL. Otherwise, there
are two options:

1. **DISCON-Wrapper** (recommended). `DISCON-Wrapper
   <https://github.com/mayankchetan/discon-wrapper>`_ lets a 64-bit OpenFAST
   use a 32-bit controller DLL without recompiling either one. It has two
   parts:

   - ``discon-server``, a 32-bit program that loads the controller DLL and
     waits for connections, and
   - ``discon-client``, a 64-bit DLL that OpenFAST loads in place of the
     controller (set ``DLL_FileName`` to the client DLL and ``DLL_ProcName``
     to ``DISCON``).

   During the simulation, the client sends the controller inputs to the server
   over a local network (WebSocket) connection and returns the controller's
   outputs to OpenFAST, so OpenFAST behaves as if it had loaded the controller
   directly. Environment variables tell the client the server address and the
   controller DLL and procedure to call. See the DISCON-Wrapper README for the
   setup steps. The tool is in an early stage of development; please report
   problems on its GitHub repository.

2. **Build a 32-bit OpenFAST yourself.** This needs an older Intel Fortran
   compiler suite that still includes 32-bit ``ifort``. The Visual Studio
   projects in ``vs-build`` (see :ref:`install_vs_windows`) now have only 64-bit
   configurations, so a 32-bit platform would have to be added to them. 32-bit
   builds are no longer tested or supported.
