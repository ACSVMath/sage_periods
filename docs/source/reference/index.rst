Reference Manual
================

Public APIs
-----------

.. toctree::
   :maxdepth: 2

   picard_fuchs
   certificates
   preparation

Supporting APIs
---------------

.. toctree::
   :maxdepth: 2

   diagonal
   pipeline
   profiling
   rham_koszul
   reconstruction
   poly_lin_alg
   errors

.. note::

   This package accesses Sage's Singular interface for doing batch reductions modulo a Groebner basis, used in the differential form reductions of :class:`~sage_periods/rham_koszul/RhamKoszulData` and :func:`~sage_periods/rham_koszul/elementary_reduction_step`. 
   
   Importing ``sage_periods`` changes Singular's  ``notWarnSB`` from ``False`` to ``True``. This may suppress warnings from Singular relating to generating sets and standard bases for ideals and modules.
   