sage-periods: A SageMath Package to Compute Rational Diagonals and Periods
===========================================================================

This package computes annihilating linear differential equations for diagonals of rational functions and period integrals of rational functions with a single parameter [MS26]_.

Our methods are based on the MAGMA `package <https://github.com/lairez/periods>`_ of Pierre Lairez implementing the algorithm described in [Lairez16]_. This package integrates well with the `sage-acsv <https://github.com/ACSVMath/sage_acsv>`_ and `ore-algebra <https://github.com/mkauers/ore_algebra/>`_ packages.

Most users will need only the functions:

- :func:`compute_diagonal_annihilator <sage_periods.picard_fuchs.compute_diagonal_annihilator>` - Takes a symbolic rational function :math:`F(x_1,\dots,x_d)` and a *direction vector* :math:`\mathbf{r}\in\mathbb{N}^d` and computes an operator representing a linear ODE with polynomial coefficients annihilating the :math:`\mathbf{r}`-*diagonal* :math:`S(t) = \sum_{n \geq 0}f_{n\mathbf{r}}t^n` defined by the coefficients :math:`f_{\mathbf{i}}` of *any* convergent Laurent expansion of :math:`F`. By default the *main diagonal* :math:`\mathbf{r}=\mathbf{1}` is chosen.

- :func:`compute_period_annihilator <sage_periods.picard_fuchs.compute_period_annihilator>` - Takes a symbolic rational function :math:`R(x_1,\dots,x_d,t)` and computes an operator representing a linear ODE with polynomial coefficients annihilating all *period integrals* :math:`P(t) = \int_\Gamma R(\mathbf{x},t) d\mathbf{x}` for suitable closed chains of integration :math:`\Gamma`.

All public facing functions and classes in are documented in our :doc:`reference manual <reference/index>`.

Quickstart
----------

To install the package from the source code, clone the `GitHub repository <https://github.com/ACSVMath/sage_periods>`_ and run the command

.. code-block:: sh

   sage -pip install .

from the root directory (the directory containing the ``pyproject.toml`` file).
Alternatively, to install the latest version of the main branch directly from
the GitHub repository, run

.. code-block:: sh

   sage -pip install git+https://github.com/ACSVMath/sage_periods.git

Examples
--------

After importing :func:`compute_diagonal_annihilator<sage_periods.picard_fuchs.compute_diagonal_annihilator>` as above, one can run

.. code-block:: ipycon

   sage: var('x y')
   sage: F = 1/(1-x-y)
   sage: compute_diagonal_annihilator(F)
   (t - 1/4)*Dt + 1/2

to show that the main diagonal

.. math::

   S(t) = \sum_{n \geq 0}\binom{2n}{n}t^n = (1-4t)^{-1/2}

of :math:`1/(1-x-y)` satisfies :math:`(t-1/4)S'(t) + (1/2)S(t) = 0`.

Further examples can be found in the documentation for each function.

Bibliography
------------

.. [Lairez16] Pierre Lairez,
   `Computing Periods of Rational Integrals <https://doi.org/10.1090/mcom/3054>`__,
   *Mathematics of Computation* **85** (2016), no. 300, 1719–1752.

.. [MS26] Stephen Melczer and John Hunn Smith,
   `SagePeriods: A SageMath Package for Fast Diagonals of Rational Functions <https://github.com/ACSVMath/sage_periods/blob/main/papers/MelczerSmith26.pdf>`__,
   extended abstract for the International Congress on Mathematical Software (ICMS 2026), 2026. (to be updated after publication)

.. toctree::
   :hidden:

   reference/index
