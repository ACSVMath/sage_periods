sage-periods: A SageMath Package to Compute Rational Diagonals and Periods
===========================================================================

This package computes annihilating linear differential equations for diagonals of rational functions and period integrals of rational functions with a single parameter [MS26]_.

Our methods are based on the MAGMA `package <https://github.com/lairez/periods>`_ of Pierre Lairez implementing the algorithm described in [Lairez16]_. This package integrates well with the `sage-acsv <https://github.com/ACSVMath/sage_acsv>`_ and `ore-algebra <https://github.com/mkauers/ore_algebra/>`_ packages.

Most users will need only the functions:

- :func:`compute_diagonal_annihilator <sage_periods.picard_fuchs.compute_diagonal_annihilator>` - Takes a symbolic rational function :math:`F(x_1,\dots,x_d)` and a *direction vector* :math:`\mathbf{r}\in\mathbb{N}^d`. By default it computes a linear differential operator annihilating the two-sided :math:`\mathbf{r}`-*diagonal* :math:`S(t) = \sum_{n \in \mathbb{Z}}f_{n\mathbf{r}}t^n` of any convergent Laurent expansion of :math:`F`. For the Taylor expansion of a function analytic at the origin, this is the usual power-series diagonal. Pass ``one_sided=True`` to annihilate :math:`\sum_{n\geq0}f_{n\mathbf{r}}t^n` instead, if you're working with a different Laurent expansion. By default the *main diagonal* :math:`\mathbf{r}=\mathbf{1}` is chosen.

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

Import :func:`compute_diagonal_annihilator<sage_periods.picard_fuchs.compute_diagonal_annihilator>` and run

.. code-block:: ipycon

   sage: from sage_periods import compute_diagonal_annihilator
   sage: x, y = var('x y')
   sage: F = 1/(1-x-y)
   sage: compute_diagonal_annihilator(F)
   (t - 1/4)*Dt + 1/2

to show that the main diagonal

.. math::

   \Delta F(t) = \sum_{n \geq 0}\binom{2n}{n}t^n = (1-4t)^{-1/2}

of :math:`1/(1-x-y)` satisfies :math:`(t-1/4)(\Delta F)'(t) + (1/2)(\Delta F)(t) = 0`.

To certify that a computed operator is correct (at the expense of a longer computation time), use the ``certify`` flag.

.. code-block:: ipycon

   sage: from sage_periods import compute_diagonal_annihilator
   sage: x, y = var('x y')
   sage: F = 1/(1-x-y)
   sage: L, cert = compute_diagonal_annihilator(F,certify=True)
   sage: print(L)
   (t - 1/4)*Dt + 1/2

The function returning successfully means that the operator :math:`L` has been certified to annihilate :math:`\Delta F`.

You can also attempt to obtain an annihilating operator of lower order via recurrence guessing.

.. code-block:: ipycon

   sage: from sage_periods import compute_diagonal_annihilator
   sage: x, y, z, s = var('x y z s')
   sage: F = ((1 + x)*(1 + y)*(1 + z)) / (1 - s*((1 + x*y)*(1 + z^2)*(x + y)+ (1 + x^2)*(1 + y^2)*z))
   sage: L = compute_diagonal_annihilator(F,minimize=False)
   sage: print(f"Order: {L.order()}, Degree: {L.degree()}")
   Order: 8, Degree: 22
   sage: Lmin = compute_diagonal_annihilator(F,minimize=True)
   Minimization: order 8 reduced to certified order 4.
   sage: print(f"Order: {Lmin.order()}, Degree: {Lmin.degree()}")
   Order: 4, Degree: 7

.. note:: Minimization only works for diagonals of *Taylor* series expansions, not general Laurent expansions. In particular, we need ``R`` to have nonzero denominator at the origin.

When ``certify=True`` and ``minimize=True`` are used together, the returned
certificate records the operator before minimization. Use
:func:`get_certified_operator <sage_periods.certificates.get_certified_operator>`
to rebuild that operator in the returned operator's parent, and
:func:`verify_certificate <sage_periods.certificates.verify_certificate>` to
replay its certificate. The minimized operator is checked separately for the
selected Taylor expansion.

.. code-block:: ipycon

   sage: from sage_periods import compute_diagonal_annihilator, get_certified_operator, verify_certificate
   sage: x, y = var('x y')
   sage: Lmin, cert = compute_diagonal_annihilator(1/(1-x-y), 
   ....:     minimize=True, certify=True)
   sage: Lcert = get_certified_operator(Lmin, cert)
   sage: verify_certificate(cert)
   True

For plain periods, on larger inputs it often quite helpful in reducing computation to minimize denominator degree via a toric change-of-variables.
This denominator reduction is applied automatically for diagonals.

.. code-block:: ipycon

   sage: from sage_periods import compute_period_annihilator
   sage: w, x, y, z, t = var('w x y z t')
   sage: p = 1/w^2/x/y/z + 1/w/x^2/y/z + z + x + y + w  
   sage: L = compute_period_annihilator(1/((1-t*p)*w*x*y*z),t,"Dt",minimize_denom_deg=False)
   sage: print(f"Order: {L.order()}, Degree: {L.degree()}")  
   Order: 21, Degree: 50
   sage: Lmin = compute_period_annihilator(1/((1-t*p)*w*x*y*z),t,"Dt",minimize_denom_deg=True)
   sage: print(f"Order: {Lmin.order()}, Degree: {Lmin.degree()}")
   Order: 4, Degree: 9

For a Laurent expansion on an annulus, the one-sided diagonal can differ from the default two-sided diagonal. Set ``one_sided=True`` to use the Cauchy integrand :math:`F(\mathbf{x})/\big(x_1\cdots x_d(1-t/\mathbf{x}^{\mathbf{r}})\big)`, whose picard-fuchs operator annihilates :math:`\sum_{n\geq0}f_{n\mathbf{r}}t^n`.

.. code-block:: ipycon

   sage: from sage_periods import compute_diagonal_annihilator
   sage: x, y, s = var('x y s')
   sage: F = 1/(1-x*y) + 1/(1-2*x*y)
   sage: # On 1/2 < |x*y| < 1, the one-sided diagonal is 1/(1-s).
   sage: L = compute_diagonal_annihilator(F, vari=[x,y], t=s, one_sided=True)


.. note:: This keeps one more integration variable, so the default transformation is usually faster. For a Taylor expansion at the origin, the two diagonals agree.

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
