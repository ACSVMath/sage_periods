r"""
Main functions to compute annihilating D-finite operators for diagonals and periods.
"""

# Sage package imports
from sage.all import *
from sage.rings.finite_rings.finite_field_constructor import GF
from sage.rings.integer import Integer
from sage.rings.polynomial.ore_polynomial_ring import OrePolynomialRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.rational_field import QQ
from sage.symbolic.ring import SR
from sage.matrix.constructor import matrix
from sage.arith.misc import random_prime
from sage.misc.reset import reset

# Imports from our modules
# from .reconstruction import ReconstructionData, compute_reductions_dependency, recon_add_rat
# from .rham_koszul import RhamKoszulData, gauss_manin_helper
from .diagonal import minimize_diagonal_annihilator, diagonal_to_period, normalize_diagonal_arguments, first_coordinate_section
from .preparation import compute_homogenization, compute_prepared_fraction, minimize_denominator_degree, normalize_period_arguments, probe_reduction_order, _has_rational_coefficients
from .pipeline import compute_gauss_manin_connection, compute_reductions_dependency, _prepare_coefficient_data
from .reconstruction import (CRTLifter, operator_residues, operator_from_lift,
                             operator_residue_count, ratfun_residues,
                             ratfuns_from_lift, reconstruction_degree_hint)
from .errors import BadPrimeError, NeedMorePrimesError, ReductionOrderTooSmallError
from .profiling import ProfileData
from .certificates import PeriodCertificate, verify_certificate

# Check if ore_algebra is available, and import it if so
from . import _is_ore_algebra_installed
if _is_ore_algebra_installed:
    from ore_algebra import OreAlgebra
else:
    print("Warning: 'ore_algebra' is not installed. Operators will be output as dense univariate OrePolynomials in Q[t][Dt]. Some features may be disabled.")

from sage.misc.verbose import verbose, set_verbose


def compute_diagonal_annihilator(R, r = None, vari = None, Dt = None, t = None, reduction_order = None, minimize = False, certify = False, minimize_denom_deg = None, ncpus = 1, ensure_termination = False, one_sided = False):
    r"""
    Given a symbolic rational function `R(x_1,...,x_d)`, compute a D-finite equation annihilating the `r`-diagonal of `R`.

    By default, the `r`-diagonal is the two-sided series `S(t) = \sum_{n \in \ZZ} f_{nr} t^n`,
    where `f_i` are the coefficients of a convergent Laurent expansion of `R` on a torus.
    The operator works for every such expansion.
    When `R` is analytic at the origin and the Taylor expansion is used, `f_{nr} = 0` for `n < 0`, so `S(t)` is
    the usual power-series diagonal `\sum_{n \geq 0} f_{nr} t^n`. Set ``one_sided=True`` to
    annihilate only this nonnegative part for general Laurent expansions. This uses the
    Cauchy integrand `R(x)/(x_1 \cdots x_d (1 - t/x^r))` and may cost more than the default
    transformation, because it integrates over 1 extra variable.

    INPUT:

    * ``R`` -- A rational function with rational number coefficients, either an element of ``SymbolicRing`` or the Fraction Field of a Multivariate Polynomial Ring.
    * ``r`` -- (Optional) A vector of integers specifying the direction of the diagonal, taken as the all ones vector if not specified.
    * ``vari`` -- (Optional) A vector of all variables appearing in ``R``, used to fix the order of the variables for computation. Taken as ``R.variables()`` if not specified.
    * ``Dt`` -- (Optional) The name for the differential symbol in the output, taken as ``Dt`` by default.
    * ``t`` -- (Optional) The name for the variable in the output, taken as ``t`` by default.
    * ``reduction_order`` -- (Optional) The smallest order to start computing the modular Lairez reduction at. When ``None`` is passed in, a small order is selected
      which is likely to give the best combination of small operator size and small runtime.
    * ``minimize`` -- (Optional) If ``True``, attempt to return a lower-order
      operator using ``OreAlgebra``'s recurrence guessing capabilities.
      Any replacement is verified to annihilate the diagonal and
      right-divide the operator returned with ``minimize=False``; otherwise
      the original operator is returned. Without ``ore_algebra``, minimization
      is skipped with a warning.
    * ``certify`` -- If ``True``, return an operator and its verified partial certificate.
      With ``minimize=True``, the partial certificate proves the original operator;
      the minimization routine verifies the returned right divisor separately.
    * ``minimize_denom_deg`` -- (Optional) Torus change-of-variables preprocessing
      lowering the denominator degree (see :func:`~sage_periods.picard_fuchs.compute_period_annihilator`); can
      greatly speed up computation. ``None`` (default) and ``True`` both apply it
      over all torus variables, ``False`` disables it.
    * ``ncpus`` -- (Optional) Parameter specifying number of CPU cores to use for
      multiprocessing.
    * ``ensure_termination`` -- (Optional) Some speedups (e.g. rank specialization in Stage 2) lack termination guarantees,
      but failure is extremely unlikely. Setting to ``True`` forces execution to fall back to slower methods with guaranteed termination.
    * ``one_sided`` -- (Optional) If ``True``, annihilate
      `\sum_{n \geq 0} f_{nr}t^n` on each torus where ``R`` has a convergent
      Laurent expansion. The current ``minimize`` routine does not support
      this mode.

    OUTPUT:

    * ``L`` -- An element of the differential ``OreAlgebra`` in ``t`` and ``Dt``
      that annihilates the specified `r`-diagonal of ``R``; without ``ore_algebra``, an
      element of Sage's ``OrePolynomialRing`` over ``QQ[t]``. With
      ``minimize=True``, this may be a verified right divisor of the original
      operator.
    * If ``certify=True``, return ``(L, cert)`` instead. The verified
      :class:`~sage_periods.certificates.PeriodCertificate` ``cert`` proves the original operator; when
      ``minimize=True``, the returned right divisor is verified during minimization.

    EXAMPLES:

    Computing the main diagonal annihilator on a typical example.

    ::

        sage: var('t x y')
        sage: F = 1/(1-x-y-x*y**3)
        sage: compute_diagonal_annihilator(F)
        (t^6 + 2/3*t^5 + 5/9*t^4 + 4/9*t^3 - 1/9*t^2 - 2/81*t + 1/243)*Dt^2 + (4*t^5 + 10/3*t^4 + 8/9*t^2 - 4/27*t + 2/81)*Dt + 2*t^4 + 2*t^3 - 2/3*t^2 - 2/27*t - 8/81

    You can pass nonstandard directions with positive integer entries,

    ::

        sage: r = [2,3]
        sage: compute_diagonal_annihilator(F,r=r,vari=[x,y])
        (243*t^8 - 810*t^7 + 837*t^6 - 2412*t^5 - 1779*t^4 - 202*t^3 + 27*t^2)*Dt^3 + (2187*t^7 - 4617*t^6 + 972*t^5 - 594*t^4 - 5661*t^3 - 1557*t^2 + 54*t)*Dt^2 + (4374*t^6 - 3888*t^5 - 4374*t^4 + 3168*t^3 + 2010*t^2 - 1296*t + 6)*Dt + 1458*t^5 + 486*t^4 - 1296*t^3 - 1368*t^2 + 750*t - 30

    and also different names for ``t`` and ``Dt``.

    ::

        sage: var('z')
        sage: compute_diagonal_annihilator(F,r=r,vari=[x,y],t=z, Dt='Dz')
        (243*z^8 - 810*z^7 + 837*z^6 - 2412*z^5 - 1779*z^4 - 202*z^3 + 27*z^2)*Dz^3 + (2187*z^7 - 4617*z^6 + 972*z^5 - 594*z^4 - 5661*z^3 - 1557*z^2 + 54*z)*Dz^2 + (4374*z^6 - 3888*z^5 - 4374*z^4 + 3168*z^3 + 2010*z^2 - 1296*z + 6)*Dz + 1458*z^5 + 486*z^4 - 1296*z^3 - 1368*z^2 + 750*z - 30

    Certification returns the operator and a certificate. A reduction order
    can be selected explicitly, and denominator preprocessing can be disabled 
    -- it's enabled by default. All three of these flags are independent of
    one another.

    ::

        sage: from sage_periods import verify_certificate
        sage: var('a b c')
        sage: G = 1/(1-a-b-c)
        sage: L, cert = compute_diagonal_annihilator(G, reduction_order=2,
        ....:     minimize_denom_deg=False, certify=True)
        sage: verify_certificate(cert)
        True

    With ``ore_algebra``, minimization may return the original operator if it
    finds no improvement.

    ::

        sage: M = compute_diagonal_annihilator(G, reduction_order=2,  # optional - ore_algebra
        ....:     minimize_denom_deg=False, minimize=True)
        sage: M.order() <= L.order()  # optional - ore_algebra
        True

    On the annulus `1/2 < |xy| < 1`, the one-sided diagonal below is
    `1/(1-s)`, while its two-sided diagonal also contains `1/(1-2s)`.

    ::

        sage: x, y, s = var('x y s')
        sage: H = 1/(1-x*y) + 1/(1-2*x*y)
        sage: L, cert = compute_diagonal_annihilator(H, vari=[x, y], t=s,
        ....:     one_sided=True, certify=True, reduction_order=1)
        sage: verify_certificate(cert)
        True
        sage: P = PolynomialRing(QQ, 's'); K = P.fraction_field(); q = K.gen()
        sage: Y = 1/(1-q)
        sage: sum(K(P(c.list())) * Y.derivative(q, i) for i, c in enumerate(L.list()))
        0

    Without ``ore_algebra``, the operator is a Sage ``OrePolynomial``. The
    import warning appears once when starting a session without that package:

    ::

        sage: from sage_periods import compute_diagonal_annihilator
        Warning: 'ore_algebra' is not installed. Operators will be output as dense univariate OrePolynomials in Q[t][Dt]. Some features may be disabled.
        sage: var('t x y')
        sage: F = 1/(1-x-y-x*y**3)
        sage: L = compute_diagonal_annihilator(F)
        sage: L
        (t^6 + 2/3*t^5 + 5/9*t^4 + 4/9*t^3 - 1/9*t^2 - 2/81*t + 1/243)*Dt^2 + (4*t^5 + 10/3*t^4 + 8/9*t^2 - 4/27*t + 2/81)*Dt + 2*t^4 + 2*t^3 - 2/3*t^2 - 2/27*t - 8/81
        sage: L.parent()
        Ore Polynomial Ring in Dt over Univariate Polynomial Ring in t over Rational Field twisted by d/dt
        sage: M = compute_diagonal_annihilator(F, minimize=True)
        Warning: 'ore_algebra' is not installed; skipping diagonal minimization.
        sage: M.parent()
        Ore Polynomial Ring in Dt over Univariate Polynomial Ring in t over Rational Field twisted by d/dt

    .. WARNING::

        Sage's ``OrePolynomial`` does not reliably apply a differential
        operator when called on a polynomial, such as ``L(t^2 + 2*t - 3)``,
        among other limitations.
        
        Our package's method for minimization also requires ``OreAlgebra``, hence why we strongly recommend it.
    """

    if one_sided and minimize:
        raise ValueError("minimize=True is not supported for one-sided Laurent diagonals.")

    # Validate inputs and "normalize" arguments so R is symbolic, r and vari are defined
    # (with vari consisting of "standardized" symbolic variables that can be cleared at the end of compute_period_annihilator),
    # vari / r - entry order is optimized for minimal complexity in the resulting diagonal transformation,
    # and t and Dt are defined. Also check that coefficients are rational!
    R_normalized, r, vari_normalized, Dt, t = normalize_diagonal_arguments(R,r,vari,Dt,t)

    # The diagonal is (2 pi i)^(1-d) times the integral of the diagonal integrand G over a
    # torus |x_i| = eps_i (any convergent Laurent expansion is extracted over such a torus; the integral
    # picks up f_{nr} for all n in ZZ, i.e. the two-sided diagonal, which is the Taylor diagonal when R is analytic at 0),
    # so the torus contract of Lemma 9.1(i) suffices: walk over all torus variables by default.
    if minimize_denom_deg is None:
        minimize_denom_deg = True
    
    # !! vari and r may be reordered in order to make our diagonal transformation "nicer."
    # Also, if R was an element in a fraction field, we will have created symbolic variables
    

    # Corner case: If R is constant then it is its own diagonal. 
    if R_normalized.is_constant():
        u = SR.temp_var()
        period_input = R_normalized/u if R_normalized else u
        L = compute_period_annihilator(
            period_input, t, Dt, reduction_order=reduction_order, certify=certify,
            minimize_denom_deg=minimize_denom_deg, ncpus=ncpus,
            ensure_termination=ensure_termination)
        SR.cleanup_var(u)
        return L

    if one_sided:
        # Use the expansion from Section 3.2.2 of Melczer's "Introduction to Analytic Combinatorics"
        _vtmp = None
        if t in vari_normalized:
            _vtmp = SR.temp_var()
            R_normalized = R_normalized.subs({t: _vtmp})
            vari_normalized = [_vtmp if v == t else v for v in vari_normalized]
        xr = prod(v**ri for v, ri in zip(vari_normalized, r))
        G = R_normalized * prod(v**(ri-1) for v, ri in zip(vari_normalized, r)) / (xr-t)
        try:
            return compute_period_annihilator(
                G, t, Dt, reduction_order=reduction_order, certify=certify,
                minimize_denom_deg=minimize_denom_deg, ncpus=ncpus,
                ensure_termination=ensure_termination)
        finally:
            if _vtmp is not None:
                SR.cleanup_var(_vtmp)
        
    # Edge case: If R is univariate, then we can compute a first order operator for it.
    if len(vari_normalized) == 1:

        if certify: # In this case, in order to get certificate it's best to just pass to standard algorithm
            # if t is the variable in F, we must replace vari[0] with a fresh variable.
            _vtmp = None
            if vari_normalized[0] == t:
                _vtmp = SR.temp_var()
                G = _vtmp**(r[0]-1)*R.subs({vari_normalized[0]:_vtmp}) / (_vtmp**r[0]-t)
            else:
                G = vari_normalized[0]**(r[0]-1)*R / (vari_normalized[0]**r[0]-t)

            L, cert = compute_period_annihilator(
                G, t, Dt, reduction_order=reduction_order, certify=True,
                minimize_denom_deg=minimize_denom_deg, ncpus=ncpus,
                ensure_termination=ensure_termination)
            
            if _vtmp is not None:
                SR.cleanup_var(_vtmp)

        else: #Othewrwise, if no certificate is needed, can compute first-order operator directly using log derivative formula.

            actual_diag = (R_normalized.subs({vari_normalized[0]:t}) if r[0] == 1 else
                           first_coordinate_section(R_normalized, z1=vari_normalized[0], m=r[0], u=t, vari=vari_normalized))
            # Build OreAlgebra object for operator, if installed
            # First, recast A as the poly ring in t over F[x_0,...,x_n]
            _A_iso = PolynomialRing(QQ,t)
            _t_iso = _A_iso.gen()

            # Now build the correct structure with t as the variable and Dt acting on it
            # TODO: if ore_algebra installed, can use DFiniteFunctionRing and .ann() to do this instead.
            if _is_ore_algebra_installed:
                Alg = OreAlgebra(_A_iso, (Dt, lambda p: p,
                                            lambda p: p.derivative(_t_iso))) # This allows us more customization in the naming of our operator variable.
                Dt = Alg.gen()
            else:
                Alg = PolynomialRing(_A_iso, Dt,order='degrevlex')
                Alg = OrePolynomialRing(_A_iso, _A_iso.derivation(), Dt)
                Dt = Alg.gen()

            if actual_diag == 0:
                L = Alg.one()
            else:
                _FF_iso = _A_iso.fraction_field()
                G_over_H = _FF_iso(actual_diag.derivative())/_FF_iso(actual_diag) # Do exact arithmetic over QQ(t) instead of symbolics to avoid >1s loading time on first call due to lazy loading of sage's maxima interface.
                G = G_over_H.numerator()
                H = G_over_H.denominator()
                L = Alg(H)*Dt - Alg(G)

        # Minimization
        if minimize:
            Rvars = vari_normalized
            Ring_min = PolynomialRing(QQ,Rvars).fraction_field()
            P = Ring_min(R_normalized).numerator()
            Q = Ring_min(R_normalized).denominator()
            minimized = minimize_diagonal_annihilator(L,P,Q,r,L.parent().base_ring().gen(),ncpus=ncpus)
            return (minimized, cert) if certify else minimized
        else:
            return (L, cert) if certify else L



    # Compute diagonal transformation.
    G = diagonal_to_period(R_normalized,r,vari_normalized,t)

    # Compute period operator and/or certificates
    L = compute_period_annihilator(
        G, t, Dt, reduction_order=reduction_order, certify=certify,
        minimize_denom_deg=minimize_denom_deg, ncpus=ncpus,
        ensure_termination=ensure_termination)
    if certify:
        L, cert = L

    # Clear symbolic variables that we created in normalize_diagonal_arguments.
    for v in vari_normalized:
        reset(str(v))

    # Minimize the diagonal operator using recurrence guessing,
    # plus rigourous verification of the minimization.
    if minimize:
        Rvars = vari_normalized
        Ring_min = PolynomialRing(QQ,Rvars).fraction_field()
        P = Ring_min(R_normalized).numerator()
        Q = Ring_min(R_normalized).denominator()
        minimized = minimize_diagonal_annihilator(L,P,Q,r,L.parent().base_ring().gen(),ncpus=ncpus)
        return (minimized, cert) if certify else minimized
    else:
        return (L, cert) if certify else L

    
def compute_period_annihilator(R, t, Dt,reduction_order = None, certify = False, minimize_denom_deg = None, ncpus = 1, ensure_termination=False):
    r"""
    Given a symbolic rational function `R(t,x_1,...,x_n)`, compute a D-finite equation
    annihilating the period integrals (i.e., residues) of `R` with respect to `x_1,...,x_n`.

    INPUT:

    * ``R`` -- A rational function in `\mathbb{Q}(t)(x_1,...,x_n)`, either an element of ``SymbolicRing`` or the Fraction Field over a Multivariate Polynomial Ring in variables including `t`.
    * ``t`` -- A variable (either symbolic or a generator) appearing in ``R`` which names the output.
    * ``Dt`` -- A string used to name the operator for differentiation with respect to ``t``.
    * ``reduction_order`` -- (Optional) The smallest order to start computing the modular Lairez reduction at. When ``None`` is passed in, a small order is selected
      which is likely to give the best combination of small operator size and small runtime.
    * ``certify`` -- If ``True``, return an operator and its verified partial certificate.
    * ``minimize_denom_deg`` -- (Optional) Torus (monomial) change of variables lowering the 
      denominator degree before the reduction pipeline. ``None`` (default): walk
      only over the variables `x_i` dividing the denominator of ``R``; then the
      output still annihilates the periods of ``R`` over all cycles (does nothing
      when no `x_i` divides the denominator). ``True``: walk over all
      `x_i`; the output is then only guaranteed to annihilate periods over
      cycles in the torus `(\mathbb{C}^*)^n` (e.g. residues, diagonals,
      constant terms). ``False``: disabled.
    * ``ncpus`` -- (Optional) Parameter specifying number of CPU cores to use for
      multiprocessing.
    * ``ensure_termination`` -- (Optional) Some speedups (e.g. rank specialization in Stage 2) lack termination guarantees,
      but failure is extremely unlikely. Setting to ``True`` forces execution to fall back to slower methods with guaranteed termination.

    OUTPUT:

    * ``L`` -- An element of the differential ``OreAlgebra`` in ``t`` and ``Dt``
      that annihilates the specified periods of ``R``; without
      ``ore_algebra``, an element of Sage's ``OrePolynomialRing`` over ``QQ[t]``.
    * If ``certify=True``, return ``(L, cert)`` instead, where ``cert`` is a
      verified :class:`~sage_periods.certificates.PeriodCertificate` for ``L``.


    EXAMPLES:

    Computing a period annihilator for a typical example.

    ::

            sage: var('t x y')
            sage: F = (1+y*x+t)/(1-x*t+x/y)
            sage: compute_period_annihilator(F,t,'Dt')
            (t^4 + t^3 + 3*t)*Dt + t^3 + 2*t^2 + 12

    The result may change significantly depending on which variable is treated as the paramater.

    ::

            sage: compute_period_annihilator(F,x,'Dx')
            x*Dx + 1

    Another example, taken from [Lairez16]_.

    ::

            sage: # Apery example 
            sage: var('w z t')
            sage: F = 1/(1-(1-x*y)*z-t*x*y*z*(1-x)*(1-y)*(1-z))
            sage: compute_period_annihilator(F,t,'Dt')
            (t^8 - 257551/5980*t^7 + 434946/1495*t^6 + 374641/598*t^5 - 528511/1495*t^4 + 58941/5980*t^3)*Dt^4 + (170/13*t^7 - 2993981/5980*t^6 + 5837574/1495*t^5 + 8354793/2990*t^4 - 3626052/1495*t^3 + 54575/1196*t^2)*Dt^3 + (565/13*t^6 - 8477641/5980*t^5 + 68078253/5980*t^4 - 4844873/5980*t^3 - 20736217/5980*t^2 + 6549/230*t)*Dt^2 + (475/13*t^5 - 2841061/2990*t^4 + 10195067/1495*t^3 - 92604/23*t^2 - 15836/23*t - 2183/598)*Dt + 53/13*t^4 - 223701/2990*t^3 + 864791/2990*t^2 - 815887/2990*t + 10915/598

    Certification returns the operator and a certificate. A reduction order
    can be selected explicitly, and denominator preprocessing can be disabled 
    -- it's enabled by default. All three of these flags are independent of
    one another.

    ::

            sage: from sage_periods import verify_certificate
            sage: G = 1/(1-t*x*y)
            sage: L, cert = compute_period_annihilator(G, t, 'Dt',
            ....:     reduction_order=1, minimize_denom_deg=False, certify=True)
            sage: verify_certificate(cert)
            True

    A parameter-only rational function is its own zero-dimensional period.

    ::

            sage: s = SR.var('s')
            sage: compute_period_annihilator(s, s, 'Ds')
            s*Ds - 1
            sage: L, cert = compute_period_annihilator(s, s, 'Ds',
            ....:     reduction_order=1, certify=True)
            sage: verify_certificate(cert)
            True
            sage: compute_period_annihilator(SR(0), s, 'Ds')
            1

    Without ``ore_algebra``, the operator is a Sage ``OrePolynomial``. The
    import warning appears once when starting a session without that package:

    ::

        sage: from sage_periods import compute_period_annihilator
        Warning: 'ore_algebra' is not installed. Operators will be output as dense univariate OrePolynomials in Q[t][Dt]. Some features may be disabled.
        sage: var('t x y')
        sage: F = 1/(1-x-y-x*y**3)
        sage: L = compute_period_annihilator(F,x,'Dx')
        sage: L
        (x^5 - 7/3*x^4 + 5/3*x^3 - 5/27*x^2 - 4/81*x)*Dx^2 + (4*x^4 - 20/3*x^3 + 10/3*x^2 - 20/27*x - 2/81)*Dx + 2*x^3 - 2*x^2 + 2/3*x - 2/27
        sage: L.parent()
        Ore Polynomial Ring in Dx over Univariate Polynomial Ring in x over Rational Field twisted by d/dx

    .. WARNING::

        Sage's ``OrePolynomial`` does not reliably apply a differential
        operator when called on a polynomial, such as ``L(x^2 + 2*x - 3)``,
        among other limitations.
        
        Our package's method for minimization also requires ``OreAlgebra``, hence why we strongly recommend it.




    .. NOTE::

        In the case where `R` and `t` are elements of a ``FractionField``, this function will create ``SymbolicRing`` variables corresponding to
        the variables of `R` and `t`. But these symbolic variables may be shadowed by their fraction field counterparts.

    """

    verbose(f"Computing operator annihilating residue of {R}", level=1)
    
    '''
        TODO:
        * Add criteria for automatically enabling heuristics for variable order etc., based on the complexity of R.
        * Build fraction field with t in coefficient field *early.* That way we can use it later on and reap the speedups.
        * Collect all algebraic irrational coefficients found in R and build a finite algebraic extension over QQ, 
        then use this to make K.
    '''

    # If we've passed in a non-SR R, verify assumptions on it, then put into SR.
    t_name = str(t)
    if R.parent() != SR:
        assert t in R.parent().gens(), "t must be a generator of the parent ring of R."
        R = SR(R)
    else:
        if R.parent() == SR:
            assert t.parent() == SR, "If R is symbolic, then t must be a symbolic ring element as well."
    vari = [v for v in R.variables() if v != t]
    
    # Check that coefficients of R are rational.
    assert _has_rational_coefficients(R), "The coefficients of ``R`` must be in ``QQ``. Algebraic coefficients to be added in a future release."

    # Edge case: if R is "parameter-only", i.e. period at a point, it should return itself.
    # (Non-certified branch below)
    if not vari and certify:
        u = SR.temp_var()
        try:
            return compute_period_annihilator(
                R/u if R else u, t, Dt, reduction_order=reduction_order,
                certify=True, minimize_denom_deg=minimize_denom_deg,
                ncpus=ncpus, ensure_termination=ensure_termination)
        finally:
            SR.cleanup_var(u)

    # Define base field and set up variables
    F = QQ  # TODO: Add Possiblity of working over algebraically defined coefficients.
    K = PolynomialRing(F,t_name).fraction_field()
    t = K.gen()

    # Build OreAlgebra object over F[t] (if possible)
    _A_iso = PolynomialRing(F,t)
    _t_iso = _A_iso.gen()

    # Now build the correct structure with t as the variable and Dt acting on it
    if _is_ore_algebra_installed:
        Alg = OreAlgebra(_A_iso, (Dt, lambda p: p,
                                    lambda p: p.derivative(_t_iso))) # This allows us more customization in the naming of our operator variable.
        Dt = Alg.gen()
    else:
        Alg = PolynomialRing(_A_iso, Dt,order='degrevlex')
        Alg = OrePolynomialRing(_A_iso, _A_iso.derivation(), Dt)
        Dt = Alg.gen()

    if not vari:
        R = K(R)
        if not R:
            return Alg.one()
        Rprime = R.derivative(t)
        denom = lcm(R.denominator(), Rprime.denominator())
        return Alg(_A_iso(denom*R))*Dt - Alg(_A_iso(denom*Rprime))

    # Introduce homogenizing variable
    extra_var = SR.temp_var()
    A = PolynomialRing(K,vari+[extra_var],len(vari)+1, order="degrevlex")
    B = A.fraction_field()

    # Cast R into B
    R = B(R)

    # Torus (monomial) change of variables lowering the denominator degree
    if minimize_denom_deg is not False and not R.is_zero():
        xgens = list(B.gens())[:-1]  # exclude the homogenization variable
        if minimize_denom_deg is None:
            # Auto: walk only over the x_i dividing the reduced denominator.
            den_exps = R.denominator().exponents()
            xgens = [x for k, x in enumerate(xgens) if all(e[k] > 0 for e in den_exps)]
        if xgens:
            R = minimize_denominator_degree(R, xgens)
    
    # Prepare our rational function
    Fhom = compute_homogenization(R)
    a,f,q = compute_prepared_fraction(Fhom)
    verbose(f"The prepared fraction has the form (a,f,q) = {(a,f,q)}",level=1)

    verbose("Starting to compute Picard-Fuchs operator using evaluation-interpolation.",level=1)

    # Choose the reduction order.  If the user passed r=1, start there.
    # If none passed, probe r = 1 and r = 2 modulo one prime
    # and start at whichever produces the operator of smaller order, 
    # if both execution times are under 30 seconds.
    # Else, pick whichever one is faster.
    coefficient_data = _prepare_coefficient_data(a, f)
    seed = {}
    degree_hint = None
    profile = ProfileData()
    if reduction_order is None:
        verbose("Choosing the reduction order by probing modulo one prime.",level=1)
        # NOTE: This function modifies profile in place
        r, seed, degree_hint = probe_reduction_order(a, f,ensure_termination, profile=profile, coefficient_data=coefficient_data) # Future: add , "ncpus=ncpus", passed in from caller.
        verbose(f"Auto-probe selected reduction order r = {r}.",level=1)
    else:
        r = Integer(reduction_order)
        assert r >= 1, "reduction_order must be a positive integer."

    # Run a modular algorithm to compute L mod p. If no relations are found, r will be increased.
    # If the denominator of R defines a smooth variety, the algorithm is guaranteed to terminate with r=1. In general the algorithm
    # will terminate, but the smallest value of r guaranteed to make it stop is still an open problem.
    deq = None
    while not deq:
        verbose("    r: " + str(r),level=1)
        try:
            ### Run the modular algorithm, with fixed r ###
            # Incremental CRT accumulator for the modular operators, keyed by operator shape
            # (so degenerate primes sit in minority classes instead of being discarded).
            # Start from the probe's operator (if any): it was computed at this same r,
            # so is valid.
            lifter = CRTLifter()
            Lp_coeffs_dict = set() if certify else set(seed) # When certifying, we can't include a seed because it throws off later computations.
            # Certify mode keeps the seed's operator shape only, to vet the probe's profile.
            seed_shapes = {}
            for sp, sc in seed.items():
                try:
                    sshape, sints = operator_residues(sc)
                except BadPrimeError:
                    continue
                if certify:
                    seed_shapes[sp] = sshape
                else:
                    lifter.fold(sp, sints, sshape)
            # Store primes p which can't be used in CRT lifting
            bad_primes = [] 
            primectr = 0

            # Buckets for reconstructed operators (modulo many primes)
            L_recon_candidate = None
            candidate_shape, candidate_primes = None, frozenset()
            '''
                Notes on picking primes:
                - Should be less than 2^31, so that we can store field elements as single int64 objects
                - Should be less than 2^29, because of this error:
                ``NotImplementedError: Division of multivariate polynomials over prime fields with characteristic > 2^29 is not implemented.``
                (since we divide by RK.w_prime)

                - According to [Lairez16]_, we should pick a prime much larger than e*n*N to give a high probability of not yielding a degenerate specialization.
                - Here we take a lower bound that's a couple of orders of magnitude lower than our upper bound.
            '''
            p = random_prime(2**26 - 1, proof=True, lbound=2**23) # There are over 3 million primes in this interval
            while True:
                # Find a prime that's not in our list yet
                while p in Lp_coeffs_dict or p in bad_primes:
                    p = random_prime(2**26-1, proof=True, lbound=2**23)

                verbose("p: "+str(p),level=1)
                primectr +=1
        
                verbose(f"Computing differential operator modulo prime number {primectr} ({p}).",level=1)
        
                #######################################################################################
                # STAGE 1: Compute M, rho_0(t) and B(t) through evaluation and rational interpolation. 
                # This is the only stage where it might be necessary to increase r.
                #######################################################################################
                try:
                    # NOTE: This function modifies profile in place
                    stage1 = compute_gauss_manin_connection(
                        a, f, r, p, profile=profile, degree_hint=degree_hint,
                        coefficient_data=coefficient_data, certify=certify)
                    if certify:
                        rho0, M, B, cofactors = stage1
                    else:
                        rho0, M, B = stage1
                except BadPrimeError:
                    bad_primes.append(p)
                    continue
                except ReductionOrderTooSmallError as e:
                    # Increase r (we're inside a try already)
                    raise e
                
                if degree_hint is None:
                    if certify:
                        flat = [c for cofactor in cofactors for c in cofactor.values()]
                        certmat = matrix(rho0.base_ring(), len(flat), 1, flat)
                        degree_hint = reconstruction_degree_hint(rho0, B, certmat)
                    else:
                        degree_hint = reconstruction_degree_hint(rho0, B)

                # If we get a trivial basis, then we're done.
                if not M:
                    Lp_coeffs_denoms_cleared = [PolynomialRing(GF(p), str(t)).one()]
                else:
                    ###############################################################################################
                    # STAGE 2: Use matrix formula for rho[i] to compute a dependency among the rho[i].
                    # Note that compute_reductions_dependency returns ALL coeffs up to m, with cleared denominators.
                    # (in particular this means rho[m] won't usually have 1 as its leading coeff, so our operator isn't monic.)
                    ###############################################################################################
                    verbose("Computing linear relation... ",level=1)
                    try:
                        Lp_coeffs_denoms_cleared = compute_reductions_dependency(rho0,B,ensure_termination=ensure_termination)
                    except BadPrimeError:
                        bad_primes.append(p)
                        continue
                    
                Lp_coeffs_dict.add(p)
                
                # At this point, we have a list of coeffs for our forms rho[i], evaluated in F_p(t), constituting an operator L_p over F_p(t)
                ###############################################################################################################
                # STAGE 3:  Fold L_p into the incremental CRT accumulator, then try to lift the majority class to QQ(t).
                # Assumes we cleared denominators at end of Stage 2 so that L_p has polynomial coefficients.
                ###############################################################################################################
                verbose(f"Found an equation of order {len(Lp_coeffs_denoms_cleared)-1} and degree {max([p.numerator().degree() for p in Lp_coeffs_denoms_cleared])}.",level=1)
                try:
                    shape, ints = operator_residues(Lp_coeffs_denoms_cleared)
                except BadPrimeError:
                    bad_primes.append(p)
                    continue
                if certify:
                    # If certificates present, also fold certificate data into CRT lift.
                    basis_sig = tuple(tuple(m.exponents(False)[0]) for m in M)
                    supports = tuple(tuple(sorted(d)) for d in cofactors)
                    cert_entries = list(rho0.list()) + list(B.list()) + [
                        d[e] for d, support in zip(cofactors, supports) for e in support]
                    cert_shape, cert_ints = ratfun_residues(cert_entries)
                    lifter.fold(p, ints + cert_ints,
                                (shape, basis_sig, supports, cert_shape))
                else:
                    lifter.fold(p, ints, shape)
                try:
                    # Try to lift operator and see if the result is valid, both versions (cert and not)
                    majority_shape, values, majority_primes = lifter.lift_majority()
                    if certify:
                        op_shape, basis_sig, supports, cert_shape = majority_shape
                        noperator = operator_residue_count(op_shape)
                        L_coeffs = operator_from_lift(t, op_shape, values[:noperator])
                        lifted_cert_entries = ratfuns_from_lift(
                            t, cert_shape, values[noperator:])
                        lift_result = (tuple(L_coeffs), tuple(lifted_cert_entries),
                                       basis_sig, supports)
                    else:
                        L_coeffs = operator_from_lift(t, majority_shape, values)
                        lift_result = L_coeffs
                except NeedMorePrimesError:
                    L_coeffs = None

                # If the prime that produced our profile is not in the majority shape class
                # (or was never folded), the profile may be degenerate too: reset it,
                # so that it is re-recorded at the next prime.
                # In certify mode the probe's prime is never folded, so compare its
                # operator shape with the majority's instead of resetting unconditionally.
                profile_ok = profile.prof_prime in lifter.majority_primes() or (
                    profile.prof_prime in seed_shapes and lifter.classes
                    and seed_shapes[profile.prof_prime] == lifter._majority()[0][0])
                if profile.prof_prime is not None and not profile_ok:
                    verbose(f"Profile prime {profile.prof_prime} is not in the majority class; resetting profile.",level=1)
                    profile.reset()

                if L_coeffs is None:
                    # Not enough primes in the majority class to rationally reconstruct. Add more.
                    verbose("Rational reconstruction failed to lift one or more of our coefficients. Need more primes.",level=1)
                    continue

                stable = (L_recon_candidate is not None and L_recon_candidate == lift_result
                          and majority_shape == candidate_shape
                          and candidate_primes < majority_primes)
                if certify:
                    # If we're certifying, don't need "stability" in our lift; just take
                    # ...the first L that lifts successfully. 
                    cert_operator, cert = _assemble_certificate(a, f, Alg, Dt, lift_result)
                    if verify_certificate(cert):
                        deq = (cert_operator, cert)
                        break
                    if stable:
                        raise RuntimeError("Reconstructed partial certificate failed exact verification.")
                    verbose("Lifted certificate does not verify yet. Need more primes.", level=1)
                elif stable:
                    # We take this as the reconstructed operator having stabilized
                    # Break and return the operator
                    break
                L_recon_candidate = lift_result
                candidate_shape, candidate_primes = majority_shape, majority_primes

            if not certify:
                # Build operator then return it.
                deq = _operator_from_coefficients(Alg, Dt, L_coeffs)
        except ReductionOrderTooSmallError as e:
            r += 1
            # Reset profile and seeded operator because they belong to the previous r.
            profile.reset()
            seed = {}
            degree_hint = None
            continue

    # _first_run = False
    # free symbolic variables, return
    SR.cleanup_var(extra_var)
    return deq


def _operator_from_coefficients(Alg, Dt, L_coeffs):
    r"""Operator c_{m-1} Dt^{m-1} - sum_{k<m-1} c_k Dt^k from the Stage-2 relation."""
    m = len(L_coeffs)
    return Alg(L_coeffs[m-1]*Dt**(m-1) - sum([L_coeffs[k]*(Dt**k) for k in range(m-1)]))


def _assemble_certificate(a, f, Alg, Dt, lift_result):
    r"""Build the operator and its :class:`~sage_periods.certificates.PeriodCertificate` from a certified Stage-3 lift."""
    L_coeffs, lifted_cert_entries, basis_sig, supports = lift_result
    # Build operator
    deq = _operator_from_coefficients(Alg, Dt, L_coeffs)
    nbasis = len(basis_sig)
    Kt = a.parent().base_ring()
    # Build rho0 and B over QQ
    rho0_Q = list(lifted_cert_entries[:nbasis])
    B_Q = matrix(Kt, nbasis, nbasis,
                 list(lifted_cert_entries[nbasis:nbasis + nbasis**2]))
    # Build beta0 and gammas
    flat = lifted_cert_entries[nbasis + nbasis**2:]
    reconstructed = []
    offset = 0
    for support in supports:
        reconstructed.append({e: flat[offset + i] for i, e in enumerate(support)})
        offset += len(support)
    cert = PeriodCertificate(
        a=a, f=f, basis_exponents=basis_sig, rho0=rho0_Q,
        B=B_Q, beta0=reconstructed[0], gammas=reconstructed[1:],
        operator_coefficients=list(deq.list()))
    return deq, cert
