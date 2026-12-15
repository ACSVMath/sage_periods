r"""Utilities for working with diagonals."""

# sage core imports
from sage.rings.number_field.number_field import CyclotomicField
from sage.rings.integer import Integer
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.rings.rational_field import QQ
from sage.symbolic.ring import SR
from sage.rings.integer_ring import ZZ
from sage.arith.functions import lcm
from sage.misc.misc_c import prod

# package imports
from .preparation import _has_rational_coefficients

# OreAlgebra imports
# Check if ore_algebra is available, and import it if so
from . import _is_ore_algebra_installed
if _is_ore_algebra_installed:
    from ore_algebra import OreAlgebra as _OreAlgebra
    from ore_algebra import guess as _guess
from sage.misc.verbose import verbose


def normalize_diagonal_arguments(R, r = None, vari = None, Dt = None, t = None):
    r"""
    Runs input validation of arguments passed into :func:`~sage_periods.picard_fuchs.compute_diagonal_annihilator`,
    then makes sure that all of ``R,r,vari,Dt,t`` are defined and of the correct 
    format to be processed by :func:`~sage_periods.diagonal.diagonal_to_period`.

    INPUT:

    * ``R`` -- A symbolic or polynomial rational function.
    * ``r`` -- (Optional) List of positive integers giving the diagonal direction;
      defaults to all ones.
    * ``vari`` -- (Optional) Variables in the order corresponding to ``r``.
    * ``Dt`` -- (Optional) Derivative symbol; requires ``t`` when supplied.
    * ``t`` -- (Optional) Series variable; defaults to a symbolic ``t``.

    OUTPUT:

    * ``(R, r, vari, Dt, t)`` with symbolic ``R`` and ``vari``, and the smallest
      entry of ``r`` first, with the same permutation applied to ``vari``.
      Constants have empty ``r`` and ``vari``.

    EXAMPLES:

    ::

        sage: from sage_periods.diagonal import normalize_diagonal_arguments
        sage: x, y = var('x y')
        sage: R, r, vari, Dt, t = normalize_diagonal_arguments(1/(1-x-y), [2, 1], [x, y])
        sage: (r, vari, Dt, t)
        ([1, 2], [y, x], 'Dt', t)
    """

    # Basics checks and argument processing
    # assert Dt != 'D', "Please pick a different operator symbol; D is reserved."
    assert Dt == None or isinstance(Dt,str), "Derivative symbol Dt must be None or a string."
    assert not(Dt != None and t == None), "If you pass Dt, then you must pass t as well."
    if t != None and Dt == None:
        Dt = f"D{t}"

    R_parent = R.parent() if hasattr(R, 'parent') else None # Covers if someone passes in an int, float, etc.
    R_symbolic = SR(R)
    Rvariables_symbolic = R_symbolic.variables()
    # Preserve the parent generator order for polynomial and fraction-field inputs.
    if R_parent != SR:
        Rvariables_poly = [v for v in R_parent.gens() if SR(v) in Rvariables_symbolic] if Rvariables_symbolic else []

    # Check that coefficients of R are rational (TODO: Add algebraic coefficients.)
    # if R_parent is not None:
    #     # assert R.is_rational_expression(), "R must be a symbolic rational function or fraction field element."
    #     Rnum = R.numerator()
    #     Rdenom = R.denominator()
    #     Rnumcoeffs = Rnum.coefficients()
    #     Rdenomcoeffs = Rdenom.coefficients()
    # else: # R must be a constant
    #     Rnumcoeffs = [R]
    #     Rdenomcoeffs = [1]
    # assert (all(_is_rational_number(c) for c in Rnumcoeffs) and
    #     all(_is_rational_number(c) for c in Rdenomcoeffs)), "The coefficients of ``R`` must be in ``QQ``. Algebraic coefficients to be added in a later release."
    assert _has_rational_coefficients(R), "The coefficients of ``R`` must be in ``QQ``. Algebraic coefficients to be added in a later release."

    # Default behavior if the user does not pass t nor Dt
    if t == None and Dt == None:
        t = SR.var('t') # This gets cleaned up somewhere, but I don't know where !!
        Dt = 'Dt'
    t = SR(t)

    # get dimension from number of input variables, NOT r!
    if R_parent == SR:
        d = len(Rvariables_symbolic)
    else:
        d = len(Rvariables_poly)
    
    # Corner case: R is a constant. (Note that a constant has the same diagonal in every positive direction.)
    if not d:
        if r is not None and not all(isinstance(ri, (int, Integer)) and ri > 0 for ri in r):
            raise ValueError("Direction vector r must contain positive integers.")
        if r is not None and vari is not None and len(r) != len(vari):
            raise ValueError("r must have the same length as vari.")
        return R_symbolic, [], [], Dt, t
    
    # Handle passing of r / not.
    if r != None:
        assert len(r) == d, "Length of direction vector must be the same as number of variables appearing in R."
        if vari == None:
            if R_parent == SR:
                print(f"WARNING: You specified a direction vector but not a list of variables. The ordering {Rvariables_symbolic} will be used")
            else:
                print(f"WARNING: You specified a direction vector but not a list of variables. The ordering {Rvariables_poly} will be used")
        else:
            assert len(r) == len(vari), "r must have the same length as vari"
        assert all(isinstance(x,int) or isinstance(x,Integer) for x in r), "Direction vector r must be a list of positive integers, or None."
        assert (0 not in r) and (Integer(0) not in r), "Direction vector r must be a list of positive integers, or None."
        assert all( ri > 0 or ri > Integer(0) for ri in r), "Direction vector r must be a list of positive integers, or None."
    else:
        r = [1]*d

    # Handling passing of vari
    if vari != None:
        if R_parent == SR:
            assert all(x.parent() == SR for x in vari), "Since R is symbolic, vari must contain all symbolic variables."
            assert set(vari) == set(Rvariables_symbolic) and len(vari)==d, "The set of variables contained in vari must exactly equal the set of variables contained in R."
        else:
            assert all(x in R_parent.gens() for x in vari), "Since R is a fraction field element, vari must contain only elements of R's parent."
            assert set(vari) == set(Rvariables_poly) and len(vari) == d, "set(vari) must exactly equal the set of variables contained in R."
    else:
        if R_parent == SR:
            vari = Rvariables_symbolic
        else:
            vari = [ SR(v) for v in Rvariables_poly]

    R = R_symbolic
    vari = [SR(v) for v in vari]

    # Permute r, vari, vari_normalized so that smallest r-entry lies in front, saving computation in first_coordinate_section.
    _min_idx = r.index(min(r))
    _indices_permuted = [_min_idx] + [i for i in range(d) if i != _min_idx]
    r = [r[i] for i in _indices_permuted]
    vari = [vari[i] for i in _indices_permuted]

    return R, r, vari, Dt, t

def diagonal_to_period(R, r, vari , t):
    r"""Convert normalized diagonal arguments to a period integrand,
    via the standard transformation.

    INPUT:

    * ``R`` -- Symbolic rational function.
    * ``r`` -- Positive integer direction, with its smallest entry first.
    * ``vari`` -- Variables ordered to match ``r``.
    * ``t`` -- Series variable.

    OUTPUT:

    * A symbolic rational period integrand.

    EXAMPLES:

    ::

        sage: from sage_periods.diagonal import diagonal_to_period
        sage: x, y, t = var('x y t')
        sage: diagonal_to_period(1/(1-x-y), [1, 1], [x, y], t)
        -1/((y + t/y - 1)*y)
    """
    # Takes symbolic R and direction-variable order pair (r,vari) and converts this to the period integrand of the corresponding diagonal in t,
    # ...applying a RoU filter, if necessary.

    # !! Assumes R, r, vari, t are normalized and that the smallest entry of r lies in front.
    d = len(r)

    if r[0] > 1:
        # Build root of unity filter / first-coordinate section of F over cyclotomic field over $\zeta$,
        # where $\zeta$ is a primitive r1-th root of unity.
        m = r[0]
        Rsec = first_coordinate_section(R, vari[0], m, u=vari[0], vari=vari)
        chvar = [vari[0] / prod(vari[i]**(m * r[i]) for i in range(1, d))] \
                + [vari[i]**m for i in range(1, d)]
        G = Rsec.subs({vari[i]: chvar[i] for i in range(d)}) / prod(vari[1:])
    else:
        # r[0] = 1 means we can use the usual change of variables formula for G, and sub into F directly.
        chvar = [vari[0]/prod(vari[i]**(r[i]) for i in range(1,d))] + [vari[i] for i in range(1,d)]
        G = R.subs({vari[i]: chvar[i] for i in range(d)})/prod(vari[1:]) 
            
    # Change the first variable of G to t. If t is provided and is in F, but is not the first variable, then we swap t and vari[0].
    if t in vari and t != vari[0]:
        G = G.subs({ vari[0] : t, t:vari[0]})
    else:
        G = G.subs({ vari[0] : t})

    return G


# TODO: Further improvement directions:
# - Make pull-request for implementing recursive doubling on the _to_list() method, to allow multiprocessing.
# - OR, write a method which does this yourself! :)
# - *** Implement the singularity-based degree-bounding methods found in "MINIMIZATION OF DIFFERENTIAL EQUATIONS
# ...AND ALGEBRAIC VALUES OF E-FUNCTIONS" by Bostan-Rivoal-Salvy 2022; then L.order()-1 and this degree 
# (dependent on order) as arguments for order and degree in _guess().
# - Convert to Cython + statically type?
def minimize_diagonal_annihilator(L, P, Q, r, t,ncpus=1):
    r"""
    Try to replace the annihilating operator ``L`` of the ``r``-diagonal of
    `P/Q` by a proper right factor, following Section 8.1 of [Lairez16]_:
    generate series terms of the diagonal (first using naive Taylor series expansion, 
    then generating terms from the diagonal recurrence induced by the operator),
    guess a smaller operator ``M`` with ``ore_algebra``, and certify it.

    The certification means thus: when this function returns an operator of 
    complexity strictly less than ``L``, that operator is a proper right factor
    of L which also annihilates the diagonal.

    If ``ore_algebra`` is unavailable, warn and return ``L`` unchanged.

    .. WARNING::
    
        The returned operator, even if it is smaller, may or may not be minimal!
        All that is guaranteed is that it is a right factor of the input operator
        annihilating the diagonal.

    This is an internal function for sage_periods, and is not meant to be
    called by the user.

    INPUT:

    * ``L`` -- An annihilating differential operator for the diagonal.
    * ``P``, ``Q`` -- Numerator and denominator polynomials over `\mathbb Q`.
    * ``r`` -- Positive integer diagonal direction.
    * ``t`` -- Series variable (currently unused).
    * ``ncpus`` -- (Optional) Number of workers passed to ``ore_algebra.guess``.

    OUTPUT:

    * A certified lower-order right factor when found; otherwise ``L``.

    EXAMPLES:

    ::

        sage: from sage_periods.diagonal import minimize_diagonal_annihilator
        sage: from sage_periods import _is_ore_algebra_installed
        sage: if _is_ore_algebra_installed:  # optional - ore_algebra
        ....:     from ore_algebra import OreAlgebra
        ....:     A = OreAlgebra(PolynomialRing(QQ, 't'), 'Dt')
        ....:     X = PolynomialRing(QQ, ['x', 'y'])
        ....:     minimize_diagonal_annihilator(A.gen(), X.one(), X.one(), [1, 1], 't') == A.gen()
        True
    """

    if not _is_ore_algebra_installed:
        print("Warning: 'ore_algebra' is not installed; skipping diagonal minimization.")
        return L

    Alg = L.parent()
    Dt = Alg.gen()
    if L.order() <= 1:
        return L

    Rt = Alg.base_ring()

    try:
        # The number of seed terms must get the recurrence for the diagonal
        # coefficients past its singular indices.
        rec = L.to_S(_OreAlgebra(PolynomialRing(QQ, 'n'), 'Sn'))
        lc_roots = rec.leading_coefficient().roots(ZZ, multiplicities=False) 
        max_root = max([rt for rt in lc_roots if rt >= 0], default=-1)
        n0 = rec.order() + max_root + 1 # Recurrence holds past this value.
        if n0 > 200:                        # TODO: Add accounting of wall-clock time? Or a heuristic calculation based on number of cores detected on current machine?
            verbose("Skipping minimization: too many seed terms required.",level=1)
            print("Skipping minimization: too many seed terms required.")
            return L

        Ldeg = max((c.degree() for c in list(L.list())), default=0)
        # Gather heuristic number of terms needed for guessing.
        # VERY questionable. Is there a better way to do this?
        # TODO:
        # - Investigate SOTA literature bounds order and degree (BRS 21, ...others?)
        # - Also investigate ``solver``, ``method`` and pass in ``ncpus`` parameter from caller.
        # - Parallel methods for minimization: Bostan, Rivoal, Salvy 23,  Kauers-Koutschan 22
        n_terms = max(120, 3 * (L.order() + 2) * (Ldeg + 4)) 
        n_terms = min(n_terms, 600)
        n_terms = max(n_terms, n0 + 50)

        seeds = diagonal_series_terms(P, Q, r, n0)
        data = rec.to_list(seeds, n_terms)
        if data is None or any(c is None for c in data):
            # TODO: Add timeout flag here, since we could need a small number of seed
            # ...terms, while n_terms could be huge.
            verbose("Skipping minimization: could not unroll the recurrence.",level=1)
            print("Skipping minimization: could not unroll the recurrence.")
            return L

        M = _guess(data, Alg,ncpus=ncpus,method="linalg")
    except (ValueError, ArithmeticError, ZeroDivisionError) as e:
        verbose(f"Skipping minimization: {e}",level=1)
        print(f"Skipping minimization: {e}")
        return L

    if M.order() >= L.order():
        print("Guessed recurrence order exceeds L's order; keeping L.")
        return L

    # Certification step (relative to L).
    quo, rem = L.quo_rem(M)
    if rem != 0:                # TODO: Instead of blanket reject, can compute G = gcrd(L,M) and certify it!
        verbose("Guessed operator does not right-divide L; keeping L.", level=1)
        print("Guessed operator does not right-divide L; keeping L.")
        return L

    # L = quo * M only over QQ(t): quo generally has rational coefficients, and
    # ore_algebra's indicial_polynomial requires polynomial ones. Left-multiplying
    # by a nonzero c(t) only scales the indicial polynomial at 0 by a constant,
    # so clearing denominators leaves its integer roots unchanged.
    quo_coeffs = list(quo.list())
    quo_den = lcm([Rt(c.denominator()) for c in quo_coeffs])
    quo = Alg([Rt(quo_den * c) for c in quo_coeffs])
    ind = quo.indicial_polynomial(Rt.gen())
    sigma = max([rt for rt in ind.roots(ZZ, multiplicities=False) if rt >= 0], default=-1)

    if sigma >= 0:
        m = M.order()
        need = sigma + m + 1
        if need > len(data):
            data = rec.to_list(seeds, need)
            if data is None or any(c is None for c in data):
                verbose("Skipping minimization: could not extend the series.", level=1)
                print("Skipping minimization: could not extend the series.")
                return L
        ytr = Rt(data[:need])
        Mc = list(M.list())
        g = sum(Rt(Mc[i]) * ytr.derivative(i) for i in range(len(Mc)))
        if any(g[j] != 0 for j in range(sigma + 1)):
            verbose("Guessed operator fails the certification; keeping L.", level=1)
            print("Guessed operator fails the certification; keeping L.")
            return L

    verbose(f"Minimization: order {L.order()} reduced to certified order {M.order()}.", level=1)
    print(f"Minimization: order {L.order()} reduced to certified order {M.order()}.")
    return sum(Alg(Rt(c)) * Dt**i for i, c in enumerate(list(M.list())))


# The problem: naive .taylor() or PowerSeriesRing construction forces us to compute 
# coefficients in a bigger box than we need, when we're not looking along main diagonal.
# The same is true of LazyPowerSeries. We tested it, and ours consistently outperformed it,
# the advantage growing as our diagonal direction gets further and further from the main diagonal.

# TODO: Further improvement directions:
# - Parallelization via recursive doubling?
# - Convert to Cython + statically type? # NOTE: Did this; improved performance significantly. By around ~3.5-4x in random trials.
def diagonal_series_terms(P, Q, r, N):
    r"""
    Return the first ``N`` terms of the ``r``-diagonal of the power series
    expansion of `P/Q` at the origin, where `P` and `Q` are polynomials over
    `\mathbb{Q}` in the same variables and `Q(0) \neq 0`.

    The expansion of `1/Q` is computed layer by layer in the total degree,
    pruning every exponent outside the box `\prod_i [0, (N-1) r_i]`: since
    polynomial multiplication only increases exponents, no pruned monomial can
    contribute to a diagonal coefficient inside the box, so the computed terms
    are exact.

    This is an internal function for sage_periods, and is not meant to be
    called by the user.

    INPUT:

    * ``P``, ``Q`` -- Polynomials over `\mathbb Q` in the same variables, with `Q(0)\ne 0`.
    * ``r`` -- Positive integer diagonal direction.
    * ``N`` -- Number of coefficients, starting at degree zero.

    OUTPUT:

    * A list of ``N`` rational diagonal coefficients.

    EXAMPLES:

    ::

        sage: from sage_periods.diagonal import diagonal_series_terms
        sage: A = PolynomialRing(QQ, ['x', 'y']); x, y = A.gens()
        sage: diagonal_series_terms(A.one(), 1-x-y, [1, 1], 4)
        [1, 2, 6, 20]
    """
    d = P.parent().ngens()
    assert len(r) == d, "r must have same length as number of generators of P and Q."
    zero = tuple([0] * d)
    Qd = {(e,) if isinstance(e, (int, Integer)) else tuple(e): QQ(c) for e, c in Q.dict().items()}
    c0 = Qd.pop(zero, None)
    if c0 is None or c0 == 0:
        raise ValueError("The denominator vanishes at the origin, so the power series diagonal is not defined.")
    box = tuple((N - 1) * ri for ri in r)
    maxdeg = sum(box)

    # Homogeneous-layer recurrence for y = 1/Q: writing Q = c0 + (higher order),
    # the degree-m part of y is y_m = -(1/c0) * sum_{|e|>=1} Q_e * y_{m-|e|}.
    layers = {0: {zero: 1 / c0}}
    Qterms = [                      # multiply by -1/c0 here, not in the inner loop.
        (e, -c / c0, sum(e))
        for e, c in Qd.items()
        if all(a <= b for a, b in zip(e, box)) # Also, disacrd monomials outside the box early.
    ]
    for m in range(1, maxdeg + 1):
        layer = {}
        for e, c, de in Qterms:
            src = layers.get(m - de)
            if not src:
                continue
            for ey, cy in src.items():
                enew = tuple(a + b for a, b in zip(ey, e))
                if any(a > b for a, b in zip(enew, box)):
                    continue
                layer[enew] = layer.get(enew, QQ(0)) + c * cy
        layer = {e: c for e, c in layer.items() if c}
        if layer:
            layers[m] = layer
    ycoeff = {}
    for lay in layers.values():
        ycoeff.update(lay)

    # Multiply by P and extract the diagonal coefficients;
    # standard Cauchy product.
    Pd = {(e,) if isinstance(e, (int, Integer)) else tuple(e): QQ(c) for e, c in P.dict().items()}
    terms = []
    for j in range(N):
        target = tuple(j * ri for ri in r)
        s = QQ(0)
        for e, c in Pd.items():
            rem = tuple(a - b for a, b in zip(target, e))
            if any(a < 0 for a in rem):
                continue
            v = ycoeff.get(rem)
            if v is not None:
                s += c * v
        terms.append(s)
    return terms


def _compress_invariant_poly(P, idx, m, Anew):
    """
    P is a polynomial invariant under x_idx -> zeta * x_idx.
    Therefore every exponent of variable idx is divisible by `m`.
    Replace x_idx^(m*k) by newvar^k.
    """
    new_gens = Anew.gens()
    out = Anew.zero()

    # Can't just use subs; best to deal with exponent vectors.
    for exp, c in P.dict().items():
        if isinstance(exp, (int, Integer)):
            exp = (exp,)
        e = exp[idx]
        if e % m != 0:
            raise ValueError("Polynomial is not m-invariant in the chosen variable.")
        new_exp = list(exp)
        new_exp[idx] = e // m
        mon = prod(new_gens[i]**new_exp[i] for i in range(len(new_exp)))
        out += Anew(c) * mon

    return out


def _coerce_poly_to_QQ(P, AQQ):
    """
    Try to coerce all coefficients of P exactly into QQ.
    """
    qq_gens = AQQ.gens()
    out = AQQ.zero()

    for exp, c in P.dict().items():
        if isinstance(exp, (int, Integer)):
            exp = (exp,)
        cq = QQ(c)   # raises if coefficient is not rational
        mon = prod(qq_gens[i]**exp[i] for i in range(len(exp)))
        out += cq * mon
    return out


def first_coordinate_section(R, z1, m, u=None, vari=None):
    r"""
    Takes a symbolic rational function and returns its first-coordinate
    section, which is the subseries including only first-index entries
    which are divisible by `m`. This is obtained by applying the `m`th root
    of unity filter in the first coordinate to `R`.

    INPUT:

    * ``R``   -- A symbolic rational function.
    * ``z1``  -- The variable to section.
    * ``m``   -- A positive integer.
    * ``u``    -- (Optional) A replacement variable after sending `z_1^{mk} \mapsto u^k`. Defaults to ``z1``.
    * ``vari`` -- (Optional) An ordered variable list. Defaults to ``sorted(R.variables())``.

    ASSUMPTIONS:

    * ``R`` has coefficients in ``QQ`` (or at least in a field that survives coercion through the chosen cyclotomic field).
    * ``m`` is greater than 1. If ``m`` is 0 then our code in ``picard_fuchs`` uses a different formula for computing its diagonal.

    OUTPUT:

    * ``out`` -- A rational function equal to the first-coordinate ``m``-section of ``R``.

    EXAMPLES:

    A nontrivial example.

    ::

            sage: var('t x y')
            sage: F = 1/(1-x-y-x*y**3)
            sage: r=[2,3]
            sage: first_coordinate_section(F,x, 2)
            (y - 1)/(x*y^6 + 2*x*y^3 - y^2 + x + 2*y - 1)

    A trivial example.

    ::

            sage: # If a constant is passed in, an error will be thrown.
            sage: first_coordinate_section(SR(1),x, 7)
            Traceback (most recent call last):
            ...
            ValueError: z1 must be one of the variables of R.

    """

    if u is None:
        u = z1
    if vari is None:
        vari = sorted(R.variables(), key=str)
    if z1 not in vari:
        raise ValueError("z1 must be one of the variables of R.")

    # Assuming m > 1
    names_old = [str(v) for v in vari]
    idx = names_old.index(str(z1))

    # Work over a cyclotomic field containing a primitive m-th root of unity
    Kz = CyclotomicField(m)
    zeta = Kz.gen()

    A = PolynomialRing(Kz, names_old, order="degrevlex")
    B = A.fraction_field()
    gens = A.gens()
    xx = gens[idx]

    # Convert R into B
    RB = B(R)
    N = RB.numerator()
    D = RB.denominator()

    # Build the roots-of-unity average with a common denominator:
    #   (1/m) sum_j N(zeta^j x)/D(zeta^j x)
    # = (1/m) * Num / Den

    # This common denominator is necessary
    Njs = []
    Djs = []
    for j in range(m):
        subs_dict = {gens[k]: gens[k] for k in range(len(gens))}
        subs_dict[xx] = (zeta**j) * xx
        Njs.append(A(N.subs(subs_dict)))
        Djs.append(A(D.subs(subs_dict)))

    Den = prod(Djs)
    Num = A.zero()
    for j in range(m):
        term = Njs[j]
        for i in range(m):
            if i != j:
                term *= Djs[i]
        Num += term
    Num *= Kz(1) / Kz(m)

    # Rewrite z1^(m*k) -> u^k
    names_new = [str(u) if k == idx else names_old[k] for k in range(len(names_old))]
    Anew = PolynomialRing(Kz, names_new, order="degrevlex")

    Num_c = _compress_invariant_poly(Num, idx, m, Anew)
    Den_c = _compress_invariant_poly(Den, idx, m, Anew)

    # Put coefficients back into QQ (We should always be able to do this,
    # because first-coordinate section always has rational coefficients.)
    AQQ = PolynomialRing(QQ, names_new, order="degrevlex")
    Num_q = _coerce_poly_to_QQ(Num_c, AQQ)
    Den_q = _coerce_poly_to_QQ(Den_c, AQQ)
    out = AQQ.fraction_field()(Num_q) / AQQ.fraction_field()(Den_q)

    return SR(out)
