r"""
Methods and classes supporting reductions modulo the Jacobian ideal and higher order relations.
"""

# Sage imports
from sage.rings.integer import Integer
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.structure.sequence import Sequence
from sage.rings.integer_ring import ZZ
from sage.matrix.constructor import matrix
from sage.structure.element import parent


from .poly_lin_alg import ReducedElement, as_polynomial, echelonized_basis_poly, linear_normal_form_p
from .errors import ReductionOrderTooSmallError


# For RhamKoszulData object.
from dataclasses import dataclass, field 

# For doing batch reductions mod a Groebner basis in Singular
# Suppress SB Warning 
from sage.libs.singular.function_factory import ff
from sage.libs.singular.option import opt_verb
opt_verb['notWarnSB'] = True

from sage.misc.verbose import verbose, set_verbose

'''
 Classes used to store (and cache) results of computations.
'''

@dataclass(slots=True)
class RhamKoszulData:
    r"""
    Container for the encoded Rham-Koszul reduction data attached to a homogeneous polynomial `f`.

    Instances of this class store the auxiliary polynomial ring with variables
    `u` and `v`, the encoded Jacobian Groebner basis implementing the
    Griffiths-Dwork step, the syzygy data used in the higher reductions, and
    caches for the degree-sliced spaces `U^r_q` and `W_{\downarrow}`.
    """
    f: object
    ring: object
    xring: object | None = None
    tox: object | None = None
    fromx: object | None = None
    deg: int | Integer = 0
    df: list = field(default_factory=list)
    tsyzlm: list = field(default_factory=list)
    syz: list = field(default_factory=list)
    dim: int | Integer = 0
    jac: object | None = None
    basisWdown: dict = field(default_factory=dict)
    basis_U: dict = field(default_factory=dict)
    vars: list = field(default_factory=list)
    r: int | Integer = 1
    certify: bool = False
    gens: list = field(default_factory=list)
    u: object | None = None
    v: object | None = None
    vshift: int = 0 
    # Eliminated fields variant and repmode.
    # For profiling: ``profile`` is the ``ProfileData`` shared across points and
    # primes. The remaining fields are per-point (per-fibre) data:
    # - ``record_profile``: this fibre records a candidate profile (state "recording", r = 2).
    # - ``profile_active``: this fibre uses the armed profile (state "armed", r = 2,
    #   and matching syzygy-generator leading monomials).
    # - ``syzlm_exps`` / ``tsyzlm_exps``: exponent tuples of the leading monomials
    #   of ``syz`` and ``tsyzlm``.
    # - ``used_syzlms``: leading monomials of the staircase lifts contributing a pivot.
    # - ``wdown_liftlms``: leading monomials of the lifts behind each ``basisWdown[(1, q)]``.
    profile: object | None = None
    record_profile: bool = False
    profile_active: bool = False
    syzlm_exps: tuple = ()
    tsyzlm_exps: tuple = ()
    used_syzlms: set = field(default_factory=set)
    wdown_liftlms: dict = field(default_factory=dict)
    emod: object | None = None
    basis: object | None = None
    # For staircase caching   
    filtered_quotients: dict = field(default_factory=dict)
    staircase_keys: object | None = None

    def __init__(self,f,r=1,profile=None,staircase_keys=None,certify=False):
        r"""
        Initialise the Rham-Koszul reduction context attached to a homogeneous polynomial `f`.

        This is the setup phase for the reductions in Sections 4.3 and 7 of [Lairez16]_.
        It builds the encoded polynomial ring with auxiliary variables `u`, `v`,
        prepares the Jacobian ideal implementing the Griffiths-Dwork step, computes the
        relevant syzygy data, and initialises the caches that will later store the
        degree-sliced spaces `U^r_q` and `W_{\downarrow}`.

        INPUT:

        * ``f`` -- A homogeneous multivariate polynomial.
        * ``r`` -- The reduction order to be used later for ``[]_r``.
        * ``profile`` -- (Optional) Shared :class:`~sage_periods.profiling.ProfileData` for reduction order 2 profiling.
        * ``staircase_keys`` -- (Optional) Set containing derivative staircase cache keys, updated throughout the computation.
        * ``certify`` -- (Optional) If ``True``, track reduction cofactors.

        OUTPUT:

        * ``U`` -- A record ``U`` of type :class:`~sage_periods.rham_koszul.RhamKoszulData` containing all data
          needed by :func:`~sage_periods.rham_koszul.hom_reduce`, :func:`~sage_periods.rham_koszul.gauss_manin_helper`, and the other reduction routines.

        EXAMPLES:

        ::

            sage: from sage_periods.rham_koszul import RhamKoszulData
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: U = RhamKoszulData(x0**2 + x1**2, r=1)
            sage: U.r
            1
        """
    
        self.f=f
        self.r=r
        self.certify=certify
        self.dim=parent(f).ngens()
        self.ring=parent(f)
        self.basis_U={}
        self.basisWdown={}
        self.deg=f.degree()
        
        n = self.dim
        names = ["u", "v"] + [f"x{i}" for i in range(n)]
        R = PolynomialRing(self.ring.base_ring(), n + 2, names=names, order="degrevlex")
    
        # Default encoding: variables are ordered u, v, x0, ..., x_{n-1}.  The maps
        # tox and fromx move between the original polynomial ring and the extended one.
        u = R.gen(0)
        v = R.gen(1)
        tox = self.ring.hom([R.gen(i+2) for i in range(n)],R)  # to extended ring
        fromx = R.hom([self.ring.one(), self.ring.zero()] + [self.ring.gen(i) for i in range(n)],self.ring)  # from extended ring
        self.vshift = 2
    
        self.u = u
        self.v = v
        self.xring = R
        self.tox = tox
        self.fromx = fromx
        self.profile=profile
        self.staircase_keys=staircase_keys
        self.filtered_quotients={}
        self.used_syzlms=set()
        self.wdown_liftlms={}
    
        # Store df and the x-variables in the encoded ring
        self.df = [tox(f.derivative(self.ring.gen(i))) for i in range(n)]
        self.vars = [tox(self.ring.gen(i)) for i in range(n)]
    
        # The powers u^(n-i) v^i encode the standard basis used to represent the form
        # module inside the polynomial ring A[u,v]. See the discussion in Section 7.1 of Lairez
        # on the construction of the polynomial module M'.
        self.gens = [u ** (n - i) * v ** i for i in range(n + 1)]
        xrels = [u ** i * v ** (n + 1 - i) for i in range(n + 2)]
    
        # Build the ideal implementing the Griffiths-Dwork reduction step in encoded
        # form: the relations df_i * omega - xi_i, together with the monomial relations
        # cutting back to the encoded module.

        # Allow passing to Singular and batching based on whether or not r > 1.
        # (Note that in the smooth case, it is a bad idea to pass to singular, 
        # because we add the overhead of converting to and from Singular with 
        # no gains from batching.)
        if self.r > 1:
            self.jac = ff.groebner(self.xring.ideal([self.df[i] * self.gens[0] - self.gens[i + 1] for i in range(n)] + xrels))
        else:
            self.jac = self.xring.ideal([self.df[i] * self.gens[0] - self.gens[i + 1] for i in range(n)] + xrels).groebner_basis()
        # We only keep the Groebner basis. The original generators can be found in the above way, easily.
    
        # Compute Groebner basis for Syz; this suffices, via Lemma 32 in Lairez 2016
        self.syz = [p for p in self.jac if p.degree(u) < n]
        self.syzlm_exps = tuple(tuple(s.lm().exponents()[0]) for s in self.syz)

        # Profiling only applies to r = 2. An armed profile is only used if this
        # fibre's syzygy generators have the same leading monomials as the
        # profiled fibres; otherwise this point is computed unfiltered.
        use_profile = profile is not None and self.r == 2
        self.record_profile = use_profile and profile.state == "recording"
        self.profile_active = (use_profile and profile.state == "armed"
                               and profile.syzgen_lms == self.syzlm_exps)

        # Generate Groebner basis for lms of Trivial Syzygies, conditional on needing them (r>1)
        if self.r > 1:
            if self.profile_active:
                # Reuse the leading monomial exponents of the accepted profile,
                # avoiding a Groebner basis computation.
                self.tsyzlm = [R.monomial(*e) for e in profile.tsyzlms]
            else:
                triv_syz = [
                    self.df[i] * self.gens[j+1] -
                    self.df[j] * self.gens[i+1]
                    for i in range(n)
                    for j in range(i+1, n)
                    ] + xrels
                self.tsyzlm = [p.lm() for p in self.xring.ideal(triv_syz).groebner_basis()]
        else:
            self.tsyzlm = []
        self.tsyzlm_exps = tuple(tuple(m.exponents()[0]) for m in self.tsyzlm)

    def profile_candidate(self):
        r"""
        Return this fibre's candidate profile ``(tsyzlms, syzgen_lms, syzlms)``,
        to be passed to ``ProfileData.add_profile_candidate`` once the
        Gauss-Manin computation at this point has succeeded.

        OUTPUT:

        * A tuple of trivial-syzygy leading exponents, syzygy-generator
          leading exponents, and a frozenset of contributing lift exponents.

        TESTS:

        ::

            sage: from sage_periods.rham_koszul import RhamKoszulData
            sage: A = PolynomialRing(QQ, ['x0', 'x1']); x0, x1 = A.gens()
            sage: U = RhamKoszulData(x0**2 + x1**2)
            sage: U.profile_candidate()[2] == frozenset()
            True
        """
        return (self.tsyzlm_exps, self.syzlm_exps, frozenset(self.used_syzlms))
        

@dataclass(slots=True)
class RKGaussManinData:
    r"""
    Container for the finite-dimensional data returned by :func:`~sage_periods.rham_koszul.gauss_manin_helper`.

    Its fields store the monomial basis closed under the reduced connection action,
    the corresponding exponent vectors, the projection of the starting classes onto
    that basis, and the matrix of multiplication by ``-der`` followed by reduction.
    ``proj_cofactors`` and ``gm_cofactors`` store the reduction cofactors when
    certification is enabled, otherwise ``None`` entries.
    """
    basis: list = field(default_factory=list)
    ebasis: list = field(default_factory=list)
    proj: object | None = None
    gm: object | None = None
    proj_cofactors: list = field(default_factory=list)
    gm_cofactors: list = field(default_factory=list)


'''
 These helpers build degree slices of syzygy spaces.  They work entirely 
 at the level of monomials and leading monomials, so that the costly 
 linear-algebra part (and even ideal construction, for the Groebner basis)
 is replaced by simple manipulations of exponent vectors.
'''

# Cache for the staircase of basis_syzygies, keyed by the
# leading-monomial data (exponent vectors) of the syzygy Groebner basis and of
# the trivial syzygy module, together with the requested degree.  Exponent
# vectors do not depend on the coefficient field, so this cache is valid
# across evaluation points and across primes.  (At a degenerate evaluation
# point the leading monomial data, and hence the key, differs, so nothing
# wrong is returned from the cache.)
_staircase_cache = {}

def _diff_stairs(a, B, vars, deg):
    r"""
    Compute the degree ``deg`` staircase descendants of the monomial ``a`` modulo ``B``.

    This is a degree-by-degree staircase walk. Starting from ``a``, it multiplies by
    the variables in ``vars`` until total degree ``deg`` is reached, reducing modulo the
    forbidden monomials ``B`` at each stage. The result is a monomial basis for the
    relevant degree slice outside the leading-monomial ideal generated by ``B``.

    INPUT:

    * ``a`` -- A monomial, represented as an element of a Sage multivariate polynomial ring.
    * ``B`` -- A list of polynomials or monomials in the same ring, forming a Groebner basis, 
      used through their leading monomials as the forbidden staircase boundary.
    * ``vars`` -- A list of generators of ``parent(a)`` used to build staircase descendants.
    * ``deg`` -- A non-negative integer specifying the target total degree.

    OUTPUT:

    * ``descendants`` -- A Python ``set`` of monomials in ``parent(a)`` giving the
      admissible degree ``deg`` descendants of ``a`` modulo ``B``.
    """
    # Work on exponent vectors: membership of a monomial in a monomial ideal
    # is just divisibility by one of its generators, so no polynomial
    # arithmetic is needed.
    ring = a.parent()
    a_exp = a.exponents()[0]
    forbidden = [b.exponents()[0] for b in B]
    var_exps = [v.exponents()[0] for v in vars]

    def _reducible(m):
        return any(b.divides(m) for b in forbidden)

    d0 = sum(a_exp)
    if deg < d0:
        # No descendant can have smaller total degree than the starting monomial.
        return set()
    current = set() if _reducible(a_exp) else {a_exp}
    for _ in range(deg - d0):
        # Extend by one variable and discard reducible monomials.
        nxt = set()
        for m in current:
            for ve in var_exps:
                m2 = m.eadd(ve)
                if m2 not in nxt and not _reducible(m2):
                    nxt.add(m2)
        current = nxt
    return {ring.monomial(*e) for e in current}


def basis_syzygies(U, deg):
    r"""
    Return a degree slice of non-trivial syzygy space used in Algorithm 3 of [Lairez16]_.

    In the notation of [Lairez16]_, the faster recursion uses a complement `A_q` of the
    trivial syzygies `S'_q` inside the full syzygy space `S_q`. This routine extracts
    one homogeneous slice of that complement from the Groebner basis data prepared
    in the init method of :class:`~sage_periods.rham_koszul.RhamKoszulData`.

    INPUT:

    * ``U`` -- The reduction context record produced by initialization of
      :class:`~sage_periods.rham_koszul.RhamKoszulData` class.
    * ``deg`` -- An integer specifying the polynomial degree slice to extract.

    OUTPUT:

    * ``syzygies`` -- A sequence of multivariate polynomials representing a basis of
      the requested homogeneous slice of non-trivial syzygies.
    """
    return _basis_syzygies_with_lms(U, deg)[0]


def _syz_quotients(U, deg):
    r"""
    Return the cached staircase enumeration underlying :func:`~sage_periods.rham_koszul.basis_syzygies`:
    a list of pairs ``(quotient_exponent, syzygy_index)`` describing the
    degree ``deg`` staircase lifts, together with the leading monomial
    exponents of the syzygy generators.

    This is an internal function for sage_periods, and is not meant to be
    called by the user.

    OUTPUT:

    * ``(quotients, syzlm_exps)`` as described above.

    TESTS:

    ::

        sage: from sage_periods.rham_koszul import RhamKoszulData, _syz_quotients
        sage: A = PolynomialRing(QQ, ['x0', 'x1']); x0, x1 = A.gens()
        sage: U = RhamKoszulData(x0**2 + x1**2)
        sage: isinstance(_syz_quotients(U, 0), tuple)
        True
    """
    # The staircase walk below depends only on the leading monomials of the
    # syzygy Groebner basis and of the trivial syzygy module, not on their
    # coefficients. These leading monomial patterns are the same at every
    # non-degenerate evaluation point and prime, so the enumerated quotient
    # exponents are cached across calls, keyed by the leading monomial data.
    syzlm_exps = U.syzlm_exps
    key = (syzlm_exps, U.tsyzlm_exps, deg)
    if U.staircase_keys is not None:
        U.staircase_keys.add(key)
    quotients = _staircase_cache.get(key)

    if quotients is None:
        # For each generator a in A, enumerate the admissible staircase monomials above its leading monomial
        # then lift them back to actual multiples of a. This is used to extract degree q
        # pieces of the non-trivial syzygy space A_q appearing in the faster construction of X^r_q.
        quotients = []
        BB = list(U.tsyzlm)

        for i, a in enumerate(U.syz):
            lm = a.lm()

            # Compute the admissible degree-deg monomials divisible by lm but not by the
            # leading monomials already seen.
            D = _diff_stairs(lm, BB, U.vars, deg+1)
            for d in D:
                quotients.append((tuple((d // lm).exponents()[0]), i))

            # Augment the forbidden set so that the output is echelon-like and contains
            # no duplicate leading monomial.
            BB.append(lm)

        _staircase_cache[key] = quotients

    return quotients, syzlm_exps


def _basis_syzygies_with_lms(U, deg):
    r"""
    Same as :func:`~sage_periods.rham_koszul.basis_syzygies` but also returns the leading monomial exponent
    of each returned lift.

    When ``U.profile_active`` is set, only the lifts whose leading monomial
    was recorded as contributing a pivot in the accepted profile are returned.

    This is an internal function for sage_periods, and is not meant to be
    called by the user.
    """
    ring = U.xring
    # An armed profile is fixed for this fibre; cache only selected exponents,
    # not coefficient-dependent syzygy polynomials.
    selected = U.filtered_quotients.get(deg) if U.profile_active else None
    if selected is None:
        quotients, syzlm_exps = _syz_quotients(U, deg)
        filt = U.profile.syzlms if U.profile_active else None
        selected = []
        for qe, i in quotients:
            liftlm = tuple(q + s for q, s in zip(qe, syzlm_exps[i]))
            if filt is None or liftlm in filt:
                selected.append((qe, i, liftlm))
        if U.profile_active:
            U.filtered_quotients[deg] = selected

    ret = [ring.monomial(*qe) * U.syz[i] for qe, i, _ in selected]
    liftlms = [lm for _, _, lm in selected]
    return ret, liftlms

# Number of terms at which ``exterior_derivative`` switches from the term-by-term
# loop to the coefficient/derivative formula. Measured crossover: ~25 terms over QQ,
# ~35 over GF(p).
_EXTERIOR_DERIVATIVE_COEFF_CUTOFF = 30

def exterior_derivative(U, a):
    r"""
    Compute the encoded exterior differential `d` on the auxiliary representation.

    The polynomial `a` is interpreted in the `u, v`-encoding of forms, as a part of the
    :class:`~sage_periods.rham_koszul.RhamKoszulData` structure `U`. Splitting `a` by powers of `v` recovers the coefficients
    of the form components, and the returned polynomial is the encoded image under `d`.

    This is an internal function for sage_periods, and is not 
    meant to be called by the user.

    INPUT:

    * ``U`` -- A :class:`~sage_periods.rham_koszul.RhamKoszulData` structure.
    * ``a`` -- A polynomial, interpreted in the ``u``, ``v`` encoding of forms.

    OUTPUT:

    * ``da`` -- A polynomial representing the top-form `d(a)` in our encoded representation.

    ASSUMPTIONS:

    * The polynomial ``a`` represents an n-form in our encoded ring. This will not work if other-grade forms are present!

    EXAMPLES:

    A nontrivial example.

    ::

            sage: from sage_periods.rham_koszul import RhamKoszulData, exterior_derivative
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: X0, X1 = U.vars
            sage: a = 3*X0*U.u*U.v + 2*X1*U.v**2 # This corresponds to the form \alpha = 3x0xi[0]  +2x1 xi[1]
            sage: exterior_derivative(U, a)
            5*u^2
            
    A trivial example.

    ::

            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: exterior_derivative(U, U.xring.zero())
            0 

    This function is meant to be applied to `n`-forms. If you apply it
    to, for instance, an `(n+1)`-form, it will not work correctly.

    ::

            sage: eta = 3*U.u**2 
            sage: # In form-land the output should be 0, but this will return eta itself.
            sage: exterior_derivative(U,eta)
            3*u^2      

    """
    sh = U.vshift

    # Large inputs: Pierre's formula, d(a) = c_0 + sum_i d/dx_{i-1}(c_i) * u^i,
    # where c_i is the v^i-coefficient of ``a``. Each ``coefficient`` call has a
    # fixed cost of a few microseconds, but its work per term runs in compiled code,
    # so this beats the Python loop below once ``a`` has a few dozen terms.
    if a.number_of_terms() >= _EXTERIOR_DERIVATIVE_COEFF_CUTOFF:
        A = U.xring
        out = a.coefficient({U.v: 0})
        for i in range(1, a.degree(U.v) + 1):
            ci = a.coefficient({U.v: i})
            if ci:
                out += ci.derivative(A.gen(i - 1 + sh)) * U.u**i
        return out

    # Small inputs: single pass over the terms of ``a``: a term c * u^p * v^i * x^E
    # with i >= 1 contributes c * E_{i-1} * u^{p+i} * x^{E - e_{i-1}} (the partial
    # derivative of its v^i-coefficient with respect to x_{i-1}, times u^i),
    # and v-free terms pass through unchanged.  This is the same map as above
    # but avoids the fixed cost of one ``coefficient`` call per ``v``-degree.
    out = {}
    for e, c in a.dict().items():
        i = e[1]
        if i == 0:
            enew = tuple(e)
            out[enew] = out.get(enew, 0) + c
        else:
            xidx = i - 1 + sh
            k = e[xidx]
            if k == 0:
                continue
            enew = list(e)
            enew[1] = 0
            enew[0] = e[0] + i
            enew[xidx] = k - 1
            enew = tuple(enew)
            out[enew] = out.get(enew, 0) + c * k
    return U.xring({e: c for e, c in out.items() if c})


def elementary_reduction_step(U, L0):
    r"""
    Perform one batched Griffiths-Dwork reduction step on the encoded family ``L0``.

    Each element of ``L0`` is first reduced modulo the encoded Jacobian Groebner basis
    stored in ``U.jac``. The remaining `\beta`-part is then sent through
    :func:`~sage_periods.rham_koszul.exterior_derivative`, producing the next batch that appears in the recursive
    construction of the higher reductions.

    This is an internal function for sage_periods, and is not 
    meant to be called by the user.

    INPUT:

    * ``U`` -- A :class:`~sage_periods.rham_koszul.RhamKoszulData` object containing the encoded Jacobian data.
    * ``L0`` -- A Python list of encoded polynomials or :class:`~sage_periods.poly_lin_alg.ReducedElement` pairs in
      ``U.xring`` to be reduced in batch.

    OUTPUT:

    * ``L`` -- A list in the same format after one batched Griffiths-Dwork
      reduction step.

    EXAMPLES:

    A nontrivial example.

    ::

            sage: from sage_periods.rham_koszul import RhamKoszulData, elementary_reduction_step
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: X0, X1 = U.vars
            sage: L0 = [X0*U.v, X1*U.v**2]
            sage: U.jac
            [u^3, u^2*v, u*v^2, v^3, u^2*x0 - 1/2*u*v, v^2*x0 - u*v*x1, u^2*x1 - 1/2*v^2]
            sage: L0[0].reduce(U.jac)
            v*x0
            sage: L0[1].reduce(U.jac)
            v^2*x1
            sage: # These two encoded polynomials are already in normal form
            sage: # modulo the Groebner basis of Jac, and exterior_derivative sends
            sage: # x0*v to u and x1*v^2 to u^2.
            sage: elementary_reduction_step(U, L0)
            [u, u^2]
            
    A trivial example.

    ::

            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: elementary_reduction_step(U, [])
            []

    A paired element also retains its cofactor:

    ::

            sage: from sage_periods.poly_lin_alg import ReducedElement
            sage: from sage_periods.rham_koszul import elementary_reduction_step
            sage: elementary_reduction_step(U, [ReducedElement(U.vars[0]*U.v, U.xring.zero())])
            [ReducedElement(value=u, cofactor=v*x0)]

    """
    if len(L0) == 0:
        return L0

    paired = isinstance(L0[0], ReducedElement)
    values = [p.value for p in L0] if paired else L0
    if U.r >1: # Should we batch in Singular, or just do 1-by-1 in sage?
        L = ff.reduce(U.xring.ideal(values),U.jac)
    else:
        L = [p.reduce(U.jac) for p in values]
    if not paired:
        return [exterior_derivative(U, p) for p in L]
    tracked = L0[0].cofactor is not None
    return [ReducedElement(exterior_derivative(U, nf),
                           as_polynomial(old.cofactor) + nf - nf.coefficient({U.v: 0})
                           if tracked else None)
            for old, nf in zip(L0, L)]


'''
  The following routines implement the fast recursive higher reductions.  The
  code works degree by degree and stores the spaces
  in a split form adapted to batched echelonisation.
'''


def basis_U(U, r, q):
    r"""
    Compute the degree `q` slice `U^r_q` used by the fast higher reduction `[]_r`.

    This is a code-level refinement of the spaces `X^r_q` from Section 4.3 of [Lairez16]_.
    Instead of storing the whole `X^r_q` at once, the implementation keeps:

    - ``basis_U(r, q)``: the exact degree ``q`` pivot part, and
    - ``basisWdown(r, q)``: the strictly lower-degree tail (called `W_{\downarrow}` here).

    Together these two lists encode the same information needed from `X^r_q` for the
    recursive reduction.

    This is an internal function for sage_periods, and is not meant to be called by the user.

    INPUT:

    * ``U`` -- An :class:`~sage_periods.rham_koszul.RhamKoszulData` object, holding our Rham-Koszul complex / reduction data.
    * ``r`` -- A non-negative integer specifying the order of the higher reduction.
    * ``q`` -- An integer specifying the degree of the slice taken.

    OUTPUT:

    * ``None`` -- No direct return value. The objects ``U.basis_U[(r, q)]`` and, when relevant,
      ``U.basisWdown[(r, q)]`` are filled in place.

    EXAMPLES:

    A nontrivial example.

    ::

            sage: from sage_periods.rham_koszul import RhamKoszulData, basis_U
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: # For this f, Jac(f) is 0-dimensional, so V(f) is smooth.
            sage: # Thus all syzygies are trivial syzygies, so they will not be apart of this space.
            sage: basis_U(U, 1, 4)
            sage: U.basis_U[(1, 4)]
            []
            sage: [p.value for p in U.basisWdown[(1, 4)]]
            [0, 0, 0]
            

    A trivial example.

    ::

            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0^2 + x1^2
            sage: U = RhamKoszulData(f)
            sage: basis_U(U, 0, 4)
            sage: U.basis_U[(0, 4)]
            []

    .. NOTE::

        Technically [0] is not a basis, but this doesn't affect futher computations.

    """
    
    if r < 0:
        raise ValueError("r must be non-negative")
    if (r, q) in U.basis_U:
        # Cached value already available.
        return None
    if r == 0:
        # There is no higher reduction space at level 0.
        U.basis_U[(r, q)] = []
        return None
    if r == 1:
        # Base case: X^1_q = d A_{q-1}.  The non-trivial syzygies supply the A-part,
        # and cast_syzygies applies d in the chosen representation mode.
        syz, liftlms = _basis_syzygies_with_lms(U, q - U.deg)
        U.basisWdown[(r, q)] = [ReducedElement(
            exterior_derivative(U, p), p if U.certify else None)
            for p in syz] # cast_syzygies, in the r=1 case.
        U.wdown_liftlms[(r, q)] = liftlms
        U.basis_U[(r, q)] = []
        return None
    if r > 1:
        # Recursive step: use the already-computed data at order r-1, both in degree
        # q and in degree q + deg(f).  This mirrors the recursion
        # X^{r}_q = dA_{q-1} + red^GD_q( X^{r-1}_{q+deg(f)} cap F_q ).
        basis_U(U, r - 1, q)
        basis_U(U, r - 1, q + U.deg)

        # Push the stored lower-degree tail down by one Griffiths-Dwork step.
        rels = elementary_reduction_step(U, U.basisWdown[(r - 1, q + U.deg)])
        inputs = U.basis_U[(r-1,q)] + rels

        if r == 2 and U.record_profile:
            # Record which syzygy staircase lifts contribute pivots.  The
            # exterior derivative and the Griffiths-Dwork step act elementwise,
            # so at this level the i-th relation is the image of the i-th
            # lift, and a row basis of the input rows singles out a subset of
            # lifts spanning the same space X^2_q.
            new, piv = echelonized_basis_poly(inputs, return_matrix=False,
                                              return_pivot_rows=True)
            off = len(U.basis_U[(r-1, q)])
            liftlms = U.wdown_liftlms.get((r - 1, q + U.deg), [])
            for i in piv:
                if i >= off and i - off < len(liftlms):
                    U.used_syzlms.add(liftlms[i - off])
        else:
            # Echelonize together the previous degree-q slice and the newly produced relations.
            new = echelonized_basis_poly(inputs, return_matrix=False)

        # Split the resulting echelon basis into the exact-degree-q pivot part and the strict lower-degree tail.
        U.basis_U[(r, q)], U.basisWdown[(r, q)] = [p for p in new if p.value.degree() == q], [p for p in new if p.value.degree() < q]
        return None


def _hom_reduce_helper(U, L, r):
    r"""
    Recursive worker for :func:`~sage_periods.rham_koszul.hom_reduce`.

    Starting from the current top degree ``q``, the function repeatedly performs one batched GD step,
    then eliminates the degree-``q`` component against the precomputed space `U^r_q`.

    INPUT:

    * ``U`` -- A :class:`~sage_periods.rham_koszul.RhamKoszulData` object carrying the cached reduction data.
    * ``L`` -- A mutable list of encoded :class:`~sage_periods.poly_lin_alg.ReducedElement` pairs in ``U.xring``.
      It is modified in place.
    * ``r`` -- A positive integer specifying the order of the higher reduction.

    OUTPUT:

    * ``None`` -- No direct return value. The list ``L`` is rewritten in place by
      its reduced encoded representatives.

    TESTS:

    ::

        sage: from sage_periods.rham_koszul import RhamKoszulData, _hom_reduce_helper
        sage: from sage_periods.poly_lin_alg import ReducedElement
        sage: A = PolynomialRing(QQ, ['x0', 'x1']); x0, x1 = A.gens()
        sage: U = RhamKoszulData(x0**2 + x1**2)
        sage: L = [ReducedElement(U.xring.one())]
        sage: _hom_reduce_helper(U, L, 1)
        sage: L[0].value
        1
    """
    if len(L) == 0:
        return None

    q = ZZ(max(p.value.degree() for p in L)) # compute_weight
    while q > 0:
        # First apply one Griffiths-Dwork reduction step to the whole batch.
        newL = elementary_reduction_step(U, list(L))
        L[:] = newL

        if r > 1:
            # Then quotient out by the precomputed degree-q part U^r_q.
            basis_U(U, r, q)
            L[:] = linear_normal_form_p(list(L), U.basis_U[(r, q)], False)
            '''
                TODO: It *might* be faster to write a version of linear_normal_form
                that works in some VectorSpace / CombinatorialFreeModule,
                rather than working with polynomials naively.
            '''

        # Each step lowers the relevant degree by deg(f).
        q -= U.deg
    return None


def hom_reduce(U, L, r):
    r"""
    Reduce a list of homogeneous numerators modulo the higher reduction `[\cdot]_r`.

    This is the user-facing wrapper around the internal encoded recursion. It
    converts ordinary polynomials to the internal top-form representation, applies
    the recursive reduction based on the precomputed `U^r_q` spaces, and decodes the
    result back to the original polynomial ring.

    This is an internal function for sage_periods, and is not 
    meant to be called by the user.

    INPUT:

    * ``U`` -- A :class:`~sage_periods.rham_koszul.RhamKoszulData` object, passed "by reference" for cache reuse.
    * ``L`` -- A list of polynomials in ``U.ring`` of the appropriate homogeneous degree.
    * ``r`` -- A positive integer representing the order of the reduction.

    OUTPUT:

    * ``None`` -- No direct return value. The list ``L`` is replaced in place by its
      ``[]_r``-reduced representatives.

    EXAMPLES:

    A nontrivial example.

    ::

            sage: from sage_periods.rham_koszul import RhamKoszulData, hom_reduce
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: L = [R(1), x0, x1]
            sage: # The terms x0 and x1 lie in the Jacobian ideal generated by 2*x0 and 2*x1 
            sage: # and therefore reduce to 0, while the constant class 1 is unchanged.
            sage: hom_reduce(U, L, 1)
            sage: L
            [1, 0, 0]
            
    A trivial example.

    ::

            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: L = []
            sage: hom_reduce(U, L, 1)
            sage: L
            []
    """

    if r < 1:
        raise ValueError("r must be positive")
    if len(L) == 0:
        return None
    if Sequence(list(L)).universe() != U.ring:
        raise TypeError("Bad argument type")

    L[:] = [p.value for p in _reduced_elements(U, L, r)]

    return None


def _reduced_elements(U, polynomials, r):
    r"""Reduce ordinary polynomials and retain their encoded cofactors."""
    enc = [ReducedElement(U.tox(p) * U.gens[0],
                          U.xring.zero() if U.certify else None)
           for p in polynomials]
    _hom_reduce_helper(U, enc, r)
    return [ReducedElement(U.fromx(p.value), as_polynomial(p.cofactor)) for p in enc]


def gauss_manin_helper(U, der, L, ret=None):
    r"""
    Compute the finite-dimensional linear action induced by multiplication by ``-der``.

    One works on the smallest monomially generated subspace stable under
    the reduction of the connection operator. Starting from the classes represented
    by `L`, this routine constructs that monomial basis frontier-by-frontier, reduces
    all images in batch, and returns both the action matrix and the projection of `L`
    onto the resulting basis.

    This is an internal function for sage_periods, and is not 
    meant to be called by the user.

    INPUT:

    * ``U`` -- An :class:`~sage_periods.rham_koszul.RhamKoszulData` object, passed "by reference" for cache reuse.
    * ``der`` -- A polynomial in ``U.ring``, typically the evaluated `f^\delta`.
    * ``L`` -- A sequence of polynomials whose reduced classes generate the starting space.
    * ``ret`` -- An optional output record variable passed by reference.

    Profiling (``r = 2``) is controlled by ``U.profile``: when ``U.record_profile``
    is set, the pivot-contributing lifts are recorded into ``U.used_syzlms``;
    when ``U.profile_active`` is set, the lifts are filtered by the armed profile.

    OUTPUT:

    * ``ret`` -- An :class:`~sage_periods.rham_koszul.RKGaussManinData` record with these fields:

      * ``basis`` -- The monomial basis found by the closure process.
      * ``ebasis`` -- The exponent vectors of ``basis``.
      * ``proj`` -- The matrix expressing the reduced input classes in that basis.
      * ``gm`` -- The matrix of the map `P \mapsto [-\mathrm{der} P]_r` in that basis.
      * ``proj_cofactors`` -- Cofactors for the input projections, or ``None`` entries.
      * ``gm_cofactors`` -- Cofactors for the basis images under ``gm``, or ``None`` entries.

    EXAMPLES:

    A nontrivial example.

    ::

            sage: from sage_periods.rham_koszul import RhamKoszulData, gauss_manin_helper
            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: # Expected outputs:
            sage: #   basis  = [1]
            sage: #   ebasis = (((0, 0),),)
            sage: #   proj   = [1]
            sage: #   gm     = [-1]
            sage: # Justification: the reduced class of 1 spans a one-dimensional space, and
            sage: # multiplication by -1 acts on it by the scalar -1.
            sage: ret = gauss_manin_helper(U, R(1), [R(1)])
            sage: ret.basis
            [1]
            sage: ret.ebasis
            (((0, 0),),)
            sage: ret.proj
            [1]
            sage: ret.gm
            [-1] 
            sage: ret.proj_cofactors, ret.gm_cofactors
            ([None], [None])

    With certification enabled, the cofactor lists contain encoded polynomials:

    ::

            sage: U = RhamKoszulData(f, certify=True)
            sage: ret = gauss_manin_helper(U, R(1), [R(1)])
            sage: ret.proj_cofactors, ret.gm_cofactors
            ([0], [0])

    A trivial example.

    ::

            sage: R = PolynomialRing(QQ, ["x0", "x1"])
            sage: x0, x1 = R.gens()
            sage: f = x0**2 + x1**2
            sage: U = RhamKoszulData(f)
            sage: ret = gauss_manin_helper(U, R(1), [])
            sage: ret.basis
            []
            sage: ret.ebasis
            ()
            sage: ret.proj
            []
            sage: ret.gm
            []
            
    """
    basis = []
    basis_set = set()
    gm = []

    # Reduce the initial generators and extract the monomials supporting them.
    proj = _reduced_elements(U, L, U.r)
    verbose("Initial proj after hom_reduce:",level=1)
    verbose(proj,level=1)
    xmons = list(set().union(*(set(p.value.monomials()) for p in proj))) if proj else []

    while len(xmons) > 0:
        # Add the current frontier of monomials to the basis.
        xmons = sorted(xmons)
        basis.extend(xmons)
        basis_set.update(xmons)
        verbose("xmons:",level=1)
        verbose(xmons,level=1)
        verbose("basis:",level=1)
        verbose(basis,level=1)

        # Compute the images of the current frontier under the connection term and
        # reduce them modulo []_r, all in batch.
        nf = [-der * p for p in xmons]
        verbose("nf: ",level=1)
        verbose(nf,level=1)
        nf = _reduced_elements(U, nf, U.r) # We want cofactors too, hence why we don't call hom_reduce.
        verbose("hom_reduced nf:",level=1)
        verbose(nf,level=1)
        gm.extend(nf)

        # If the reduced images exceed the expected degree bound, then r was too
        # small for the higher reduction to have stabilised.
        if max(p.value.degree() for p in nf) > (U.dim - 1) * U.deg:
            raise ReductionOrderTooSmallError("Degree condition met! Raise r",U.r)

        # Continue with the newly discovered monomials, exactly as in the monomial
        # closure construction of M in Algorithm 4 of Lairez 2016.
        newmons = set().union(*(set(p.value.monomials()) for p in nf))
        xmons = list(newmons.difference(basis_set))
        verbose("xmons after subtracting against basis:",level=1)
        verbose(xmons,level=1)

    ret = RKGaussManinData() if ret is None else ret
    ret.basis = basis

    # Each image is a column; fill only its nonzero coefficients.
    index = {m.exponents()[0]: i for i, m in enumerate(basis)}
    def coefficient_matrix(images):
        out = matrix(U.ring.base_ring(), len(basis), len(images), sparse=False)
        for j, image in enumerate(images):
            for e, c in image.value.dict().items():
                out[index[e], j] = c
        return out

    ret.gm = coefficient_matrix(gm)
    ret.proj = coefficient_matrix(proj)
    # Also return cofactor basis and matrix
    ret.proj_cofactors = [p.cofactor for p in proj]
    ret.gm_cofactors = [p.cofactor for p in gm]

    ret.ebasis = tuple(tuple(m.exponents(False)) for m in basis)
    return ret

__all__ = [
    "basis_syzygies",
    "gauss_manin_helper",
    "elementary_reduction_step",
    "exterior_derivative",
    "hom_reduce",
    "RKGaussManinData",
    "RhamKoszulData",
]
