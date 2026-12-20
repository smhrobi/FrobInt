#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""
frobint.py -- FrobInt general evaluator and Python interface.
Optional accelerated Python entry points are documented in FAST.md.

Iterated integrals along a path,

    G(w_1,...,w_n; t0 -> t1) = Int_{t0}^{t1} k_{w1}(t) Int_{t0}^{t} k_{w2}(t') ... ,

and nilpotent systems  dY_i/dt = sum_l k_l(t) sum_j c_ijl Y_j,  to any number of digits.

Kernels.  A letter is a sum of terms

    coef * N(t)/D(t) * prod_j p_j(t)^(e_j) * prod_a ( psi_a^(d)(t) )^(n_a) * prod_b ( Y_b[i][j](t) )^(m_b)

  N, D, p_j   polynomials,
  e_j         any exponents: rational (square roots, cube roots, ...), real or complex numbers,
  psi_a       holonomic functions: solutions of linear differential equations with polynomial
              coefficients (periods of elliptic curves and of higher varieties, hypergeometric
              functions, ...), d = order of derivative, n_a = integer power (may be negative).
  Y_b         matrix atoms (2.4): solution matrices of linear systems dY/dt = M(t) Y with M rational, or of the
              adjoint system dZ/dt = -Z M (inverse of a fundamental matrix); an entry to an integer power.

Method.  Local charts S = t - c (or S = 1/t at infinity).
  regular centre : Taylor series (fast path, FLINT series arithmetic)
  singular centre: generalised power series  sum S^(lambda+n) log^k(S) c_{lambda,n,k}  with any
                   number of exponent classes lambda; primitives without constant term
                   (regularisation with the tangential base point d/dS).
  Branches: log p_j(t) is continued along the path, so that all powers of p_j are consistent.
  Matrix atoms: Taylor recursion of d Y' = A Y at regular points; at a singular point a local fundamental matrix
                (diagonal shearing to a simple pole, generalised eigenspaces of the residue, exponent classes,
                logarithms at resonances), matched to the values at the entry of the chart.
  Cache (2.4): per chart, the series of every rational part N/D of a term (and its products with powers and atoms)
               is computed once, however many letters share it.
  Local atoms (2.5): holonomic and matrix atoms normalised at a singular base point by their coefficients in a
               canonical local basis (Frobenius basis; normal form H(S) S^R0 C of a system with a simple pole).

Conventions
  * leftmost letter = outermost integration (as GiNaC G({a1,...,an},x)).
  * p_j^e = exp(e log p_j) with the principal logarithm at a regular base point; at a base point
    where p_j vanishes, the principal value just after the base point along the path.
  * base at a singular point: regularised, G(0; 0->x) = log x.
  * a singular point ON the path is crossed inside its chart, on the side given by bow:
    "below" = the path is displaced by -i0 times its direction (the point stays on the left).
"""
import math
import sys
from fractions import Fraction
import flint
from flint import acb, arb, acb_poly, acb_series, acb_mat, fmpq, fmpz, fmpz_poly, ctx

__version__ = "2.7.0rc1"

# Optional modules load only on first access. The original, standalone
# Python/Mathematica engine does not require the C++ backend.
def __getattr__(name):
    features = {
        "RationalLine": ("frobline", "Line"),
        "Canon26": ("frobsidis", "Canon26"),
        "Expansion": ("frobcharts", "Expansion"),
        "FS1Store": ("frobstore", "FS1Store"),
        "MasterSet": ("frobstore", "MasterSet"),
        "fast_evaluate": ("frobwords", "fast_evaluate"),
        "compile_words": ("frobwords", "compile_words"),
        "WordExpansion": ("frobwords", "WordExpansion"),
        "SpectralLine": ("frobspectral", "SpectralLine"),
        "build_spine": ("frobgrid", "build_spine"),
        "build_grid_line": ("frobgrid", "build_line"),
        "assemble_grid": ("frobgrid", "assemble"),
        "CombSurface": ("frobsurface", "CombSurface"),
        "TensorPatch": ("frobpatch", "TensorPatch"),
    }
    if name not in features:
        raise AttributeError(name)
    from importlib import import_module
    module, symbol = features[name]
    obj = getattr(import_module(("." if __package__ else "") + module, __package__), symbol)
    globals()[name] = obj
    return obj

LOG2_10 = 3.3219280948873626
HALF = Fraction(1, 2)
MHALF = Fraction(-1, 2)
FAST_RATIONAL = True       # False: rational letters go through the general series product (for tests)


# --------------------------------------------------------------------------- numbers
def _is_rat_token(x):
    if isinstance(x, int):
        return True
    if isinstance(x, (list, tuple, acb, arb, float, complex)):
        return False
    s = str(x).strip()
    if "," in s:
        return False
    try:
        if "/" in s:
            p, q = s.split("/")
            int(p), int(q)
        else:
            int(s)
        return True
    except ValueError:
        return False


def _fmpq(x):
    if isinstance(x, int):
        return fmpq(x)
    s = str(x).strip()
    if "/" in s:
        p, q = s.split("/")
        return fmpq(int(p), int(q))
    return fmpq(int(s))


def _real(x):
    if isinstance(x, arb):
        return x
    if isinstance(x, int):
        return arb(x)
    if isinstance(x, float):
        return arb(x)
    if isinstance(x, Fraction):
        return arb(fmpq(x.numerator, x.denominator))
    s = str(x).strip()
    if "/" in s:
        return arb(_fmpq(s))
    return arb(s)


def num(x):
    """number token -> acb.  int | 'p/q' | decimal string | 're,im' | (re, im) | acb"""
    if isinstance(x, acb):
        return x
    if isinstance(x, arb):
        return acb(x)
    if isinstance(x, complex):
        return acb(x.real, x.imag)
    if isinstance(x, (list, tuple)):
        return acb(_real(x[0]), _real(x[1]))
    if isinstance(x, str) and "," in x:
        re, im = x.split(",")
        return acb(_real(re), _real(im))
    return acb(_real(x))


def expo(x):
    """exponent token -> Fraction (exact real rational; decimals are read exactly) or acb"""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, (acb, arb)):
        return acb(x)
    if isinstance(x, (tuple, list)) or (isinstance(x, str) and "," in x):
        return num(x)
    try:
        return Fraction(str(x).strip())
    except ValueError:
        return num(x)


def to_acb(e):
    if isinstance(e, Fraction):
        return acb(arb(fmpq(e.numerator, e.denominator)))
    if isinstance(e, int):
        return acb(e)
    return e


def eadd(a, b):
    if isinstance(a, (Fraction, int)) and isinstance(b, (Fraction, int)):
        return Fraction(a) + Fraction(b)
    return to_acb(a) + to_acb(b)


def emul(a, n):
    """exponent a times an integer or Fraction n"""
    if isinstance(a, (Fraction, int)) and isinstance(n, (Fraction, int)):
        return Fraction(a) * Fraction(n)
    return to_acb(a) * to_acb(Fraction(n) if isinstance(n, int) else n)


ZERO = ("q", Fraction(0))


def expo_split(e):
    """e = rep + n with n integer and 0 <= Re(rep) < 1.  Returns (class key, rep, n)."""
    if isinstance(e, int):
        return ZERO, Fraction(0), e
    if isinstance(e, Fraction):
        n = math.floor(e)
        rep = e - n
        return ("q", rep), rep, n
    re = float(e.real.mid())
    im = float(e.imag.mid())
    n = int(math.floor(re + 1e-12))
    rep = e - n
    if rep.real.contains(0) and rep.imag.contains(0):
        return ZERO, Fraction(0), n
    return ("n", round(re - n, 12), round(im, 12)), rep, n


def carg(z):
    """principal argument, stable on the negative real axis (value +pi there)."""
    re, im = z.real, z.imag
    if im.contains(0) and re < 0:
        if im == 0:
            return arb.pi()
        return arb.pi() + arb(0, 1) * (im.rad() / (-re)).upper()
    return z.arg()


def clog(z):
    """principal logarithm, stable on the negative real axis (imaginary part +pi there)."""
    return acb(abs(z).log(), carg(z))


def fabs(z):
    return float(abs(z).mid()) if isinstance(z, (acb, arb)) else abs(z)


def cfloat(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


def has_zero(x):
    return x.real.contains(0) and x.imag.contains(0)


def mid(x):
    """the midpoint of a ball, as an exact number"""
    return acb(x.real.mid(), x.imag.mid())


def relrad(xs):
    """largest radius of a list of balls relative to the largest of their absolute values"""
    big = arb(0)
    rad = arb(0)
    for x in xs:
        big = big.max(abs(mid(x)))
        rad = rad.max(x.real.rad() + x.imag.rad())
    if big == 0:
        return arb(0)
    return (rad / big).upper()          # an arb: a float would underflow beyond 300 digits


def with_radius(xs, rel):
    """attach the relative radius rel to exact numbers.  Linear recurrences are run on midpoints,
    because ball arithmetic overestimates their error exponentially (wrapping); the radius attached
    here covers the rounding of the recurrence and the uncertainty of its input."""
    rel = arb(rel).max(arb(2) ** (-(ctx.prec - 24)))
    unit = arb(0, 1)
    out = []
    for x in xs:
        if x == 0:
            out.append(x)
        else:
            e = unit * (abs(x) * rel)
            out.append(x + acb(e, e))
    return out


# --------------------------------------------------------------------------- polynomials
class RPoly:
    """polynomial in root form: lc * prod (t - r_i)^{m_i}; roots are indices into the table of
    singular points of the problem."""
    __slots__ = ("lc", "roots", "deg")

    def __init__(self, lc, roots):
        self.lc = lc
        self.roots = roots          # list of (index, multiplicity)
        self.deg = sum(m for _, m in roots)

    def mult(self, idx):
        for i, m in self.roots:
            if i == idx:
                return m
        return 0


def _iszero_token(c):
    if isinstance(c, int):
        return c == 0
    if isinstance(c, (acb, arb)):
        return c == 0
    if _is_rat_token(c):
        return _fmpq(c) == 0
    return False


def poly_roots(coeffs):
    """coeffs low -> high (tokens).  Returns (lc, [(root acb, multiplicity)])."""
    coeffs = list(coeffs)
    while len(coeffs) > 1 and _iszero_token(coeffs[-1]):
        coeffs = coeffs[:-1]
    if len(coeffs) <= 1:
        return (num(coeffs[0]) if coeffs else acb(0)), []
    if all(_is_rat_token(c) for c in coeffs):
        qs = [_fmpq(c) for c in coeffs]
        den = fmpz(1)
        for q in qs:
            den = den * q.q / den.gcd(q.q)
        zp = fmpz_poly([(q * den).p for q in qs])
        lc = acb(arb(fmpq(zp[zp.degree()], den)))
        _, facs = zp.factor()
        out = []
        for f, e in facs:
            if f.degree() == 1:
                out.append((acb(arb(fmpq(-f[0], f[1]))), e))
            else:
                for r, m in f.complex_roots():
                    out.append((r, e * m))
        return lc, out
    cs = [num(c) for c in coeffs]
    if len(cs) == 2:
        return cs[1], [(-cs[0] / cs[1], 1)]
    p = acb_poly(cs)
    # the tolerance of acb_poly.roots is a float: beyond 250 digits the roots are isolated to
    # 1e-250 and then refined to the working precision
    bits = ctx.prec - 16
    if bits <= 830:
        rts = p.roots(tol=2.0 ** (-bits), maxprec=4 * ctx.prec)
    else:
        rts = [_refine_root(p, r) for r in p.roots(tol=2.0 ** (-830), maxprec=4 * ctx.prec)]
    return cs[-1], [(r, 1) for r in rts]


def _refine_root(p, r):
    """a simple root of p isolated in the ball r -> a ball of the working precision that contains
    it (Newton's method on midpoints, then one step of the interval Newton method, which proves
    that the returned ball contains the root)."""
    dp = p.derivative()
    m = mid(r)
    for _ in range(64):
        step = mid(p(m)) / mid(dp(m))
        m = mid(m - step)
        if abs(step) < abs(m) * (arb(2) ** (-(ctx.prec - 8))) or step == 0:
            break
    pm = p(m)
    size = (abs(pm) / abs(mid(dp(m)))).upper() * 4 + abs(m) * arb(2) ** (-(ctx.prec - 4))
    unit = arb(0, 1)
    Z = m + acb(unit * size, unit * size)
    dZ = dp(Z)
    if has_zero(dZ):
        return r
    NZ = m - pm / dZ
    return NZ if Z.contains(NZ) else r


# --------------------------------------------------------------------------- Laurent pieces
def lau_mul(a, b, NW):
    """(va, ca) * (vb, cb), coefficients kept for exponents < NW."""
    va, ca = a
    vb, cb = b
    v = va + vb
    L = NW - v
    if L <= 0 or not ca or not cb:
        return None
    if len(ca) == 1:
        c = [ca[0] * x for x in cb[:L]]
    elif len(cb) == 1:
        c = [cb[0] * x for x in ca[:L]]
    else:
        c = (acb_series(ca[:L], L) * acb_series(cb[:L], L)).coeffs()
    return (v, c)


def lau_add(a, b):
    if a is None:
        return b
    if b is None:
        return a
    va, ca = a
    vb, cb = b
    v = min(va, vb)
    n = max(va + len(ca), vb + len(cb)) - v
    c = [acb(0)] * n
    for i, x in enumerate(ca):
        c[va - v + i] = x
    o = vb - v
    for i, x in enumerate(cb):
        c[o + i] = c[o + i] + x
    return (v, c)


class NoConvergence(ValueError):
    """the series of a chart do not converge at the requested point (a singular point that is not
    in the list, for example a zero of a denominator)"""


class Chart:
    """arithmetic of generalised power series in one chart.
    A series is a dict  (class key, k) -> (v, [c_0, c_1, ...])  meaning
        sum_i c_i S^(rep + v + i) log^k(S),   rep = representative of the exponent class."""

    def __init__(self, NW):
        self.NW = NW
        self.reps = {ZERO: Fraction(0)}
        self._add = {}

    def cls(self, e):
        key, rep, n = expo_split(e)
        if key not in self.reps:
            self.reps[key] = rep
        return key, n

    def cls_add(self, ka, kb):
        if ka == ZERO:
            return kb, 0
        if kb == ZERO:
            return ka, 0
        t = self._add.get((ka, kb))
        if t is None:
            t = self.cls(eadd(self.reps[ka], self.reps[kb]))
            self._add[(ka, kb)] = t
        return t

    def mono(self, e, coeffs):
        """S^e * (power series with the given coefficients)"""
        key, n = self.cls(e)
        L = self.NW - n
        if L <= 0:
            return {}
        return {(key, 0): (n, list(coeffs[:L]))}

    def const(self, c):
        return {(ZERO, 0): (0, [c])}

    def mul(self, A, B):
        out = {}
        for (ka, k1), a in A.items():
            for (kb, k2), b in B.items():
                key, sh = self.cls_add(ka, kb)
                pr = lau_mul(a, b, self.NW - sh)
                if pr is not None:
                    kk = (key, k1 + k2)
                    out[kk] = lau_add(out.get(kk), (pr[0] + sh, pr[1]))
        return out

    def add(self, A, B, coef=None):
        """A += coef * B (in place), returns A"""
        for kk, b in B.items():
            if coef is not None:
                b = (b[0], [coef * x for x in b[1]])
            A[kk] = lau_add(A.get(kk), b)
        return A

    def integrate(self, A):
        """primitive without constant term"""
        out = {}
        for (key, k), (v, c) in A.items():
            if key == ZERO:
                i1 = -1 - v
                if 0 <= i1 < len(c) and not (c[i1] == 0):
                    kk = (key, k + 1)
                    out[kk] = lau_add(out.get(kk), (0, [c[i1] / (k + 1)]))
                den = [None if (v + i + 1) == 0 else (v + i + 1) for i in range(len(c))]
            else:
                r0 = to_acb(self.reps[key]) + (v + 1)
                den = [r0 + i for i in range(len(c))]
            cur = [acb(0) if d is None else x / d for x, d in zip(c, den)]
            fac = 1
            for j in range(k + 1):
                kk = (key, k - j)
                out[kk] = lau_add(out.get(kk), (v + 1, cur if fac == 1 else [fac * x for x in cur]))
                if j < k:
                    cur = [acb(0) if d is None else x / d for x, d in zip(cur, den)]
                    fac = -fac * (k - j)
        return out

    def deriv(self, A):
        """d/dS"""
        out = {}
        for (key, k), (v, c) in A.items():
            if key == ZERO:
                d1 = [x * (v + i) for i, x in enumerate(c)]
            else:
                r0 = to_acb(self.reps[key]) + v
                d1 = [x * (r0 + i) for i, x in enumerate(c)]
            out[(key, k)] = lau_add(out.get((key, k)), (v - 1, d1))
            if k >= 1:
                out[(key, k - 1)] = lau_add(out.get((key, k - 1)), (v - 1, [k * x for x in c]))
        return out

    def shiftpow(self, A, n):
        """multiply by S^n (n integer)"""
        return {kk: (v + n, c[: max(self.NW - v - n, 0)]) for kk, (v, c) in A.items()}

    def inv(self, A):
        """1/A for a series with a unique leading term c0 S^e0:  1/A = S^(-e0)/c0 * sum (-B)^k,
        B = A/(c0 S^e0) - 1.  Fails when the leading order contains a logarithm or two different
        exponents with the same real part (then no chart can be centred at this point)."""
        comps = {kk: a for kk, a in A.items() if any(not has_zero(x) for x in a[1])}
        if not comps:
            raise ValueError("division by a kernel that vanishes identically")
        lead = []
        for (key, k), (v, c) in comps.items():
            i0 = 0
            while has_zero(c[i0]):
                i0 += 1
            re = (0.0 if key == ZERO else float(to_acb(self.reps[key]).real.mid())) + v + i0
            lead.append((re, key, k, v + i0, c[i0]))
        lead.sort(key=lambda t: t[0])
        if lead[0][2] != 0 or (len(lead) > 1 and lead[1][0] - lead[0][0] < 1e-9):
            raise ValueError("a kernel divides by a function whose leading behaviour at this point "
                             "is not a single power; a chart cannot be centred there")
        _, key0, _, n0, c0 = lead[0]
        e0 = eadd(self.reps[key0], n0)
        minv = self.mono(emul(e0, -1), [1 / c0])
        An = self.mul(comps, minv)                    # = 1 + B
        B = {}
        for kk, (v, c) in An.items():
            if kk == (ZERO, 0) and v <= 0 < v + len(c):
                c = list(c)
                c[-v] = c[-v] - 1
            if any(not has_zero(x) for x in c):
                B[kk] = (v, c)
        if not B:
            return minv
        if all(kk == (ZERO, 0) for kk in B):
            v, c = An[(ZERO, 0)]
            if v < 0:
                # leading coefficients below the order 0 vanish (the leading term was divided out); 2.4: a series
                # stored with exact zeros in front (matrix atoms) has v < 0 here
                c = list(c[-v:])
                v = 0
            L = max(self.NW, 2)
            f = acb_series(([acb(0)] * v + list(c))[:L], L).inv().coeffs()
            return self.mul(self.mono(0, f), minv)
        gap = None
        for (key, k), (v, c) in B.items():
            i0 = 0
            while i0 < len(c) and has_zero(c[i0]):
                i0 += 1
            re = (0.0 if key == ZERO else float(to_acb(self.reps[key]).real.mid())) + v + i0
            gap = re if gap is None else min(gap, re)
        if gap < 1e-9:
            raise ValueError("a kernel divides by a function whose leading behaviour at this point "
                             "is not a single power; a chart cannot be centred there")
        nit = int(self.NW / gap) + 2
        if nit > 4000:
            raise ValueError("exponents too close for an expansion of a quotient at this point")
        negB = {kk: (v, [-x for x in c]) for kk, (v, c) in B.items()}
        res = self.const(acb(1))
        term = self.const(acb(1))
        for _ in range(nit):
            term = self.mul(term, negB)
            term = {kk: a for kk, a in term.items() if a[1]}
            if not term:
                break
            self.add(res, term)
        return self.mul(res, minv)

    def power(self, A, n):
        if n == 0:
            return self.const(acb(1))
        if n < 0:
            A = self.inv(A)
            n = -n
        out = A
        for _ in range(n - 1):
            out = self.mul(out, A)
        return out

    def eval(self, A, L, S):
        tot = acb(0)
        for (key, k), (v, c) in A.items():
            if not c:
                continue
            val = acb_poly(c)(S)
            if key == ZERO:
                if v != 0:
                    val = val * S ** v
            else:
                val = val * ((to_acb(self.reps[key]) + v) * L).exp()
            if k:
                val = val * L ** k
            tot = tot + val
        return tot

    def tail(self, A, Sabs, Labs, N):
        """size of the last three terms below exponent N"""
        t = arb(0)
        sa = arb(Sabs)
        la = arb(Labs)
        for (key, k), (v, c) in A.items():
            re = 0.0 if key == ZERO else float(to_acb(self.reps[key]).real.mid())
            for q in range(max(0, N - v - 3), min(len(c), N - v)):
                t = t.max(abs(c[q]) * sa ** arb(re + v + q) * la ** k)
        return t


# --------------------------------------------------------------------------- holonomic atoms
def _falling(i):
    """coefficients (low -> high) of x(x-1)...(x-i+1)"""
    p = [1]
    for j in range(i):
        q = [0] * (len(p) + 1)
        for a, c in enumerate(p):
            q[a + 1] += c
            q[a] -= j * c
        p = q
    return p


def _poly_taylor(cs, x, upto):
    """Taylor coefficients Q^(j)(x)/j! for j = 0..upto of the polynomial with coefficients cs"""
    out = []
    work = list(cs)
    for j in range(upto + 1):
        if not work:
            out.append(acb(0))
            continue
        b = [acb(0)] * len(work)
        b[-1] = work[-1]
        for i in range(len(work) - 2, -1, -1):
            b[i] = work[i] + b[i + 1] * x
        out.append(b[0])
        work = b[1:]
    return out


class HolAtom:
    """psi with  sum_i P_i(t) psi^(i)(t) = 0,  fixed by the values (psi, psi', ...) at a point.
    local=True (2.5): psi is normalised at the base point of the path, also a singular point of the equation, by its
    coefficients in the Frobenius basis there: values = {(x, j): c} (or a list of ((x, j), c)), psi = sum c y_(x,j),
    where y_(x,j) = S^x log^j(S)/j! + ... is the solution whose coefficient of S^x' log^k(S)/k! vanishes at every other
    basis position (x', k) (x an exponent, j < its multiplicity; S = t - point, log S from arg S = the direction of the
    first leg).  At a regular point the exponents are 0, 1, ..., r-1 and psi^(k)(point) = k! c_(k,0)."""

    def __init__(self, coeffs, point, values, local=False):
        self.r = len(coeffs) - 1
        self.raw = [list(cl) for cl in coeffs]     # tokens (exact factorisation of P_r)
        self.coefs = [[num(c) for c in cl] for cl in coeffs]
        self.point = point
        self.values = values
        self.local = bool(local)
        self.lead = None            # RPoly of P_r, set by the problem

    def local_coefs(self):
        """the coefficients of a local atom, read at the working precision: list of (exponent, j, coefficient)"""
        items = self.values.items() if isinstance(self.values, dict) else self.values
        out = []
        for lab, c in items:
            x, j = lab
            out.append((expo(x), int(j), num(c)))
        return out

    def values_at_regular(self):
        """(psi, psi', ...) at a regular point from the local coefficients: psi^(k) = k! c_(k,0)"""
        W = [acb(0)] * self.r
        for x, j, c in self.local_coefs():
            ok = isinstance(x, Fraction) and x.denominator == 1 and 0 <= x < self.r and j == 0
            if not ok:
                raise ValueError("holonomic atom normalised at a regular point: the exponents are 0, ..., r-1 "
                                 "without logarithms, not (%s, %d)" % (x, j))
            W[int(x)] = W[int(x)] + c * math.factorial(int(x))
        return W


    def shifted(self, P, c):
        """p[i][j]: coefficient of S^j in P_i(c + S)"""
        out = []
        for cl in self.coefs:
            n = len(cl)
            row = P._numer(cl, c, n).coeffs() if n > 1 else [cl[0]]
            out.append(row + [acb(0)] * (n - len(row)))
        return out

    def taylor(self, P, c, N, W):
        """Taylor coefficients a_0..a_{N-1} at a regular point c from W = (psi, psi', ...)(c)"""
        r = self.r
        p = self.shifted(P, c)
        rel = relrad(W) + max(relrad(pi) for pi in p)
        a = [acb(0)] * max(N, r)
        f = 1
        for i in range(r):
            a[i] = mid(W[i]) / f
            f *= (i + 1)
        lead = mid(p[r][0])
        nz = [[(j, mid(pi[j])) for j in range(len(pi)) if not (pi[j] == 0)] for pi in p]
        for n in range(0, N - r):
            tot = acb(0)
            for i in range(r + 1):
                for j, pij in nz[i]:
                    if (i == r and j == 0) or n - j < 0:
                        continue
                    m = n - j + i
                    fac = 1
                    for q in range(i):
                        fac *= (m - q)
                    if fac:
                        tot = tot + pij * (a[m] * fac)
            fac = 1
            for q in range(r):
                fac *= (n + r - q)
            a[n + r] = mid(-tot / (lead * fac))
        return with_radius(a[:N], rel)

    # ---- local operator in theta form:  sum_m S^m Q_m(theta),  theta = S d/dS
    def theta_form(self, P, idx):
        r = self.r
        Q = {}
        if idx == "inf":
            dmax = max(len(cl) - 1 - i for i, cl in enumerate(self.coefs))
            for i, cl in enumerate(self.coefs):
                fall = [c * (-1) ** a for a, c in enumerate(_falling(i))]       # [-x]_i
                for j, pij in enumerate(cl):
                    if pij == 0:
                        continue
                    m = dmax - (j - i)
                    q = Q.setdefault(m, [acb(0)] * (r + 1))
                    for a, c in enumerate(fall):
                        q[a] = q[a] + pij * c
        else:
            p = self.shifted(P, P.sing[idx])
            mlead = self.lead.mult(idx)
            lead_series = P._shift(self.lead, P.sing[idx], idx, len(p[r]) + 1).coeffs()
            lead_series = lead_series + [acb(0)] * (len(p[r]) + 1 - len(lead_series))
            # the leading coefficient vanishes exactly to order mlead
            p[r] = [acb(0)] * mlead + lead_series[: len(p[r]) - mlead]
            for i in range(r + 1):
                fall = _falling(i)
                for j, pij in enumerate(p[i]):
                    if has_zero(pij):
                        continue
                    m = j + (r - i)
                    q = Q.setdefault(m, [acb(0)] * (r + 1))
                    for a, c in enumerate(fall):
                        q[a] = q[a] + pij * c
        m0 = min(Q)
        mmax = max(Q)
        return [Q.get(m, [acb(0)] * (r + 1)) for m in range(m0, mmax + 1)]


def _match_label(lab, labels):
    """index of the basis label (x, j) equal to lab (rational exponents exactly, others to 1e-8)"""
    x, j = lab
    for b, (xb, jb) in enumerate(labels):
        if jb != j:
            continue
        if isinstance(x, Fraction) and isinstance(xb, Fraction):
            if x == xb:
                return b
        else:
            d = abs(complex(to_acb(x).real.mid(), to_acb(x).imag.mid()) -
                    complex(to_acb(xb).real.mid(), to_acb(xb).imag.mid()))
            if d < 1e-8 * max(1.0, abs(complex(to_acb(x).real.mid(), to_acb(x).imag.mid()))):
                return b
    raise ValueError("no local solution with the exponent %s and the power %d of the logarithm here (basis: %s)"
                     % (x, j, ", ".join("(%s, %d)" % (str(xb) if isinstance(xb, Fraction) else xb.str(6), jb)
                                        for xb, jb in labels)))


def indicial_roots(q0, r):
    """roots of the indicial polynomial with multiplicities; rational roots are returned as
    exact Fractions.  Returns a list of (exponent, multiplicity)."""
    cs = [complex(float(c.real.mid()), float(c.imag.mid())) for c in q0]
    big = max(abs(x) for x in cs)
    while cs and abs(cs[-1]) < 1e-14 * big:
        cs = cs[:-1]
    if len(cs) - 1 != r:
        raise ValueError("irregular singular point of a holonomic kernel (indicial polynomial of "
                         "degree %d instead of %d)" % (len(cs) - 1, r))
    lead = cs[-1]
    mon = [c / lead for c in cs]
    z = [(0.4 + 0.9j) ** k for k in range(r)]
    for _ in range(800):                      # Durand-Kerner in double precision
        nz = []
        for k in range(r):
            val = 0j
            for c in reversed(mon):
                val = val * z[k] + c
            den = 1 + 0j
            for m in range(r):
                if m != k:
                    den *= (z[k] - z[m])
            nz.append(z[k] - val / den if den != 0 else z[k] + 1e-3)
        z = nz
    groups = []
    for x in z:
        for g in groups:
            if abs(g[0] - x) < 1e-3 * max(1.0, abs(x)):
                g.append(x)
                break
        else:
            groups.append([x])
    out = []
    for g in groups:
        x = sum(g) / len(g)
        mult = len(g)
        ex = None
        if abs(x.imag) < 1e-3:
            fr = Fraction(x.real).limit_denominator(720)
            if abs(float(fr) - x.real) < 1e-3:
                t = _poly_taylor(q0, to_acb(fr), mult - 1)
                if all(has_zero(v) for v in t):
                    ex = fr
        if ex is None:
            if mult > 1:
                raise ValueError("could not determine a multiple exponent of a holonomic kernel")
            xa = acb(x.real, x.imag)
            for _ in range(int(math.log2(ctx.prec)) + 8):   # Newton, midpoints only
                xm = acb(xa.real.mid(), xa.imag.mid())
                t = _poly_taylor(q0, xm, 1)
                xa = xm - t[0] / t[1]
            ex = xa
        out.append((ex, mult))
    return out


def frobenius_basis(atom, P, idx, chart):
    """local basis of solutions at a singular point of the equation, as series of the chart"""
    return frobenius_basis_labeled(atom, P, idx, chart)[0]


def frobenius_basis_labeled(atom, P, idx, chart):
    """local basis of solutions at a singular point of the equation, as series of the chart, and the label (x, j) of
    every basis solution: S^x log^j(S)/j! + ..., zero coefficients at the other basis positions (2.5)"""
    r = atom.r
    Q = atom.theta_form(P, idx)
    roots = indicial_roots(Q[0], r)
    relQ = max(relrad(q) for q in Q)
    Q = [[mid(x) for x in q] for q in Q]
    NW = chart.NW
    classes = []
    for ex, mu in roots:
        for cl in classes:
            d = to_acb(eadd(ex, emul(cl[0][0], -1)))
            n = round(float(d.real.mid()))
            if has_zero(d - n):
                cl.append((ex, mu))
                break
        else:
            classes.append([(ex, mu)])
    basis = []
    labels = []
    for cl in classes:
        base = min(cl, key=lambda t: float(to_acb(t[0]).real.mid()))[0]
        members = []
        for ex, mu in cl:
            d = to_acb(eadd(ex, emul(base, -1)))
            members.append((int(round(float(d.real.mid()))), ex, mu))
        members.sort(key=lambda t: t[0])
        for na, xa, mua in members:
            K = sum(m for n_, _, m in members if n_ >= na)
            res = {n_ - na: m for n_, _, m in members if n_ > na}
            x0 = to_acb(xa)
            key, sh = chart.cls(xa)
            nterm = max(NW - sh + 1, 2)
            for j in range(mua):
                cs = [None] * nterm
                c0 = [acb(0)] * K
                c0[j] = acb(1)
                cs[0] = c0
                for n in range(1, nterm):
                    x = x0 + n
                    rhs = [acb(0)] * K
                    for m in range(1, min(n, len(Q) - 1) + 1):
                        prev = cs[n - m]
                        tq = _poly_taylor(Q[m], x - m, K - 1)
                        for k in range(K):
                            s = acb(0)
                            for jj in range(K - k):
                                if not (prev[k + jj] == 0):
                                    s = s + tq[jj] * prev[k + jj]
                            rhs[k] = rhs[k] - s
                    mu = res.get(n, 0)
                    t0 = _poly_taylor(Q[0], x, K)
                    c = [acb(0)] * K
                    for k in range(K - 1 - mu, -1, -1):
                        s = rhs[k]
                        for jj in range(mu + 1, K - k):
                            s = s - t0[jj] * c[k + jj]
                        c[k + mu] = mid(s / t0[mu])
                    cs[n] = c
                ser = {}
                fk = 1
                for k in range(K):
                    if k:
                        fk *= k
                    col = [cs[n][k] / fk for n in range(nterm)]
                    tiny = arb(2) ** (-(ctx.prec - 40))
                    if all(abs(v) < tiny for v in col):
                        continue
                    col = with_radius(col, relQ)
                    ser[(key, k)] = (sh, col[: max(NW - sh, 0)])
                basis.append(ser)
                labels.append((xa, j))
    return basis, labels


# --------------------------------------------------------------------------- matrix atoms
def _trim(cs):
    """a coefficient list without its trailing exact zeros"""
    cs = list(cs)
    while cs and cs[-1] == 0:
        cs.pop()
    return cs


def _arbkey(a):
    return (tuple(int(v) for v in a.mid().man_exp()), tuple(int(v) for v in a.rad().man_exp()))


def _tokkey(x):
    """an exact, hashable key of a number token or of a (nested) list of tokens"""
    if isinstance(x, acb):
        return ("c", _arbkey(x.real), _arbkey(x.imag))
    if isinstance(x, arb):
        return ("r", _arbkey(x))
    if isinstance(x, (list, tuple)):
        return tuple(_tokkey(y) for y in x)
    if isinstance(x, Fraction):
        return ("q", x.numerator, x.denominator)
    return ("s", str(x).strip())


def _nullspace(X, dim):
    """a basis (dim column vectors) of the null space of the square matrix X (list of rows of exact numbers) whose
    rank r - dim is known: Gaussian elimination with complete pivoting, r - dim pivots."""
    r = len(X)
    A = [list(row) for row in X]
    colp = list(range(r))
    big = arb(0)
    for k in range(r - dim):
        best, bi, bj = arb(-1), k, k
        for i in range(k, r):
            for j in range(k, r):
                v = abs(mid(A[i][j]))
                if v > best:
                    best, bi, bj = v, i, j
        if not (best > 0):
            raise ValueError("matrix atom: the rank of a residue matrix is lower than expected")
        big = big.max(best)
        A[k], A[bi] = A[bi], A[k]
        if bj != k:
            for row in A:
                row[k], row[bj] = row[bj], row[k]
            colp[k], colp[bj] = colp[bj], colp[k]
        piv = A[k][k]
        for i in range(k + 1, r):
            if A[i][k] == 0:
                continue
            f = mid(A[i][k] / piv)
            A[i] = [mid(A[i][j] - f * A[k][j]) if j > k else acb(0) for j in range(r)]
    rest = arb(0)
    for i in range(r - dim, r):
        for j in range(r - dim, r):
            rest = rest.max(abs(mid(A[i][j])))
    if rest > big * arb(2) ** (-(ctx.prec // 2)):
        raise ValueError("matrix atom: the generalised eigenspaces of a residue matrix could not be separated")
    p = r - dim
    out = []
    for f in range(p, r):
        x = [acb(0)] * r
        x[f] = acb(1)
        for k in range(p - 1, -1, -1):
            s = acb(0)
            for j in range(k + 1, r):
                if not (x[j] == 0) and not (A[k][j] == 0):
                    s = s + A[k][j] * x[j]
            x[k] = mid(-s / A[k][k])
        v = [acb(0)] * r
        for j in range(r):
            v[colp[j]] = x[j]
        out.append(v)
    return out


def _mat_attach(Y, rel, r, cc):
    """matrix series [Y_0, Y_1, ...] (acb_mat on midpoints) -> entry lists [i][j] with an attached radius: for every
    coefficient the relative radius rel times the largest entry of its column (columns are independent solutions)"""
    rel = arb(rel).max(arb(2) ** (-(ctx.prec - 24)))
    unit = arb(0, 1)
    N = len(Y)
    out = [[[None] * N for _ in range(cc)] for _ in range(r)]
    for n, Yn in enumerate(Y):
        for j in range(cc):
            col = [Yn[i, j] for i in range(r)]
            sc = arb(0)
            for x in col:
                sc = sc.max(abs(x))
            e = unit * (sc * rel)
            ee = acb(e, e)
            for i in range(r):
                x = col[i]
                out[i][j][n] = x if x == 0 else x + ee
    return out


def _residue_exponents(q0, r):
    """eigenvalues with multiplicities of a residue matrix from its characteristic polynomial q0 (balls, low -> high,
    monic of degree r).  Unlike indicial_roots (scalar equations of low order) multiple eigenvalues of high
    multiplicity are expected: approximate roots (double precision) are clustered with a wide tolerance, the mean of a
    cluster is identified as a rational number and its multiplicity is VERIFIED: the first m Taylor coefficients of
    q0 at that number contain zero and the next one does not.  Non-rational eigenvalues must be simple (Newton)."""
    cs = [complex(float(c.real.mid()), float(c.imag.mid())) for c in q0]
    if len(cs) - 1 != r:
        raise ValueError("matrix atom: characteristic polynomial of degree %d instead of %d" % (len(cs) - 1, r))
    lead = cs[-1]
    mon = [c / lead for c in cs]
    z = [(0.4 + 0.9j) ** k for k in range(r)]
    for _ in range(1500):                     # Durand-Kerner in double precision
        nz = []
        for k in range(r):
            val = 0j
            for c in reversed(mon):
                val = val * z[k] + c
            den = 1 + 0j
            for m in range(r):
                if m != k:
                    den *= (z[k] - z[m])
            nz.append(z[k] - val / den if den != 0 else z[k] + 1e-3)
        z = nz
    left = sorted(z, key=lambda x: (x.real, x.imag))
    out = []
    while left:
        x0 = left[0]
        grp = [x for x in left if abs(x - x0) < 0.05 * max(1.0, abs(x0))]
        # recentre on the cluster mean and collect again (a spread multiple root)
        xm = sum(grp) / len(grp)
        grp = [x for x in left if abs(x - xm) < 0.05 * max(1.0, abs(xm))]
        xm = sum(grp) / len(grp)
        mult = len(grp)
        ex = None
        if abs(xm.imag) < 1e-2:
            fr = Fraction(xm.real).limit_denominator(720)
            t = _poly_taylor(q0, to_acb(fr), mult)
            k0 = 0
            while k0 < len(t) and has_zero(t[k0]):
                k0 += 1
            if k0 == mult:
                ex = fr
            elif k0 > 0:
                raise ValueError("matrix atom: an eigenvalue %s of the residue of multiplicity %d next to other "
                                 "eigenvalues within 0.05" % (fr, k0))
        if ex is None:
            if mult > 1:
                raise ValueError("matrix atom: a multiple eigenvalue of the residue that is not rational")
            xa = acb(xm.real, xm.imag)
            for _ in range(int(math.log2(ctx.prec)) + 8):     # Newton, midpoints only
                xmid = acb(xa.real.mid(), xa.imag.mid())
                t = _poly_taylor(q0, xmid, 1)
                xa = xmid - t[0] / t[1]
            ex = xa
        out.append((ex, mult))
        for x in grp:
            left.remove(x)
    if sum(m for _, m in out) != r:
        raise ValueError("matrix atom: the eigenvalues of the residue were not all found")
    return out


def _strip_lead(A):
    """a chart series without exact zeros in front of its components (v = the order of the first coefficient that is
    not an exact zero) and without components that vanish exactly"""
    out = {}
    for kk, (v, c) in A.items():
        i0 = 0
        while i0 < len(c) and c[i0] == 0:
            i0 += 1
        if i0 < len(c):
            out[kk] = (v + i0, c[i0:])
    return out


def _padd(p, q, cq=None):
    """p + cq * q for coefficient lists"""
    n = max(len(p), len(q))
    out = []
    for k in range(n):
        a = p[k] if k < len(p) else acb(0)
        b = q[k] if k < len(q) else acb(0)
        out.append(a + (b if cq is None else cq * b))
    return out


class MatAtom:
    """A matrix atom: the solution matrix Y(t) of the linear system

        dY/dt = M(t) Y,     M = A(t)/d(t)    (A: r x r matrix of polynomials over the common denominator d),

    fixed by its values Y(point) (r x c, any number c of columns; c = r for a fundamental matrix).
    adjoint=True: the atom is Z with dZ/dt = -Z M, given by Z(point) (c x r); with Z(point) = Y(point)^-1 it is the
    inverse of the fundamental matrix along the whole path.  Kernel terms use the entries of an atom as factors:
    (atom, i, j, n) = Y[i][j]^n (or Z[i][j]^n), n any integer.

    Regular points: Taylor recursion of d Y' = A Y (on midpoints, radius attached).  Singular points (zeros of d,
    infinity): a local fundamental matrix Y = diag(S^k_i) P S^(lambda) sum_n p_n(log S) S^n by the Frobenius method for
    the system (a diagonal shearing first, if the pole is of higher order; exponent classes, generalised eigenspaces of
    the residue, logarithms at resonances), matched to the values at the entry of the chart.

    local=True (2.5): the atom is normalised at the base point of the path, which may be a singular point where M has a
    simple pole, S = t - point, log S continued from arg S = the direction of the first leg.  values = C (r x c): column
    k of Y is the solution whose coefficient of S^mu (log S)^0, projected onto the generalised eigenspace of the residue
    R0 = Res M for every eigenvalue mu, is the projection of column k of C.  Without resonance (no two eigenvalues of R0
    differ by a non-zero integer) Y = H(S) S^R0 C with H(0) = 1 (the normal form).  Adjoint: Z = C (H S^R0)^-1, i.e. the
    internal Z^T = H^-T S^(-R0^T) C^T.  At a regular point of M the atom is Y(point) = C."""

    def __init__(self, A, d, point, values, adjoint=False, local=False):
        self.rawA = [[(list(e) if isinstance(e, (list, tuple)) else [e]) for e in row] for row in A]
        self.rawd = d
        self.point = point
        self.values = [list(row) for row in values]
        self.adjoint = bool(adjoint)
        self.local = bool(local)
        self.r = len(self.rawA)
        if self.r == 0 or any(len(row) != self.r for row in self.rawA):
            raise ValueError("the matrix of a matrix atom must be square")
        nr = len(self.values)
        nc = len(self.values[0]) if nr else 0
        if nr == 0 or any(len(row) != nc for row in self.values):
            raise ValueError("the values of a matrix atom must be a matrix")
        if self.adjoint:
            if nc != self.r:
                raise ValueError("the values of an adjoint matrix atom have r = %d columns" % self.r)
            self.c = nr
        else:
            if nr != self.r:
                raise ValueError("the values of a matrix atom have r = %d rows" % self.r)
            self.c = nc

    def entry(self, i, j):
        """internal position (row, column) of the entry (i, j) of the atom as given by the user; an adjoint atom
        Z is kept as Z^T, the solution of dZ^T/dt = -M^T Z^T"""
        nr, nc = (self.c, self.r) if self.adjoint else (self.r, self.c)
        if not (0 <= i < nr and 0 <= j < nc):
            raise ValueError("entry (%d, %d) outside the matrix atom (%d x %d)" % (i, j, nr, nc))
        return (j, i) if self.adjoint else (i, j)

    def user_values(self, W):
        """internal values -> the matrix as the user sees it"""
        if self.adjoint:
            return [[W[j][i] for j in range(self.r)] for i in range(self.c)]
        return [list(row) for row in W]

    def prepare(self, P):
        """numbers at the working precision; the zeros of d become singular points of the problem"""
        r = self.r
        A = [[_trim([num(x) for x in e]) for e in row] for row in self.rawA]
        if self.adjoint:
            A = [[[-x for x in A[j][i]] for j in range(r)] for i in range(r)]
            W = [[num(self.values[j][i]) for j in range(self.c)] for i in range(r)]
        else:
            W = [[num(self.values[i][j]) for j in range(self.c)] for i in range(r)]
        self.A = A
        self.W0 = W
        self.den = P._rpoly(self.rawd)
        if isinstance(self.rawd, tuple) and len(self.rawd) == 2 and self.rawd[0] == "F":
            f = acb_poly([1])
            for e, cl in self.rawd[1]:
                if int(e) < 0:
                    raise ValueError("the denominator of a matrix atom must be a polynomial")
                q = acb_poly([num(x) for x in cl])
                for _ in range(int(e)):
                    f = f * q
            self.dco = _trim(f.coeffs())
        else:
            self.dco = _trim([num(x) for x in self.rawd])
        if not self.dco:
            raise ValueError("the denominator of a matrix atom is zero")
        self.degA = max([len(e) - 1 for row in A for e in row] + [-1])
        self.pt = num(self.point)

    # ---- Taylor series at a regular point
    def taylor(self, P, c, N, W):
        """Taylor coefficients of the entries at a regular point c from W = Y(c): lists [i][j] of N coefficients"""
        r, cc = self.r, self.c
        Ash = [[(P._numer(e, c, len(e)).coeffs() if len(e) > 1 else list(e)) for e in row] for row in self.A]
        dsh = P._numer(self.dco, c, len(self.dco)).coeffs() if len(self.dco) > 1 else list(self.dco)
        rel = relrad([x for row in W for x in row]).max(relrad(dsh))
        for row in Ash:
            for e in row:
                if e:
                    rel = rel.max(relrad(e))
        K = max([len(e) for row in Ash for e in row] + [0])
        Am = [acb_mat(r, r, [mid(e[k]) if k < len(e) else acb(0) for row in Ash for e in row]) for k in range(K)]
        Dm = [mid(x) for x in dsh]
        if has_zero(Dm[0]):
            raise ValueError("matrix atom: Taylor series at a zero of its denominator")
        f0 = 1 / Dm[0]
        nD = len(Dm)
        Y = [acb_mat(r, cc, [mid(x) for row in W for x in row])]
        zero = acb_mat(r, cc)
        for n in range(N - 1):
            acc = zero
            for k in range(min(n, K - 1) + 1):
                acc = acc + Am[k] * Y[n - k]
            for k in range(1, min(n + 1, nD - 1) + 1):
                if not (Dm[k] == 0):
                    acc = acc - Y[n + 1 - k] * (Dm[k] * (n + 1 - k))
            Y.append((acc * (f0 / (n + 1))).mid())
        return _mat_attach(Y, rel, r, cc)

    # ---- local fundamental matrix at a singular point
    def local_system(self, P, idx):
        """the system in the chart: S^m e(S) dY/dS = B(S) Y with polynomials B (matrix) and e, e(0) != 0"""
        r = self.r
        if idx == "inf":
            a = self.degA
            nd = self.den.deg + 1
            e = (P._unit_series(P._unit_inf(self.den, nd), nd) * self.den.lc).coeffs()
            if a < 0:
                return [[[] for _ in range(r)] for _ in range(r)], e, 0
            # dY/dS = -S^-2 M(1/S) Y,  A(1/S) = S^-a Arev(S),  d(1/S) = S^-deg(d) e(S)
            B = [[_trim([-(el[a - k]) if a - k < len(el) else acb(0) for k in range(a + 1)]) for el in row]
                 for row in self.A]
            m = 2 + a - self.den.deg
            if m < 0:
                B = [[([acb(0)] * (-m) + el) if el else [] for el in row] for row in B]
                m = 0
            return B, e, m
        c = P.sing[idx]
        m = self.den.mult(idx)
        B = [[(P._numer(el, c, len(el)).coeffs() if len(el) > 1 else list(el)) for el in row] for row in self.A]
        e = P._shift(self.den, c, idx, self.den.deg - m + 1).coeffs()
        return B, e, m

    def local_basis(self, P, idx, ch):
        """r solution columns, each a list of r chart series (dicts of the Chart), spanning the solutions in the chart"""
        return self.local_basis_nf(P, idx, ch)[0]

    def local_basis_nf(self, P, idx, ch):
        """local_basis and the matrix that maps the coefficients C of the canonical normalisation (local=True) to the
        coefficients of the basis (None where it is not defined: a pole of higher order)"""
        r = self.r
        NW = ch.NW
        B, e, m = self.local_system(P, idx)
        if not e or has_zero(e[0]):
            raise ValueError("matrix atom: degenerate denominator at this point")
        relQ = relrad(e)
        for row in B:
            for el in row:
                if el:
                    relQ = relQ.max(relrad(el))
        # ---- a simple pole:  Y = diag(S^dsh) Z,   S e(S) dZ/dS = Bh(S) Z
        dsh = [0] * r
        if m == 0:
            Bh = [[([acb(0)] + el) if el else [] for el in row] for row in B]
        elif m == 1:
            Bh = B
        else:
            val = [[None] * r for _ in range(r)]
            for i in range(r):
                for j in range(r):
                    for k, x in enumerate(B[i][j]):
                        if not has_zero(x):
                            val[i][j] = k
                            break
            dist = [0] * r
            for _ in range(r + 2):
                changed = False
                for i in range(r):
                    for j in range(r):
                        if val[i][j] is None:
                            continue
                        w = val[i][j] - m + 1          # d_i - d_j <= ord(M_ij) + 1
                        if dist[j] + w < dist[i]:
                            dist[i] = dist[j] + w
                            changed = True
                if not changed:
                    break
            else:
                raise ValueError("matrix atom: pole of order %d that a diagonal shearing does not reduce" % m)
            dsh = dist
            Bh = []
            for i in range(r):
                row = []
                for j in range(r):
                    el = B[i][j]
                    s = dsh[j] - dsh[i] - m + 1
                    if val[i][j] is None:
                        el = []
                    elif s >= 0:
                        el = [acb(0)] * s + list(el)
                    else:
                        el = list(el[-s:])
                    if i == j and dsh[i] != 0:
                        el = _padd(el, e, acb(-dsh[i]))
                    row.append(el)
                Bh.append(row)
        nB = max([len(el) for row in Bh for el in row] + [1])
        em = [mid(x) for x in e]
        e0inv = 1 / em[0]
        # ---- residue: exponents (eigenvalues) and generalised eigenspaces
        if m == 0:
            blocks = [(Fraction(0), r, 0)]
            Pm = acb_mat(r, r, [1 if i == j else 0 for i in range(r) for j in range(r)])
            Pinv = Pm
        else:
            R0b = acb_mat(r, r, [(Bh[i][j][0] if Bh[i][j] else acb(0)) * (1 / e[0])
                                 for i in range(r) for j in range(r)])
            roots = _residue_exponents(R0b.charpoly().coeffs(), r)
            R0m = R0b.mid()
            blocks = []
            cols = []
            for mu, a in roots:
                X = R0m - to_acb(mu)
                Xa = X
                for _ in range(a - 1):
                    Xa = (Xa * X).mid()
                V = _nullspace([[Xa[i, j] for j in range(r)] for i in range(r)], a)
                blocks.append((mu, a, len(cols)))
                cols.extend(V)
            if len(cols) != r:
                raise ValueError("matrix atom: the generalised eigenspaces of the residue do not span")
            Pm = acb_mat(r, r, [cols[j][i] for i in range(r) for j in range(r)])
            try:
                Pinv = Pm.inv().mid()
            except ZeroDivisionError:
                raise ValueError("matrix atom: the generalised eigenvectors of the residue are dependent")
        Bp = []
        for k in range(nB):
            Bk = acb_mat(r, r, [mid(Bh[i][j][k]) if k < len(Bh[i][j]) else acb(0) for i in range(r) for j in range(r)])
            Bp.append((Pinv * Bk * Pm).mid() if m != 0 else Bk)
        blk_of = [0] * r
        for bi, (mu, a, off) in enumerate(blocks):
            for q in range(off, off + a):
                blk_of[q] = bi
        R0p = (Bp[0] * e0inv).mid()
        R0p = acb_mat(r, r, [R0p[i, j] if blk_of[i] == blk_of[j] else acb(0) for i in range(r) for j in range(r)])
        Nfull = []
        for bi, (mu, a, off) in enumerate(blocks):
            mu_a = to_acb(mu)
            Nfull.append(acb_mat(r, r, [(R0p[i, j] - (mu_a if i == j else 0)) if blk_of[i] == bi and blk_of[j] == bi
                                        else acb(0) for i in range(r) for j in range(r)]).mid())
        # ---- classes of exponents (mod Z)
        classes = []
        for bi, (mu, a, off) in enumerate(blocks):
            for cl in classes:
                dlt = to_acb(eadd(mu, emul(blocks[cl[0]][0], -1)))
                nn = round(float(dlt.real.mid()))
                if has_zero(dlt - nn):
                    cl.append(bi)
                    break
            else:
                classes.append([bi])
        ident = acb_mat(r, r, [1 if i == j else 0 for i in range(r) for j in range(r)])
        tiny = arb(2) ** (-(ctx.prec - 40))
        basis = []
        pidx = []                   # the column of P (generalised eigenvector) that starts every basis solution
        for cl in classes:
            lam0 = min((blocks[bi][0] for bi in cl), key=lambda x: float(to_acb(x).real.mid()))
            lam0a = to_acb(lam0)
            nb = {bi: int(round(float((to_acb(blocks[bi][0]) - lam0a).real.mid()))) for bi in cl}
            s = sum(blocks[bi][1] for bi in cl)
            qoff = {}
            q = 0
            for bi in cl:
                qoff[bi] = q
                pidx.extend(range(blocks[bi][2], blocks[bi][2] + blocks[bi][1]))
                q += blocks[bi][1]
            key, sh = ch.cls(lam0)
            NT = max(NW - sh - min(dsh) + 1, 2)
            # exp(L N) on the generalised eigenvectors of a block: the start of its solutions
            init = {}
            for bi in cl:
                mu, a, off = blocks[bi]
                E = acb_mat(r, s, [1 if (off <= i < off + a and j - qoff[bi] == i - off) else 0
                                   for i in range(r) for j in range(s)])
                Np = ident
                lst = []
                fk = 1
                for k in range(a):
                    if k:
                        Np = (Np * Nfull[bi]).mid()
                        fk *= k
                        if all(x == 0 for x in Np.entries()):
                            break
                    lst.append((Np * E * (acb(1) / fk)).mid())
                init[bi] = lst
            zero = acb_mat(r, s)
            p = []
            for n in range(NT):
                rhs = []
                for k in range(1, n + 1):
                    if k >= nB and k >= len(em):
                        break
                    for L, Mk in enumerate(p[n - k]):
                        while len(rhs) <= L:
                            rhs.append(zero)
                        if k < nB:
                            rhs[L] = rhs[L] + Bp[k] * Mk
                        if k < len(em) and not (em[k] == 0):
                            rhs[L] = rhs[L] - Mk * (em[k] * (lam0a + (n - k)))
                            if L >= 1:
                                rhs[L - 1] = rhs[L - 1] - Mk * (em[k] * L)
                rhs = [x * e0inv for x in rhs]
                res = [bi for bi in cl if nb[bi] == n]
                T = ((-R0p) + (lam0a + n))
                if res:
                    pd = [1 if blk_of[i] in res else 0 for i in range(r)]
                    Pi = acb_mat(r, r, [pd[i] if i == j else 0 for i in range(r) for j in range(r)])
                    Qi = ident - Pi
                    Tinv = (T * Qi + Pi).inv() * Qi
                else:
                    Tinv = T.inv()
                K = len(rhs) - 1
                x = [None] * (K + 1)
                for L in range(K, -1, -1):
                    arg = rhs[L] if L == K else rhs[L] - x[L + 1] * (L + 1)
                    x[L] = Tinv * arg
                out = x
                if res:
                    Nres = acb_mat(r, r)
                    ares = 0
                    for bi in res:
                        Nres = Nres + Nfull[bi]
                        ares += blocks[bi][1]
                    y = [zero]
                    for L in range(0, K + ares):
                        src = Pi * rhs[L] if L <= K else zero
                        y.append((src + Nres * y[L]) * (acb(1) / (L + 1)))
                    nL = max(K + 1, len(y))
                    out = [(x[L] if L <= K else zero) + (y[L] if L < len(y) else zero) for L in range(nL)]
                    for bi in res:
                        for L, M0 in enumerate(init[bi]):
                            while len(out) <= L:
                                out.append(zero)
                            out[L] = out[L] + M0
                p.append([Mx.mid() for Mx in out])
            # back to the coordinates of the atom, chart series
            nL = max([len(pn) for pn in p] + [0])
            V = [[(Pm * pn[L]).mid() if L < len(pn) else None for L in range(nL)] for pn in p]
            rel = arb(relQ).max(arb(2) ** (-(ctx.prec - 24)))
            unit = arb(0, 1)
            for b in range(s):
                column = [dict() for _ in range(r)]
                for L in range(nL):
                    for i in range(r):
                        nt = NW - sh - dsh[i]
                        if nt <= 0:
                            continue
                        coeffs = []
                        for n in range(min(nt, NT)):
                            Vn = V[n][L]
                            if Vn is None:
                                coeffs.append(acb(0))
                                continue
                            x = Vn[i, b]
                            if not (x == 0):
                                sc = arb(0)
                                for i2 in range(r):
                                    sc = sc.max(abs(Vn[i2, b]))
                                ee = unit * (sc * rel)
                                x = x + acb(ee, ee)
                            coeffs.append(x)
                        if all(abs(v) < tiny for v in coeffs):
                            continue
                        column[i][(key, L)] = (sh + dsh[i], coeffs)
                basis.append([_strip_lead(A) for A in column])
        if len(basis) != r:
            raise ValueError("matrix atom: %d local solutions instead of %d" % (len(basis), r))
        # the canonical normalisation (2.5): the solution with coefficient vector c (projections of the S^mu log^0
        # coefficient onto the generalised eigenspaces) is sum_k basis_k (P^-1 c)_(pidx k); defined for a simple pole
        # (or a regular point) only, where no shearing changes the coordinates
        nf = None
        if m <= 1:
            nf = acb_mat(r, r, [Pinv[pidx[k], j] for k in range(r) for j in range(r)])
        return basis, nf


# --------------------------------------------------------------------------- the problem
class Problem:
    """
    bases   : polynomials p_j (coefficient lists low -> high, or ('F', [(exponent, coeffs), ...]))
    letters : list of letters; a letter is a list of terms
                (coef, numerator coeffs, denominator, pows [, hols])
              pows: list of (j, exponent) -- or of plain j, meaning exponent -1/2
              hols: list of (atom, derivative order, integer power)
              mats: list of (matrix atom, i, j, integer power): the entry Y[i][j] of a MatAtom
              or ("Q", terms of the numerator, terms of the denominator): a quotient of two sums
    rows    : rows[i] = list of (letter, [(j, coef), ...]); every j refers to an earlier state.
    hol     : list of HolAtom
    mat     : list of MatAtom
    Terms are read into (coef, numerator, denominator, pows, hols, mats, rid); rid numbers the distinct pairs
    (numerator, denominator), so that their series are computed once per chart (cache of release 2.4).
    """

    def __init__(self, bases, letters, rows, prec, hol=(), mat=()):
        ctx.prec = prec
        self.prec = prec
        self.tol_same = max(2.0 ** (-min(prec // 3, 800)), 1e-250)
        self.sing = []
        self._rpcache = {}
        self.rads = [self._rpoly(p) for p in bases]
        self.hol = list(hol)
        for at in self.hol:
            at.lead = self._rpoly(at.raw[-1])
        self.mat = list(mat)
        for at in self.mat:
            at.prepare(self)
        self._ratkeys = {}
        self._ratnum = []           # the numerator of every rational part, read once
        def read_terms(terms):
            tl = []
            for term in terms:
                coef, numc, denc, pows = term[:4]
                hl = list(term[4]) if len(term) > 4 else []
                ml = []
                for q in (term[5] if len(term) > 5 else ()):
                    a, i, j, n = q
                    if not (0 <= a < len(self.mat)):
                        raise ValueError("a kernel uses the matrix atom %d of %d" % (a, len(self.mat)))
                    ii, jj = self.mat[a].entry(i, j)
                    ml.append((a, ii, jj, int(n)))
                pw = []
                for q in pows:
                    if isinstance(q, int):
                        pw.append((q, MHALF))
                    else:
                        pw.append((q[0], expo(q[1])))
                dk = _tokkey(denc)
                den = self._rpcache.get(dk)
                if den is None:
                    den = self._rpcache[dk] = self._rpoly(denc)
                rk = (_tokkey(numc), dk)
                rid = self._ratkeys.get(rk)
                if rid is None:
                    rid = self._ratkeys[rk] = len(self._ratkeys)
                    self._ratnum.append([num(c) for c in numc])
                tl.append((num(coef), self._ratnum[rid], den, pw, hl, ml, rid))
            return tl
        self.letters = []         # numerator terms of every letter
        self.letden = []          # terms of its denominator, or None
        for terms in letters:
            if isinstance(terms, tuple) and len(terms) == 3 and terms[0] == "Q":
                self.letters.append(read_terms(terms[1]))
                self.letden.append(read_terms(terms[2]))
            else:
                self.letters.append(read_terms(terms))
                self.letden.append(None)
        # rational letters c N(t)/D(t) with a short denominator: at a regular point the product of
        # the kernel with a series is a division by the linear factors of D, which costs O(N)
        # operations instead of a series product.  These are in particular the letters of the GPLs.
        self.ratfast = {}
        for l, terms in enumerate(self.letters):
            if FAST_RATIONAL and self.letden[l] is None and len(terms) == 1:
                coef, numc, den, pw, hl, ml, rid = terms[0]
                if not pw and not hl and not ml and 1 <= den.deg <= 4 and len(numc) <= 3:
                    f = coef / den.lc
                    if len(numc) == 1:
                        f = f * numc[0]
                    self.ratfast[l] = (f, numc if len(numc) > 1 else None, den)
        # coefficients of the rows: read here, at the working precision
        self.rows = [[(l, [(j, cf if isinstance(cf, int) else num(cf)) for j, cf in combo])
                      for l, combo in r] for r in rows]
        self.n = len(rows)
        self.singf = [cfloat(z) for z in self.sing]
        self.Rmax = max([abs(w) for w in self.singf] + [0.0])
        self.used_letters = sorted({l for r in rows for (l, _) in r})

    def _sing_index(self, r):
        for i, z in enumerate(self.sing):
            if fabs(z - r) < self.tol_same * max(1.0, fabs(z)):
                return i
        self.sing.append(r)
        return len(self.sing) - 1

    def _rpoly(self, coeffs):
        if isinstance(coeffs, tuple) and len(coeffs) == 2 and coeffs[0] == "F":
            facs = coeffs[1]
        else:
            facs = [(1, list(coeffs))]
        lc = acb(1)
        acc = {}
        for e, cl in facs:
            l1, rts = poly_roots(list(cl))
            lc = lc * l1 ** e
            for r, m in rts:
                i = self._sing_index(r)
                acc[i] = acc.get(i, 0) + e * m
        return RPoly(lc, sorted(acc.items()))

    # ---- series of polynomials
    def _shift(self, rp, c, skip, NS):
        """lc * prod_{i != skip} (c - r_i + S)^m as a series"""
        f = acb_series([rp.lc], NS)
        for i, m in rp.roots:
            if i == skip:
                continue
            lin = acb_series([c - self.sing[i], 1], NS)
            for _ in range(m):
                f = f * lin
        return f

    def _unit(self, rp, c, skip, NS):
        """the linear factors of prod_{i != skip} (1 + S/(c - r_i))^m : list of (1/(c - r_i), m)"""
        return [(1 / (c - self.sing[i]), m) for i, m in rp.roots if i != skip]

    def _unit_inf(self, rp, NS):
        """the linear factors of prod (1 - r_i S)^m"""
        return [(-self.sing[i], m) for i, m in rp.roots]

    def _unit_series(self, facs, NS):
        f = acb_series([1], NS)
        for b, m in facs:
            lin = acb_series([1, b], NS)
            for _ in range(m):
                f = f * lin
        return f

    def _numer(self, cs, c, NS):
        X = acb_series([c, 1], NS)
        r = acb_series([cs[-1]], NS)
        for a in reversed(cs[:-1]):
            r = r * X + a
        return r

    def chart_radius(self, idx):
        """radius of convergence in S = t - c (finite centre) or S = 1/t (infinity)"""
        if idx == "inf":
            return 1.0 / self.Rmax if self.Rmax > 0 else float("inf")
        return self.nearest(self.singf[idx], skip=idx)

    def nearest(self, zf, skip=None, index=False):
        best = float("inf")
        bi = None
        for i, w in enumerate(self.singf):
            if i == skip:
                continue
            d = abs(zf - w)
            if d < best:
                best = d
                bi = i
        return (best, bi) if index else best

    # ---- a power of a series with constant term 1
    @staticmethod
    def _upow(facs, e, N):
        """prod_i (1 + b_i S)^(m_i e) as a series with N terms.  Every factor is a binomial series
        with a two-term recurrence; the factors are multiplied with fast series arithmetic."""
        out = None
        integer = isinstance(e, Fraction) and e.denominator == 1
        ea = to_acb(e)
        for b, m in facs:
            if integer and int(e) * m >= 0:
                f = acb_series([1], N)
                lin = acb_series([1, b], N)
                for _ in range(int(e) * m):
                    f = f * lin
            else:
                al = ea * m
                cs = [acb(1)] * N
                cur = acb(1)
                for n in range(N - 1):
                    cur = cur * b * (al - n) / (n + 1)
                    cs[n + 1] = cur
                f = acb_series(cs, N)
            out = f if out is None else out * f
        return out if out is not None else acb_series([1], N)

    # ---- kernels in a regular chart: acb_series in S = t - c
    def kernels_regular(self, c, N, logs, holW, matW=None):
        """kernel series of the used letters at the regular point c, and the Taylor series of every atom
        (holonomic and matrix atoms are transported).  Per call (one step) the series of a rational part
        N(t)/D(t) is computed once (key rid), the inverse of a denominator once, and every product of a rational
        part with powers and atoms once (key: the prefix of its factors)."""
        units = {}
        pows = {}
        holser = {}
        holtay = {}
        mattay = {}
        matser = {}
        invser = {}
        dencache = {}
        ratcache = {}
        pre = {}

        def powser(j, e):
            key = (j, e if isinstance(e, Fraction) else _tokkey(e))
            f = pows.get(key)
            if f is None:
                g = units.get(j)
                if g is None:
                    g = units[j] = self._unit(self.rads[j], c, None, N)
                f = self._upow(g, e, N) * (to_acb(e) * logs[j]).exp()
                pows[key] = f
            return f

        def hols(a, d):
            f = holser.get((a, d))
            if f is None:
                t = holtay.get(a)
                if t is None:
                    t = holtay[a] = self.hol[a].taylor(self, c, N + self.hol[a].r, holW[a])
                cs = t
                for q in range(d):
                    cs = [cs[i + 1] * (i + 1) for i in range(len(cs) - 1)]
                f = holser[(a, d)] = acb_series(cs[:N], N)
            return f

        def mats(a, i, j):
            f = matser.get((a, i, j))
            if f is None:
                t = mattay.get(a)
                if t is None:
                    t = mattay[a] = self.mat[a].taylor(self, c, N, matW[a])
                f = matser[(a, i, j)] = acb_series(t[i][j], N)
            return f

        def inverse(key, f):
            g = invser.get(key)
            if g is None:
                g = invser[key] = f.inv()
            return g

        def ratser(numc, den, rid):
            f = ratcache.get(rid)
            if f is None:
                f = self._numer(numc, c, N) if len(numc) > 1 else acb_series([numc[0]], N)
                if den.deg > 0:
                    di = dencache.get(id(den))
                    if di is None:
                        di = dencache[id(den)] = self._shift(den, c, None, N).inv()
                    f = f * di
                elif not (den.lc == 1):
                    f = f / den.lc
                ratcache[rid] = f
            return f

        def termsum(terms):
            tot = None
            for coef, numc, den, pw, hl, ml, rid in terms:
                f = ratser(numc, den, rid)
                key = (rid,)
                if pw:
                    key = (rid, tuple((j, e if isinstance(e, Fraction) else _tokkey(e)) for j, e in pw))
                    g = pre.get(key)
                    if g is None:
                        g = f
                        for j, e in pw:
                            g = g * powser(j, e)
                        pre[key] = g
                    f = g
                for a, d, n in hl:
                    key = key + (("h", a, d, n),)
                    g = pre.get(key)
                    if g is None:
                        h = hols(a, d)
                        if n < 0:
                            h = inverse(("h", a, d), h)
                        g = f
                        for _ in range(abs(n)):
                            g = g * h
                        pre[key] = g
                    f = g
                for a, i, j, n in ml:
                    key = key + (("m", a, i, j, n),)
                    g = pre.get(key)
                    if g is None:
                        h = mats(a, i, j)
                        if n < 0:
                            h = inverse(("m", a, i, j), h)
                        g = f
                        for _ in range(abs(n)):
                            g = g * h
                        pre[key] = g
                    f = g
                if not (coef == 1):
                    f = f * coef
                tot = f if tot is None else tot + f
            return tot

        out = {}
        for l in self.used_letters:
            if l in self.ratfast:
                continue
            tot = termsum(self.letters[l])
            if self.letden[l] is not None:
                tot = tot * termsum(self.letden[l]).inv()
            out[l] = tot
        for a in range(len(self.hol)):       # every atom is transported
            if a not in holtay:
                holtay[a] = self.hol[a].taylor(self, c, N + self.hol[a].r, holW[a])
        for a in range(len(self.mat)):
            if a not in mattay:
                mattay[a] = self.mat[a].taylor(self, c, N, matW[a])
        return out, (holtay, mattay)


# --------------------------------------------------------------------------- evaluation
class Result:
    def __init__(self):
        self.values = None
        self.error = 0.0
        self.steps = []
        self.prec = None
        self.regularised_end = False
        self.logs = None
        self.holW = None
        self.matW = None            # matrix atoms at the end of the path (None at a regularised end)
        self.series = None          # local series at the end of the path, if asked for


def nterms(ratio, digits, extra=0.0):
    ratio = min(max(ratio, 1e-6), 0.999)
    return int(math.ceil((digits * math.log(10) + 6.0 + extra) / (-math.log(ratio)))) + 6


class Evaluator:
    def __init__(self, prob, digits, theta=0.25, bow="below", verbose=False):
        self.P = prob
        self.digits = digits
        self.theta = theta
        self.bow = bow
        self.verbose = verbose
        self.err = arb(0)
        self.log = []
        self.logs = None            # continued log p_j at the current point
        self.holW = None            # (psi, psi', ...) of every holonomic atom at the current point
        self.matW = None            # values (internal orientation, r x c) of every matrix atom at the current point
        self.tol = arb(10) ** (-digits)
        self.nmin = 0               # least number of terms of a chart (for the series output)
        self.last_chart = None      # (chart, series of the states) of the last singular chart
        self.last_taylor = None     # Taylor series of the states of the last regular step

    def sing_index(self, z):
        zf = cfloat(z)
        for i, w in enumerate(self.P.singf):
            if abs(zf - w) < 1e-13 * max(1.0, abs(w)):
                if fabs(z - self.P.sing[i]) < self.P.tol_same * max(1.0, abs(w)):
                    return i
        return None

    def principal_logs(self, c):
        vals = []
        for rp in self.P.rads:
            v = rp.lc
            for i, m in rp.roots:
                v = v * (c - self.P.sing[i]) ** m
            vals.append(clog(v))
        return vals

    # ---- one Taylor step from a regular point
    def step_regular(self, c, h, vec, rho, nmul=1, nforce=None):
        P = self.P
        ratio = abs(cfloat(h)) / rho
        N = nterms(ratio, self.digits) * nmul if nforce is None else nforce
        kern, holtay = P.kernels_regular(c, N, self.logs, self.holW, self.matW)
        Y = [None] * P.n
        new = [None] * P.n
        tail = arb(0)
        hf = abs(h)
        lins = {}
        for i in range(P.n):
            if not P.rows[i]:
                Y[i] = acb_series([vec[i]], N)
                new[i] = vec[i]
                continue
            tot = None
            for l, combo in P.rows[i]:
                if len(combo) == 1 and combo[0][1] == 1:
                    z = Y[combo[0][0]]
                else:
                    z = None
                    for j, cf in combo:
                        z = Y[j] * cf if z is None else z + Y[j] * cf
                rf = P.ratfast.get(l)
                if rf is None:
                    if kern[l] is None:
                        continue
                    pr = kern[l] * z
                else:
                    f, numc, den = rf
                    pr = z
                    for q, m in den.roots:
                        lin = lins.get(q)
                        if lin is None:
                            lin = lins[q] = acb_series([c - P.sing[q], 1], N)
                        for _ in range(m):
                            pr = pr / lin
                    if numc is not None:
                        pr = pr * P._numer(numc, c, N)
                    if not (f == 1):
                        pr = pr * f
                tot = pr if tot is None else tot + pr
            Y[i] = tot.integral() + vec[i] if tot is not None else acb_series([vec[i]], N)
            cs = Y[i].coeffs()
            new[i] = acb_poly(cs)(h)
            # the truncation tail: the last three of the N coefficients.  Trailing coefficients that are exactly zero
            # are not stored (a state whose series is a polynomial of low degree, e.g. a constant, is exact); counting
            # from len(cs) would take its constant term as a tail and refuse every step at high precision (2.3).
            for k in range(max(0, N - 3), len(cs)):
                tail = tail.max(abs(cs[k]) * hf ** k)
        # matrix atoms: their own truncation relative to their size, counted at the scale of the states (2.4)
        mtail = arb(0)
        for a, Ys in holtay[1].items():
            sc = arb(0)
            tl = arb(0)
            for i, row in enumerate(Ys):
                for j, cs in enumerate(row):
                    sc = sc.max(abs(self.matW[a][i][j]))
                    for k in range(max(0, N - 3), len(cs)):
                        tl = tl.max(abs(cs[k]) * hf ** k)
            if sc > 0:
                mtail = mtail.max(tl / sc)
        if mtail > 0:
            scale = arb(1)
            for v in new:
                scale = scale.max(abs(v))
            tail = tail.max(mtail * scale)
        tail = tail / (1.0 - min(ratio, 0.999))
        self.last_taylor = Y
        return new, tail, holtay, N

    def commit_regular(self, c, h, holtay):
        """continue log p_j and the atoms over the accepted step"""
        P = self.P
        holtay, mattay = holtay
        for j, rp in enumerate(P.rads):
            d = acb(0)
            for i, m in rp.roots:
                d = d + m * (1 + h / (c - P.sing[i])).log()
            self.logs[j] = self.logs[j] + d
        for a, at in enumerate(P.hol):
            cs = holtay[a]
            W = []
            for d in range(at.r):
                W.append(acb_poly(cs)(h))
                cs = [cs[i + 1] * (i + 1) for i in range(len(cs) - 1)]
            self.holW[a] = W
        for a, Ys in mattay.items():
            self.matW[a] = [[acb_poly(cs)(h) for cs in row] for row in Ys]

    def walk_regular(self, a, b, vec):
        """adaptive regular steps along the straight segment a -> b (no charts at singular points)"""
        P = self.P
        seg = b - a
        segf = cfloat(seg)
        Ltot = abs(segf)
        tau = 0.0
        while tau < 1.0:
            rem = (1.0 - tau) * Ltot
            curz = a + seg * arb(tau)
            curf = cfloat(curz)
            rho = P.nearest(curf)
            h = min(self.theta * rho, rem)
            nmul = 1
            for attempt in range(16):
                tnew = min(1.0, tau + h / Ltot)
                if rem - h < 1e-13 * Ltot:
                    tnew = 1.0
                hvec = seg * (arb(tnew) - arb(tau))
                new, tail, holtay, N = self.step_regular(curz, hvec, vec, rho, nmul)
                scale = arb(1)
                for v in new:
                    scale = scale.max(abs(v))
                if tail < self.tol * scale or attempt == 15:
                    break
                if nmul < 16:
                    nmul *= 2
                else:
                    h = 0.5 * h
                    nmul = 2
            self.err += tail
            self.commit_regular(curz, hvec, holtay)
            self.log.append(("reg", curf, cfloat(hvec), N))
            vec = new
            tau = tnew
        return vec

    # ---- pass through (or start at, or end at) a singular point or infinity
    def pass_singular(self, idx, entry, exit_, C0, hol_entry=None, mat_entry=None):
        """entry = (h_in, theta_in, vec) or None (then C0 = constants of the regularised base);
        exit_  = (h_out, theta_out) or None;  h = t - c (finite centre) or 1/t (infinity).
        hol_entry: for a base chart, one (h, theta) per holonomic atom: the point where it is known (None: local);
        mat_entry: for a base chart, one (h, theta) per matrix atom.
        Returns (C, vec_out)."""
        P = self.P
        inf = idx == "inf"
        rho = P.chart_radius(idx)
        rmax = 0.0
        for pt in (entry, exit_) + tuple(hol_entry or ()) + tuple(mat_entry or ()):
            if pt is not None:
                rmax = max(rmax, abs(cfloat(pt[0])) / rho)
        N = max(nterms(rmax, self.digits, extra=2.0 * math.log(10)), self.nmin)
        if entry is None and inf:
            raise ValueError("a base point at infinity is not supported yet")

        def point(h, th):
            L = acb(abs(h).log(), th)
            return L.exp(), L

        c = None if inf else P.sing[idx]
        if entry is not None:
            S_in, L_in = point(entry[0], entry[1])
        if exit_ is not None:
            S_out, L_out = point(exit_[0], exit_[1])

        def rest(rp, S):
            d = acb(0)
            for i, m in rp.roots:
                if inf:
                    d = d + m * (1 - P.sing[i] * S).log()
                elif i != idx:
                    d = d + m * (1 + S / (c - P.sing[i])).log()
            return d

        # ---- the power atoms: p_j = S^mu * exp(l0) * unit(S)
        mus, l0 = [], []
        for j, rp in enumerate(P.rads):
            mu = -rp.deg if inf else rp.mult(idx)
            mus.append(mu)
            if entry is not None:
                l0.append(self.logs[j] - mu * L_in - rest(rp, S_in))
            else:
                # base point: principal value just after the base along the exit direction
                q0 = P._shift(rp, c, idx, 1).coeffs()[0]
                th = exit_[1]
                dd = (acb(0, 1) * th).exp()
                l0.append(acb(abs(q0).log(), carg(q0 * dd ** mu) - mu * th))
        new_logs = None
        if exit_ is not None:
            new_logs = [mus[j] * L_out + l0[j] + rest(rp, S_out) for j, rp in enumerate(P.rads)]

        def build(NW, probe=None):
            ch = Chart(NW)
            NS = NW + 4
            units = {}
            holgps = {}
            for a, at in enumerate(P.hol):
                if inf or at.lead.mult(idx) > 0:
                    basis, labels = frobenius_basis_labeled(at, P, idx, ch)
                else:
                    basis = []
                    labels = None           # Taylor basis: psi^(q) = delta_qb at the centre
                    for b in range(at.r):
                        W = [acb(1) if q == b else acb(0) for q in range(at.r)]
                        basis.append(ch.mono(0, at.taylor(P, c, NW + 2, W)))

                def dt(A):
                    D = ch.deriv(A)
                    if inf:                     # d/dt = -S^2 d/dS
                        D = {kk: (v, [-x for x in cc]) for kk, (v, cc) in ch.shiftpow(D, 2).items()}
                    return D
                ders = [basis]
                for q in range(at.r - 1):
                    ders.append([dt(A) for A in ders[-1]])
                if entry is None and at.local:
                    # normalised at this (base) point by its Frobenius coefficients (2.5)
                    if labels is None:
                        Cv = list(at.values_at_regular())
                    else:
                        Cv = [acb(0)] * len(basis)
                        for x, j, cf in at.local_coefs():
                            b = _match_label((x, j), labels)
                            Cv[b] = Cv[b] + cf
                else:
                    if entry is not None:
                        Sm, Lm = S_in, L_in
                    else:
                        Sm, Lm = point(hol_entry[a][0], hol_entry[a][1])
                    M = acb_mat(at.r, at.r, [ch.eval(ders[q][b], Lm, Sm)
                                             for q in range(at.r) for b in range(at.r)])
                    Cv = M.solve(acb_mat(at.r, 1, list(self.holW[a])))
                    Cv = [Cv[b, 0] for b in range(at.r)]
                    # a basis solution whose share is below the working accuracy is absent (for example
                    # the logarithmic solution when the function is regular at this point)
                    share = [abs(Cv[b]) * abs(M[0, b]) for b in range(at.r)]
                    big = arb(0)
                    for x in share:
                        big = big.max(x)
                    thr = big * self.tol * 100       # the constants are known to the truncation error
                    Cv = [acb(0) if share[b] < thr else Cv[b] for b in range(at.r)]
                for q in range(at.r):
                    tot = {}
                    for b in range(at.r):
                        if not (Cv[b] == 0):
                            ch.add(tot, ders[q][b], Cv[b])
                    holgps[(a, q)] = tot
            # matrix atoms: local fundamental matrix, matched to the values at the entry of the chart
            matgps = {}
            for a, at in enumerate(P.mat):
                basis, nf = at.local_basis_nf(P, idx, ch)
                r_, cc = at.r, at.c
                Wm = acb_mat(r_, cc, [self.matW[a][i][j] for i in range(r_) for j in range(cc)])
                if entry is None and at.local:
                    # normalised at this (base) point: the coefficients are given (2.5)
                    if nf is None:
                        raise ValueError("matrix atom normalised at a singular point: the system must have a simple "
                                         "pole there (no shearing)")
                    Cm = nf * Wm
                    Cl = [[Cm[b, j] for j in range(cc)] for b in range(r_)]
                    for j in range(cc):
                        # rounding noise of P^-1 C (a column inside one generalised eigenspace) is dropped
                        big = arb(0)
                        for b in range(r_):
                            big = big.max(abs(Cl[b][j]))
                        thr = big * arb(2) ** (-(ctx.prec - 30))
                        for b in range(r_):
                            if abs(Cl[b][j]) < thr:
                                Cl[b][j] = acb(0)
                else:
                    if entry is not None:
                        Sm, Lm = S_in, L_in
                    else:
                        Sm, Lm = point(mat_entry[a][0], mat_entry[a][1])
                    Bv = acb_mat(r_, r_, [ch.eval(basis[b][i], Lm, Sm) for i in range(r_) for b in range(r_)])
                    try:
                        Cm = Bv.solve(Wm)
                    except ZeroDivisionError:
                        raise ValueError("matrix atom: the local solutions are not independent at the entry of the "
                                         "chart")
                    colsz = []
                    for b in range(r_):
                        sz = arb(0)
                        for i in range(r_):
                            sz = sz.max(abs(Bv[i, b]))
                        colsz.append(sz)
                    Cl = [[Cm[b, j] for j in range(cc)] for b in range(r_)]
                    for j in range(cc):
                        # a local solution whose share is below the working accuracy is absent (as for scalar atoms)
                        share = [abs(Cl[b][j]) * colsz[b] for b in range(r_)]
                        big = arb(0)
                        for x in share:
                            big = big.max(x)
                        thr = big * self.tol * 100
                        for b in range(r_):
                            if share[b] < thr:
                                Cl[b][j] = acb(0)
                for i in range(r_):
                    for j in range(cc):
                        tot = {}
                        for b in range(r_):
                            if not (Cl[b][j] == 0):
                                ch.add(tot, basis[b][i], Cl[b][j])
                        matgps[(a, i, j)] = _strip_lead(tot)
            # probe: the kernels with few terms only, from the atoms matched with all terms (their pole orders)
            holk, matk = holgps, matgps
            if probe is not None and probe < NW:
                cha = ch
                ch = Chart(probe)
                ch.reps.update(cha.reps)
                NS = probe + 4
                tr = lambda A: {kk: (v, cc[:probe - v]) for kk, (v, cc) in A.items() if probe - v > 0}
                holk = {k: tr(A) for k, A in holgps.items()}
                matk = {k: tr(A) for k, A in matgps.items()}
            # kernels; the rational part of a term (key rid), its product with powers and every product with
            # atoms are computed once per chart (2.4)
            ratc = {}
            prec_ = {}
            upows = {}
            apows = {}

            def termsum(terms):
                tot = {}
                for coef, numc, den, pw, hl, ml, rid in terms:
                    key = (rid, tuple((j, e if isinstance(e, Fraction) else _tokkey(e)) for j, e in pw))
                    term = prec_.get(key)
                    if term is None:
                        base = ratc.get(rid)
                        if base is None:
                            if inf:
                                f = acb_series(list(reversed(numc)), NS)
                                f = f * (P._unit_series(P._unit_inf(den, NS), NS) * den.lc).inv()
                                E = Fraction(den.deg - (len(numc) - 1) - 2)
                                pref = acb(-1)
                            else:
                                f = P._numer(numc, c, NS) if len(numc) > 1 else acb_series([numc[0]], NS)
                                f = f * P._shift(den, c, idx, NS).inv()
                                E = Fraction(-den.mult(idx))
                                pref = acb(1)
                            base = ratc[rid] = (f, E, pref)
                        f, E, pref = base
                        for j, e in pw:
                            ke = (j, e if isinstance(e, Fraction) else _tokkey(e))
                            u = upows.get(ke)
                            if u is None:
                                g = units.get(j)
                                if g is None:
                                    g = units[j] = (P._unit_inf(P.rads[j], NS) if inf
                                                    else P._unit(P.rads[j], c, idx, NS))
                                u = upows[ke] = (P._upow(g, e, NS), (to_acb(e) * l0[j]).exp())
                            f = f * u[0]
                            pref = pref * u[1]
                            E = eadd(E, emul(e, mus[j]))
                        term = prec_[key] = ch.mono(E, (f * pref).coeffs())
                    for a, d, n in hl:
                        key = key + (("h", a, d, n),)
                        t2 = prec_.get(key)
                        if t2 is None:
                            hp = apows.get(("h", a, d, n))
                            if hp is None:
                                hp = apows[("h", a, d, n)] = ch.power(holk[(a, d)], n)
                            t2 = prec_[key] = ch.mul(term, hp)
                        term = t2
                    for a, i, j, n in ml:
                        key = key + (("m", a, i, j, n),)
                        t2 = prec_.get(key)
                        if t2 is None:
                            mp = apows.get(("m", a, i, j, n))
                            if mp is None:
                                mp = apows[("m", a, i, j, n)] = ch.power(matk[(a, i, j)], n)
                            t2 = prec_[key] = ch.mul(term, mp)
                        term = t2
                    ch.add(tot, term, None if coef == 1 else coef)
                return tot

            kern = {}
            for l in P.used_letters:
                tot = termsum(P.letters[l])
                if P.letden[l] is not None:
                    tot = ch.mul(tot, ch.inv(termsum(P.letden[l])))
                kern[l] = tot
            return ch, kern, (holgps, matgps)

        def ratmul(ch, rf, z):
            """(rational letter) * z in the chart: the pole at the centre is a shift of the exponent,
            the other linear factors are divided out of every component of z"""
            f, numc, den = rf
            va = -den.mult(idx)
            out = {}
            for kk, (vb, cb) in z.items():
                v = va + vb
                L = ch.NW - v
                if L <= 0 or not cb:
                    continue
                ser = acb_series(cb[:L], L)
                for q, m in den.roots:
                    if q == idx:
                        continue
                    lin = acb_series([c - P.sing[q], 1], L)
                    for _ in range(m):
                        ser = ser / lin
                if numc is not None:
                    ser = ser * P._numer(numc, c, L)
                if not (f == 1):
                    ser = ser * f
                out[kk] = (v, ser.coeffs())
            return out

        def core(N):
            NW = N + 4
            # a kernel with a pole of order p > 1 at the centre costs p - 1 terms of every state above it; the series
            # are lengthened by the largest sum of these costs along a chain of the (nilpotent) state graph.
            # (Release 2.3 lengthened by n * (p_max - 1), the worst case of this sum.)  The pole orders do not depend
            # on the length of the series: a short probe gives them (2.4; before, a full build was made twice).
            probe = 8 if NW > 8 else None
            ch, kern, (holgps, matgps) = build(NW, probe=probe)
            pl = {}
            for l in kern:
                p = 0
                for (key, k), (v, cc) in kern[l].items():
                    p = max(p, -v)
                pl[l] = p
            extra = 0
            if max(list(pl.values()) + [0]) > 1:
                deficit = [0] * P.n
                for i in range(P.n):
                    dmx = 0
                    for l, combo in P.rows[i]:
                        w = max(pl.get(l, 0) - 1, 0)
                        for j, _ in combo:
                            dmx = max(dmx, deficit[j] + w)
                    deficit[i] = dmx
                extra = max(deficit)
            if probe is not None or extra > 0:
                NW = NW + extra
                ch, kern, (holgps, matgps) = build(NW)
            Y = [None] * P.n
            C = [None] * P.n
            for i in range(P.n):
                if not P.rows[i]:
                    C[i] = entry[2][i] if entry is not None else C0[i]
                    Y[i] = ch.const(C[i])
                    continue
                g = {}
                for l, combo in P.rows[i]:
                    if not kern[l]:
                        continue
                    if len(combo) == 1 and combo[0][1] == 1:
                        z = Y[combo[0][0]]
                    else:
                        z = {}
                        for j, cf in combo:
                            ch.add(z, Y[j], num(cf))
                    rf = None if inf else P.ratfast.get(l)
                    ch.add(g, ch.mul(kern[l], z) if rf is None else ratmul(ch, rf, z))
                I = ch.integrate(g)
                if entry is not None:
                    C[i] = entry[2][i] - ch.eval(I, L_in, S_in)
                else:
                    C[i] = C0[i]
                ch.add(I, ch.const(C[i]))
                Y[i] = I
            vec_out = None
            holnew = None
            tail = arb(0)
            scale = arb(1)
            if exit_ is not None:
                vec_out = [ch.eval(Y[i], L_out, S_out) for i in range(P.n)]
                for v in vec_out:
                    scale = scale.max(abs(v))
                holnew = [[ch.eval(holgps[(a, q)], L_out, S_out) for q in range(at.r)]
                          for a, at in enumerate(P.hol)]
                holnew = (holnew, [[[ch.eval(matgps[(a, i, j)], L_out, S_out) for j in range(at.c)]
                                    for i in range(at.r)] for a, at in enumerate(P.mat)])
            # matrix atoms: their size (entry and exit values) for a relative truncation test
            msz = {}
            for a, at in enumerate(P.mat):
                sz = arb(0)
                for row in self.matW[a]:
                    for x in row:
                        sz = sz.max(abs(x))
                if holnew is not None:
                    for row in holnew[1][a]:
                        for x in row:
                            sz = sz.max(abs(x))
                msz[a] = sz
            # truncation: last terms at the largest |S| used
            for pt, Lp in ((entry, L_in if entry is not None else None),
                           (exit_, L_out if exit_ is not None else None)):
                if pt is None:
                    continue
                sf = float(abs(pt[0]).mid())
                lf = max(1.0, abs(cfloat(Lp)))
                for i in range(P.n):
                    tail = tail.max(ch.tail(Y[i], sf, lf, N))
                for kk in holgps:
                    tail = tail.max(ch.tail(holgps[kk], sf, lf, N))
                for (a, i, j), ser in matgps.items():
                    if msz[a] > 0:
                        tail = tail.max(ch.tail(ser, sf, lf, N) / msz[a] * scale)
            return C, vec_out, holnew, tail / (1.0 - min(rmax, 0.999)), scale, (ch, Y)

        for attempt in range(5):
            try:
                C, vec_out, holnew, tail, scale, chy = core(N)
            except NoConvergence:
                raise
            except ValueError:
                # with too few terms a basis solution that is absent may look present
                if attempt == 4:
                    raise
                N = 2 * N
                continue
            if tail < self.tol * scale:
                break
            if attempt == 4:
                raise NoConvergence("the series of the chart do not converge at the requested point")
            N = 2 * N               # slow convergence (entire kernel or hidden singularity)
        self.err += tail
        if exit_ is not None:
            self.logs = new_logs
            for a in range(len(P.hol)):
                self.holW[a] = holnew[0][a]
            for a in range(len(P.mat)):
                self.matW[a] = holnew[1][a]
        self.log.append(("sing", idx, None if inf else P.singf[idx], N))
        self.last_chart = chy
        return C, vec_out

    # ---- the path
    def chart_series(self, phi, order):
        """the series of the states in the last singular chart, in the variable u = S exp(-i phi):
        for every state a list of (exponent, power of log u, coefficient), exponents up to order.
        S^e log^k S = exp(i phi e) u^e (log u + i phi)^k."""
        ch, Y = self.last_chart
        iphi = acb(0, 1) * phi
        out = []
        for A in Y:
            byexp = {}
            for (key, k), (v, cs) in A.items():
                for m, c in enumerate(cs):
                    if c == 0:
                        continue
                    n = v + m
                    e = ch.reps[key] + n if isinstance(ch.reps[key], Fraction) else None
                    lab = ("q", e) if e is not None else (key, n)
                    ex = to_acb(e) if e is not None else to_acb(ch.reps[key]) + n
                    if float(ex.real.mid()) > order + 1e-9:
                        continue
                    byexp.setdefault(lab, (e if e is not None else ex, ex, {}))[2][k] = c
            terms = []
            for lab, (eshow, ex, ck) in byexp.items():
                ph = (iphi * ex).exp()
                kmax = max(ck)
                for j in range(kmax + 1):
                    tot = acb(0)
                    for k, c in ck.items():
                        if k >= j:
                            tot = tot + c * math.comb(k, j) * iphi ** (k - j)
                    tot = tot * ph
                    if not (tot == 0):
                        terms.append((eshow, j, tot))
            terms.sort(key=lambda z: (float(to_acb(z[0]).real.mid()), float(to_acb(z[0]).imag.mid()), z[1]))
            out.append(terms)
        return out

    def taylor_series(self, c, vec, order):
        """Taylor series of the states at a regular point c: lists of (exponent, 0, coefficient)"""
        rho = self.P.nearest(cfloat(c))
        self.step_regular(c, acb(0), vec, rho, nforce=order + 1)
        out = []
        for A in self.last_taylor:
            cs = A.coeffs()
            out.append([(Fraction(m), 0, x) for m, x in enumerate(cs[:order + 1]) if not (x == 0)])
        return out

    def run(self, path, init=None, init_logs=None, series=None):
        """init: values of the states at the base point (default: 1 for states without rows,
        0 otherwise).  At a singular base point they are the constants of its chart.
        init_logs: values of log p_j at a regular base point (default: principal)."""
        P = self.P
        path = list(path)
        if series is not None:
            self.nmin = series + 8
        inf_dir = None
        if isinstance(path[-1], str) and path[-1].startswith("inf"):
            tok = path[-1]
            inf_dir = num(tok[4:]) if len(tok) > 4 else acb(1)
            inf_dir = inf_dir / abs(inf_dir)
            path = path[:-1]
        pts = [num(z) for z in path]
        if inf_dir is not None:
            af = cfloat(pts[-1])
            dfl = cfloat(inf_dir)
            RF = max(2.02 * P.Rmax / self.theta, 1.01 * abs(af), 1.0)
            pr = (af * dfl.conjugate()).real
            lam = -pr + math.sqrt(pr * pr - abs(af) ** 2 + RF * RF)
            pts.append(pts[-1] + inf_dir * arb(lam))        # far point on the ray
        nodes = []
        for q, z in enumerate(pts):
            i = self.sing_index(z)
            nodes.append((P.sing[i] if i is not None else z, i, q))
        full = [nodes[0]]
        for a, b in zip(nodes[:-1], nodes[1:]):
            af, bf = cfloat(a[0]), cfloat(b[0])
            seg = bf - af
            onleg = []
            for i, w in enumerate(P.singf):
                if i == a[1] or i == b[1]:
                    continue
                tau = ((w - af) * seg.conjugate()).real / abs(seg) ** 2
                if 0.0 < tau < 1.0 and abs(w - (af + tau * seg)) < 1e-12 * max(1.0, abs(seg)):
                    onleg.append((tau, i))
            for tau, i in sorted(onleg):
                full.append((P.sing[i], i, None))
            full.append(b)
        nodes = full
        res = Result()
        n = P.n
        if init is None:
            vec = [acb(1) if not P.rows[i] else acb(0) for i in range(n)]
        else:
            vec = [num(x) for x in init]
        node_values = [None] * len(pts)
        node_values[0] = list(vec)
        C = None
        cur, cur_idx = nodes[0][0], nodes[0][1]
        # holonomic and matrix atoms: values at the base point, or at a point of the first leg, or (local) their
        # coefficients in the local basis at the base point
        self.holW = []
        for at in P.hol:
            if not at.local:
                self.holW.append([num(v) for v in at.values])
            elif cur_idx is None:
                self.holW.append(at.values_at_regular())
            else:
                self.holW.append([acb(0)] * at.r)       # set at the exit of the base chart
        self.matW = [[list(row) for row in at.W0] for at in P.mat]
        hol_entry = None
        mat_entry = None
        if cur_idx is None:
            self.logs = ([num(x) for x in init_logs] if init_logs is not None
                         else self.principal_logs(cur))
            for at in P.hol:
                if fabs(num(at.point) - cur) > 1e-30 * max(1.0, fabs(cur)):
                    raise ValueError("the values of a holonomic kernel must be given at the base "
                                     "point of the path")
            for at in P.mat:
                if fabs(at.pt - cur) > 1e-30 * max(1.0, fabs(cur)):
                    raise ValueError("the values of a matrix atom must be given at the base point of the path")
        else:
            C = list(vec)
            if P.hol:
                # every holonomic atom at its own point of the first leg (2.5; before: all at the first atom's point)
                hol_entry = []
                for at in P.hol:
                    if at.local:
                        if fabs(num(at.point) - cur) > 1e-30 * max(1.0, fabs(cur)):
                            raise ValueError("a holonomic atom normalised at a point (local) must be given at the "
                                             "base point of the path")
                        hol_entry.append(None)
                    else:
                        hol_entry.append(num(at.point) - cur)
            if P.mat:
                mat_entry = []
                for at in P.mat:
                    if at.local:
                        # normalised at the base point itself (2.5)
                        if fabs(at.pt - cur) > 1e-30 * max(1.0, fabs(cur)):
                            raise ValueError("a matrix atom normalised at a point (local) must be given at the base "
                                             "point of the path")
                        mat_entry.append(None)
                    else:
                        mat_entry.append(at.pt - cur)
        pending_entry = None
        for k in range(1, len(nodes)):
            b, b_idx, b_q = nodes[k]
            a, a_idx, a_q = nodes[k - 1]
            seg = b - a
            segf = cfloat(seg)
            Ltot = abs(segf)
            d = seg / abs(seg)
            tau = 0.0
            if a_idx is not None:
                rhoA = P.nearest(P.singf[a_idx], skip=a_idx)
                hA = min(self.theta * rhoA, Ltot * (0.5 if b_idx is not None else 1.0))
                tau = hA / Ltot
                hvec = seg * arb(tau)
                th_out = carg(acb(d))
                if pending_entry is None:
                    he = ([None if h_ is None else (h_, th_out) for h_ in hol_entry] if hol_entry is not None
                          else None)
                    me = ([None if h_ is None else (h_, th_out) for h_ in mat_entry] if mat_entry is not None
                          else None)
                    for shrink in range(40):
                        try:
                            Cn, vec = self.pass_singular(a_idx, None, (hvec, th_out), C, hol_entry=he,
                                                         mat_entry=me)
                            break
                        except NoConvergence:
                            if shrink == 39:
                                raise
                            tau = 0.5 * tau
                            hvec = seg * arb(tau)
                else:
                    h_in, d_in, vec_in = pending_entry
                    a_in = carg(acb(-d_in))
                    two_pi = 2 * arb.pi()
                    diff = th_out - a_in
                    df = float(diff.mid())
                    if self.bow == "below":       # arg increases: theta_in in [theta_out - 2pi, theta_out)
                        while df <= 0:
                            df += 2 * math.pi
                            diff = diff + two_pi
                        while df > 2 * math.pi:
                            df -= 2 * math.pi
                            diff = diff - two_pi
                    else:
                        while df >= 0:
                            df -= 2 * math.pi
                            diff = diff - two_pi
                        while df < -2 * math.pi:
                            df += 2 * math.pi
                            diff = diff + two_pi
                    th_in = th_out - diff
                    # only th_out - th_in matters; a common shift by 2 pi k keeps |log S| small in the chart, where
                    # the local solutions carry powers of log S (2.4)
                    kshift = round(float(((th_in + th_out) / 2).mid()) / (2 * math.pi))
                    if kshift:
                        th_in = th_in - two_pi * kshift
                        th_out = th_out - two_pi * kshift
                    for shrink in range(40):
                        try:
                            Cn, vec = self.pass_singular(a_idx, (h_in, th_in, vec_in), (hvec, th_out), None)
                            break
                        except NoConvergence:
                            if shrink == 39:
                                raise
                            tau = 0.5 * tau
                            hvec = seg * arb(tau)
                    pending_entry = None
                    if a_q is not None:
                        node_values[a_q] = list(Cn)
            while True:
                rem = (1.0 - tau) * Ltot
                curz = a + seg * arb(tau)
                if b_idx is not None:
                    rhoB = P.nearest(P.singf[b_idx], skip=b_idx)
                    if rem <= self.theta * rhoB * (1 + 1e-12):
                        pending_entry = (curz - b, d, vec)
                        break
                if rem <= 1e-15 * Ltot:
                    break
                curf = cfloat(curz)
                rho, si = P.nearest(curf, index=True)
                if P.Rmax > 0 and abs(curf) > 2.0 * P.Rmax / self.theta:
                    # far outside all singular points: one step in the chart at infinity
                    Rb = P.Rmax / self.theta
                    dfl = segf / Ltot
                    pr = (curf * dfl.conjugate()).real
                    disc = pr * pr - abs(curf) ** 2 + Rb * Rb
                    lam = rem if (pr >= 0 or disc < 0) else min(rem, -pr - math.sqrt(disc))
                    if lam > 2.0 * self.theta * rho:
                        tnew = min(1.0, tau + lam / Ltot)
                        if rem - lam < 1e-13 * Ltot:
                            tnew = 1.0
                        h_in = 1 / curz
                        h_out = 1 / (a + seg * arb(tnew))
                        th_o = carg(h_out)
                        th_i = th_o - carg(h_out / h_in)
                        try:
                            _, vec = self.pass_singular("inf", (h_in, th_i, vec), (h_out, th_o), None)
                            tau = tnew
                            if tau >= 1.0:
                                break
                            continue
                        except ValueError:
                            pass            # no chart at infinity: regular steps instead
                if si is not None and si != b_idx:
                    # deep inside the chart of a nearby singular point: one step in that chart
                    R = self.theta * P.nearest(P.singf[si], skip=si)
                    if rho < 0.5 * R:
                        dfl = segf / Ltot
                        w = curf - P.singf[si]
                        pr = (w * dfl.conjugate()).real
                        lam = -pr + math.sqrt(max(pr * pr - abs(w) ** 2 + R * R, 0.0))
                        lam = min(lam, rem)
                        if lam > 2.0 * self.theta * rho:
                            tnew = min(1.0, tau + lam / Ltot)
                            if rem - lam < 1e-13 * Ltot:
                                tnew = 1.0
                            h_in = curz - P.sing[si]
                            h_out = a + seg * arb(tnew) - P.sing[si]
                            th_o = carg(h_out)
                            th_i = th_o - carg(h_out / h_in)
                            try:
                                _, vec = self.pass_singular(si, (h_in, th_i, vec), (h_out, th_o), None)
                                tau = tnew
                                if tau >= 1.0:
                                    break
                                continue
                            except ValueError:
                                pass            # no chart at that point: regular steps instead
                h = min(self.theta * rho, rem)
                # adaptive: if the series has not converged, first take more terms (entire kernels,
                # slow convergence), then shorten the step (hidden singularity)
                nmul = 1
                for attempt in range(16):
                    tnew = min(1.0, tau + h / Ltot)
                    if rem - h < 1e-13 * Ltot:
                        tnew = 1.0
                    hvec = seg * (arb(tnew) - arb(tau))
                    new, tail, holtay, N = self.step_regular(curz, hvec, vec, rho, nmul)
                    scale = arb(1)
                    for v in new:
                        scale = scale.max(abs(v))
                    if tail < self.tol * scale or attempt == 15:
                        break
                    if nmul < 16:
                        nmul *= 2
                    else:
                        h = 0.5 * h
                        nmul = 2
                self.err += tail
                self.commit_regular(curz, hvec, holtay)
                self.log.append(("reg", curf, cfloat(hvec), N))
                vec = new
                tau = tnew
                if tau >= 1.0:
                    break
            if b_idx is not None and k == len(nodes) - 1:
                h_in, d_in, vec_in = pending_entry
                th_in = carg(acb(-d_in))
                for shrink in range(40):
                    try:
                        Cn, _ = self.pass_singular(b_idx, (h_in, th_in, vec_in), None, None)
                        break
                    except NoConvergence:
                        if shrink == 39:
                            raise
                        vec_in = self.walk_regular(b + h_in, b + h_in / 2, vec_in)
                        h_in = h_in / 2
                vec = Cn
                res.regularised_end = True
                self.logs = None
            if b_idx is None and b_q is not None:
                node_values[b_q] = list(vec)
        if inf_dir is not None:
            F = pts[-1]
            Cn, _ = self.pass_singular("inf", (1 / F, -carg(F), vec), None, None)
            vec = Cn
            res.regularised_end = True
            self.logs = None
        if series is not None:
            # the local series at the end of the path (at the base point, if the path is one point)
            if inf_dir is not None:
                res.series = ("inf", self.chart_series(-carg(inf_dir), series))
            elif len(nodes) == 1 and cur_idx is not None:
                he = ([None if h_ is None else (h_, arb(0)) for h_ in hol_entry] if hol_entry is not None
                      else None)
                me = ([None if h_ is None else (h_, arb(0)) for h_ in mat_entry] if mat_entry is not None
                      else None)
                rho0 = min(P.nearest(P.singf[cur_idx], skip=cur_idx), 1.0)
                self.pass_singular(cur_idx, None, (acb(arb(rho0) * arb(2) ** (-10)), arb(0)), C, hol_entry=he,
                                   mat_entry=me)
                res.series = ("base", self.chart_series(arb(0), series))
            elif len(nodes) > 1 and nodes[-1][1] is not None:
                res.series = ("sing", self.chart_series(th_in, series))
            else:
                res.series = ("reg", self.taylor_series(nodes[-1][0], vec, series))
        node_values[-1] = list(vec)
        res.values = vec
        res.node_values = node_values
        res.logs = self.logs
        res.holW = self.holW
        # the matrix atoms at the end of the path (as the user sees them), for the next piece of a path with corners
        res.matW = (None if res.regularised_end else
                    [at.user_values(W) for at, W in zip(P.mat, self.matW)])
        rad = arb(0)
        for v in vec:
            rad = rad.max(v.real.rad()).max(v.imag.rad())
        res.error = (self.err + rad).upper()
        res.log10_error = float((res.error + arb(10) ** (-10 ** 6)).log().mid()) / math.log(10)
        res.steps = self.log
        res.prec = P.prec
        return res


# --------------------------------------------------------------------------- letters and states
def rat(a):
    """letter 1/(t-a)"""
    if isinstance(a, int):
        return [(1, [1], [-a, 1], [])]
    if _is_rat_token(a):
        q = _fmpq(a)
        return [(1, [int(q.q)], [-int(q.p), int(q.q)], [])]
    if isinstance(a, (str, tuple, list)):
        # kept as a token: it is read at the working precision of the evaluation
        return [(-1, [1], [a, -1], [])]
    z = num(a)
    return [(1, [1], [-z, acb(1)], [])]


def root(j):
    """letter 1/sqrt(p_j)"""
    return [(1, [1], [1], [(j, MHALF)])]


def comb(a, j):
    """letter 1/((t-a) sqrt(p_j))"""
    r = rat(a)[0]
    return [(r[0], r[1], r[2], [(j, MHALF)])]


def ker(numc, denc, rj=(), coef=1, pows=(), hols=(), mats=()):
    """letter coef * N(t)/D(t) * prod_{j in rj} p_j^(-1/2) * prod p_j^e * prod (psi_a^(d))^n * prod Y_a[i][j]^n
    (mats: (matrix atom a, i, j, n))"""
    pw = [(j, MHALF) for j in rj] + [(j, e) for j, e in pows]     # exponents are read in Problem
    if mats:
        return [(coef, numc, denc, pw, list(hols), list(mats))]
    return [(coef, numc, denc, pw, list(hols))]


def word_rows(word_letters):
    """rows of the companion system of one word; word_letters = letter indices, leftmost
    outermost.  State k = suffix of length k; the word is the last state."""
    n = len(word_letters)
    rows = [[]]
    for k in range(1, n + 1):
        rows.append([(word_letters[n - k], [(k - 1, 1)])])
    return rows


def trie_rows(words):
    """rows for a set of words sharing suffixes.  Returns (rows, index of each word)."""
    states = {(): 0}
    rows = [[]]
    idx = []
    for w in words:
        w = tuple(w)
        for k in range(1, len(w) + 1):
            suf = w[len(w) - k:]
            if suf not in states:
                states[suf] = len(rows)
                rows.append([(suf[0], [(states[suf[1:]], 1)])])
        idx.append(states[w])
    return rows, idx


def system_rows(mats, dim, order):
    """States of  dg/dt = eps * sum_l M_l k_l(t) g,  g = sum_k eps^k g_k.
    State index of (component a, order k) is k*dim + a; init[k*dim + a] = g_k[a] at the base."""
    rows = [[] for _ in range(dim)]
    for k in range(1, order + 1):
        for a in range(dim):
            r = []
            for l, M in enumerate(mats):
                combo = [((k - 1) * dim + b, M[a][b]) for b in range(dim) if M[a][b] != 0]
                if combo:
                    r.append((l, combo))
            rows.append(r)
    return rows


def evaluate(radicands, letters, rows, path, digits=30, theta=0.25, bow="below",
             guard_bits=64, verbose=False, init=None, hol=(), init_logs=None, series=None, mat=()):
    """mat: matrix atoms, MatAtom objects or tuples / dicts of its arguments (A, d, point, values[, adjoint])"""
    prec = int(digits * LOG2_10) + guard_bits
    old = ctx.prec
    oldcap = ctx.cap
    try:
        ctx.cap = 10 ** 8
        ctx.prec = prec
        atoms = [h if isinstance(h, HolAtom) else (HolAtom(**h) if isinstance(h, dict) else HolAtom(*h)) for h in hol]
        matoms = [m if isinstance(m, MatAtom) else (MatAtom(**m) if isinstance(m, dict) else MatAtom(*m))
                  for m in mat]
        P = Problem(radicands, letters, rows, prec, hol=atoms, mat=matoms)
        ev = Evaluator(P, digits, theta=theta, bow=bow, verbose=verbose)
        res = ev.run(path, init=init, init_logs=init_logs, series=series)
    finally:
        ctx.prec = old
        ctx.cap = oldcap
    return res


def G(word, path, radicands=(), digits=30, **kw):
    """word: list of letters (each a list of terms, see rat/root/comb/ker).  Returns (acb, info)."""
    letters = list(word)
    rows = word_rows(list(range(len(letters))))
    res = evaluate(list(radicands), letters, rows, path, digits=digits, **kw)
    return res.values[-1], res


# --------------------------------------------------------------------------- text interface
class _Tok:
    def __init__(self, text):
        self.t = text.split()
        self.i = 0

    def more(self):
        return self.i < len(self.t)

    def peek(self):
        return self.t[self.i]

    def next(self):
        x = self.t[self.i]
        self.i += 1
        return x

    def int(self):
        return int(self.next())

    def key(self, name):
        k = self.next()
        if k != name:
            raise ValueError("expected '%s', found '%s'" % (name, k))

    def poly(self):
        d = self.int()
        return [self.next() for _ in range(d + 1)]

    def polyf(self):
        nf = self.int()
        return ("F", [(self.int(), self.poly()) for _ in range(nf)])


def parse_request(text):
    """Token format (whitespace separated):
       digits D theta TH bow below|above guard GB
       nrad R   R x POLYF                                   base polynomials p_j
       [nhol H  H x ( r  (r+1) x POLY  point  r values )]   holonomic kernels: sum_i P_i psi^(i) = 0,
                                                            values (psi, psi', ...) at the point
       nlet L   L x ( nterms  nterms x TERM   ndterms  ndterms x TERM )     numerator, denominator
                                                            (ndterms = 0: no denominator)
       nstate n n x ( nrows   nrows x ( letter nc  nc x ( j coef ) ) )
       npath np z0 .. z_{np-1}                               the last point may be inf or inf:direction
       [ninit n v0 .. v_{n-1}]                               values of the states at the base point
       [nlogs R l0 .. l_{R-1}]                               values of log p_j at the base point
       TERM  := coef POLY POLYF  np  np x ( j exponent )  nh  nh x ( atom order power )
       POLY  := deg c0 .. cdeg          POLYF := nfactors  nfactors x ( exponent POLY )
       numbers: integer | p/q | decimal | re,im"""
    T = _Tok(text)
    T.key("digits"); digits = T.int()
    T.key("theta"); theta = float(T.next())
    T.key("bow"); bow = T.next()
    T.key("guard"); guard = T.int()
    T.key("nrad"); rads = [T.polyf() for _ in range(T.int())]
    hol = []
    if T.peek() == "nhol":
        T.key("nhol")
        for _ in range(T.int()):
            r = T.int()
            cf = [T.poly() for _ in range(r + 1)]
            pt = T.next()
            vals = [T.next() for _ in range(r)]
            hol.append((cf, pt, vals))
    T.key("nlet")
    letters = []
    def read_terms():
        terms = []
        for _ in range(T.int()):
            coef = T.next()
            numc = T.poly()
            den = T.polyf()
            pw = [(T.int(), T.next()) for _ in range(T.int())]
            hl = [(T.int(), T.int(), T.int()) for _ in range(T.int())]
            terms.append((coef, numc, den, pw, hl))
        return terms
    for _ in range(T.int()):
        tn = read_terms()
        td = read_terms()
        letters.append(("Q", tn, td) if td else tn)
    T.key("nstate")
    rows = []
    for _ in range(T.int()):
        r = []
        for _ in range(T.int()):
            l = T.int()
            combo = []
            for _ in range(T.int()):
                j = T.int()
                c = T.next()
                combo.append((j, 1 if c == "1" else c))      # token: read at the working precision
            r.append((l, combo))
        rows.append(r)
    T.key("npath")
    path = [T.next() for _ in range(T.int())]
    init = None
    logs = None
    series = None
    while T.more():
        k = T.next()
        if k == "ninit":
            init = [T.next() for _ in range(T.int())] or None
        elif k == "nlogs":
            logs = [T.next() for _ in range(T.int())] or None
        elif k == "nseries":
            series = T.int()
        else:
            raise ValueError("unknown key '%s'" % k)
    return dict(radicands=rads, letters=letters, rows=rows, path=path, digits=digits,
                theta=theta, bow=bow, guard_bits=guard, init=init, hol=hol, init_logs=logs,
                series=series)


def serve(fin=None, fout=None):
    """Read requests terminated by a line END; answer
       OK n m / m*n lines 're im' (the n states at each of the m path points) /
       ERR log10(error) / STEPS k / ENDREG 1 (0: the path ends at a singular point) /
       LOGS R + R lines (log p_j at the end; LOGS 0 if undefined) /
       HOL H + H lines (psi, psi', ... of every holonomic kernel at the end) /
       DONE          or   FAIL message / DONE"""
    fin = fin or sys.stdin
    fout = fout or sys.stdout
    buf = []
    for line in fin:
        if line.strip() == "QUIT":
            break
        if line.strip() != "END":
            buf.append(line)
            continue
        text = "".join(buf)
        buf = []
        try:
            if text.startswith("FAST "):
                if __package__:
                    from .frobbridge import dispatch
                else:
                    from frobbridge import dispatch
                reply = dispatch(text[5:], parse_request)
                fout.write(reply + "\nDONE\n")
                fout.flush()
                continue
            req = parse_request(text)
            res = evaluate(**req)
            nd = req["digits"] + 8
            old = ctx.prec
            ctx.prec = res.prec
            out = ["OK %d %d" % (len(res.values), len(res.node_values))]
            for vec in res.node_values:
                for v in vec:
                    out.append("%s %s" % (v.real.str(nd, radius=False), v.imag.str(nd, radius=False)))
            out.append("ERR %.3f" % res.log10_error)
            out.append("STEPS %d" % len(res.steps))
            out.append("ENDREG %d" % (0 if res.regularised_end else 1))
            if res.logs is None:
                out.append("LOGS 0")
                out.append("HOL 0")
            else:
                out.append("LOGS %d" % len(res.logs))
                for v in res.logs:
                    out.append("%s %s" % (v.real.str(nd + 10, radius=False),
                                          v.imag.str(nd + 10, radius=False)))
                # the holonomic kernels at the end point: one line per atom, (psi, psi', ...)
                out.append("HOL %d" % len(res.holW))
                for W in res.holW:
                    out.append(" ".join("%s %s" % (v.real.str(nd + 10, radius=False),
                                                   v.imag.str(nd + 10, radius=False)) for v in W))
            if res.series is not None:
                # SERIES kind n / for every state: TERMS m / m lines: exponent (re im), power of
                # the logarithm, coefficient (re im); the variable is given by the kind
                kind, ser = res.series
                out.append("SERIES %s %d" % (kind, len(ser)))
                for terms in ser:
                    out.append("TERMS %d" % len(terms))
                    for e, j, c in terms:
                        if isinstance(e, Fraction):
                            es = "%d/%d 0" % (e.numerator, e.denominator)
                        else:
                            es = "%s %s" % (e.real.str(nd, radius=False), e.imag.str(nd, radius=False))
                        out.append("%s %d %s %s" % (es, j, c.real.str(nd, radius=False),
                                                    c.imag.str(nd, radius=False)))
            ctx.prec = old
        except Exception as e:           # report, never die
            out = ["FAIL %s: %s" % (type(e).__name__, str(e).replace("\n", " "))]
        out.append("DONE")
        fout.write("\n".join(out) + "\n")
        fout.flush()


if __name__ == "__main__":
    serve()
