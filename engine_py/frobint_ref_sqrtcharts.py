#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""
frobint_ref_sqrtcharts.py -- the first engine of FrobInt (Python + python-flint), kept as an
independent reference.

Evaluates iterated integrals over algebraic one-forms with any number of square roots,

    G(w_1,...,w_n; t0 -> t1) = Int_{t0}^{t1} k_{w1}(t) Int_{t0}^{t} k_{w2}(t') ...

and, more generally, nilpotent systems  dY_i/dt = sum_l k_l(t) sum_j c_ijl Y_j  along a path,
to any number of digits, by numerical Frobenius series in local charts of the curve.

Kernel of a letter:  sum over terms of   coef * N(t) / ( D(t) * prod_{j in S} sqrt(p_j(t)) ).

Charts:  t = c + s^m,  m = 2 when a radicand has a zero of odd order at c, else m = 1.
  regular centre : plain Taylor series (fast path, acb_series)
  singular centre: Laurent series in s with powers of log s; primitives without constant term
                   (shuffle regularisation, tangential base point d/ds)

Conventions
  * leftmost letter = outermost integration (as GiNaC G({a1,...,an},x)).
  * u_j = sqrt(p_j): principal value at a regular base point; at a base point where p_j vanishes,
    the principal value just after the base point along the path; then continued along the path.
  * base at a singular point: regularised, G(0; 0->x) = log x.
  * a singular point ON the path is crossed inside its chart, on the side given by bow:
    "below" = the path is displaced by -i0 times its direction (the point stays on the left).
"""
import math
import sys
import flint
from flint import acb, arb, acb_poly, acb_series, fmpq, fmpz, fmpz_poly, ctx

LOG2_10 = 3.3219280948873626


# --------------------------------------------------------------------------- numbers
def _is_rat_token(x):
    if isinstance(x, int):
        return True
    if isinstance(x, (list, tuple)):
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


def csqrt(z):
    """principal square root that is stable ON the cut: a ball whose imaginary part contains
    zero and whose real part is negative is treated as a negative real number (value +i sqrt|x|)."""
    re, im = z.real, z.imag
    if im.contains(0) and re < 0:
        w = (-re).sqrt()
        e = float((im.rad() / (2 * w)).upper()) if not (im == 0) else 0.0
        return acb(arb(0, e), w)
    return z.sqrt()


def carg(z):
    """principal argument, stable on the negative real axis (value +pi there)."""
    re, im = z.real, z.imag
    if im.contains(0) and re < 0:
        e = float((im.rad() / (-re)).upper()) if not (im == 0) else 0.0
        return arb.pi() + arb(0, e)
    return z.arg()


def rsqrt_series(f):
    """1/sqrt of a power series with the stable principal root of its constant term."""
    c0 = f.coeffs()[0]
    return (f * (1 / c0)).rsqrt() * (1 / csqrt(c0))


def fabs(z):
    return float(abs(z).mid()) if isinstance(z, (acb, arb)) else abs(z)


def cfloat(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


# --------------------------------------------------------------------------- polynomials
class RPoly:
    """polynomial kept in root form: lc * prod (t - r_i)^{m_i}; roots are indices into the
    table of singular points of the problem."""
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


def poly_roots(coeffs):
    """coeffs low -> high (tokens).  Returns (lc, [(root acb, multiplicity)])."""
    while len(coeffs) > 1 and _iszero_token(coeffs[-1]):
        coeffs = coeffs[:-1]
    if len(coeffs) <= 1:
        return num(coeffs[0]) if coeffs else acb(0), []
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
    p = acb_poly(cs)
    rts = p.roots(tol=2.0 ** (-(ctx.prec - 16)), maxprec=4 * ctx.prec)
    return cs[-1], [(r, 1) for r in rts]


def _iszero_token(c):
    if isinstance(c, int):
        return c == 0
    if isinstance(c, (acb, arb)):
        return c == 0
    if _is_rat_token(c):
        return _fmpq(c) == 0
    return False


# --------------------------------------------------------------------------- Laurent helpers
def lau_mul(a, b, NW):
    """(va, ca) * (vb, cb), coefficients kept for exponents < NW."""
    va, ca = a
    vb, cb = b
    v = va + vb
    L = NW - v
    if L <= 0:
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
    for i, x in enumerate(cb):
        c[vb - v + i] = c[vb - v + i] + x
    return (v, c)


def lau_eval(a, s):
    v, c = a
    val = acb_poly(c)(s)
    if v != 0:
        val = val * s ** v
    return val


def lp_add(A, B, coef=None):
    """log-polynomials: dict k -> Laurent.  A += coef*B (returns A)."""
    for k, b in B.items():
        if coef is not None:
            b = (b[0], [coef * x for x in b[1]])
        A[k] = lau_add(A.get(k), b)
    return A


def lp_integrate(g):
    """primitive of sum_k L^k g_k(s) without constant term, L = log s."""
    out = {}
    for k, (v, c) in g.items():
        i1 = -1 - v
        if 0 <= i1 < len(c):
            a = c[i1]
            if not (a == 0):
                out[k + 1] = lau_add(out.get(k + 1), (0, [a / (k + 1)]))
        cur = [(c[i] / (v + i + 1)) if (v + i + 1) != 0 else acb(0) for i in range(len(c))]
        fac = 1
        for j in range(k + 1):
            out[k - j] = lau_add(out.get(k - j), (v + 1, cur if fac == 1 else [fac * x for x in cur]))
            if j < k:
                cur = [(cur[i] / (v + 1 + i)) if (v + 1 + i) != 0 else acb(0) for i in range(len(cur))]
                fac = -fac * (k - j)
    return out


def lp_eval(Y, s, L):
    tot = acb(0)
    for k, a in Y.items():
        tot = tot + lau_eval(a, s) * L ** k
    return tot


# --------------------------------------------------------------------------- the problem
class Problem:
    """
    radicands : list of coefficient lists (low -> high)
    letters   : list of letters; a letter is a list of terms
                (coef, numerator coeffs, denominator coeffs, [radicand indices])
    rows      : rows[i] = list of (letter, [(j, coef), ...]); state 0 is the constant 1 and
                has no rows; every j refers to an earlier state.
    """

    def __init__(self, radicands, letters, rows, prec):
        ctx.prec = prec
        self.prec = prec
        self.tol_same = max(2.0 ** (-min(prec // 3, 800)), 1e-250)
        self.sing = []
        self.rads = [self._rpoly(p) for p in radicands]
        self.letters = []
        for terms in letters:
            tl = []
            for coef, numc, denc, rj in terms:
                tl.append((num(coef), [num(c) for c in numc], self._rpoly(denc), list(rj)))
            self.letters.append(tl)
        self.rows = rows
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
        """coeffs: a coefficient list (low -> high), or a factored polynomial
        ('F', [(exponent, coefficient list), ...])."""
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

    # ---- shifted series of an RPoly at centre c (variable S = t - c), root `skip` removed
    def _shift(self, rp, c, skip, NS):
        f = acb_series([rp.lc], NS)
        for i, m in rp.roots:
            if i == skip:
                continue
            lin = acb_series([c - self.sing[i], 1], NS)
            for _ in range(m):
                f = f * lin
        return f

    def _numer(self, cs, c, NS):
        X = acb_series([c, 1], NS)
        r = acb_series([cs[-1]], NS)
        for a in reversed(cs[:-1]):
            r = r * X + a
        return r

    def chart_degree(self, idx):
        if idx is None:
            return 1
        if idx == "inf":
            return 2 if any(rp.deg % 2 == 1 for rp in self.rads) else 1
        return 2 if any(rp.mult(idx) % 2 == 1 for rp in self.rads) else 1

    def chart_radius(self, idx):
        """radius of convergence of the chart in S = t - c (finite centre) or S = 1/t (infinity)"""
        if idx == "inf":
            return 1.0 / self.Rmax if self.Rmax > 0 else float("inf")
        return self.nearest(self.singf[idx], skip=idx)

    def _shift_any(self, rp, idx, NS):
        """the polynomial without its vanishing or growing factor, as a series in S"""
        if idx == "inf":            # P(1/S) = S^-deg * lc * prod (1 - r S)^m
            f = acb_series([rp.lc], NS)
            for i, m in rp.roots:
                lin = acb_series([1, -self.sing[i]], NS)
                for _ in range(m):
                    f = f * lin
            return f
        return self._shift(rp, self.sing[idx], idx, NS)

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

    # ---- kernels in a regular chart: list (per letter) of acb_series in S = t - c
    def kernels_regular(self, c, N, sig):
        rsq = [rsqrt_series(self._shift(rp, c, None, N)) * sig[j] for j, rp in enumerate(self.rads)]
        out = {}
        for l in self.used_letters:
            tot = None
            for coef, numc, den, rj in self.letters[l]:
                f = self._numer(numc, c, N) if len(numc) > 1 else acb_series([numc[0]], N)
                if den.deg > 0:
                    f = f * self._shift(den, c, None, N).inv()
                elif not (den.lc == 1):
                    f = f / den.lc
                for j in rj:
                    f = f * rsq[j]
                if not (coef == 1):
                    f = f * coef
                tot = f if tot is None else tot + f
            out[l] = tot
        return out, rsq

    # ---- kernels in a singular chart centred at sing[idx]: Laurent series in s
    def kernels_singular(self, idx, NW, sig):
        """Laurent series in s of all kernels in the chart at sing[idx] (t = c + s^m) or at
        infinity (idx = "inf", t = 1/s^m).  Returns (kernels, rsq, m, uexp) with
        u_j = s^uexp[j] / rsq[j](S),  S = s^m."""
        inf = idx == "inf"
        m = self.chart_degree(idx)
        if inf:
            uexp = [-(m * rp.deg) // 2 for rp in self.rads]
        else:
            c = self.sing[idx]
            uexp = [(m * rp.mult(idx)) // 2 for rp in self.rads]
        vmin_all = 0
        terms_all = {}
        for l in self.used_letters:
            tl = []
            for coef, numc, den, rj in self.letters[l]:
                if inf:
                    v = m * (den.deg - (len(numc) - 1)) - sum(uexp[j] for j in rj) - m - 1
                else:
                    v = -m * den.mult(idx) - sum(uexp[j] for j in rj) + (m - 1)
                tl.append(v)
                vmin_all = min(vmin_all, v)
            terms_all[l] = tl
        NS = (NW - vmin_all) // m + 2
        rsq = [rsqrt_series(self._shift_any(rp, idx, NS)) * sig[j] for j, rp in enumerate(self.rads)]
        out = {}
        for l in self.used_letters:
            lau = None
            for (coef, numc, den, rj), v in zip(self.letters[l], terms_all[l]):
                if inf:
                    f = acb_series(list(reversed(numc)), NS)
                else:
                    f = self._numer(numc, c, NS) if len(numc) > 1 else acb_series([numc[0]], NS)
                f = f * self._shift_any(den, idx, NS).inv()
                for j in rj:
                    f = f * rsq[j]
                f = f * (coef * (-m if inf else m))
                cs = f.coeffs()
                cs = cs + [acb(0)] * (NS - len(cs))
                if m == 1:
                    cl = cs
                else:
                    cl = [acb(0)] * (m * len(cs))
                    cl[::m] = cs
                cl = cl[: max(NW - v, 0)]
                lau = lau_add(lau, (v, cl))
            out[l] = lau
        return out, rsq, m, uexp


# --------------------------------------------------------------------------- evaluation
class Result:
    def __init__(self):
        self.values = None
        self.error = 0.0
        self.steps = []
        self.prec = None
        self.regularised_end = False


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

    # ---- classification of a point
    def sing_index(self, z):
        zf = cfloat(z)
        for i, w in enumerate(self.P.singf):
            if abs(zf - w) < 1e-13 * max(1.0, abs(w)):
                if fabs(z - self.P.sing[i]) < self.P.tol_same * max(1.0, abs(w)):
                    return i
        return None

    def principal_u(self, c):
        vals = []
        for rp in self.P.rads:
            v = rp.lc
            for i, m in rp.roots:
                v = v * (c - self.P.sing[i]) ** m
            vals.append(csqrt(v))
        return vals

    # ---- one Taylor step from a regular point
    def step_regular(self, c, h, vec, uvals, rho):
        P = self.P
        ratio = abs(cfloat(h)) / rho
        N = nterms(ratio, self.digits)
        prin = self.principal_u(c)
        sig = [1 if fabs(uvals[j] - prin[j]) <= fabs(uvals[j] + prin[j]) else -1 for j in range(len(prin))]
        kern, rsq = P.kernels_regular(c, N, sig)
        Y = [None] * P.n
        new = [None] * P.n
        tail = arb(0)
        hf = abs(h)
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
                pr = kern[l] * z
                tot = pr if tot is None else tot + pr
            Y[i] = tot.integral() + vec[i]
            cs = Y[i].coeffs()
            new[i] = acb_poly(cs)(h)
            for k in range(max(0, len(cs) - 3), len(cs)):
                tail = tail.max(abs(cs[k]) * hf ** k)
        self.err += tail / (1.0 - ratio)
        unew = []
        for j in range(len(rsq)):
            unew.append(1 / acb_poly(rsq[j].coeffs())(h))
        self.log.append(("reg", cfloat(c), cfloat(h), N))
        return new, unew

    # ---- pass through (or start at, or end at) a singular point
    def pass_singular(self, idx, entry, exit_, C0, uvals_in):
        """entry = (h_in (acb, t_in - c), theta_in, vec) or None (then C0 = constants);
        exit_  = (h_out (acb), theta_out) or None.
        Returns (C, vec_out, uvals_out)."""
        P = self.P
        inf = idx == "inf"
        m = P.chart_degree(idx)
        rho = P.chart_radius(idx)
        rmax = 0.0
        if entry is not None:
            rmax = max(rmax, abs(cfloat(entry[0])) / rho)
        if exit_ is not None:
            rmax = max(rmax, abs(cfloat(exit_[0])) / rho)
        ratio = rmax ** (1.0 / m)
        depth = P.n
        N = nterms(ratio, self.digits, extra=2.0 * math.log(10))
        # preliminary pass for pole order
        NW = N + 4

        def point(h, th):
            r = abs(h)                       # arb
            L = (r.log() + acb(0, 1) * th) / m
            s = L.exp()
            return s, L

        nr = len(P.rads)
        if inf:
            uexp0 = [-(m * rp.deg) // 2 for rp in P.rads]
        else:
            mu = [rp.mult(idx) for rp in P.rads]
            uexp0 = [(m * x) // 2 for x in mu]
        # signs of the roots
        sig = [1] * nr
        if entry is None and inf:
            raise ValueError("a base point at infinity is not supported yet")
        if entry is None:
            q0 = [P._shift_any(rp, idx, 1).coeffs()[0] for rp in P.rads]   # deflated radicand at c
        if entry is not None:
            s_in, L_in = point(entry[0], entry[1])
            # full prediction with the series (sigma = +1)
            NSs = NW // m + 3
            S_in = entry[0]
            for j, rp in enumerate(P.rads):
                rs = rsqrt_series(P._shift_any(rp, idx, NSs))
                pred = s_in ** uexp0[j] / acb_poly(rs.coeffs())(S_in)
                sig[j] = 1 if fabs(uvals_in[j] - pred) <= fabs(uvals_in[j] + pred) else -1
        else:
            # base point: principal value just after the base along the exit direction
            th = exit_[1]
            d = (acb(0, 1) * th).exp()
            sdir = (acb(0, 1) * th / m).exp()
            for j in range(nr):
                z1 = sdir ** ((m * mu[j]) // 2) * csqrt(q0[j])
                z2 = csqrt(q0[j] * d ** mu[j])
                sig[j] = 1 if fabs(z1 - z2) <= fabs(z1 + z2) else -1
        kern, rsq, m, uexp = P.kernels_singular(idx, NW, sig)
        pmax = max([0] + [-kern[l][0] for l in kern if kern[l] is not None])
        if pmax > 1:
            NW = N + 4 + depth * (pmax - 1)
            kern, rsq, m, uexp = P.kernels_singular(idx, NW, sig)
        Y = [None] * P.n
        C = [None] * P.n
        for i in range(P.n):
            if not P.rows[i]:
                C[i] = entry[2][i] if entry is not None else C0[i]
                Y[i] = {0: (0, [C[i]])}
                continue
            g = {}
            for l, combo in P.rows[i]:
                if kern[l] is None:
                    continue
                if len(combo) == 1 and combo[0][1] == 1:
                    z = Y[combo[0][0]]
                else:
                    z = {}
                    for j, cf in combo:
                        lp_add(z, Y[j], num(cf))
                for k, lau in z.items():
                    pr = lau_mul(kern[l], lau, NW)
                    if pr is not None:
                        g[k] = lau_add(g.get(k), pr)
            I = lp_integrate(g)
            if entry is not None:
                C[i] = entry[2][i] - lp_eval(I, s_in, L_in)
            else:
                C[i] = C0[i]
            I[0] = lau_add(I.get(0), (0, [C[i]]))
            Y[i] = I
        vec_out = None
        uvals_out = None
        if exit_ is not None:
            s_out, L_out = point(exit_[0], exit_[1])
            vec_out = [lp_eval(Y[i], s_out, L_out) for i in range(P.n)]
            uvals_out = []
            for j in range(nr):
                uvals_out.append(s_out ** uexp[j] / acb_poly(rsq[j].coeffs())(exit_[0]))
            # tail estimate from the last coefficients
            sf = abs(s_out)
            lf = max(1.0, abs(cfloat(L_out)))
            tail = arb(0)
            for i in range(P.n):
                for k, (v, cs) in Y[i].items():
                    for q in range(max(0, N - v - 3), min(len(cs), N - v)):
                        tail = tail.max(abs(cs[q]) * sf ** (v + q) * lf ** k)
            self.err += tail / (1.0 - ratio)
        self.log.append(("sing", idx, None if inf else P.singf[idx], N, m))
        return C, vec_out, uvals_out

    # ---- the path
    def run(self, path, init=None):
        """init: values of the states at the base point (default: 1 for states without rows,
        0 otherwise).  At a singular base point they are the constants of its chart."""
        P = self.P
        path = list(path)
        inf_dir = None
        if isinstance(path[-1], str) and path[-1].startswith("inf"):
            # the path ends at infinity, reached along a ray from the last finite point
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
        # nodes: (point, singular index or None, index in the given path or None)
        nodes = []
        for q, z in enumerate(pts):
            i = self.sing_index(z)
            nodes.append((P.sing[i] if i is not None else z, i, q))
        # insert singular points lying on the open legs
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
        uvals = self.principal_u(cur) if cur_idx is None else None
        if cur_idx is not None:
            C = list(vec)
        pending_entry = None      # (theta_in) when we have just arrived at a singular node
        for k in range(1, len(nodes)):
            b, b_idx, b_q = nodes[k]
            a, a_idx, a_q = nodes[k - 1]
            seg = b - a
            segf = cfloat(seg)
            Ltot = abs(segf)
            th_dir = math.atan2(segf.imag, segf.real)
            d = seg / abs(seg)
            tau = 0.0
            if a_idx is not None:
                rhoA = P.nearest(P.singf[a_idx], skip=a_idx)
                hA = min(self.theta * rhoA, Ltot * (0.5 if b_idx is not None else 1.0))
                tau = hA / Ltot
                hvec = seg * arb(tau)
                th_out = arb(th_dir)
                th_out = carg(acb(d))
                if pending_entry is None:
                    Cn, vec, uvals = self.pass_singular(a_idx, None, (hvec, th_out), C, None)
                else:
                    h_in, d_in, vec_in, uv_in = pending_entry
                    # arg of (t - c) at entry, continued to the exit on the chosen side
                    a_in = carg(acb(-d_in))
                    two_pi = 2 * arb.pi()
                    diff = th_out - a_in          # in (-2pi, 2pi)
                    df = float(diff.mid())
                    if self.bow == "below":       # arg increases: theta_in in [theta_out - 2pi, theta_out)
                        while df <= 0:
                            df += 2 * math.pi
                            diff = diff + two_pi
                        while df > 2 * math.pi:
                            df -= 2 * math.pi
                            diff = diff - two_pi
                        th_in = th_out - diff
                    else:
                        while df >= 0:
                            df -= 2 * math.pi
                            diff = diff - two_pi
                        while df < -2 * math.pi:
                            df += 2 * math.pi
                            diff = diff + two_pi
                        th_in = th_out - diff
                    Cn, vec, uvals = self.pass_singular(a_idx, (h_in, th_in, vec_in), (hvec, th_out), None, uv_in)
                    pending_entry = None
                    if a_q is not None:
                        node_values[a_q] = list(Cn)
            while True:
                rem = (1.0 - tau) * Ltot
                curz = a + seg * arb(tau)
                if b_idx is not None:
                    rhoB = P.nearest(P.singf[b_idx], skip=b_idx)
                    if rem <= self.theta * rhoB * (1 + 1e-12):
                        pending_entry = (curz - b, d, vec, uvals)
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
                        _, vec, uvals = self.pass_singular("inf", (h_in, th_i, vec), (h_out, th_o), None, uvals)
                        tau = tnew
                        if tau >= 1.0:
                            break
                        continue
                if si is not None and si != b_idx:
                    # deep inside the chart of a nearby singular point: one step in that chart
                    # replaces a chain of short regular steps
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
                            _, vec, uvals = self.pass_singular(si, (h_in, th_i, vec), (h_out, th_o), None, uvals)
                            tau = tnew
                            if tau >= 1.0:
                                break
                            continue
                h = min(self.theta * rho, rem)
                tnew = min(1.0, tau + h / Ltot)
                if rem - h < 1e-13 * Ltot:
                    tnew = 1.0
                hvec = seg * (arb(tnew) - arb(tau))
                vec, uvals = self.step_regular(curz, hvec, vec, uvals, rho)
                tau = tnew
                if tau >= 1.0:
                    break
            if b_idx is not None and k == len(nodes) - 1:
                # path ends at a singular point: regularised value = constants of its chart
                h_in, d_in, vec_in, uv_in = pending_entry
                th_in = carg(acb(-d_in))
                Cn, _, _ = self.pass_singular(b_idx, (h_in, th_in, vec_in), None, None, uv_in)
                vec = Cn
                res.regularised_end = True
            if b_idx is None and b_q is not None:
                node_values[b_q] = list(vec)
        if inf_dir is not None:
            # regularised value at infinity = constants of the chart at infinity
            F = pts[-1]
            Cn, _, _ = self.pass_singular("inf", (1 / F, -carg(F), vec), None, None, uvals)
            vec = Cn
            res.regularised_end = True
        node_values[-1] = list(vec)
        res.values = vec
        res.node_values = node_values
        rad = arb(0)
        for v in vec:
            rad = rad.max(v.real.rad()).max(v.imag.rad())
        res.error = (self.err + rad).upper()
        res.log10_error = float((res.error + arb(10) ** (-10 ** 6)).log().mid()) / math.log(10)
        res.steps = self.log
        res.prec = P.prec
        return res


# --------------------------------------------------------------------------- word interface
def rat(a):
    """letter 1/(t-a)"""
    if isinstance(a, int):
        return [(1, [1], [-a, 1], [])]
    if _is_rat_token(a):
        q = _fmpq(a)
        return [(1, [int(q.q)], [-int(q.p), int(q.q)], [])]
    z = num(a)
    return [(1, [1], [-z, acb(1)], [])]


def root(j):
    """letter 1/sqrt(p_j)"""
    return [(1, [1], [1], [j])]


def comb(a, j):
    """letter 1/((t-a) sqrt(p_j))"""
    r = rat(a)[0]
    return [(r[0], r[1], r[2], [j])]


def ker(numc, denc, rj, coef=1):
    """letter coef * N(t)/(D(t) prod sqrt(p_j))"""
    return [(coef, numc, denc, rj)]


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
    """States of the eps-expanded system  dg/dt = eps * sum_l M_l k_l(t) g,  g = sum_k eps^k g_k.
    mats: list (one per letter) of dim x dim matrices (nested lists; zero entries are skipped).
    State index of (component a, order k) is k*dim + a.  Returns rows; initial values are given
    separately (init[k*dim + a] = g_k[a] at the base point)."""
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
             guard_bits=64, verbose=False, init=None):
    prec = int(digits * LOG2_10) + guard_bits
    old = ctx.prec
    oldcap = ctx.cap
    try:
        ctx.cap = 10 ** 8
        P = Problem(radicands, letters, rows, prec)
        ev = Evaluator(P, digits, theta=theta, bow=bow, verbose=verbose)
        res = ev.run(path, init=init)
    finally:
        ctx.prec = old
        ctx.cap = oldcap
    return res


def G(word, path, radicands=(), digits=30, **kw):
    """word: list of letters (each a list of terms, see rat/root/comb/ker).  Returns acb."""
    letters = list(word)
    rows = word_rows(list(range(len(letters))))
    res = evaluate(list(radicands), letters, rows, path, digits=digits, **kw)
    return res.values[-1], res


# --------------------------------------------------------------------------- text interface
class _Tok:
    def __init__(self, text):
        self.t = text.split()
        self.i = 0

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
       nrad R   R x POLYF
       nlet L   L x ( nterms  nterms x ( coef POLY POLYF nr j1..jnr ) )
       nstate n n x ( nrows   nrows x ( letter nc  nc x ( j coef ) ) )
       npath np z0 .. z_{np-1}
       [ninit n v0 .. v_{n-1}]          values of the states at the base point (optional)
       POLY  := deg c0 .. cdeg          POLYF := nfactors  nfactors x ( exponent POLY )
       numbers: integer | p/q | decimal | re,im"""
    T = _Tok(text)
    T.key("digits"); digits = T.int()
    T.key("theta"); theta = float(T.next())
    T.key("bow"); bow = T.next()
    T.key("guard"); guard = T.int()
    T.key("nrad"); rads = [T.polyf() for _ in range(T.int())]
    T.key("nlet")
    letters = []
    for _ in range(T.int()):
        terms = []
        for _ in range(T.int()):
            coef = T.next()
            numc = T.poly()
            den = T.polyf()
            rj = [T.int() for _ in range(T.int())]
            terms.append((coef, numc, den, rj))
        letters.append(terms)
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
                combo.append((j, 1 if c == "1" else num(c)))
            r.append((l, combo))
        rows.append(r)
    T.key("npath")
    path = [T.next() for _ in range(T.int())]
    init = None
    if T.i < len(T.t):
        T.key("ninit")
        init = [T.next() for _ in range(T.int())]
        if not init:
            init = None
    return dict(radicands=rads, letters=letters, rows=rows, path=path, digits=digits,
                theta=theta, bow=bow, guard_bits=guard, init=init)


def serve(fin=None, fout=None):
    """Read requests terminated by a line END; answer
       OK n m / m*n lines 're im' (the n states at each of the m path points) /
       ERR log10(error) / STEPS k / DONE      or   FAIL message / DONE"""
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
            ctx.prec = old
        except Exception as e:           # report, never die
            out = ["FAIL %s: %s" % (type(e).__name__, str(e).replace("\n", " "))]
        out.append("DONE")
        fout.write("\n".join(out) + "\n")
        fout.flush()


if __name__ == "__main__":
    serve()
