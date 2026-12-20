# SPDX-License-Identifier: GPL-3.0-or-later
"""Compile FrobInt letters to a closed rational ODE by the product rule.

The state (i, products, powers) represents the i-th primitive multiplied by
a sorted monomial in atom entries and by rational powers of polynomials.
Only states reachable by differentiation from a requested output are built.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
import math
from flint import arb, ctx, fmpq

if __package__:
    from .frobline import Line, _r, as_acb
else:
    from frobline import Line, _r, as_acb


@dataclass
class FastResult:
    values: list
    dimension: int
    reports: list


def _exact(value):
    if isinstance(value, fmpq):
        return Q(int(value.p), int(value.q))
    return _r(value)


def _coeffs(c):
    if isinstance(c, (list, tuple)) and c and c[0] == "F":
        # Mathematica exports square-free factors, including the scalar.
        from flint import fmpq_poly

        poly = fmpq_poly([1])
        for exponent, factor in c[1]:
            if not isinstance(exponent, int) or exponent < 0:
                raise ValueError("invalid polynomial multiplicity")
            coeff = [fmpq(x.numerator, x.denominator) for x in map(_exact, factor)]
            poly *= fmpq_poly(coeff) ** exponent
        return tuple(map(_exact, poly.coeffs())) or (Q(0),)
    return tuple(map(_exact, c))


def _get(spec, kind):
    if __package__:
        from .frobint import HolAtom, MatAtom
    else:
        from frobint import HolAtom, MatAtom
    cls = MatAtom if kind == "m" else HolAtom
    if isinstance(spec, cls):
        return spec
    return cls(**spec) if isinstance(spec, dict) else cls(*spec)


def _powers(items, p):
    r = dict(items)
    for k, e in p:
        r[k] = r.get(k, Q(0)) + e
    return tuple(sorted((k, e) for k, e in r.items() if e))


def _mul(a, b):
    return tuple(sorted(a + b))


class _Lift:
    def __init__(self, radicands, letters, rows, origin, initial, hol, mat, limit):
        if __package__:
            from .frobint import num
        else:
            from frobint import num
        self.rows = rows
        self.limit = limit
        self.hol = [_get(h, "h") for h in hol]
        self.mat = [_get(m, "m") for m in mat]
        for atom in self.hol + self.mat:
            if atom.local or _exact(atom.point) != origin:
                raise ValueError("atoms must have ordinary initial data at the first point")
        self.base = list(map(_coeffs, radicands))
        self.letters = [self._letter(terms) for terms in letters]
        if initial is None:
            initial = [int(not row) for row in rows]
        if len(initial) != len(rows) or not rows:
            raise ValueError("wrong number of initial components")
        self.indices = {}
        self.states = []
        self.entries = []
        self.polys = {}
        self.edges = []
        for i in range(len(rows)):
            self._id((i, (), ()))
        for i, row in enumerate(rows):
            if any(
                not (0 <= l < len(letters) and all(0 <= j < i for j, w in rhs)) for l, rhs in row
            ):
                raise ValueError("rows must form a triangular iterated system")
        for idx, (i, m, p) in enumerate(self.states):
            for letter, combo in rows[i]:
                for j, w in combo:
                    for n, d, c, mm, pp in self.letters[letter]:
                        self._add(idx, (j, _mul(m, mm), _powers(p, pp)), n, d, c * _exact(w))
            for k, e in p:
                d = self.base[k]
                n = tuple(j * d[j] for j in range(1, len(d)))
                self._add(idx, (i, m, p), n, d, e)
            for atom, mult in Counter(m).items():
                rem = list(m)
                rem.remove(atom)
                for target, n, d, s in self._differentiate(atom):
                    self._add(idx, (i, _mul(tuple(rem), (target,)), p), n, d, s * mult)
        factors = {}
        for k in {k for i, m, p in self.states for k, e in p}:
            v = sum((c * origin**j for j, c in enumerate(self.base[k])), Q(0))
            if v <= 0:
                raise ValueError("radicand must start strictly positive")
            factors[k] = arb(fmpq(v.numerator, v.denominator))
        iv = list(map(num, initial))
        self.initial = []
        for i, m, p in self.states:
            w = iv[i]
            if not w.is_zero():
                for kind, a, b, c in m:
                    value = self.hol[a].values[b] if kind == "h" else self.mat[a].values[b][c]
                    w *= num(value)
                for k, e in p:
                    w *= factors[k] ** arb(fmpq(e.numerator, e.denominator))
            if not w.is_finite():
                raise ArithmeticError("nonfinite initial value")
            self.initial.append(w)

    def _letter(self, terms):
        if isinstance(terms, tuple) and terms and terms[0] == "Q":
            raise ValueError("quotients of sums require the general evaluator")
        result = []
        for term in terms:
            if not 4 <= len(term) <= 6:
                raise ValueError("invalid kernel")
            c, n, d, p = term[:4]
            powers = []
            for item in p:
                j, e = (item, Q(-1, 2)) if isinstance(item, int) else item
                if not 0 <= j < len(self.base):
                    raise ValueError("radicand index")
                powers.append((j, _exact(e)))
            prod = []
            for kind, atoms in zip(("h", "m"), term[4:]):
                for entry in atoms:
                    power = entry[-1]
                    if not isinstance(power, int) or not 0 <= power <= 64:
                        raise ValueError("atom powers must be integers from 0 to 64")
                    if kind == "h":
                        a, i, _ = entry
                        j = 0
                        if not 0 <= a < len(self.hol) or not 0 <= i < self.hol[a].r:
                            raise ValueError("holonomic derivative out of range")
                    else:
                        a, i, j, _ = entry
                        if not 0 <= a < len(self.mat):
                            raise ValueError("matrix atom out of range")
                        self.mat[a].entry(i, j)
                    prod.extend([(kind, a, i, j)] * power)
            result.append((_coeffs(n), _coeffs(d), _exact(c), tuple(prod), powers))
        return result

    def _id(self, key):
        if key not in self.indices:
            if len(self.states) >= self.limit:
                raise ValueError("product system exceeds max_states, use the general evaluator")
            self.indices[key] = len(self.states)
            self.states.append(key)
        return self.indices[key]

    def _add(self, i, target, n, d, w):
        if not any(d):
            raise ZeroDivisionError("zero polynomial denominator")
        if not w or not any(n):
            return
        pair = (tuple(c * w for c in n), tuple(d))
        if pair not in self.polys:
            self.polys[pair] = len(self.entries)
            self.entries.append(
                [[[j, 0, str(v)] for j, v in enumerate(poly) if v] for poly in pair]
            )
        self.edges.append((i, self._id(target), self.polys[pair], 1))

    def _differentiate(self, atom):
        kind, a, i, j = atom
        if kind == "h":
            h = self.hol[a]
            if i + 1 < h.r:
                yield ("h", a, i + 1, 0), (1,), (1,), 1
            else:
                for k in range(h.r):
                    yield ("h", a, k, 0), _coeffs(h.raw[k]), _coeffs(h.raw[-1]), -1
        else:
            m = self.mat[a]
            for k in range(m.r):
                if m.adjoint:
                    yield ("m", a, i, k), _coeffs(m.rawA[k][j]), _coeffs(m.rawd), -1
                else:
                    yield ("m", a, k, j), _coeffs(m.rawA[i][k]), _coeffs(m.rawd), 1


def fast_evaluate(
    radicands,
    letters,
    rows,
    path,
    digits=35,
    *,
    init=None,
    hol=(),
    mat=(),
    bow="below",
    checked=True,
    guard=26,
    max_states=10000,
):
    """Opt-in product lift for regular real rational paths. Returns FastResult.
    Use evaluate() for singular endpoints, arbitrary quotients or inverse entries.
    """
    pts = list(map(_r, path))
    if len(pts) < 2 or bow not in ("below", "above"):
        raise ValueError("supply at least two points and a valid bow")
    with ctx.workprec(math.ceil((digits + guard + 70) * math.log2(10))):
        lift = _Lift(radicands, letters, rows, pts[0], init, hol, mat, max_states)
        reports = []
        y = lift.initial
        with Line(len(y), lift.entries, lift.edges) as line:
            for a, b in zip(pts, pts[1:]):
                side = (1 if b > a else -1) * (1 if bow == "above" else -1)
                if checked:
                    result, err = line.checked(y, a, b, digits, side, guard=guard)
                else:
                    result = line.transport(y, a, b, digits, side, guard=guard)
                    err = None
                y = result.values
                reports.append(
                    dict(
                        steps=result.steps,
                        seconds=result.seconds,
                        agreement=err,
                        bits=result.bits,
                        tail_log2=result.worst_tail_bits,
                    )
                )
        return FastResult([as_acb(w) for w in y[: len(rows)]], len(y), reports)


class WordExpansion:
    """Reusable ordinary Taylor charts for an iterated integral on a real segment.

    Each call returns the requested rows in their original or selected order.
    Stored files are self-contained and have an integrity checksum.
    """

    magic = b"FrobInt-words-1\n"

    def __init__(self, data):
        from flint import acb_poly

        self.data = data
        self.start, self.end = map(Q, data["interval"])
        self.indices = tuple(data["indices"])
        self.bits = data["bits"]
        self.dimension = data["dimension"]
        self.digits = data["digits"]
        if (
            self.start == self.end
            or not self.indices
            or len(set(self.indices)) != len(self.indices)
            or not 5 <= self.digits <= 1200
            or not self.digits * math.log2(10) <= self.bits <= 4096
            or not all(0 <= i < self.dimension for i in self.indices)
        ):
            raise ValueError("invalid expansion")
        self.tiles = []
        t = Q(0)
        with ctx.workprec(self.bits + 32):
            for start, width, values in data["charts"]:
                if Q(start) != t or Q(width) <= 0 or set(map(int, values)) != set(self.indices):
                    raise ValueError("incomplete chart")
                table = {int(i): row for i, row in values.items()}
                polys = []
                for i in self.indices:
                    row = [as_acb(w) for w in table[i]]
                    if not row or not all(z.is_finite() for z in row):
                        raise ArithmeticError("invalid coefficients")
                    polys.append(acb_poly(row))
                self.tiles.append((t, Q(width), polys))
                t += Q(width)
        if t != 1:
            raise ValueError("incomplete interval")

    def _eval(self, t):
        for a, w, polys in self.tiles:
            if a <= t <= a + w:
                u = (t - a) / w
                x = arb(fmpq(u.numerator, u.denominator))
                return [p(x) for p in polys]
        raise ValueError("point outside expansion")

    def at(self, x):
        with ctx.workprec(self.bits + 32):
            return self._eval((_r(x) - self.start) / (self.end - self.start))

    def many(self, xs):
        with ctx.workprec(self.bits + 32):
            return [self._eval((_r(x) - self.start) / (self.end - self.start)) for x in xs]

    def array(self, xs):
        """Return binary64 complex rows for many exact coordinates."""
        import numpy as np

        ts = [(_r(x) - self.start) / (self.end - self.start) for x in xs]
        if any(not 0 <= t <= 1 for t in ts):
            raise ValueError("point outside expansion")
        out = np.empty((len(ts), len(self.indices)), dtype=np.complex128)
        for a, w, polys in self.tiles:
            idx = [i for i, t in enumerate(ts) if a <= t < a + w or t == a + w == 1]
            if not idx:
                continue
            x = np.array([float((ts[i] - a) / w) for i in idx])
            for j, p in enumerate(polys):
                coef = np.asarray([complex(v) for v in p.coeffs()] or [0j])
                out[idx, j] = np.polynomial.polynomial.polyval(x, coef)
        if not np.isfinite(out).all():
            raise ArithmeticError("binary64 overflow")
        return out

    def save(self, path):
        if __package__:
            from .frobspectral import _save
        else:
            from frobspectral import _save
        _save(path, self.magic, self.data)

    @classmethod
    def load(cls, path):
        if __package__:
            from .frobspectral import _load
        else:
            from frobspectral import _load
        doc = _load(path, cls.magic)
        if not doc.get("agreement", 0) >= doc["digits"]:
            raise ValueError("expansion failed checks")
        return cls(doc)


def compile_words(
    radicands,
    letters,
    rows,
    path,
    digits=35,
    *,
    init=None,
    hol=(),
    mat=(),
    bow="below",
    guard=26,
    max_states=10000,
    selected=None,
):
    """Integrate once and compile outputs on the last regular segment for repeated calls.
    Earlier legs may take detours specified by bow. Other restrictions match fast_evaluate.
    """
    if __package__:
        from .frobline import _plan
        from .frobcharts import _pack
    else:
        from frobline import _plan
        from frobcharts import _pack
    pts = list(map(_r, path))
    if len(pts) < 2 or pts[-1] == pts[-2] or bow not in ("above", "below"):
        raise ValueError("supply a nonempty last interval and valid bow")
    selected = list(range(len(rows))) if selected is None else list(selected)
    if (
        not selected
        or len(set(selected)) != len(selected)
        or any(not isinstance(i, int) or not 0 <= i < len(rows) for i in selected)
    ):
        raise ValueError("invalid selection")
    with ctx.workprec(math.ceil((digits + guard + 70) * math.log2(10))):
        lift = _Lift(radicands, letters, rows, pts[0], init, hol, mat, max_states)
        y = lift.initial
        with Line(len(y), lift.entries, lift.edges, selected=selected) as line:
            for j, (a, b) in enumerate(zip(pts, pts[1:])):
                if a == b:
                    continue
                side = (1 if b > a else -1) * (1 if bow == "above" else -1)
                if j < len(pts) - 2:
                    run, _ = line.checked(y, a, b, digits, side, guard=guard)
                    y = run.values
                    continue
                if any(c[1] or h[1] for c, h, r in _plan(a, b, line.poles, side, 0.31)):
                    raise ValueError("last interval crosses a pole")
                lo = line.transport(y, a, b, digits, side, guard=guard, save=True)
                hi = line.transport(
                    y, a, b, digits + 10, side, ratio=0.31 * 0.86, guard=guard + 16, save=True
                )

        def expansion(run):
            return WordExpansion(
                dict(
                    interval=[str(a), str(b)],
                    indices=selected,
                    bits=run.bits,
                    digits=digits,
                    dimension=len(y),
                    charts=_pack(run, a, b),
                )
            )

        ans, other = expansion(hi), expansion(lo)
        samples = {
            s + u * h for r in (ans, other) for s, h, _ in r.tiles for u in (Q(0), Q(1, 2), Q(1))
        }
        worst = arb(0)
        for t in samples:
            for v, w in zip(ans._eval(t), other._eval(t)):
                if not (v.is_finite() and w.is_finite()):
                    raise ArithmeticError("nonfinite comparison")
                worst = max(worst, (abs(v - w) / max(1, abs(v))).upper())
        score = -float(worst.log() / arb(10).log()) if not worst.is_zero() else hi.bits * math.log10(2)
        if score < digits:
            raise ArithmeticError(f"only {score:.2f} matching digits")
        ans.data.update(agreement=score, samples=len(samples))
        return ans
