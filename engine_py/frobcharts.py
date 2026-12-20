# SPDX-License-Identifier: GPL-3.0-or-later
"""Portable, target-only Taylor charts for real, ordinary SIDIS intervals."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path
from flint import acb, acb_poly, arb, ctx

if __package__:
    from .frobline import _r, as_acb, _plan
    from .frobsidis import aq
else:
    from frobline import _r, as_acb, _plan
    from frobsidis import aq

_MAGIC = b"FrobInt-interval-1\n"


def _pack(run, a, b):
    chunks = []
    for c, h, values in run.charts:
        if c[1] or h[1]:
            raise ValueError("detour is outside the real chart")
        chunks.append([str((c[0] - a) / (b - a)), str(h[0] / (b - a)), values])
    return chunks


def _error(lhs, rhs):
    if set(lhs) != set(rhs) or any(set(lhs[m]) != set(rhs[m]) for m in lhs):
        raise ArithmeticError("different decoded orders")
    worst = arb(0)
    for m in lhs:
        for k, w in lhs[m].items():
            v = rhs[m][k]
            if not (w.is_finite() and v.is_finite()):
                raise ArithmeticError("nonfinite expansion")
            worst = max(worst, (abs(w - v) / max(arb(1), abs(v))).upper())
    return -float(worst.log() / arb(10).log()) if not worst.is_zero() else ctx.prec * math.log10(2)


class Expansion:
    """An interval with checked local power series and its physical decoder.

    Open the file once, then call .at((x,z)) repeatedly. No native solver or
    input catalogue is needed after compilation. All points are rational and
    in the stored closed interval. No extrapolation or interpolation across poles.
    """

    @classmethod
    def build(
        cls, closure, point, digits, waypoints, guard, own, *, initial_point=None, initial=None
    ):
        waypoints = [tuple(map(_r, p)) for p in waypoints]
        end = tuple(map(_r, point))
        start = waypoints[-1] if waypoints else closure.base
        if initial is not None:
            if waypoints or initial_point is None:
                raise ValueError("an explicit starting vector needs one starting point")
            start = tuple(map(_r, initial_point))
        if start[0] <= 0 or end[0] <= 0:
            raise ValueError("positive x' required")
        terms = [
            [m, k, p, row]
            for (m, k), (p, row) in closure.decode_terms.items()
            if not own or m in closure.targets
        ]
        selected = sorted({i for m, k, p, row in terms for i, j, f in row})
        fids = {f for m, k, p, row in terms for i, j, f in row}
        obj, a, b, side = closure.segment(start, end, selected)
        with obj as line:
            if any(c[1] or h[1] for c, h, r in _plan(a, b, line.poles, side, 0.31)):
                raise ValueError(
                    "split at poles and use a waypoint to reach the next regular interval"
                )
            y = initial if initial is not None else closure._walk(waypoints, digits, True, guard)[1]
            low = line.transport(y, a, b, digits, side, guard=guard, save=True)
            high = line.transport(
                y, a, b, digits + 10, side, ratio=0.31 * 0.86, guard=guard + 16, save=True
            )
        data = dict(
            key=closure.key,
            source=closure.sha256,
            boundary=closure.boundary_sha256,
            start=list(map(str, start)),
            end=list(map(str, end)),
            via=[list(map(str, p)) for p in waypoints],
            digits=digits,
            terms=terms,
            functions={str(i): closure.decode_funcs[i] for i in sorted(fids)},
            bits=high.bits,
            charts=_pack(high, a, b),
        )
        result = cls(data)
        # Compare both partitions, including interior points. The check uses
        # the ordinary decoder on the low-order raw state, independent of at().
        with ctx.workprec(high.bits + 32):
            other = cls(dict(data, charts=_pack(low, a, b)))
            samples = {Q(0), Q(1)}
            for obj in [result, other]:
                for t, h, _ in obj._tiles:
                    samples.update([t, t + h / 2, t + h])
            worst = high.bits * math.log10(2)
            for t in samples:
                p = tuple(x + t * (u - x) for x, u in zip(start, end))
                check = closure.decode(other._raw(t), p, own)
                worst = min(worst, _error(result.at(p), check))
            worst = min(
                worst,
                _error(result.at(end), closure.decode(high.values, end, own)),
                _error(result.at(start), closure.decode(y, start, own)),
            )
            if worst < digits:
                raise ArithmeticError(f"only {worst:.2f} matching digits in decoded expansion")
        result.data.update(agreement=worst, samples=len(samples))
        return result

    def __init__(self, data):
        self.data = data
        self.key = data["key"]
        self.start = tuple(map(Q, data["start"]))
        self.end = tuple(map(Q, data["end"]))
        self.bits = data["bits"]
        self.digits = data["digits"]
        if not (5 <= self.digits <= 1200 and self.digits * math.log2(10) <= self.bits <= 4096):
            raise ValueError("invalid precision")
        if len(self.start) != 2 or len(self.end) != 2 or self.start == self.end:
            raise ValueError("invalid interval")
        self.axis = 0 if self.start[0] != self.end[0] else 1
        self._tiles = []
        self._terms = data["terms"]
        self._funcs = {int(f): v for f, v in data["functions"].items()}
        self._ids = {i for m, k, p, row in self._terms for i, j, f in row}
        self.masters = tuple(dict.fromkeys(m for m, k, p, row in self._terms))
        self._constant = None
        t = Q(0)
        with ctx.workprec(self.bits + 32):
            for l, w, values in data["charts"]:
                if Q(l) != t or Q(w) <= 0 or set(map(int, values)) != self._ids:
                    raise ValueError("gap, overlap or missing state")
                table = {}
                for i, series in values.items():
                    cs = [as_acb(pair) for pair in series]
                    if not cs or not all(v.is_finite() for v in cs):
                        raise ValueError("invalid stored coefficient")
                    table[int(i)] = acb_poly(cs)
                self._tiles.append((t, Q(w), table))
                t += Q(w)
            if t != 1:
                raise ValueError("incomplete coverage")
            if self.start[0] == self.end[0] and all(
                b == 0 for rf in self._funcs.values() for poly in rf for a, b, w in poly
            ):
                self._constant = self._weights(self.start)
        self._workbits = min(self.bits + 32, math.ceil((self.digits + 23) * math.log2(10)))

    def _weights(self, p):
        X, B = 2 * p[0], 1 - p[1]
        log = aq(X * Q(13, 16)).log() * 3

        def value(poly):
            return sum((Q(w) * X**a * B**b for a, b, w in poly), Q(0))

        funcs = {f: aq(value(num) / value(den)) for f, (num, den) in self._funcs.items()}
        logpow = {
            j: log**j / math.factorial(j) for m, k, pow, row in self._terms for _, j, f in row
        }
        xp = {power: aq(X) ** power for m, k, power, row in self._terms}
        return [
            (
                m,
                str(k),
                [(i, xp[pow] * funcs[f] * logpow[j]) for i, j, f in row if not logpow[j].is_zero()],
            )
            for m, k, pow, row in self._terms
        ]

    def _raw(self, t):
        for l, h, table in self._tiles:
            if l <= t <= l + h:
                u = acb(aq((t - l) / h))
                return {i: p(u) for i, p in table.items()}
        raise ValueError("point outside expansion")

    def at(self, point):
        p = tuple(map(_r, point))
        i = self.axis
        if len(p) != 2:
            raise ValueError("point requires x' and z'")
        t = (p[i] - self.start[i]) / (self.end[i] - self.start[i])
        if not 0 <= t <= 1 or p[1 - i] != self.start[1 - i] + t * (
            self.end[1 - i] - self.start[1 - i]
        ):
            raise ValueError("point outside expansion")
        with ctx.workprec(self._workbits):
            y = self._raw(t)
            result = {}
            for m, k, row in self._constant or self._weights(p):
                s = acb(0)
                for j, w in row:
                    s += y[j] * w
                if not s.is_finite():
                    raise ArithmeticError("nonfinite value")
                result.setdefault(m, {})[k] = s
            return result

    def save(self, path):
        """Create a new file, refusing to overwrite an existing expansion."""
        body = json.dumps(self.data, separators=(",", ":"), allow_nan=False).encode()
        with Path(path).open("xb") as f:
            f.write(_MAGIC + hashlib.sha256(body).digest() + gzip.compress(body, 4, mtime=0))

    @classmethod
    def load(cls, path, *, expected=None):
        """Pass the original Closure as expected to reject stale input data."""
        raw = Path(path).read_bytes()
        if not raw.startswith(_MAGIC):
            raise ValueError("not a FrobInt interval")
        sha = len(_MAGIC)
        body = gzip.decompress(raw[sha + 32 :])
        if raw[sha : sha + 32] != hashlib.sha256(body).digest():
            raise ValueError("damaged expansion")
        data = json.loads(body)
        if expected is not None and (
            data["key"] != expected.key
            or data["source"] != expected.sha256
            or data["boundary"] != expected.boundary_sha256
            or not set(expected.targets) <= set(m for m, k, p, row in data["terms"])
        ):
            raise ValueError("different export, boundaries or targets")
        if not data.get("agreement", 0) >= data["digits"]:
            raise ValueError("unchecked expansion")
        return cls(data)
