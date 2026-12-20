# SPDX-License-Identifier: GPL-3.0-or-later
"""Piecewise Chebyshev representation of decoded outputs on one straight line.

This is optional numerical compression with empirical validation at additional
points. It never replaces transport, prescribes a branch or infers a limit.
"""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import zlib

from flint import acb, arb, arb_mat, ctx, fmpz_mat

if __package__:
    from .frobline import _r
    from .frobsidis import aq
else:
    from frobline import _r
    from frobsidis import aq

_MAGIC = b"FrobInt-Chebyshev-1\n"


def fingerprint(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _save(path, magic, data):
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
    encoded = magic + hashlib.sha256(raw).digest() + zlib.compress(raw, 2)
    with Path(path).open("xb") as f:
        f.write(encoded)


def _load(path, magic):
    with Path(path).open("rb") as f:
        if f.read(len(magic)) != magic:
            raise ValueError("unrecognised spectral file")
        checksum = f.read(32)
        try:
            raw = zlib.decompress(f.read())
        except zlib.error as exc:
            raise ValueError("corrupt spectral file") from exc
    if hashlib.sha256(raw).digest() != checksum:
        raise ValueError("spectral checksum mismatch")
    return json.loads(raw)


def _mid(x):
    m, e = x.mid().man_exp()
    return Q(int(m)) * Q(2) ** int(e)


def _round(x, scale):
    return int((x.mid() * scale + arb("0.5")).mid().floor().unique_fmpz())


def _orders(vals):
    return [(g, k) for g, row in vals.items() for k in row]


def _flat(v, labels):
    a = []
    for g, k in labels:
        z = v[g][k]
        if not z.is_finite():
            raise ArithmeticError("nonfinite reference")
        a.extend((z.real.mid(), z.imag.mid()))
    return a


def _err(a, b):
    if len(a) != len(b) or not a:
        raise ArithmeticError("inconsistent validation width")
    worst = 0.0
    for i in range(0, len(a), 2):
        d = abs(acb(a[i] - b[i], a[i + 1] - b[i + 1]))
        s = max(arb(1), abs(acb(b[i], b[i + 1])))
        q = float((d / s).upper())
        if not math.isfinite(q):
            raise ArithmeticError("invalid validation sample")
        worst = max(worst, q)
    return worst


@lru_cache(maxsize=24)
def _dct(n, bits):
    # FLINT's orthonormal type-II DCT needs an extra 1/sqrt(2) for row zero.
    a = arb_mat.dct(n) * (arb(2) / n).sqrt()
    r = arb(1) / n
    for j in range(n):
        a[0, j] = r
    nodes = tuple(_mid(((arb(2 * j + 1) / (2 * n)).cos_pi() + 1) / 2) for j in range(n))
    return a, nodes


def _basis(n, u):
    y = [arb(1), u]
    x = 2 * u
    for _ in range(2, n):
        y.append(x * y[-1] - y[-2])
    return y


def _weights(n, u, bits):
    s = 1 << bits
    return [_round(v, s) for v in _basis(n, u)]


def _point(p, q, t):
    return tuple(x + t * (y - x) for x, y in zip(p, q))


def _position(p, q, point):
    v = tuple(map(_r, point))
    if len(v) != 2:
        raise ValueError("expected x' and z'")
    i = int(q[0] == p[0])
    t = (v[i] - p[i]) / (q[i] - p[i])
    if not 0 <= t <= 1 or _point(p, q, t) != v:
        raise ValueError("point outside compiled segment")
    return t


class _Panel:
    """Map t to a Chebyshev coordinate linearly or in log distance to a pole."""

    def __init__(self, a, b, c=None):
        self.a, self.b, self.c = a, b, c
        if not 0 <= a < b <= 1 or (c is not None and a <= c <= b):
            raise ValueError("invalid interval")
        if c is not None:
            self.ratio = aq((b - c) / (a - c)).log()

    def coordinate(self, t):
        if self.c is None:
            return aq(2 * (t - self.a) / (self.b - self.a) - 1)
        return 2 * aq((t - self.c) / (self.a - self.c)).log() / self.ratio - 1

    def point(self, v):
        if self.c is None:
            return self.a + v * (self.b - self.a)
        return self.c + (self.a - self.c) * _mid((aq(v) * self.ratio).exp())

    def token(self):
        return str(self.a), str(self.b), str(self.c) if self.c is not None else ""


def _fit(at, labels, panel, n, bits, digits, extra=()):
    dct, nodes = _dct(n, ctx.prec)
    samples = [_flat(at(panel.point(u)), labels) for u in nodes]
    a = dct * arb_mat(samples)
    scale = 1 << bits
    # Use exact integers for the expensive contractions. Quantisation uses
    # an absolute scale, so small values do not lose digits to large neighbours.
    coeff = [[_round(a[i, j], scale) for j in range(a.ncols())] for i in range(n)]
    # Only drop coefficients when their whole absolute tail is tiny.
    budget = scale // (10 ** (digits + 3))
    while len(coeff) > 4:
        size = max(map(abs, coeff[-1]))
        if size > budget:
            break
        budget -= size
        coeff.pop()
    mat = fmpz_mat(coeff)
    f = arb(2) ** (-2 * bits)
    tests = [panel.a, panel.b, *(panel.point(Q(i, 17)) for i in (1, 4, 8, 11, 15)), *extra]
    tests = list(dict.fromkeys(t for t in tests if panel.a <= t <= panel.b))
    worst = 0.0
    for t in tests:
        w = _weights(len(coeff), panel.coordinate(t), bits)
        result = (fmpz_mat(1, len(w), w) * mat).entries()
        ref = _flat(at(t), labels)
        worst = max(worst, _err([x * f for x in result], ref))
        if worst > 10.0 ** (-digits):
            return None
    return dict(interval=panel.token(), coeff=coeff, checked=len(tests), error=worst)


def _compile(at, labels, centres, bits, digits, n, depth, gap):
    """Use one panel when smooth. Resolve a failing centre separately on each side."""
    centres = sorted(set(x for x in centres if 0 < x < 1))
    probes = [c + sign * gap * Q(5, 4) for c in centres for sign in (-1, 1)]
    parts = []

    def visit(panel, d):
        a, b, c = panel.a, panel.b, panel.c
        try:
            part = _fit(at, labels, panel, n, bits, digits, probes)
        except (ValueError, ArithmeticError) as e:
            if "singular centre" not in str(e):
                raise
            part = None
        if part is not None:
            parts.append(part)
            return
        if d <= 0:
            raise ArithmeticError(f"unresolved samples for {labels[0]} on [{float(a)}, {float(b)}]")
        inside = [x for x in centres if a < x < b]
        if inside:
            # Bisect between centres so each logarithmic map sees just one.
            if len(inside) > 1:
                k = len(inside) // 2
                t = (inside[k - 1] + inside[k]) / 2
                visit(_Panel(a, t), d - 1)
                visit(_Panel(t, b), d - 1)
                return
            x = inside[0]
            if min(x - a, b - x) <= gap:
                raise ArithmeticError("unresolved neighbouring centres")
            for end in (a, b):
                u = end
                sign = 1 if end > x else -1
                while abs(u - x) > gap:
                    v = x + sign * max(gap, abs(u - x) / 64)
                    visit(_Panel(min(u, v), max(u, v), x), d - 1)
                    u = v
            return
        mid = panel.point(Q(1, 2))
        visit(_Panel(a, mid, c), d - 1)
        visit(_Panel(mid, b, c), d - 1)

    visit(_Panel(Q(0), Q(1)), depth)
    return sorted(parts, key=lambda p: Q(p["interval"][0]))


def _combine(blocks):
    # Systems sharing a subdivision can be contracted by one matrix product.
    shared = defaultdict(list)
    for indices, parts in blocks:
        shared[tuple(tuple(p["interval"]) for p in parts)].append((indices, parts))
    out = []
    for group in shared.values():
        idx = [i for indices, _ in group for i in indices]
        merged = []
        for parts in zip(*(v for _, v in group)):
            n = max(len(p["coeff"]) for p in parts)
            coef = [[] for _ in range(n)]
            for p in parts:
                c = p["coeff"]
                for j in range(n):
                    coef[j].extend(c[j] if j < len(c) else [0] * len(c[0]))
            merged.append(
                dict(
                    interval=parts[0]["interval"],
                    coeff=coef,
                    checked=sum(p["checked"] for p in parts),
                    error=max(p["error"] for p in parts),
                )
            )
        out.append(dict(indices=idx, parts=merged))
    return out


class SpectralLine:
    """Validated polynomial approximations to complex outputs on a finite line.
    at() returns acb values. array() returns complex128 for fast scans.
    Provide matching original data for the guard bands near singular centres.
    Exact singular limits require separate analysis.
    """

    @classmethod
    def build(cls, source, *, digits=32, n=52, depth=8, gap=Q(1, 2**20), progress=None):
        if not (10 <= digits <= 100 and 12 <= n <= 256 and 0 <= depth <= 16):
            raise ValueError("invalid accuracy, order or depth")
        gap = _r(gap)
        if not 0 < gap < Q(1, 100):
            raise ValueError("invalid centre exclusion")
        name = None
        if isinstance(source, (str, Path)):
            name = fingerprint(source)
            if __package__:
                from .frobstore import MasterSet
                from .frobcharts import Expansion
            else:
                from frobstore import MasterSet
                from frobcharts import Expansion
            with open(source, "rb") as f:
                is_expansion = f.readline(64) == b"FrobInt-interval-1\n"
            source = Expansion.load(source) if is_expansion else MasterSet.load(source)
        stores = getattr(source, "stores", None)
        if stores:
            p, q, _ = stores[0].pieces[0]
            if any(len(s.pieces) != 1 or s.pieces[0][:2] != (p, q) for s in stores):
                raise ValueError("pack a shared segment first")
        else:
            p, q = source.start, source.end
            stores = [source]
        bits = math.ceil((digits + 12) * math.log2(10))
        with ctx.workprec(max(200, bits + 72)):
            labels, blocks, holes = [], [], set()
            for st in stores:
                centres = []
                if hasattr(st, "pieces"):
                    for tile in st._piece(*st.pieces[0]):
                        if not tile.reg and tile.c.imag.contains(0):
                            centres.append(_mid(tile.c.real))
                # Round only the subdivision locations, never the input coordinates.
                centres = [t.limit_denominator(10**16) for t in centres]
                holes.update(centres)

                def at(t):
                    return st.at(_point(p, q, t))

                own = _orders(at(Q(0)))
                if not own:
                    raise ValueError("empty output set")
                parts = _compile(at, own, centres, bits, digits, n, depth, gap)
                blocks.append((list(range(len(labels), len(labels) + len(own))), parts))
                labels.extend(own)
                if progress:
                    progress(st.key, len(parts), max(p["error"] for p in parts))
            doc = dict(
                start=list(map(str, p)),
                end=list(map(str, q)),
                labels=labels,
                bits=bits,
                digits=digits,
                source=name,
                holes=list(map(str, sorted(holes))),
                gap=str(gap),
                blocks=_combine(blocks),
            )
            return cls(doc)

    def __init__(self, doc):
        self._source_path = None
        self._original = None
        self.data = doc
        self.bits = doc["bits"]
        self.digits = doc["digits"]
        self.start, self.end = tuple(map(Q, doc["start"])), tuple(map(Q, doc["end"]))
        self.labels = tuple(map(tuple, doc["labels"]))
        self.gap = Q(doc["gap"])
        self.holes = list(map(Q, doc["holes"]))
        if (
            len(self.start) != 2
            or len(self.end) != 2
            or self.start == self.end
            or not self.labels
            or len(set(self.labels)) != len(self.labels)
            or not 10 <= self.digits <= 100
            or not self.digits * math.log2(10) <= self.bits <= 1024
            or not 0 < self.gap < Q(1, 100)
        ):
            raise ValueError("invalid spectral parameters")
        self.groups = []
        used = []
        with ctx.workprec(self.bits + 72):
            self.scale = arb(2) ** (-2 * self.bits)
            for block in doc["blocks"]:
                idx = block["indices"]
                used.extend(idx)
                group = []
                for part in block["parts"]:
                    a, b, c = part["interval"]
                    panel = _Panel(Q(a), Q(b), Q(c) if c else None)
                    mat = fmpz_mat(part["coeff"])
                    if (
                        mat.ncols() != 2 * len(idx)
                        or not 2 <= mat.nrows() <= 256
                        or not 0 <= part["error"] <= 10.0 ** (-self.digits)
                    ):
                        raise ValueError("unvalidated spectral table")
                    panel.matrix = mat
                    panel.raw = part["coeff"]
                    panel.fp = None
                    group.append(panel)
                if not group:
                    raise ValueError("empty table")
                self.groups.append((idx, group))
        if sorted(used) != list(range(len(self.labels))):
            raise ValueError("missing or duplicate outputs")

    def save(self, path):
        _save(path, _MAGIC, self.data)

    @classmethod
    def load(cls, path, *, expected=None):
        doc = _load(path, _MAGIC)
        if expected is not None and (not doc["source"] or doc["source"] != fingerprint(expected)):
            raise ValueError("source changed")
        obj = cls(doc)
        if expected is not None:
            obj._source_path = Path(expected).resolve()
        return obj

    def _fallback(self, point):
        if self._source_path is None:
            raise ValueError("near a singular centre, supply the matching original expansion")
        if self._original is None:
            if __package__:
                from .frobstore import MasterSet
                from .frobcharts import Expansion
            else:
                from frobstore import MasterSet
                from frobcharts import Expansion
            src = self._source_path
            if fingerprint(src) != self.data["source"]:
                raise ValueError("source changed since opening")
            with src.open("rb") as f:
                cls = Expansion if f.readline(64) == b"FrobInt-interval-1\n" else MasterSet
            self._original = cls.load(src)
        return self._original.at(point)

    def _locate(self, t):
        for idx, group in self.groups:
            for p in group:
                if p.a <= t <= p.b:
                    yield idx, p
                    break
            else:
                raise ValueError("no validated polynomial for point")

    def at(self, point):
        point = tuple(point)
        t = _position(self.start, self.end, point)
        if any(abs(t - c) <= self.gap for c in self.holes):
            return self._fallback(point)
        result = {}
        with ctx.workprec(self.bits + 72):
            for idx, p in self._locate(t):
                w = _weights(p.matrix.nrows(), p.coordinate(t), self.bits)
                vals = iter((fmpz_mat(1, len(w), w) * p.matrix).entries())
                for i in idx:
                    g, k = self.labels[i]
                    result.setdefault(g, {})[k] = acb(next(vals), next(vals)) * self.scale
        return result

    def array(self, points):
        """complex128 rows, columns in self.labels order. Exact coordinate pairs."""
        import numpy as np

        ts = [_position(self.start, self.end, p) for p in points]
        out = np.empty((len(ts), len(self.labels)), dtype=np.complex128)
        buckets = defaultdict(list)
        columns = {}
        for i, t in enumerate(ts):
            if any(abs(t - c) <= self.gap for c in self.holes):
                vals = self._fallback(_point(self.start, self.end, t))
                out[i] = [complex(vals[g][k]) for g, k in self.labels]
                continue
            for idx, p in self._locate(t):
                buckets[p].append(i)
                columns[p] = idx
        with ctx.workprec(self.bits + 72):
            for p, rows in buckets.items():
                if p.fp is None:
                    p.fp = np.ldexp(np.asarray(p.raw, dtype=np.float64), -self.bits)
                # Calculate the local coordinate before conversion to double.
                u = np.asarray([float(p.coordinate(ts[i])) for i in rows])
                b = np.polynomial.chebyshev.chebvander(u, len(p.raw) - 1)
                values = b @ p.fp
                out[np.ix_(rows, columns[p])] = values[:, 0::2] + 1j * values[:, 1::2]
        if not np.isfinite(out).all():
            raise ArithmeticError("unrepresentable binary64 output")
        return out
