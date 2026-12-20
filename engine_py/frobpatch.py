# SPDX-License-Identifier: GPL-3.0-or-later
"""Fit and independently test a bivariate Chebyshev expansion."""

from __future__ import annotations

from fractions import Fraction as Q
import math
from flint import acb, arb, arb_mat, fmpz_mat, ctx

if __package__:
    from .frobspectral import (
        _r,
        _weights,
        _flat,
        _err,
        _dct,
        _round,
        _orders,
        _save,
        _load,
        aq,
        _basis,
    )
else:
    from frobspectral import (
        _r,
        _weights,
        _flat,
        _err,
        _dct,
        _round,
        _orders,
        _save,
        _load,
        aq,
        _basis,
    )

_MAGIC = b"FrobInt-rectangle-1\n"


class TensorPatch:
    """Chebyshev interpolation on a rectangle with empirical validation."""

    @classmethod
    def build(cls, function, xrange, zrange, *, digits=22, nx=30, nz=30, key="function"):
        """Sample function((x, z)) at exact rational nodes and 28 extra points.

        The function returns {name: {order: acb}} and should use the current
        FLINT precision. Keep singularities outside the closed rectangle.
        """
        a, b = map(_r, xrange)
        p, q = map(_r, zrange)
        if not a < b or p == q:
            raise ValueError("invalid rectangle")
        if not (12 <= digits <= 90 and 8 <= nx <= 100 and 8 <= nz <= 100):
            raise ValueError("invalid dimensions or precision")
        bits = math.ceil((digits + 15) * math.log2(10))
        with ctx.workprec(max(216, bits + 85)):
            _, xx = _dct(nx, ctx.prec)
            zmat, zz = _dct(nz, ctx.prec)
            xs = [(a + (b - a) * t).limit_denominator(32768) for t in xx]
            if len(set(xs)) != nx or not all(a < x < b for x in xs):
                raise ValueError("x nodes unresolved. Increase the width of the rectangle")
            labels = _orders(function((a, p)))
            if not labels:
                raise ValueError("empty output set")
            width = len(labels) * 2
            # Use the actual rational nodes instead of assuming exact DCT nodes.
            design = arb_mat([_basis(nx, aq(2 * (x - a) / (b - a) - 1)) for x in xs])
            interpolation = design.inv()
            zrows = []
            for x in xs:
                samples = arb_mat([_flat(function((x, p + (q - p) * t)), labels) for t in zz])
                zrows.append((zmat * samples).entries())
            cube = interpolation * arb_mat(zrows)
            scale = 1 << bits
            rows = [
                [_round(cube[i, j * width + k], scale) for k in range(width)]
                for i in range(nx)
                for j in range(nz)
            ]
            doc = dict(
                key=key,
                labels=labels,
                origin=[str(a), str(p)],
                end=[str(b), str(q)],
                nx=nx,
                nz=nz,
                digits=digits,
                bits=bits,
                rows=rows,
            )
            obj = cls(doc)
            error = 0.0
            # Check held-out positions directly against the supplied function.
            for x in (a, b, a + (b - a) * Q(4, 13), a + (b - a) * Q(9, 17)):
                for t in [Q(0), Q(1), Q(1, 11), Q(3, 10), Q(1, 2), Q(7, 9), Q(19, 20)]:
                    pt = (x, p + t * (q - p))
                    ref = _flat(function(pt), labels)
                    error = max(error, _err(_flat(obj.at(pt), labels), ref))
            if error > 10.0 ** (-digits):
                raise ArithmeticError(
                    f"unresolved rectangular fit ({error:.3g}). Increase nx, nz or use a smaller region"
                )
            doc.update(checked=28, max_scaled_error=error)
            return obj

    def __init__(self, data):
        self.data = data
        self.labels = tuple(map(tuple, data["labels"]))
        self.key = data["key"]
        self.origin = tuple(map(Q, data["origin"]))
        self.end = tuple(map(Q, data["end"]))
        self.nx, self.nz = data["nx"], data["nz"]
        self.bits = data["bits"]
        self.digits = data["digits"]
        if (
            len(self.origin) != 2
            or len(self.end) != 2
            or not self.labels
            or len(set(self.labels)) != len(self.labels)
            or not self.origin[0] < self.end[0]
            or self.origin[1] == self.end[1]
            or not 8 <= self.nx <= 100
            or not 8 <= self.nz <= 100
            or not 64 <= self.bits <= 512
            or not 12 <= self.digits <= 90
        ):
            raise ValueError("invalid patch")
        if any(type(c) is not int for row in data["rows"] for c in row):
            raise ValueError("expected integer tensor coefficients")
        self.table = fmpz_mat(data["rows"])
        if self.table.nrows() != self.nx * self.nz or self.table.ncols() != 2 * len(self.labels):
            raise ValueError("incorrect tensor dimensions")
        self.scale = arb(2) ** (-3 * self.bits)
        self.fp = None

    def _coord(self, point):
        x, z = map(_r, point)
        u, v = ((t - a) / (b - a) for t, a, b in zip((x, z), self.origin, self.end))
        if not (0 <= u <= 1 and 0 <= v <= 1):
            raise ValueError("point outside compiled rectangle")
        return 2 * u - 1, 2 * v - 1

    def at(self, point):
        u, v = self._coord(point)
        with ctx.workprec(self.bits + 80):
            x = _weights(self.nx, aq(u), self.bits)
            z = _weights(self.nz, aq(v), self.bits)
            vec = fmpz_mat(1, self.nx * self.nz, [a * b for a in x for b in z])
            ans = iter((vec * self.table).entries())
            out = {}
            for g, k in self.labels:
                out.setdefault(g, {})[k] = acb(next(ans), next(ans)) * self.scale
            return out

    def array(self, points):
        import numpy as np

        pts = list(map(self._coord, points))
        if self.fp is None:
            self.fp = np.ldexp(np.asarray(self.data["rows"], dtype=np.float64), -self.bits).reshape(
                self.nx, -1
            )
        out = np.empty((len(pts), len(self.labels)), dtype=complex)
        for i in range(0, len(pts), 256):
            chunk = pts[i : i + 256]
            x = np.polynomial.chebyshev.chebvander([float(u) for u, v in chunk], self.nx - 1)
            z = np.polynomial.chebyshev.chebvander([float(v) for u, v in chunk], self.nz - 1)
            val = np.einsum("ij,ijk->ik", z, (x @ self.fp).reshape(len(x), self.nz, -1))
            out[i : i + len(chunk)] = val[:, 0::2] + 1j * val[:, 1::2]
        if not np.isfinite(out).all():
            raise ArithmeticError("binary64 overflow")
        return out

    def save(self, path):
        _save(path, _MAGIC, self.data)

    @classmethod
    def load(cls, path):
        data = _load(path, _MAGIC)
        obj = cls(data)
        if not data.get("checked", 0) or not 0 <= data["max_scaled_error"] <= 10.0 ** (-obj.digits):
            raise ValueError("unverified patch")
        return obj
