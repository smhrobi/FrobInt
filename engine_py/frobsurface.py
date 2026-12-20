# SPDX-License-Identifier: GPL-3.0-or-later
"""Compile the FS1 logarithmic x' comb to a tensor series of the final masters.

The vertical coordinate uses Chebyshev polynomials on logit subintervals.
Horizontally we retain the actual rational nodes from FS1, with the nested
comparison to a coarser subset. This optional interpolation is empirical.
"""

from __future__ import annotations

from fractions import Fraction as Q
from collections import defaultdict
import math
from pathlib import Path
from flint import acb, arb, arb_mat, fmpz_mat, ctx

if __package__:
    from .frobspectral import (
        _r,
        _mid,
        _weights,
        _flat,
        _err,
        _dct,
        _round,
        _orders,
        _save,
        _load,
        aq,
        fingerprint,
    )
    from .frobsidis import load
    from .frobstore import FS1Store
else:
    from frobspectral import (
        _r,
        _mid,
        _weights,
        _flat,
        _err,
        _dct,
        _round,
        _orders,
        _save,
        _load,
        aq,
        fingerprint,
    )
    from frobsidis import load
    from frobstore import FS1Store

_MAGIC = b"FrobInt-Comb-1\n"
_FACTORED = b"FrobInt-Comb-2\n"


def _logit(q):
    return aq(q / (1 - q)).log()


def _inverse(t):
    return _mid(1 / (1 + (-t).exp()))


def _bary(nodes):
    return [
        1 / math.prod((x - y for j, y in enumerate(nodes) if i != j), start=arb(1))
        for i, x in enumerate(nodes)
    ]


def _lagrange(x, nodes, weights):
    for i, y in enumerate(nodes):
        if x.overlaps(y):
            # The input may be closer than working precision to a node.
            return [arb(int(i == j)) for j in range(len(nodes))]
    row = [w / (x - y) for y, w in zip(nodes, weights)]
    scale = 1 / sum(row)
    return [v * scale for v in row]


def _slab(st, x, a, b, n, bits, digits, labels):
    def at(z):
        return _flat(st.at((x, z)), labels)

    dct, nodes = _dct(n, ctx.prec)
    start, end = _logit(a), _logit(b)

    def sample(t):
        return _inverse(start + aq(t) * (end - start))

    samples = [at(sample(t)) for t in nodes]
    aij = dct * arb_mat(samples)
    scale = 1 << bits
    coeff = [[_round(aij[i, j], scale) for j in range(aij.ncols())] for i in range(n)]
    mat = fmpz_mat(coeff)
    f = arb(2) ** (-2 * bits)
    err = 0.0
    for t in [Q(0), Q(1), Q(1, 19), Q(5, 19), Q(9, 19), Q(13, 19), Q(18, 19)]:
        z = a if not t else b if t == 1 else sample(t)
        w = _weights(n, 2 * (_logit(z) - start) / (end - start) - 1, bits)
        val = (fmpz_mat(1, len(w), w) * mat).entries()
        err = max(err, _err([v * f for v in val], at(z)))
        if err > 10.0 ** (-digits):
            return None, err
    return coeff, err


def _grid(db, key):
    if key not in db.heavy:
        raise ValueError("unrecognised system")
    base = db.root / "FS1/work"
    src = base / "comb57/xs.json"
    xs = list(map(Q, load(src)["xs"]))
    if len(xs) != 57 or xs != sorted(set(xs)) or not 0 < xs[0] < xs[-1] < 1:
        raise ValueError("expected 57 ordered x' lines")
    files = [src]
    stores = []
    positions = {}
    for i in range(5):
        d = base / "stores_comb" / key / "c57" / f"C{i}"
        index = load(d / "index.json")
        if index["key"] != key or not index.get("finished") or index.get("branch_failed"):
            raise ValueError("incomplete FS1 comb chunk")
        files.extend([d / "index.json", d / "decode.pkl.xz"])
        st = FS1Store(d, targets=db.targets(key), cache_size=1)
        if any(
            (g, o) not in st.decode_terms
            for g in st.targets
            for o in range(db.lowest[g], db.need[g] + 1)
        ):
            raise ValueError("incomplete target orders")
        for a, b, name in st.pieces:
            if a[0] == b[0] and a[0] in xs:
                positions.setdefault(a[0], set()).add(i)
        stores.append(st)
    if set(positions) != set(xs) or any(len(v) != 1 for v in positions.values()):
        raise ValueError("missing or duplicate x' lines")
    return xs, [stores[next(iter(positions[x]))] for x in xs], files


def build_slab(db, key, a, b, *, n=40, digits=21, progress=None):
    """Build and check a z' interval independently for checkpointing."""
    a, b = _r(a), _r(b)
    if not 0 < a < b < 1 or not 12 <= n <= 160 or not 12 <= digits <= 40:
        raise ValueError("invalid vertical interval, degree or precision")
    xs, stores, files = _grid(db, key)
    bits = math.ceil((digits + 15) * math.log2(10))
    with ctx.workprec(max(200, bits + 72)):
        labels = _orders(stores[0].at((xs[0], a)))
        data = []
        worst = 0.0
        for i, (x, st) in enumerate(zip(xs, stores)):
            for p, q, name in st.pieces:
                if x == p[0] == q[0] and max(min(p[1], q[1]), a) <= min(max(p[1], q[1]), b):
                    files.append(st.path / name)
            coeff, err = _slab(st, x, a, b, n, bits, digits, labels)
            if coeff is None:
                raise ArithmeticError(
                    f"line {i} on {a}..{b}, error {err:.2e}. Split the z' interval or increase the order"
                )
            worst = max(worst, err)
            data.append(coeff)
            if progress:
                progress(i + 1, err)
    return dict(
        key=key,
        xs=list(map(str, xs)),
        labels=labels,
        bits=bits,
        vertical_digits=digits,
        a=str(a),
        b=str(b),
        n=n,
        coeff=data,
        error=worst,
        files={str(f.relative_to(db.root)): fingerprint(f) for f in set(files)},
    )


class CombSurface:
    """Tensor interpolation from a complete FS1 comb for one system."""

    @classmethod
    def build(cls, db, key, intervals, **kwargs):
        return cls([build_slab(db, key, a, b, **kwargs) for a, b in intervals])

    @classmethod
    def from_catalog(cls, db, key, *, digits=21, n=62):
        """Compile the nine intervals used by the 57-line FS1 campaign.
        n is a cap on sample count. Use build() for individual intervals.
        """
        intervals = [
            ("1/100", "1/30", 44),
            ("1/30", "1/10", 42),
            ("1/10", "1/5", 40),
            ("1/5", "2/7", 34),
            ("2/7", "9/20", 38),
            ("9/20", "7/10", 46),
            ("7/10", "9/10", 48),
            ("9/10", "99/100", 52),
            ("99/100", "9999/10000", 62),
        ]
        return cls([build_slab(db, key, a, b, n=min(n, m), digits=digits) for a, b, m in intervals])

    def __init__(self, panels):
        self.data = sorted(panels, key=lambda p: Q(p["a"]))
        if not self.data:
            raise ValueError("empty surface")
        first = self.data[0]
        self._fp = {}
        self._norm = {}
        self.bits = first["bits"]
        self.key = first["key"]
        self.labels = tuple(map(tuple, first["labels"]))
        self.xs = list(map(Q, first["xs"]))
        self.powers = tuple(first.get("powers", []))
        if "powers" in first and (
            len(self.powers) != len(self.labels)
            or any(type(k) is not int or abs(k) > 64 for k in self.powers)
        ):
            raise ValueError("invalid horizontal powers")
        if (
            not self.labels
            or len(set(self.labels)) != len(self.labels)
            or len(self.xs) != 57
            or not 64 <= self.bits <= 256
            or self.xs != sorted(set(self.xs))
            or not 0 < self.xs[0] < self.xs[-1] < 1
        ):
            raise ValueError("invalid surface parameters")
        self.panels = []
        sources = {}
        with ctx.workprec(self.bits + 80):
            self.s = list(map(_logit, self.xs))
            self.w = _bary(self.s)
            self.w2 = _bary(self.s[::2])
            self.scale = arb(2) ** (-3 * self.bits)
            for p in self.data:
                a, b, n = Q(p["a"]), Q(p["b"]), p["n"]
                if (
                    any(
                        p[k] != first[k] for k in ("key", "bits", "xs", "labels", "vertical_digits")
                    )
                    or any(p.get(k) != first.get(k) for k in ("source", "boundary", "powers"))
                    or (("source" in p) != ("boundary" in p))
                    or not 0 < a < b < 1
                    or not 12 <= n <= 160
                    or not 0 <= p["error"] <= 10.0 ** (-p["vertical_digits"])
                    or (self.panels and self.panels[-1][1] > a)
                ):
                    raise ValueError("inconsistent surface panels")
                for f, h in p["files"].items():
                    if sources.setdefault(f, h) != h:
                        raise ValueError("inconsistent input fingerprints")
                z = p["coeff"]
                if len(z) != len(self.xs) or any(
                    len(m) != n or any(len(r) != 2 * len(self.labels) for r in m) for m in z
                ):
                    raise ValueError("bad tensor dimensions")
                mat = fmpz_mat([r for m in z for r in m])
                self.panels.append((a, b, n, _logit(a), _logit(b), mat))
        self.files = sources

    def factored(self, closure):
        """Interpolate M/(2x')**p, restoring the known power after interpolation.
        Use the export's decoder exponents for p. Requires a direct surface
        and matching boundary inputs. Validate the new representation
        against independent points before adopting it for a new family.
        """
        p0 = self.data[0]
        if (
            self.powers
            or self.key != closure.key
            or p0.get("source") != closure.sha256
            or p0.get("boundary") != closure.boundary_sha256
        ):
            raise ValueError("expected an unfactored direct surface with matching inputs")
        powers = [closure.decode_terms[m, int(k)][0] for m, k in self.labels]
        if any(type(k) is not int or abs(k) > 64 for k in powers):
            raise ValueError("invalid powers")
        # Undoing the smallest prefactor can enlarge coefficients. Add
        # storage bits for any amplification on restoring a large factor.
        largest = max((2 * x) ** k for x in (self.xs[0], self.xs[-1]) for k in powers)
        extra = (math.ceil(largest) - 1).bit_length()
        if self.bits + extra > 256:
            raise ValueError("factored coefficients exceed storage precision")
        scales = [[(1 << extra) / (2 * x) ** k for k in powers for _ in range(2)] for x in self.xs]
        data = []
        for p in self.data:
            blocks = []
            for block, factors in zip(p["coeff"], scales):
                blocks.append(
                    [
                        [
                            (2 * a * f.numerator + f.denominator) // (2 * f.denominator)
                            for a, f in zip(row, factors)
                        ]
                        for row in block
                    ]
                )
            data.append(dict(p, coeff=blocks, powers=powers, bits=self.bits + extra))
        return type(self)(data)

    def save(self, path):
        _save(path, _FACTORED if self.powers else _MAGIC, self.data)

    @classmethod
    def load(cls, path, *, expected=None):
        with Path(path).open("rb") as f:
            magic = f.readline(64)
        if magic not in (_MAGIC, _FACTORED):
            raise ValueError("unrecognised surface")
        obj = cls(_load(path, magic))
        if bool(obj.powers) != (magic == _FACTORED):
            raise ValueError("inconsistent surface encoding")
        if expected is not None:
            targets = expected.targets(obj.key)
            if set(targets) != {g for g, k in obj.labels} or any(
                (g, str(k)) not in obj.labels
                for g in targets
                for k in range(expected.lowest[g], expected.need[g] + 1)
            ):
                raise ValueError("comb targets or required orders changed")
            if "source" in obj.data[0]:
                c = expected.closure(obj.key)
                panel = obj.data[0]
                if obj.powers and obj.powers != tuple(
                    c.decode_terms[m, int(k)][0] for m, k in obj.labels
                ):
                    raise ValueError("changed decoder powers")
                if panel["source"] != c.sha256 or panel["boundary"] != c.boundary_sha256:
                    raise ValueError("changed direct solver export or boundary")
            for name, digest in obj.files.items():
                target = expected.root / name
                if (
                    Path(name).is_absolute()
                    or ".." in Path(name).parts
                    or fingerprint(target) != digest
                ):
                    raise ValueError("changed comb source")
        return obj

    def _table(self, j):
        import numpy as np

        if j not in self._fp:
            coeff = np.asarray(self.data[j]["coeff"], dtype=np.float64)
            self._fp[j] = np.ldexp(coeff, -self.bits).reshape(len(self.xs), -1)
        return self._fp[j]

    @staticmethod
    def _horizontal(x, nodes, weights):
        """Barycentric weights for a batch in logit coordinates."""
        import numpy as np

        diff = np.subtract.outer(x, nodes)
        equal = diff == 0
        # Scale by the nearest distance, replacing 0/0 by the unit weight.
        nearest = np.min(abs(diff), axis=1, keepdims=True)
        ratio = np.divide(nearest, diff, out=equal.astype(float), where=~equal)
        horizontal = ratio * weights
        horizontal /= horizontal.sum(axis=1, keepdims=True)
        return horizontal

    @staticmethod
    def _contract(h, coeff):
        """Guard against large cancelling weights on irregular x grids."""
        import numpy as np

        out = h @ coeff
        # The weights sum to one analytically. Restore that identity in
        # extended precision when the barycentric sum is poorly conditioned.
        high = np.abs(h).sum(axis=1) > 128
        if high.any():
            rows = h[high].astype(np.longdouble)
            rows /= rows.sum(axis=1, keepdims=True)
            out[high] = rows @ coeff.astype(np.longdouble)
        return out

    def _refine(self, j, h, v, values, scale, *, cartesian):
        """Re-evaluate cancellation-prone entries with the opposite
        contraction order and a wider accumulator when available. This
        guards arithmetic in the binary64 path, not interpolation error.
        """
        import numpy as np

        n = self.panels[j][2]
        coeff = self._table(j).reshape(len(self.xs), n, len(self.labels), 2)
        if j not in self._norm:
            self._norm[j] = np.abs(coeff).sum(axis=(1, 3))
        # Losing nine or more bits to cancellation can push the scaled
        # double precision error past 1e-13. Test before restoring powers.
        peak = (np.abs(h) @ self._norm[j]) * scale
        if cartesian:
            limit = np.maximum(1, np.abs(values) * scale[:, None, :])
            flagged = np.nonzero(peak[:, None, :] > 512 * limit)
        else:
            flagged = np.nonzero(peak > 512 * np.maximum(1, np.abs(values) * scale))
        for index in zip(*flagged):
            i, k = index[0], index[-1]
            t = index[1] if cartesian else i
            a = coeff[:, :, k].astype(np.longdouble)
            w = v[t].astype(np.longdouble)
            row = h[i].astype(np.longdouble)
            values[index] = complex(row @ (a[:, :, 0] @ w), row @ (a[:, :, 1] @ w))

    def _vertical(self, z):
        for j, (a, b, _, za, zb, _) in enumerate(self.panels):
            if a <= z <= b:
                return j, float(2 * (_logit(z) - za) / (zb - za) - 1)
        raise ValueError("z' outside validated surface")

    def array_grid(self, xs, zs):
        """Evaluate a Cartesian mesh in complex128. Shape (len(xs), len(zs),
        len(labels)). Each x' is interpolated just once per occupied panel.
        Use .at for multiprecision and .array for arbitrary point pairs.
        """
        import numpy as np

        xs, zs = list(map(_r, xs)), list(map(_r, zs))
        if any(not self.xs[0] <= x <= self.xs[-1] for x in xs):
            raise ValueError("x' outside comb")
        groups = defaultdict(list)
        with ctx.workprec(self.bits + 80):
            x = list(map(float, map(_logit, xs)))
            for i, z in enumerate(zs):
                j, v = self._vertical(z)
                groups[j].append((i, v))
        out = np.empty((len(x), len(zs), len(self.labels)), dtype=np.complex128)
        if not out.size:
            return out
        if self.powers:
            scale = np.power(2 * np.asarray(xs, dtype=float)[:, None], self.powers)
        horizontal = self._horizontal(x, list(map(float, self.s)), list(map(float, self.w)))
        for j, group in groups.items():
            rows, coords = zip(*group)
            n = self.panels[j][2]
            vertical = np.polynomial.chebyshev.chebvander(coords, n - 1)
            # Tile both axes so intermediates stay small for large scans.
            for lo in range(0, len(x), 64):
                h = horizontal[lo : lo + 64]
                table = self._contract(h, self._table(j)).reshape(len(h), n, -1)
                for k in range(0, len(rows), 128):
                    sl = list(rows[k : k + 128])
                    values = vertical[k : k + 128] @ table
                    if not np.isfinite(values).all():
                        raise ArithmeticError("unrepresentable binary64 output")
                    block = values[..., 0::2] + 1j * values[..., 1::2]
                    if self.powers:
                        self._refine(
                            j,
                            h,
                            vertical[k : k + 128],
                            block,
                            scale[lo : lo + len(h)],
                            cartesian=True,
                        )
                    out[lo : lo + len(h), sl] = block
        if self.powers:
            out *= scale[:, None, :]
            if not np.isfinite(out).all():
                raise ArithmeticError("unrepresentable binary64 output")
        return out

    def array(self, points):
        """Evaluate a batch of exact coordinate pairs in complex128, in labels order."""
        import numpy as np

        groups = defaultdict(list)
        factors = []
        with ctx.workprec(self.bits + 80):
            for i, point in enumerate(points):
                x, z = map(_r, point)
                if not self.xs[0] <= x <= self.xs[-1]:
                    raise ValueError("x' outside comb")
                j, v = self._vertical(z)
                groups[j].append((i, float(_logit(x)), v))
                if self.powers:
                    factors.append(float(2 * x))
        out = np.empty((sum(map(len, groups.values())), len(self.labels)), dtype=np.complex128)
        if self.powers:
            scale = np.power(np.asarray(factors)[:, None], self.powers)
        nodes = np.array(list(map(float, self.s)))
        weights = np.array(list(map(float, self.w)))
        for j, group in groups.items():
            coeff = self._table(j)
            n = self.panels[j][2]
            for start in range(0, len(group), 256):
                rows, x, z = zip(*group[start : start + 256])
                horizontal = self._horizontal(x, nodes, weights)
                vertical = np.polynomial.chebyshev.chebvander(z, n - 1)
                table = self._contract(horizontal, coeff).reshape(len(x), n, -1)
                v = np.einsum("ij,ijk->ik", vertical, table)
                values = v[:, 0::2] + 1j * v[:, 1::2]
                if self.powers:
                    self._refine(
                        j, horizontal, vertical, values, scale[list(rows)], cartesian=False
                    )
                out[list(rows)] = values
        if self.powers:
            out *= scale
        if not np.isfinite(out).all():
            raise ArithmeticError("unrepresentable binary64 output")
        return out

    def _factors(self, x):
        if not self.powers:
            return None
        values = {k: aq((2 * x) ** k) for k in set(self.powers)}
        return [values[k] for k in self.powers]

    def _decode(self, entries, factors):
        row = {}
        for i, (g, k) in enumerate(self.labels):
            value = acb(next(entries), next(entries)) * self.scale
            row.setdefault(g, {})[k] = value if factors is None else value * factors[i]
        return row

    def at_grid(self, xs, zs):
        """Multiprecision Cartesian scan. Return rows of .at results in input
        order, using the same fixed-point weights and exact integer sums.
        Chunk large scans by x' when the full output would be too large.
        """
        xs, zs = list(map(_r, xs)), list(map(_r, zs))
        if any(not self.xs[0] <= x <= self.xs[-1] for x in xs):
            raise ValueError("x' outside comb")
        groups = defaultdict(list)
        output = [[None] * len(zs) for _ in xs]
        with ctx.workprec(self.bits + 80):
            for i, z in enumerate(zs):
                for j, (a, b, n, za, zb, _) in enumerate(self.panels):
                    if a <= z <= b:
                        u = 2 * (_logit(z) - za) / (zb - za) - 1
                        groups[j].append((i, _weights(n, u, self.bits)))
                        break
                else:
                    raise ValueError("z' outside validated surface")
            if not xs or not zs:
                return output
            h = fmpz_mat(
                [
                    [_round(c, 1 << self.bits) for c in _lagrange(_logit(x), self.s, self.w)]
                    for x in xs
                ]
            )
            factors = [self._factors(x) for x in xs]
            width = 2 * len(self.labels)
            for j, group in groups.items():
                rows, weights = zip(*group)
                n = self.panels[j][2]
                # Integer matrix products can be reassociated exactly.
                # Contract the shorter axis first, with one product per panel.
                blocks = self.data[j]["coeff"]
                v = fmpz_mat(list(weights))
                if len(rows) <= len(xs):
                    coeff = fmpz_mat([[a for block in blocks for a in block[k]] for k in range(n)])
                    entries = (v * coeff).entries()
                    size = len(self.xs) * width
                    for k, r in enumerate(rows):
                        m = fmpz_mat(len(self.xs), width, entries[k * size : (k + 1) * size])
                        values = iter((h * m).entries())
                        for i, row in enumerate(output):
                            row[r] = self._decode(values, factors[i])
                else:
                    coeff = fmpz_mat([[a for degree in block for a in degree] for block in blocks])
                    entries = (h * coeff).entries()
                    size = n * width
                    for i, row in enumerate(output):
                        m = fmpz_mat(n, width, entries[i * size : (i + 1) * size])
                        values = iter((v * m).entries())
                        for r in rows:
                            row[r] = self._decode(values, factors[i])
        return output

    def at(self, point, details=False):
        x, z = map(_r, point)
        if not self.xs[0] <= x <= self.xs[-1]:
            raise ValueError("x' outside comb")
        with ctx.workprec(self.bits + 80):
            x0 = _logit(x)
            for a, b, n, za, zb, mat in self.panels:
                if a <= z <= b:
                    break
            else:
                raise ValueError("z' outside validated surface")
            wz = _weights(n, 2 * (_logit(z) - za) / (zb - za) - 1, self.bits)

            factors = self._factors(x)

            def value(coarse=False):
                stride = 2 if coarse else 1
                u = _lagrange(x0, self.s[::stride], self.w2 if coarse else self.w)
                ww = [0] * (n * len(self.xs))
                for i, v in enumerate(u):
                    c = _round(v, 1 << self.bits)
                    if c:
                        j = stride * i * n
                        ww[j : j + n] = [c * t for t in wz]
                return self._decode(iter((fmpz_mat(1, len(ww), ww) * mat).entries()), factors)

            y = value()
            if not details:
                return y
            coarse = value(True)
            discrepancy = {
                g: {k: abs(v - coarse[g][k]) for k, v in row.items()} for g, row in y.items()
            }
            return y, discrepancy
