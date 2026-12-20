# SPDX-License-Identifier: GPL-3.0-or-later
"""FrobInt direct rational systems. Exact line specialization and guarded
arbitrary-precision continuation at ordinary points. Data are never evaluated
as code. All path coordinates should be integer or rational strings.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import time
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
from flint import acb, arb, ctx, fmpq, fmpq_poly

BINARY = Path(__file__).resolve().parents[1] / "accelerator" / "frob-line"


def _r(x):
    if isinstance(x, fmpq):
        return Q(int(x.p), int(x.q))
    if isinstance(x, float):
        raise TypeError("use exact rationals or decimal strings for coordinates")
    return Q(x)


def _tok(z):
    if isinstance(z, (tuple, list)):
        if len(z) != 2:
            raise ValueError("two parts expected")
        return tuple(str(_r(x)) for x in z)
    if isinstance(z, (acb, arb)):
        if not z.is_finite():
            raise ValueError("nonfinite initial value")

        def exact_mid(x):
            mantissa, exponent = x.mid().man_exp()
            return str(int(mantissa) * Q(2) ** int(exponent))

        return (exact_mid(z.real), exact_mid(z.imag)) if isinstance(z, acb) else (exact_mid(z), "0")
    return str(_r(z)), "0"


def _complex(z):
    return complex(float(z[0]), float(z[1]))


def _read(sock):
    line = sock.stdout.readline()
    if not line:
        raise RuntimeError(f"line engine stopped ({sock.poll()})")
    if line.startswith(b"ERROR "):
        raise ArithmeticError(line.decode().strip())
    return line.decode().split()


def _poles(denominators):
    """Separate the distinct root balls using the square-free union."""
    union = fmpq_poly([1])
    for d in denominators:
        if len(d) <= 1:
            continue
        union *= d // union.gcd(d)
    if len(union) <= 1:
        return []
    poly = (union // union.gcd(union.derivative())).numer()
    with ctx.workprec(max(160, ctx.prec)):
        roots = []
        for v, m in poly.complex_roots():
            root = complex(v)
            if not (math.isfinite(root.real) and math.isfinite(root.imag)) or m != 1:
                raise ArithmeticError("could not separate path poles")
            if v.imag.contains(0) and not v.imag.is_zero():
                raise ArithmeticError("unresolved pole near real path")
            if v.rad() > 1e-18 * max(1, abs(root)):
                raise ArithmeticError("insufficient root resolution")
            roots.append(root)
        if len(roots) != len(poly) - 1 or len(set(roots)) != len(roots):
            raise ArithmeticError("root spacing below path resolution")
        return roots


def _plan(a, b, poles, side, ratio, *, budget=None):
    """Real endpoints. Isolate real crossings and go around each on the
    specified side in the physical coordinate. Never step through a pole."""
    if side not in (-1, 1) or not 0.02 <= ratio <= 0.65:
        raise ValueError("invalid detour or step ratio")
    if a == b:
        return []
    direction = 1 if b > a else -1
    lo, hi = sorted([float(a), float(b)])
    if lo == hi or not math.isfinite(hi - lo):
        raise ArithmeticError("unresolved endpoints")
    floor = 64 * math.ulp(max(abs(lo), abs(hi), 1.0))
    if any(min(abs(r - lo), abs(r - hi)) <= floor for r in poles):
        raise ArithmeticError("singular endpoint or inadequate spacing. Use a Frobenius chart")
    roots = sorted(
        (r.real for r in poles if r.imag == 0 and lo < r.real < hi), reverse=direction < 0
    )
    # A shared detour may bypass a whole group of close real poles. Its
    # rectangle must be free of nonreal poles on the chosen side, so that
    # shrinking it to the real segment preserves the analytic continuation.
    # Compare predicted convolution costs with the separate triangles.
    routes = []
    if roots:
        width = hi - lo
        clearance = min(
            (
                side * p.imag
                for p in poles
                if lo - floor <= p.real <= hi + floor and side * p.imag > 0
            ),
            default=math.inf,
        )
        for slope in (0.18, 0.32, 0.5, 0.75, 1.0):
            height = min(slope * width, clearance * 0.47)
            if height < floor * 16:
                continue
            for f in (0.08, 0.25, 0.5):
                offset = Q.from_float(f)
                h = Q.from_float(side * height)
                way = [(a + (b - a) * offset, h)]
                if f != 0.5:
                    way.append((b - (b - a) * offset, h))
                routes.append(way + [(b, Q(0))])
    way = []
    for z in roots:
        gap = min([abs(z - lo), abs(z - hi)] + [abs(z - p) for p in poles if p != z])
        if gap <= 10 * floor:
            break
        d = Q.from_float(gap * 0.42)
        c = Q.from_float(z)
        way.extend([(c - direction * d, Q(0)), (c, side * d), (c + direction * d, Q(0))])
    else:
        routes.append(way + [(b, Q(0))])
    best_cost = math.inf
    best = None
    ratios = (ratio,)
    if budget is not None:
        # Compare predicted convolution work, including the mandatory tail
        # window and the more expensive complex steps. Use different trial
        # radii on the second precision pass.
        digits, window = budget
        ratios = (
            (ratio, 0.34, 0.38, 0.44, 0.49, 0.52, 0.56)
            if ratio == 0.31
            else (ratio, 0.32, 0.36, 0.39, 0.43, 0.45, 0.50, 0.53)
        )
    for route in routes:
        for radius in ratios:
            try:
                plan = _partition(a, route, poles, radius, floor)
            except ArithmeticError:
                continue
            if budget is None:
                cost = sum(
                    (1.85 if c[1] or h[1] else 1.0) * (0.25 - 1 / math.log(r)) for c, h, r in plan
                )
            else:
                cost = sum(
                    (2.8 if c[1] or h[1] else 1.0)
                    * (max(30, math.ceil(digits / -math.log10(r)) + window + 1) + 12)
                    for c, h, r in plan
                )
            if cost < best_cost:
                best_cost = cost
                best = plan
    if best is None:
        raise ArithmeticError("no resolved path to requested endpoint")
    return best


def _partition(a, way, poles, ratio, floor):
    cur = (a, Q(0))
    plan = []
    for end in way:
        while end != cur:
            z = _complex(cur)
            rem = _complex(end) - z
            rad = min((abs(z - p) for p in poles), default=math.inf)
            if rad <= floor or len(plan) >= 5000:
                raise ArithmeticError("path too close to a pole")
            if abs(rem) <= ratio * rad:
                nxt = end
            else:
                q = z + (ratio * rad / abs(rem)) * rem
                nxt = (Q.from_float(q.real), Q.from_float(q.imag))
            if nxt == cur:
                raise ArithmeticError("step below path resolution")
            step = (nxt[0] - cur[0], nxt[1] - cur[1])
            size = abs(_complex(step))
            if (
                not math.isfinite(size)
                or size > 0.67 * rad
                or (size and math.isfinite(rad) and size / rad == 0)
            ):
                raise ArithmeticError("unsafe step")
            plan.append((cur, step, max(size / rad, 0.02)))
            cur = nxt
    return plan


@dataclass
class Run:
    values: list
    charts: list
    bits: int
    worst_tail_bits: int
    steps: int
    seconds: float
    convolution_seconds: float


class Line:
    """One exact rational ODE in u. Reuse its compiled coefficients for many
    destinations and independent boundary vectors. Use as a context manager.
    Each edge (i,j,k,w) means y'_i += w * rational[k] * y_j.
    Inputs are pairs [numerator,denominator] of sparse lists [a,b,"c"],
    meaning c*X**a*B**b. Axis x integrates X, z integrates B, t is affine.
    """

    def __init__(
        self,
        n,
        functions,
        edges,
        axis="x",
        factor=1,
        fixed=0,
        affine=None,
        selected=(),
        binary=None,
    ):
        self.binary = str(binary or os.environ.get("FROBINT_LINE", BINARY))
        self.n = n
        self.selected = tuple(selected)
        self.spec = (functions, edges, axis, factor, fixed, affine)
        self.sock = None

    @classmethod
    def from_matrix(cls, rows, selected=(), binary=None):
        """rows[i] holds (j, numerator, denominator) in ascending powers of u."""
        funcs, edges = [], []

        def sparse(q):
            return [[i, 0, str(_r(v))] for i, v in enumerate(q) if _r(v)]

        for i, row in enumerate(rows):
            for j, a, b in row:
                edges.append((i, j, len(funcs), 1))
                funcs.append([sparse(a), sparse(b)])
        return cls(len(rows), funcs, edges, selected=selected, binary=binary)

    def __enter__(self):
        if self.sock is not None:
            raise RuntimeError("line already open")
        t0 = time.perf_counter()
        functions, edges, axis, factor, fixed, affine = self.spec
        params = [_r(factor)]
        if axis == "t":
            if affine is None or len(affine) != 4:
                raise ValueError("affine=(X0,dX,B0,dB) required")
            params.extend(map(_r, affine))
        else:
            params.append(_r(fixed))
        if (
            axis not in ("x", "z", "t")
            or self.n <= 0
            or len(set(self.selected)) != len(self.selected)
            or any(not isinstance(i, int) or not 0 <= i < self.n for i in self.selected)
        ):
            raise ValueError("check dimension and selected indices")
        header = f"LINE {self.n} {axis} " + " ".join(map(str, params))
        header += (
            f" {len(functions)} {len(edges)} {len(self.selected)} "
            + " ".join(map(str, self.selected))
            + "\n"
        )
        self.sock = subprocess.Popen(
            [self.binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE, bufsize=1 << 18
        )
        try:
            w = self.sock.stdin.write
            w(header.encode())
            for f in functions:
                w(
                    f
                    if isinstance(f, (bytes, memoryview))
                    else json.dumps(f, separators=(",", ":")).encode()
                )
                w(b"\n")
            for i, j, k, c in edges:
                if int(c) != c:
                    raise ValueError("integer edge weight required")
                w(f"{i} {j} {k} {int(c)}\n".encode())
            self.sock.stdin.flush()
            msg = _read(self.sock)
            if len(msg) != 7 or msg[0] != "READY":
                raise RuntimeError(msg)
            self.stats = dict(
                denominators=int(msg[1]),
                polynomials=int(msg[2]),
                edges=int(msg[3]),
                width=int(msg[4]),
                native_build=float(msg[5]),
                max_degree=int(msg[6]),
            )
            denom = []
            for _ in range(self.stats["denominators"]):
                n, *cs = _read(self.sock)
                if len(cs) != int(n):
                    raise ArithmeticError("denominator transfer")
                denom.append(fmpq_poly([fmpq(x) for x in cs]))
            self.poles = _poles(denom)
            self.stats.update(poles=len(self.poles), build=time.perf_counter() - t0)
            return self
        except BaseException:
            self.close()
            raise

    def close(self):
        if self.sock is not None:
            p = self.sock
            self.sock = None
            try:
                p.stdin.close()
            except BrokenPipeError:
                pass
            p.stdout.close()
            try:
                p.wait(timeout=2)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()

    def __exit__(self, *args):
        self.close()

    def _solve(self, plan, y, digits, bits, extra, save):
        start = time.perf_counter()
        if self.sock is None:
            raise RuntimeError("use 'with Line(...) as line'")
        if len(y) != self.n:
            raise ValueError("wrong number of initial components")
        window = max(8, self.stats["max_degree"] + 1)
        orders = [
            max(30, math.ceil((digits + extra) / (-math.log10(r))) + window + 1) for _, _, r in plan
        ]
        if max(orders, default=0) > 4096 or bits > 4096:
            raise ValueError("request exceeds native precision or order limit")
        outdigits = math.ceil(bits * math.log10(2)) + 2
        lines = [f"SOLVE {bits} {max(orders, default=32)}"]
        lines.extend(" ".join(_tok(v)) for v in y)
        lines.append(f"{len(plan)} {outdigits} {int(save)}")
        for (c, h, r), order in zip(plan, orders):
            lines.append(" ".join(map(str, (*c, *h, order))))
        self.sock.stdin.write(("\n".join(lines) + "\n").encode())
        self.sock.stdin.flush()
        tail = -1000000
        cost = 0.0
        charts = []
        for (c, h, r), order in zip(plan, orders):
            info = _read(self.sock)
            if info[0] != "STEP":
                raise ArithmeticError("bad step reply")
            tail = max(tail, int(info[1]))
            cost += float(info[3])
            if save:
                data = {i: [_read(self.sock) for _ in range(order + 1)] for i in self.selected}
                charts.append((c, h, data))
        if _read(self.sock) != ["END"]:
            raise ArithmeticError("incomplete solve")
        vals = [_read(self.sock) for i in range(self.n)]
        return Run(vals, charts, bits, tail, len(plan), time.perf_counter() - start, cost)

    def sample(self, initial, start, points, *, digits=30, side=1, guard=26, ratio=0.56, sparse=False):
        """Evaluate selected states on both sides of start in at most two paths.
        Each real pole is bypassed above (+1) or below (-1). Use exact coordinates.
        Sparse mode can discard terms below the working precision.
        """
        if __package__:
            from .frobsample import sample
        else:
            from frobsample import sample
        return sample(self, initial, start, points, digits=digits, side=side,
                      guard=guard, ratio=ratio, sparse=sparse)

    def checked_sample(self, initial, start, points, *, digits=40, side=1, sparse=True, guard=26):
        """Return acb values after checking agreement at every requested point."""
        if __package__:
            from .frobsample import checked_sample
        else:
            from frobsample import checked_sample
        return checked_sample(self, initial, start, points, digits=digits, side=side,
                              sparse=sparse, guard=guard)

    def transport(
        self, initial, a, b, digits=35, side=1, ratio=0.31, guard=26, save=False, extra=12
    ):
        """One pass with a tail test. Use checked() for two precision levels."""
        if digits < 5 or guard < 4 or extra < 3:
            raise ValueError("invalid settings")
        # Keep explicit non-default user settings and the simpler plan for
        # small systems, where planning can cost more than the transport.
        budget = None
        if self.stats["width"] >= 10000 and ratio in (0.31, 0.31 * 0.86) and digits + extra < 600:
            budget = (digits + extra, max(8, self.stats["max_degree"] + 1))
        plan = _plan(_r(a), _r(b), self.poles, side, ratio, budget=budget)
        bits = 64 * math.ceil((digits + guard) * math.log2(10) / 64)
        # Entire solutions and sparse, high-degree systems may need far more
        # terms than the pole distance alone suggests. Grow the budget
        # geometrically and stop at the documented native order limit.
        for add in (0, 15, 40, 120, 300, 700, 1450, 3000, 6000):
            if add and any(
                math.ceil((digits + extra + add) / (-math.log10(r)))
                + max(8, self.stats["max_degree"] + 1)
                + 1
                > 4096
                for _, _, r in plan
            ):
                break
            run = self._solve(plan, initial, digits, bits, extra + add, save)
            if run.worst_tail_bits < -(digits + 1) * math.log2(10):
                return run
        raise ArithmeticError(f"unresolved series tail, log2(tail) {run.worst_tail_bits}")

    def checked(self, initial, a, b, digits=35, side=1, ratio=0.31, guard=26, save=False):
        """Repeat with higher order, precision and different candidate step sizes.
        Agreement uses |difference| / max(1, |value|) per state. It is an
        internal check, not an enclosure of the physical boundary data.
        """
        low = self.transport(initial, a, b, digits, side, ratio, guard)
        high = self.transport(initial, a, b, digits + 10, side, ratio * 0.86, guard + 16, save)
        err = agreement(low.values, high.values, high.bits)
        if err < digits:
            raise ArithmeticError(f"only {err:.2f} matching digits in two transports")
        return high, err


def as_acb(pair):
    return acb(arb(str(pair[0])), arb(str(pair[1])))


def agreement(first, second, bits=320):
    if len(first) != len(second) or not first:
        raise ValueError("incompatible results")
    with ctx.workprec(bits + 32):
        worst = arb(0)
        for u, v in zip(first, second):
            a, b = as_acb(u), as_acb(v)
            if not a.is_finite() or not b.is_finite():
                raise ArithmeticError("nonfinite component")
            worst = max(worst, (abs(a - b) / max(arb(1), abs(b))).upper())
        return -float(worst.log() / arb(10).log()) if not worst.is_zero() else (bits + 32) * math.log10(2)
