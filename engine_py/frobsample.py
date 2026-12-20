# SPDX-License-Identifier: GPL-3.0-or-later
"""Dense real output from guarded continuation along a line with real poles."""

import math
import time
from dataclasses import dataclass
from fractions import Fraction as Q

if __package__:
    from .frobline import _partition, _r, _read, _tok
else:
    from frobline import _partition, _r, _read, _tok


@dataclass
class Samples:
    values: dict
    steps: int
    detours: int
    complex_steps: int
    tail_log2: int
    bits: int
    seconds: float
    series_seconds: float
    attempts: int


def _route(a, targets, poles, side, ratio):
    """Travel in one direction. Size each detour for its nearest required
    output. No real point lies under a detour, even for an asymmetric grid.
    The half-disc lies strictly inside the distance to every other pole.
    """
    if not targets:
        return [], 0
    b = targets[-1]
    sense = 1 if b > a else -1
    lo, hi = sorted([float(a), float(b)])
    if lo == hi or not math.isfinite(hi - lo):
        raise ArithmeticError("unresolved endpoints")
    floor = 64 * math.ulp(max(abs(lo), abs(hi), 1.0))
    real = sorted([r.real for r in poles if r.imag == 0 and lo < r.real < hi], reverse=sense < 0)
    pts = [float(u) for u in [a, *targets]]
    if any(abs(u - r) <= floor for u in pts for r in poles):
        raise ArithmeticError("singular or unresolved sample coordinate")
    way = []
    for p in real:
        d = min(
            min(abs(u - p) for u in pts) * 0.998,
            min((0.48 * abs(p - r) for r in poles if r != p), default=math.inf),
        )
        if d < floor * 4:
            raise ArithmeticError("unresolved detour")
        # A polygon follows the prescribed semicircle. Its chords never
        # approach the pole as closely as a triangular detour would.
        n = math.ceil(math.pi / (2 * math.asin(ratio * 0.499)))
        r = Q.from_float(d)
        c = Q.from_float(p)
        way.append((c - sense * r, Q(0)))
        for j in range(1, n):
            theta = math.pi * j / n
            way.append(
                (
                    c - sense * r * Q.from_float(math.cos(theta)),
                    side * r * Q.from_float(math.sin(theta)),
                )
            )
        way.append((c + sense * r, Q(0)))
    way.append((b, Q(0)))
    plan = _partition(a, way, poles, ratio, floor)
    batches = [[] for _ in plan]
    idx = 0
    for j, (center, h, _) in enumerate(plan):
        if center[1] or h[1]:
            continue
        while idx < len(targets):
            u = targets[idx]
            t = (u - center[0]) / h[0]
            if not 0 <= t <= 1:
                break
            batches[j].append((u, t))
            idx += 1
    if idx != len(targets):
        raise ArithmeticError("sample outside real continuation")
    return [(*p, batch) for p, batch in zip(plan, batches)], len(real)


def _execute(line, initial, plan, digits, bits, extra, sparse):
    window = max(8, line.stats["max_degree"] + 1)
    orders = [
        max(30, math.ceil((digits + extra) / -math.log10(r)) + window + 1) for c, h, r, b in plan
    ]
    if len(plan) > 5000 or max(len(b) for c, h, r, b in plan) > 100000:
        raise ValueError("too many steps or probes per step")
    if max(orders) > 4096 or bits > 4096:
        raise ArithmeticError("sampling exceeds native precision or order limit")
    cmd = "SAMPLE" if sparse else "SAMPLE_FULL"
    outdigits = math.ceil(bits * math.log10(2)) + 2
    msg = [f"{cmd} {bits} {max(orders)}"]
    msg.extend(" ".join(_tok(v)) for v in initial)
    msg.append(f"{len(plan)} {outdigits} 0")
    sock = line.sock
    sock.stdin.write(("\n".join(msg) + "\n").encode())
    worst = -1000000
    cost = 0.0
    result = {}
    for (c, h, r, batch), order in zip(plan, orders):
        fields = (*c, *h, order, len(batch), *(t for _, t in batch))
        sock.stdin.write((" ".join(map(str, fields)) + "\n").encode())
        sock.stdin.flush()
        info = _read(sock)
        if info[0] != "STEP":
            raise ArithmeticError("malformed step reply")
        worst = max(worst, int(info[1]))
        cost += float(info[3])
        for u, _ in batch:
            result[u] = {i: _read(sock) for i in line.selected}
    if _read(sock) != ["END"]:
        raise ArithmeticError("incomplete sample transport")
    return result, worst, cost


def sample(line, initial, start, points, *, digits=30, side=1, guard=26, ratio=0.56, sparse=False):
    """Evaluate the selected components only, at exact real coordinates.
    One solve per direction. The real path bypasses poles on the specified
    side. Results map rational coordinates to {component: [re,im]}.
    """
    start_time = time.perf_counter()
    if line.sock is None or not line.selected or len(initial) != line.n:
        raise ValueError("open the line with selected components and a full boundary vector")
    if not isinstance(digits, int) or not isinstance(guard, int) or digits + guard > 1200:
        raise ValueError("invalid precision")
    if side not in (-1, 1) or not 0.1 <= ratio <= 0.65 or not 5 <= digits <= 1000 or guard < 4:
        raise ValueError("invalid sampling options")
    a = _r(start)
    pts = sorted(set(map(_r, points)))
    if not pts:
        raise ValueError("empty sample")
    if any(abs(float(a) - r) <= 64 * math.ulp(max(1.0, abs(float(a)))) for r in line.poles):
        raise ArithmeticError("singular starting point")
    bits = 64 * math.ceil((digits + guard) * math.log2(10) / 64)
    values = {}
    if a in pts:
        values[a] = {i: list(_tok(initial[i])) for i in line.selected}
    steps = complex_steps = detours = attempts = 0
    worst = -1000000
    cost = 0.0
    for direction in (-1, 1):
        targets = [p for p in pts if (p - a) * direction > 0][::direction]
        if not targets:
            continue
        plan, count = _route(a, targets, line.poles, side, ratio)
        detours += count
        for extra in (12, 27, 52, 132, 312, 712, 1462, 3012):
            vals, err, elapsed = _execute(line, initial, plan, digits, bits, extra, sparse)
            attempts += 1
            steps += len(plan)
            complex_steps += sum(1 for c, h, r, b in plan if c[1] or h[1])
            cost += elapsed
            if err < -(digits + 1) * math.log2(10):
                values.update(vals)
                worst = max(worst, err)
                break
        else:
            raise ArithmeticError("series tail unresolved in sample transport")
    return Samples(
        values,
        steps,
        detours,
        complex_steps,
        worst,
        bits,
        time.perf_counter() - start_time,
        cost,
        attempts,
    )


@dataclass
class CheckedVertical:
    """Decoded complex values and diagnostics for every requested z'."""

    values: dict
    agreement: dict
    passes: list
    seconds: float


def checked_vertical(c, zs, *, digits=40, own=True, sparse=True, guard=26):
    """Continue twice from the original physical base at fixed x'. Compare
    every requested decoded order, escalating to the unpruned recurrence
    on disagreement. This measures transport for the given initial vector.
    """
    if __package__:
        from .frobcharts import _error
        from .frobline import as_acb
    else:
        from frobcharts import _error
        from frobline import as_acb
    from flint import ctx

    t0 = time.perf_counter()
    x, z0 = c.base
    zs = sorted(set(map(_r, zs)))
    if not zs or not 0 < zs[0] <= zs[-1] < 1 or not 5 <= digits <= 950:
        raise ValueError("expected physical z' and 5 to 950 digits")
    selected = sorted(
        {
            i
            for (m, k), (_, terms) in c.decode_terms.items()
            if not own or m in c.targets
            for i, j, f in terms
        }
    )
    passes = []
    previous = None
    with c.axis("z", x, selected) as line:
        for j, (extra, ratio) in enumerate(((0, 0.625), (10, 0.52), (26, 0.57), (48, 0.45))):
            use_sparse = sparse and j < 2
            result = sample(
                line,
                c.initial,
                1 - z0,
                [1 - z for z in zs],
                digits=digits + extra,
                guard=guard + 16 * j,
                ratio=ratio,
                sparse=use_sparse,
                side=-1,
            )
            meta = {k: v for k, v in vars(result).items() if k != "values"}
            meta.update(digits=digits + extra, sparse=use_sparse, ratio=ratio)
            passes.append(meta)
            with ctx.workprec(result.bits + 80):
                out = {
                    z: c.decode(
                        {i: as_acb(w) for i, w in result.values[1 - z].items()}, (x, z), own=own
                    )
                    for z in zs
                }
                if previous is not None:
                    checks = {z: _error(previous[z], out[z]) for z in zs}
                    meta["agreement"] = min(checks.values())
                    if meta["agreement"] >= digits:
                        return CheckedVertical(out, checks, passes, time.perf_counter() - t0)
                previous = out
    worst = min(checks, key=checks.get)
    raise ArithmeticError(f"vertical check failed at z'={worst}, only {checks[worst]:.2f} digits")
