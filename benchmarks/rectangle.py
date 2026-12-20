"""Build a local K3 rectangle from the DE alone. Validate through other paths."""

from pathlib import Path
import json, time, sys, statistics
from fractions import Fraction as Q
import numpy as np
from flint import ctx
import frobint as f
from frobcharts import _error


def run(key, path):
    db = f.Canon26()
    c = db.closure(key)
    t = time.perf_counter()
    patch = f.TensorPatch.from_closure(
        c,
        ("29/50", "16/25"),
        "8/25",
        digits=22,
        nx=30,
        nz=26,
        progress=lambda i, n, e: print(key, i, n, e, round(time.perf_counter() - t, 2), flush=True),
    )
    patch.save(path)
    sec = time.perf_counter() - t
    print("compiled", sec, patch.data["max_scaled_error"], flush=True)
    t = time.perf_counter()
    p = f.TensorPatch.load(path, expected=c)
    opened = time.perf_counter() - t
    tests = []
    for x, z in [("3/5", "3/10"), ("5/8", "7/23"), ("7/12", "11/35")]:
        t = time.perf_counter()
        ref, info = c.integrate((x, z), digits=31, own=True)
        solve = time.perf_counter() - t
        with ctx.workprec(260):
            err = _error(p.at((x, z)), ref)
        if err < p.digits:
            raise ArithmeticError(err)
        tests.append(dict(point=[x, z], scaled_digits=err, seconds=solve))
        print(tests[-1], flush=True)
    points = [
        (Q(29, 50) + Q(3, 50) * Q(i, 1000), Q(2, 7) + Q(6, 175) * Q((i * 71) % 1001, 1000))
        for i in range(1, 1001)
    ]
    n = 1000
    times = []
    for pt in points[:150]:
        t = time.perf_counter()
        y = p.at(pt)
        times.append(time.perf_counter() - t)
    p.array(points[:10])
    t = time.perf_counter()
    arr = p.array(points)
    batch = (time.perf_counter() - t) / n
    worst = 0.0
    for j in range(0, n, 7):
        y = p.at(points[j])
        ref = np.array([complex(y[g][k]) for g, k in p.labels])
        worst = max(worst, float(np.max(abs(arr[j] - ref) / np.maximum(1, abs(ref)))))
    print("benchmark", statistics.median(times), batch, worst)
    if worst > 2e-13:
        raise ArithmeticError(worst)
    return dict(
        key=key,
        masters=len(y),
        coefficients=len(p.labels),
        origin=p.data["origin"],
        end=p.data["end"],
        digits=p.digits,
        orders=[p.nx, p.nz],
        source=c.sha256,
        boundary=c.boundary_sha256,
        build=sec,
        bytes=path.stat().st_size,
        setup=opened,
        checks=p.data["checked"],
        max_scaled_error=p.data["max_scaled_error"],
        holdouts=tests,
        points=len(times),
        median=statistics.median(times),
        batch_size=n,
        batch=batch,
        max_binary64_error=worst,
    )


if __name__ == "__main__":
    r = run(sys.argv[1], Path(sys.argv[2]))
    with Path(sys.argv[3]).open("x") as f:
        print(json.dumps(r, indent=2), file=f)
