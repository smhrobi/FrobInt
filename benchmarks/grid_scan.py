"""Warm Cartesian scans, compared with the same arbitrary pairs and scalar queries."""

import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from statistics import median

import numpy as np
from frobgrid import _write
from frobspectral import fingerprint
from frobsurface import CombSurface


def run(path):
    s = CombSurface.load(path)
    # Include real horizontal grid nodes, the outside edges, every vertical
    # panel seam and two horizontal tiles.
    xs = s.xs + [Q(i, 100) for i in range(10, 81)]
    zs = [p[0] for p in s.panels] + [Q(9999, 10000)]
    zs.extend(Q(i, 1000) for i in range(10, 946, 8))
    pts = [(x, z) for x in xs for z in zs]

    def bench(func):
        times = []
        for i in range(6):
            t = time.perf_counter()
            y = func()
            times.append(time.perf_counter() - t)
        return y, median(times[1:])

    a, slow = bench(lambda: s.array(pts))
    b, fast = bench(lambda: s.array_grid(xs, zs))
    b = b.reshape(len(pts), -1)
    delta = float(np.max(abs(a - b) / np.maximum(1, abs(a))))
    err = 0
    for i in range(0, len(pts), 41):
        r = s.at(pts[i])
        v = np.asarray([complex(r[g][k]) for g, k in s.labels])
        err = max(err, float(np.max(abs(b[i] - v) / np.maximum(1, abs(v)))))
    if not max(err, delta) < 2e-13:
        raise ArithmeticError((err, delta))
    return dict(
        key=s.key,
        source=fingerprint(path),
        coefficients=len(s.labels),
        mesh=[len(xs), len(zs)],
        points=len(pts),
        runs=5,
        paired_seconds=slow,
        cartesian_seconds=fast,
        speedup=slow / fast,
        seconds_per_point=fast / len(pts),
        max_vs_paired=delta,
        scalar_checks=len(pts[::41]),
        max_vs_scalar=err,
    )


if __name__ == "__main__":
    r = run(Path(sys.argv[1]))
    _write(Path(sys.argv[2]), r)
    print(r)
