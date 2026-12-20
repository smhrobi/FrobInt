"""Measure equal-precision scans and require equality of every midpoint and radius."""

import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from statistics import median

from frobgrid import _write
from frobspectral import fingerprint
from frobsurface import CombSurface


def run(path):
    s = CombSurface.load(path)
    xs = [Q(101 + i * 27, 1000) for i in range(32)]
    zs = [Q(11 + i * 30, 1000) for i in range(32)]

    def bench(func):
        times = []
        for i in range(3):
            t = time.perf_counter()
            y = func()
            times.append(time.perf_counter() - t)
        return y, median(times)

    a, slow = bench(lambda: [[s.at((x, z)) for z in zs] for x in xs])
    b, fast = bench(lambda: s.at_grid(xs, zs))
    for i, x in enumerate(xs):
        for j, z in enumerate(zs):
            for m, k in s.labels:
                u, v = a[i][j][m][k], b[i][j][m][k]
                if (
                    u.mid() != v.mid()
                    or u.real.rad() != v.real.rad()
                    or u.imag.rad() != v.imag.rad()
                ):
                    raise ArithmeticError((x, z, m, k))
    return dict(
        key=s.key,
        source=fingerprint(path),
        coefficients=len(s.labels),
        mesh=[len(xs), len(zs)],
        points=len(xs) * len(zs),
        runs=3,
        scalar_seconds=slow,
        cartesian_seconds=fast,
        speedup=slow / fast,
        seconds_per_point=fast / (len(xs) * len(zs)),
        identical=len(xs) * len(zs) * len(s.labels),
    )


if __name__ == "__main__":
    r = run(Path(sys.argv[1]))
    _write(Path(sys.argv[2]), r)
    print(r)
