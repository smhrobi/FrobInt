"""Interpolate the dilogarithm on a rectangle using only the Python package."""
from fractions import Fraction as Q
import json
from statistics import median
from time import perf_counter

from flint import acb, ctx, fmpq
import numpy as np
import frobint as fi


def value(point):
    x, y = point
    v, _ = fi.G([fi.rat(0), fi.rat(1)], [0, str(x*y)], digits=35)
    return {"Li2": {"0": -v}}


def build():
    interval = ["1/4", "3/4"]
    return fi.TensorPatch.build(value, interval, interval,
                                nx=24, nz=24, digits=20)


def benchmark():
    before = perf_counter()
    patch = build()
    setup = perf_counter() - before
    points = [(Q(1, 4) + Q(i, 128), Q(1, 4) + Q(j, 128))
              for i in range(65) for j in range(65)]
    patch.array(points)
    timings = []
    for _ in range(7):
        before = perf_counter()
        values = patch.array(points)
        timings.append(perf_counter() - before)

    errors, floating = [], []
    with ctx.workdps(65):
        for (x, y), (v,) in zip(points, values):
            u = x*y
            ref = acb(fmpq(u.numerator, u.denominator)).polylog(2)
            result = patch.at((x, y))["Li2"]["0"]
            errors.append(float(abs(result - ref).upper()))
            floating.append(float(abs(v - complex(ref))))
    if max(errors) >= 1e-20 or not np.isfinite(values).all() or max(floating) >= 1e-13:
        raise ArithmeticError("rectangle comparison failed")
    return dict(points=len(points), setup_seconds=setup, digits=20,
                max_absolute=max(errors), max_absolute_array=max(floating),
                median_seconds=median(timings), times_seconds=timings)


if __name__ == "__main__":
    print(json.dumps(benchmark(), indent=2))
