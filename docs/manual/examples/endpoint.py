"""Checked transport near a pole of order 20. Requires the native worker."""
from fractions import Fraction as Q
from math import comb
from statistics import median
from time import perf_counter
import json

from flint import acb, ctx, fmpq
import frobint as fi


def problem():
    den = [(-1)**j * comb(20, j) for j in range(21)]
    rows = [[], [(0, [1], den)]]
    start = 1 - Q(1, 10000)
    points = [1 - Q(1, 10000 + 125*j) for j in range(1, 81)]
    return rows, start, points


def benchmark():
    rows, start, points = problem()
    with fi.RationalLine.from_matrix(rows, selected=[1]) as line:
        def run():
            return line.checked_sample([1, 0], start, points, digits=40)

        run()
        timings = []
        for _ in range(5):
            before = perf_counter()
            result = run()
            timings.append(perf_counter() - before)

    with ctx.workdps(90):
        errors = []
        for t in points:
            exact = ((1 - t)**-19 - (1 - start)**-19) / 19
            ref = acb(fmpq(exact.numerator, exact.denominator))
            errors.append(float((abs(result.values[t][1] - ref) / abs(ref)).upper()))
    if max(errors) >= 1e-40:
        raise ArithmeticError("endpoint comparison failed")
    return dict(points=len(points), digits=40, passes=len(result.passes),
                max_relative=max(errors), median_seconds=median(timings),
                times_seconds=timings)


if __name__ == "__main__":
    print(json.dumps(benchmark(), indent=2))
