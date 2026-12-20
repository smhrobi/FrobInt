"""A portable hypergeometric example for the reusable, general FrobInt interface.
The period satisfies theta^3 F = t (theta+1/2)^3 F with theta=t d/dt.
"""

from fractions import Fraction as Q
import json
from pathlib import Path
import statistics
import sys
import time
import numpy as np
from flint import acb, ctx, fmpq
import frobint as f


def case():
    t = acb(1) / 4
    values = [
        t.hypgeom([fmpq(1, 2)] * 3, [1, 1]),
        t.hypgeom([fmpq(3, 2)] * 3, [2, 2]) / 8,
        t.hypgeom([fmpq(5, 2)] * 3, [3, 3]) * 27 / 256,
    ]
    hol = ([[-1], [8, -26], [0, 24, -36], [0, 0, 8, -8]], "1/4", values)
    args = ([], [f.ker([1], [1], hols=[(0, 0, 1)]), f.rat(-1)], f.word_rows([1, 0, 0]))
    return args, [hol]


def clausen_check(hol, points):
    """Compare the integral of the derivative with the squared Gauss function."""
    derivative = f.ker([1], [1], hols=[(0, 1, 1)])
    integral = f.compile_words([], [derivative], f.word_rows([0]),
                               ["1/4", "3/4"], digits=40, hol=hol, selected=[1])

    def reference(x):
        t = acb(fmpq(x.numerator, x.denominator))
        return t.hypgeom([fmpq(1, 4)] * 2, [1])**2

    start = reference(Q(1, 4))
    values = integral.many(points)
    errors = [float(abs(row[0] - (reference(x) - start)).upper())
              for x, row in zip(points, values)]
    if len(errors) != len(points) or not all(err < 1e-40 for err in errors):
        raise ArithmeticError("Clausen comparison failed")
    return max(errors)


def benchmark():
    with ctx.workprec(290):
        args, hol = case()
        points = [Q(1, 4) + Q(j, 46) for j in range(1, 24)]
        t = time.perf_counter()
        obj = f.compile_words(*args, ["1/4", "3/4"], digits=40, hol=hol)
        setup = time.perf_counter() - t
        t = time.perf_counter()
        old = [f.evaluate(*args, ["1/4", str(x)], digits=40, hol=hol).values for x in points]
        old_seconds = time.perf_counter() - t
        times = []
        for _ in range(9):
            t = time.perf_counter()
            values = obj.many(points)
            times.append(time.perf_counter() - t)
        err = max(float(abs(u - v).upper()) for a, b in zip(values, old) for u, v in zip(a, b))
        if not err < 1e-40:
            raise ArithmeticError(err)
        grid = [Q(1, 4) + Q(j, 10000) for j in range(1, 5001)]
        t = time.perf_counter()
        same = obj.many(grid)
        dense = time.perf_counter() - t
        obj.array(grid[:10])
        t = time.perf_counter()
        raw = obj.array(grid)
        seconds = time.perf_counter() - t
        error = float(np.max(abs(raw - np.array([[complex(v) for v in row] for row in same]))))
        if not error < 1e-13:
            raise ArithmeticError(error)
        return dict(
            digits=40,
            lift_dimension=obj.dimension,
            charts=len(obj.tiles),
            rows=len(values[0]),
            setup=setup,
            checks=len(points),
            original_total=old_seconds,
            compiled_median_total=statistics.median(times),
            maximum_absolute=err,
            max_clausen=clausen_check(hol, points),
            grid=len(grid),
            many_per_point=dense / len(grid),
            array_per_point=seconds / len(grid),
            maximum_absolute_array=error,
        )


if __name__ == "__main__":
    r = benchmark()
    print(r, flush=True)
    if len(sys.argv) > 1:
        with Path(sys.argv[1]).open("x") as out:
            print(json.dumps(r, indent=2), file=out)
