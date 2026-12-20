"""Time the complete 57-line surface at 4,096 points. Compare with multiprecision."""

import json
import random
import statistics
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from frobsurface import CombSurface
from frobspectral import fingerprint


def run(source):
    s = CombSurface.load(source)
    rng = random.Random(1442)
    pts = [
        (Q(rng.randrange(10000, 98001), 100000), Q(rng.randrange(1000, 99991), 100000))
        for _ in range(4096)
    ]
    s.array(pts[:100])
    timings = []
    for i in range(5):
        t = time.perf_counter()
        y = s.array(pts)
        timings.append((time.perf_counter() - t) / len(pts))
    checks = [(x, s.panels[i % len(s.panels)][0]) for i, x in enumerate(s.xs)]
    checks.extend((Q(7, 10), b) for a, b, *_ in s.panels)
    raw = np.concatenate((y[::10], s.array(checks)))
    points = pts[::10] + checks
    ref = []
    for p in points:
        r = s.at(p)
        ref.append([complex(r[g][k]) for g, k in s.labels])
    a = np.asarray(ref)
    err = abs(raw - a) / np.maximum(1, abs(a))
    worst = float(err.max())
    if not worst < 2.0e-13:
        raise ArithmeticError(worst)
    return dict(
        key=s.key,
        coefficients=len(s.labels),
        sha256=fingerprint(source),
        points=len(pts),
        runs=len(timings),
        batch=statistics.median(timings),
        checks=len(points),
        max_scaled_error=worst,
    )


if __name__ == "__main__":
    d = run(sys.argv[1])
    print(d)
    with Path(sys.argv[2]).open("x") as f:
        print(json.dumps(d, indent=2), file=f)
