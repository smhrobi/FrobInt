"""Off-grid comparisons of a compiled spectral segment to the original store."""

from fractions import Fraction as Q
import statistics, time, json, sys, resource, random
from pathlib import Path
import numpy as np
from flint import ctx
from frobspectral import SpectralLine, _point, fingerprint
from frobstore import MasterSet
from frobcharts import Expansion, _error


def run(source, compiled, n=100, nb=1024):
    t = time.perf_counter()
    s = SpectralLine.load(compiled)
    opened = time.perf_counter() - t
    assert fingerprint(source) == s.data["source"]
    make = lambda t: _point(s.start, s.end, t)
    print("loaded", opened, flush=True)
    points = [make(Q(k, n + 1)) for k in range(1, n + 1)]
    times = []
    for p in points:
        t = time.perf_counter()
        s.at(p)
        times.append(time.perf_counter() - t)
    print("acb", statistics.median(times), flush=True)
    grid = [make(Q(k, nb + 1)) for k in range(1, nb + 1)]
    s.array(grid[:100])
    batch = []
    for _ in range(3):
        t = time.perf_counter()
        z = s.array(grid)
        batch.append((time.perf_counter() - t) / nb)
    print("array", statistics.median(batch), flush=True)
    t = time.perf_counter()
    ref = Expansion.load(source) if Path(source).suffix == ".fi" else MasterSet.load(source)
    oldload = time.perf_counter() - t
    more = {Q(0), Q(1)}
    for c in s.holes:
        for k in (Q(101, 100), Q(2), Q(17), Q(165), Q(2030)):
            for sign in (-1, 1):
                u = c + sign * s.gap * k
                if 0 <= u <= 1 and all(abs(u - v) > s.gap for v in s.holes):
                    more.add(u)
    rng = random.Random(713)
    for _ in range(35):
        more.add(Q(rng.randrange(1, 10**11), 10**11))
    extra = [make(t) for t in sorted(more)]
    allpts = points + extra
    z = s.array(allpts)
    worst = 1000
    wr = 0.0
    old = []
    with ctx.workprec(350):
        for i, p in enumerate(allpts):
            t = time.perf_counter()
            a = ref.at(p)
            old.append(time.perf_counter() - t)
            b = s.at(p)
            e = _error(b, a)
            if e < worst:
                worst = e
                worstp = list(map(str, p))
            y = np.asarray([complex(a[g][k]) for g, k in s.labels])
            wr = max(wr, float(np.max(abs(z[i] - y) / np.maximum(1, abs(y)))))
            if i % 50 == 0:
                print("validation", i, worst, wr, flush=True)
    r = dict(
        source=Path(source).name,
        sha256=s.data["source"],
        compiled_sha256=fingerprint(compiled),
        bytes=Path(compiled).stat().st_size,
        start=list(map(str, s.start)),
        end=list(map(str, s.end)),
        masters=len({g for g, k in s.labels}),
        coefficients=len(s.labels),
        open=opened,
        old_open=oldload,
        points=n,
        verified=len(allpts),
        worst_digits=worst,
        worst_point=worstp,
        requested=s.digits,
        median=statistics.median(times),
        p95=sorted(times)[int(0.95 * (n - 1))],
        reference_median=statistics.median(old[:n]),
        batch_count=nb,
        batch=statistics.median(batch),
        batch_max_scaled_error=wr,
        peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    print(r, flush=True)
    if worst < s.digits or wr > 2.0e-13:
        raise ArithmeticError("validation failed")
    return r


if __name__ == "__main__":
    r = run(sys.argv[1], sys.argv[2])
    with Path(sys.argv[3]).open("x") as f:
        print(json.dumps(r, indent=2), file=f)
