"""Direct and projected stored-query measurements at 40 digits.
Use one process per case. Provide a previously generated 2.5 reference.
"""

from fractions import Fraction as Q
import argparse, time, json
from pathlib import Path
from frobsidis import Canon26
from frobcharts import Expansion
from corpus import errors

cases = {
    "431": ("R0431.0", ("8/13", "321709829461/765480786533"), ("8/13", "17/40")),
    "650": ("R0650.0", ("2787186573/5269733200", "2/7"), ("21/40", "2/7")),
}


def measure(case, folder, count):
    key, point, end = cases[case]
    ref = json.loads(Path(f"benchmarks/ref/r{case}-40.json").read_bytes())
    summary = dict(key=key, digits=40, point=point, interval_end=end)
    for mode in [True, False]:
        t = time.perf_counter()
        c = Canon26().closure(key)
        y, info = c.integrate(point, digits=40, checked=mode)
        elapsed = time.perf_counter() - t
        check = errors(y, ref)
        assert check["scaled_digits"] >= 40 and check["master_digits"] >= 40, check
        summary["checked" if mode else "single"] = dict(seconds=elapsed, report=info, **check)
    summary.update(source=c.sha256, boundary=c.boundary_sha256)
    t = time.perf_counter()
    expansion = c.expand(end, 40)
    path = folder / (key + ".fi")
    expansion.save(path)
    build = time.perf_counter() - t
    t = time.perf_counter()
    e = Expansion.load(path, expected=c)
    read = time.perf_counter() - t
    p = tuple(map(Q, point))
    fraction = (p[e.axis] - e.start[e.axis]) / (e.end[e.axis] - e.start[e.axis])
    assert all(fraction not in (l, l + h) for l, h, _ in e._tiles)
    vals = e.at(point)
    check = errors(vals, {k: ref[k] for k in c.targets})
    assert check["scaled_digits"] >= 40 and check["master_digits"] >= 40, check
    grid = [
        tuple(x + (u - x) * Q(j + 1, count + 1) for x, u in zip(e.start, e.end))
        for j in range(count)
    ]
    t = time.perf_counter()
    for p in grid:
        e.at(p)
    sec = time.perf_counter() - t
    summary["archive"] = dict(
        creation_with_save=build,
        load=read,
        bytes=path.stat().st_size,
        queries=count,
        seconds=sec,
        microseconds_per_query=1e6 * sec / count,
        internal_digits=e.data["agreement"],
        internal_points=e.data["samples"],
        charts=len(e._tiles),
        **check,
    )
    print(json.dumps(summary, indent=2), flush=True)
    (folder / (key + ".json")).write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=cases)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--count", type=int, default=2000)
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    measure(args.case, args.folder, args.count)
