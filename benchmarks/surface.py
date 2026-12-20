"""Compare a compiled comb with independent FS1 lines and the original comb implementation."""

from fractions import Fraction as Q
import statistics, sys, json, time, random
from pathlib import Path
from flint import ctx
from frobsurface import CombSurface
from frobsidis import Canon26, load
from frobstore import FS1Store
from frobcharts import _error


def check(source, bench=True):
    db = Canon26()
    root = db.root / "FS1"
    t = time.perf_counter()
    s = CombSurface.load(source)
    tload = time.perf_counter() - t
    k = s.key
    print(k, tload, flush=True)
    records = load(root / f"work/comb57/gate_{k}.json")
    refs = {}
    times = []
    checks = []
    scaleds = []
    with ctx.workprec(260):
        for r in records["points"]:
            if "worst_rel" not in r:
                continue
            unit = r["unit"]
            if unit not in refs:
                refs[unit] = FS1Store.from_catalog(db, k, unit)
            p = (r["x"], r["z"])
            ref = refs[unit].at(p)
            t = time.perf_counter()
            y = s.at(p)
            times.append(time.perf_counter() - t)
            sc = _error(y, ref)
            scaleds.append(sc)
            worst = 0.0
            for g, row in ref.items():
                m = max(abs(v) for v in row.values())
                if m:
                    worst = max(worst, max(float(abs(y[g][o] - v) / m) for o, v in row.items()))
            checks.append(worst)
    print("gate", len(times), max(checks), min(scaleds), statistics.median(times), flush=True)
    if max(checks) > 1.0e-16 or len(times) != records["summary"]["points"]:
        raise ArithmeticError("failed held-out lines")
    at_median = statistics.median(times)
    rng = random.Random(801)
    trial = [
        (Q(rng.randrange(10001, 97999), 100000), Q(rng.randrange(1001, 99990), 100000))
        for j in range(220)
    ]
    times = []
    for p in trial:
        t = time.perf_counter()
        s.at(p, details=True)
        times.append(time.perf_counter() - t)
    a = dict(
        key=k,
        seconds_load=tload,
        bytes=Path(source).stat().st_size,
        masters=len(y),
        coefficients=len(s.labels),
        held_out=len(checks),
        max_master_scaled=max(checks),
        min_scaled_digits=min(scaleds),
        at_median=at_median,
        random_points=len(trial),
        with_estimate_median=statistics.median(times),
        max_vertical_error=max(v["error"] for v in s.data),
    )
    if bench:
        sys.path.insert(0, str(root / "code"))
        import fs1_comb

        original = fs1_comb.Comb(k)
        both = []
        for x, z in [
            ("17/40", "3/8"),
            ("38/49", "97/100"),
            ("12/25", "999/1000"),
            ("1/2", "3/32"),
            ("7/10", "17/32"),
        ]:
            t = time.perf_counter()
            old = original.at(Q(x), Q(z))
            prior = time.perf_counter() - t
            t = time.perf_counter()
            values, delta = s.at((x, z), details=True)
            now = time.perf_counter() - t
            ref = {g: {str(k): w for k, w in v.items()} for g, v in old["M"].items() if g in values}
            with ctx.workprec(256):
                score = _error(values, ref)
                errors = old["est_p57_minus_p29"]
                est_check = (
                    max(
                        (
                            abs(float(e) - errors[g][int(o)]) / max(1.0, abs(complex(ref[g][o])))
                            for g, v in delta.items()
                            for o, e in v.items()
                        ),
                        default=0.0,
                    )
                    if errors
                    else None
                )
            print("production", x, z, score, prior, now, est_check, flush=True)
            if score < 19 or (est_check and est_check > 1e-17):
                raise ArithmeticError("reference mismatch")
            both.append(
                dict(
                    x=x, z=z, old=prior, new=now, scaled_digits=score, estimate_max_change=est_check
                )
            )
        a.update(original=both)
    return a


if __name__ == "__main__":
    d = check(sys.argv[1])
    with Path(sys.argv[2]).open("x") as f:
        print(json.dumps(d, indent=2), file=f)
