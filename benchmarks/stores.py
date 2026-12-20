"""Compare against the FS1 production stored evaluator at independent interior points.
Requires local, trusted project files. All data are read only.
"""

import argparse, sys, time, json
from fractions import Fraction as Q
from pathlib import Path
from statistics import median
from frobsidis import Canon26, ctx
from frobstore import FS1Store
from corpus import errors


def measure(db, key, unit, reps, check_reference, full=False):
    d = db.root / "FS1/work/stores" / key / unit
    t = time.perf_counter()
    store = FS1Store(d) if full else FS1Store.from_catalog(db, key, unit)
    p, q, file = store.pieces[0]
    v, info = store.at(q, True)
    cold = time.perf_counter() - t
    reference = json.loads((d / "nodes.json").read_bytes())[" ".join(map(str, q))]["M"]
    e = errors(v, reference if full else {m: reference[m] for m in store.targets})
    out = dict(
        key=key,
        unit=unit,
        first_point=list(map(str, q)),
        projected_states=len(store.need_h),
        projected_atoms=len(store.need_mat),
        cold=cold,
        **e,
    )
    if e["scaled_digits"] < 25:
        raise ArithmeticError(out)
    print("first", key, out["count"], round(cold, 3), e["scaled_digits"], flush=True)
    if check_reference:
        sys.path.insert(0, str(db.root / "FS1/code"))
        import fs1_eval, fs1_decode

        t = time.perf_counter()
        original = fs1_eval.Store(str(d), fs1_decode.load(str(d / "decode.pkl.xz")))
        original.masters(*q, want_err=False)
        out["legacy_cold"] = time.perf_counter() - t
    points = []
    for i in range(reps):
        tau = Q(2 * i + 1, 2 * reps)
        points.append(tuple(a + (b - a) * tau for a, b in zip(p, q)))
    # Probe the singular chart of R0650.0 on both sides of z' = 5/13.
    if key == "R0650.0" and unit == "SR2_8o13":
        points.extend([(Q(8, 13), Q("0.374")), (Q(8, 13), Q("0.39"))])
    timings = []
    for x, z in points:
        t = time.perf_counter()
        vals, details = store.at((x, z), True)
        took = time.perf_counter() - t
        row = dict(x=str(x), z=str(z), seconds=took, chart=details["chart"])
        if check_reference:
            t = time.perf_counter()
            prior = original.masters(x, z, want_err=False)
            row["legacy"] = time.perf_counter() - t
            with ctx.workprec(320):
                ref = {
                    m: {
                        str(k): [
                            v.real.mid().str(70, radius=False),
                            v.imag.mid().str(70, radius=False),
                        ]
                        for k, v in prior["M"][m].items()
                    }
                    for m in (prior["M"] if full else store.targets)
                }
            check = errors(vals, ref)
            if check["scaled_digits"] < 28:
                raise ArithmeticError((x, z, check))
            row["agreement"] = check["scaled_digits"]
        timings.append(row)
    out.update(points=timings, median=median(p["seconds"] for p in timings))
    if check_reference:
        out["legacy_median"] = median(p["legacy"] for p in timings)
        out["minimum"] = min(p["agreement"] for p in timings)
    print(
        "interior",
        key,
        out["median"],
        out.get("legacy_median"),
        out.get("minimum"),
        set(p["chart"] for p in timings),
        flush=True,
    )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--unit", default="SR2_8o13")
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--n", type=int, default=10)
    parser.add_argument("keys", nargs="*")
    args = parser.parse_args()
    db = Canon26()
    for key in args.keys or db.heavy:
        with args.out.open("a") as f:
            print(
                json.dumps(measure(db, key, args.unit, args.n, args.reference, args.full)), file=f
            )
