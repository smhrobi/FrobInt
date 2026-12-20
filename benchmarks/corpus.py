"""Compare every returned coefficient with an independent FS1 node."""

import argparse, json, math, sys, time, traceback, hashlib
from datetime import datetime
from fractions import Fraction
from zoneinfo import ZoneInfo
from frobsidis import Canon26, ctx, arb
from frobline import as_acb


def errors(values, ref):
    if set(values) != set(ref) or any(set(values[g]) != set(ref[g]) for g in ref):
        raise ValueError(("result schema", len(values), len(ref), list(set(ref) ^ set(values))[:4]))
    worst = 0.0
    bymaster = 0.0
    rel = 0.0
    n = 0
    where = None
    with ctx.workprec(450):
        for g, row in ref.items():
            r = {k: as_acb(w) for k, w in row.items()}
            scale = max(map(abs, r.values()))
            for k, v in r.items():
                a = values[g][k]
                if not a.is_finite() or not v.is_finite():
                    raise ArithmeticError("nonfinite " + g + " " + k)
                delta = abs(a - v)
                d = float((delta / max(arb(1), abs(v))).upper())
                if d > worst:
                    worst = d
                    where = (g, k)
                if scale:
                    bymaster = max(bymaster, float((delta / scale).upper()))
                if abs(v) > 0:
                    rel = max(rel, float((delta / abs(v)).upper()))
                n += 1

    def score(x):
        return round(-math.log10(max(x, 1e-300)), 3) if math.isfinite(x) else -999

    return dict(
        count=n,
        masters=len(values),
        scaled_digits=score(worst),
        master_digits=score(bymaster),
        relative_digits_nonzero=score(rel),
        worst=where,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--unit", default="SR2_8o13")
    parser.add_argument("--digits", type=int, default=35)
    parser.add_argument("--single", action="store_true")
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--short", action="store_true")
    parser.add_argument("--vertical",action="store_true",help="use checked dense vertical sampling")
    parser.add_argument("--out", required=True)
    parser.add_argument("keys", nargs="*")
    args = parser.parse_args()
    db = Canon26()
    failed = []
    for key in args.keys or db.heavy:
        try:
            path = db.root / "FS1/work/g1runs" / (key + "__" + args.unit + ".json")
            data = path.read_bytes()
            ref = json.loads(data)
            name, entry = next(iter(ref["nodes"].items()))
            if args.short:
                name, entry = min(
                    ref["nodes"].items(),
                    key=lambda p: abs(float(Fraction(p[0].split()[1])) - 2 / 7),
                )
            x, z = name.split()
            via = [] if x == "8/13" else [(x, "2/7")]
            if args.replay:
                date = datetime.fromisoformat(ref["started"]).replace(
                    tzinfo=ZoneInfo("Europe/Berlin")
                )
                db = Canon26(db.root, corner_cutoff=date.timestamp())
            t = time.perf_counter()
            c = db.closure(key)
            if args.replay:
                active = {m for m, v in c.sources.items() if v.startswith("canon_")}
                expected = ref["corner_start"]
                if len(active) != expected["components"] or active.intersection(
                    expected["missing_nonzero"]
                ):
                    raise ValueError("could not reproduce historical boundary mask")
            if args.vertical:
                if via or args.single:
                    raise ValueError("checked vertical requires a base x' and two passes")
                run = c.sample_vertical([z], digits=args.digits, own=False)
                m, info = run.values[Fraction(z)], run.passes
            else:
                m, info = c.integrate((x, z), args.digits, via, checked=not args.single)
            sec = time.perf_counter() - t
            record = dict(
                key=key,
                point=name,
                assigned=len(c.targets),
                vertical=args.vertical,
                seconds=round(sec, 5),
                unit=args.unit,
                requested=args.digits,
                states=c.n,
                source=c.sha256,
                boundary=c.boundary_sha256,
                reference=hashlib.sha256(data).hexdigest(),
                checked=not args.single,
                steps=[i["steps"] for i in info],
                replay=args.replay,
                reference_digits=entry.get("achieved_digits"),
                **errors(m, entry["M"]),
            )
            print(
                key,
                c.n,
                round(sec, 2),
                record["count"],
                record["scaled_digits"],
                record["master_digits"],
                flush=True,
            )
            with open(args.out, "a") as f:
                print(json.dumps(record), file=f)
            if record["scaled_digits"] < args.digits or record["master_digits"] < args.digits:
                failed.append(key)
        except Exception:
            traceback.print_exc()
            failed.append(key)
    if failed:
        sys.exit(f"Review {failed}")


if __name__ == "__main__":
    main()
