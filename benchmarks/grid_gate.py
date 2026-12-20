"""Check every assigned order at in-domain points in independent FS1 node files."""

import argparse
from pathlib import Path
from statistics import median

from flint import arb, ctx
from frobgrid import _write
from frobline import as_acb
from frobsidis import Canon26, Q, load
from frobspectral import fingerprint
from frobsurface import CombSurface


def run(path, db, runs, *, check_source=True):
    s = CombSurface.load(path, expected=db if check_source else None)
    a, b = s.xs[0], s.xs[-1]
    lo, hi = s.panels[0][0], s.panels[-1][1]
    files = sorted(runs or (db.root / "FS1/work/g1runs").glob(s.key + "__*.json"))
    records = []
    sources = {}
    outside = 0
    with ctx.workprec(250):
        for f in files:
            r = load(f)
            if r.get("key", s.key) != s.key:
                raise ValueError(f"unmatched reference {f}")
            sources[f.name] = fingerprint(f)
            for name, node in r["nodes"].items():
                x, z = map(Q, name.split())
                if not a <= x <= b or not lo <= z <= hi:
                    outside += 1
                    continue
                got = s.at((x, z))
                per_master = per_order = 0.0
                where = None
                for m, orders in got.items():
                    refs = {k: as_acb(node["M"][m][k][:2]) for k in orders}
                    scale = max(arb(1), *map(abs, refs.values()))
                    for k, v in refs.items():
                        if not (v.is_finite() and orders[k].is_finite()):
                            raise ArithmeticError("nonfinite reference or result")
                        delta = abs(orders[k] - v)
                        per_master = max(per_master, float((delta / scale).upper()))
                        err = float((delta / max(arb(1), abs(v))).upper())
                        if err > per_order:
                            per_order = err
                            where = [m, k]
                records.append(
                    dict(file=f.name, point=name, order=per_order, master=per_master, where=where)
                )
    if not records:
        raise ValueError("no points in reference data")
    return dict(
        key=s.key,
        sha256=fingerprint(path),
        inputs=sources,
        masters=len({m for m, k in s.labels}),
        orders=len(s.labels),
        points=len(records),
        distinct=len({r["point"] for r in records}),
        comparisons=len(s.labels) * len(records),
        outside=outside,
        worst_order=max(records, key=lambda r: r["order"]),
        worst_master=max(records, key=lambda r: r["master"]),
        median_order=median(r["order"] for r in records),
        median_master=median(r["master"] for r in records),
        rows=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("surface", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("runs", type=Path, nargs="*")
    p.add_argument(
        "--tolerance", type=float, default=1.0e-16, help="master-scaled acceptance threshold"
    )
    p.add_argument("--corner-cutoff", type=float, help="Unix timestamp for corner file selection")
    a = p.parse_args()
    res = run(a.surface, Canon26(corner_cutoff=a.corner_cutoff), a.runs)
    res["corner_cutoff"] = a.corner_cutoff
    res["tolerance"] = a.tolerance
    res["passed"] = res["worst_master"]["master"] <= a.tolerance
    print({k: v for k, v in res.items() if k not in ("inputs", "rows")})
    _write(a.out, res)
    if not res["passed"]:
        raise ArithmeticError("failed master-scaled surface test")
