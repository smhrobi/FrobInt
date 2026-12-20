"""Compare complete R0650 verticals from FF1, the new engine and a full precision audit."""

import argparse
from pathlib import Path

from frobgrid import _write, compare_verticals
from frobsidis import load
from frobspectral import fingerprint


def measure(ref, fast, high):
    r, a, b = map(load, (ref, fast, high))
    if (
        r["digits"] != a["digits"]
        or b["digits"] <= a["digits"]
        or b["sparse"]
        or a["source"] != b["source"]
    ):
        raise ValueError("precision or source mismatch")
    old = r["transport_s"] + r["fit_s"]
    e1 = compare_verticals(a, r)
    e2 = compare_verticals(a, b)
    if max(e1, e2) > 1.0e-21:
        raise ArithmeticError((e1, e2))

    def info(row):
        return {
            k: v
            for k, v in row.items()
            if k not in ("labels", "panels", "key", "x", "i", "source", "boundary")
        }

    return dict(
        i=a["i"],
        x=a["x"],
        key=a["key"],
        source=a["source"],
        boundary=a["boundary"],
        target_orders=len(a["labels"]),
        holdouts_per_panel=7,
        panels=len(a["panels"]),
        compare_per_panel=129,
        comparison_files=[fingerprint(p) for p in (ref, fast, high)],
        baseline=info(r),
        fast=info(a),
        audit=info(b),
        ff1_s=old,
        speedup=old / a["total_s"],
        max_fit=max(k["error"] for k in a["panels"]),
        max_vs_ff1=e1,
        max_vs_audit=e2,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--paths",
        type=Path,
        nargs=3,
        action="append",
        required=True,
        metavar=("FF1", "NEW", "AUDIT"),
    )
    args = p.parse_args()
    data = [measure(*paths) for paths in args.paths]
    baseline = sum(r["ff1_s"] for r in data)
    fast = sum(r["fast"]["total_s"] for r in data)
    result = dict(ff1_seconds=baseline, fast_seconds=fast, speedup=baseline / fast, lines=data)
    _write(args.out, result)
    print(
        baseline,
        fast,
        result["speedup"],
        max(l["max_vs_ff1"] for l in data),
        max(l["max_vs_audit"] for l in data),
    )


if __name__ == "__main__":
    main()
