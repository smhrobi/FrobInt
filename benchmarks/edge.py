"""Reproduce the small-z' precision test on the 21 SR2 paper nodes."""

import argparse
import json
import time
from datetime import datetime
from fractions import Fraction as Q
from pathlib import Path
from zoneinfo import ZoneInfo

from corpus import errors
from frobsidis import Canon26, load
from frobspectral import fingerprint


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--key", default="V0435.0")
    parser.add_argument("--digits", type=int, default=40)
    args = parser.parse_args()
    t0 = time.perf_counter()
    d = Canon26()
    refpath = d.root / f"FS1/work/g1runs/{args.key}__SR2_8o13.json"
    ref = load(refpath)
    stamp = (
        datetime.fromisoformat(ref["started"]).replace(tzinfo=ZoneInfo("Europe/Berlin")).timestamp()
    )
    c = Canon26(d.root, corner_cutoff=stamp).closure(args.key)
    active = {m for m, v in c.sources.items() if v.startswith("canon_")}
    corner = ref["corner_start"]
    if len(active) != corner["components"] or active.intersection(corner["missing_nonzero"]):
        raise ValueError("could not reproduce historical boundary mask")
    pts = load(d.root / "G1/work/lines/SR2_8o13.json")["branches"][1]
    if not pts or any(Q(x) != c.base[0] for x, z in pts):
        raise ValueError("not a vertical")
    rec = dict(
        key=c.key,
        source=c.sha256,
        boundary=c.boundary_sha256,
        reference=fingerprint(refpath),
        states=c.n,
        requested=args.digits,
        passes=[],
        nodes=[],
    )
    result = c.sample_vertical([z for x, z in pts], digits=args.digits, own=False)
    rec["passes"] = result.passes
    for x, z in pts:
        entry = ref["nodes"][f"{x} {z}"]
        compare = errors(result.values[Q(z)], entry["M"])
        rec["nodes"].append(dict(z=z, self_digits=round(result.agreement[Q(z)], 3), **compare))
    rec["seconds"] = time.perf_counter() - t0
    print(rec["seconds"], rec["nodes"][-1], flush=True)
    with args.out.open("x") as out:
        json.dump(rec, out, indent=2)
    if min(r["scaled_digits"] for r in rec["nodes"]) < args.digits:
        raise ArithmeticError("review reference values")


if __name__ == "__main__":
    main()
