"""Reproduce and validate SR2_8o13 branch 1 across the 32 heavy SIDIS systems.

Use --workers N for independent processes. Existing logs are reused only
when their inputs, branch and acceptance criteria match. The summary
distinguishes overlapping dependency systems from assigned orders.
"""

import argparse
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from frobgrid import _write
from frobsidis import Canon26, load
from frobspectral import fingerprint


def summary(db, folder, digits):
    pts = load(db.root / "G1/work/lines/SR2_8o13.json")["branches"][1]
    if len(pts) != 21 or len(set(z for x, z in pts)) != 21:
        raise ValueError("wrong endpoint line")
    rows = []
    assigned = set()
    for key in db.heavy:
        file = folder / (key + ".json")
        row = load(file)
        refpath = db.root / f"FS1/work/g1runs/{key}__SR2_8o13.json"
        ref = load(refpath)
        stamp = (
            datetime.fromisoformat(ref["started"])
            .replace(tzinfo=ZoneInfo("Europe/Berlin"))
            .timestamp()
        )
        c = Canon26(db.root, corner_cutoff=stamp).closure(key)
        own = {(m, str(k)) for m in c.targets for k in range(db.lowest[m], db.need[m] + 1)}
        if (
            row["key"] != key
            or row["requested"] != digits
            or row["source"] != c.sha256
            or row["boundary"] != c.boundary_sha256
            or row["reference"] != fingerprint(refpath)
            or not 2 <= len(row["passes"]) <= 4
            or len(row["nodes"]) != len(pts)
            or assigned.intersection(own)
        ):
            raise ValueError(f"{key} incompatible run or inputs")
        assigned.update(own)
        for q, (x, z) in zip(row["nodes"], pts):
            values = ref["nodes"][f"{x} {z}"]["M"]
            labels = {(m, k) for m, r in values.items() for k in r}
            if (
                z != q["z"]
                or q["count"] != len(labels)
                or not own.issubset(labels)
                or any(
                    not math.isfinite(q[tag]) or q[tag] < digits
                    for tag in ("self_digits", "scaled_digits", "master_digits")
                )
            ):
                raise ArithmeticError(f"review {key} {z}")
        rows.append(
            dict(
                key=key,
                assigned_masters=len(c.targets),
                assigned_orders=len(own),
                seconds=row["seconds"],
                states=c.n,
                passes=len(row["passes"]),
                comparisons=sum(q["count"] for q in row["nodes"]),
                min_self=min(q["self_digits"] for q in row["nodes"]),
                min_scaled=min(q["scaled_digits"] for q in row["nodes"]),
                min_master=min(q["master_digits"] for q in row["nodes"]),
                endpoint=row["nodes"][-1]["scaled_digits"],
                file_sha256=fingerprint(file),
            )
        )
    return dict(
        branch=1,
        unit="SR2_8o13",
        requested=digits,
        systems=len(rows),
        nodes=len(pts),
        masters=len({m for m, k in assigned}),
        elliptic=len(db.heavy_targets("elliptic / eps-singular")),
        orders=len(assigned),
        assigned_checks=len(assigned) * len(pts),
        total_including_dependencies=sum(r["comparisons"] for r in rows),
        total_worker_seconds=sum(r["seconds"] for r in rows),
        max_passes=max(r["passes"] for r in rows),
        min_self=min(r["min_self"] for r in rows),
        min_scaled=min(r["min_scaled"] for r in rows),
        min_master=min(r["min_master"] for r in rows),
        endpoint=min(r["endpoint"] for r in rows),
        runs=rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--digits", type=int, default=40)
    parser.add_argument("--check-only", action="store_true")
    a = parser.parse_args()
    db = Canon26()
    target = a.folder / "summary.json"
    if not a.check_only:
        if target.exists():
            raise FileExistsError(target)
        a.folder.mkdir(parents=True, exist_ok=True)

        def run(key):
            out = a.folder / (key + ".json")
            if not out.exists():
                subprocess.run(
                    [
                        sys.executable,
                        str(Path(__file__).with_name("edge.py")),
                        str(out),
                        "--key",
                        key,
                        "--digits",
                        str(a.digits),
                    ],
                    check=True,
                )

        with ThreadPoolExecutor(max_workers=a.workers) as pool:
            list(pool.map(run, db.heavy))
    res = summary(db, a.folder, a.digits)
    if a.check_only:
        if load(target) != res:
            raise ValueError("summary mismatch")
    else:
        _write(target, res)
    print({k: v for k, v in res.items() if k != "runs"})


if __name__ == "__main__":
    main()
