"""Audit heavy SIDIS coverage and raw boundary estimates in the chosen canon26 tree."""

import csv
import json
from pathlib import Path
import sys
from frobsidis import Canon26, load


def audit(out):
    db = Canon26()
    with (db.root / "FI1/classes.tsv").open() as f:
        meta = {r["closure"]: r for r in csv.DictReader(f, delimiter="\t")}
    seen, lines, boundary = set(), [], []
    for key in db.heavy:
        doc = load(db.root / "FS1/work/g1runs" / f"{key}__SR2_8o13.json")
        a = next(iter(doc["nodes"].values()))["M"]
        c = db.closure(key)
        report = c.boundary_report()
        del report["raw_keys"]
        boundary.append(dict(key=key, source=c.sha256, **report))
        for g in db.targets(key):
            required = set(range(db.lowest[g], db.need[g] + 1))
            if g in seen or not required <= set(map(int, a[g])):
                raise ValueError(f"{g} repeated or missing orders in {key}")
            seen.add(g)
            k3 = int("K3:" in meta[key]["classes"])
            lines.append((key, k3, g, db.classes[g], db.lowest[g], db.need[g], len(a[g])))
        del c
    out.mkdir(parents=True, exist_ok=True)
    with (out / "targets.tsv").open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "system contains_K3_block master class required_first required_last stored_orders".split()
        )
        writer.writerows(lines)
    with (out / "boundaries.jsonl").open("x") as f:
        for record in boundary:
            print(json.dumps(record), file=f)
    print(len(boundary), "systems,", len(lines), "masters,", sum(l[-1] for l in lines), "orders")


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
