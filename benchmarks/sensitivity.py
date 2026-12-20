"""Numerical response to the FS1 random-sign boundary probes on five flagged
systems and a K3 control. No production files are written. No error bounds.
"""

import json
from pathlib import Path
import sys
import time
from flint import ctx, arb
from frobsidis import Canon26

point = ("8/13", "20092326051/72744693431")


def run(c, seed, nominal):
    start = time.perf_counter()
    changes, _ = c.boundary_response(point, 35, seed=seed)
    assert changes.keys() == nominal.keys()
    with ctx.workprec(320):
        data = []
        for g, row in changes.items():
            assert row.keys() == nominal[g].keys()
            for k, shift in row.items():
                base = nominal[g][k]
                if not (base.is_finite() and shift.is_finite()):
                    raise ArithmeticError(g)
                ratio = abs(shift) / max(arb(1), abs(base))
                data.append((float(ratio), g, k, float(abs(shift))))
        ratio, master, order, absolute = max(data)
    return dict(
        key=c.key,
        boundary=c.boundary_sha256,
        point=point,
        seed=seed,
        count=len(data),
        max_scaled_shift=ratio,
        worst=[master, order],
        abs_shift_at_worst=absolute,
        seconds=time.perf_counter() - start,
    )


if __name__ == "__main__":
    db = Canon26()
    with Path(sys.argv[1]).open("x") as out:
        for key in ["V0434.0", "V0448.0", "R0614.0", "R0671.0", "R0637.0", "R0650.0"]:
            c = db.closure(key)
            nominal, _ = c.integrate(point, 35, own=True)
            for seed in [11, 23]:
                row = run(c, seed, nominal)
                print(key, seed, row["worst"], row["max_scaled_shift"], flush=True)
                print(json.dumps(row), file=out, flush=True)
