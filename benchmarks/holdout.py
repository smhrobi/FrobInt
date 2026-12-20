"""Compare stored projected data at off-grid points with a fresh rational solve.
The native solve receives differential equations plus data at P only.
"""

import json, sys, time
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import frobint as f
from frobcharts import _error
from frobsidis import load
from flint import ctx


def run(key, z):
    db = f.Canon26()
    unit = "SR2_8o13"
    src = db.root / "FS1/work/stores" / key / unit
    index = load(src / "index.json")
    cutoff = (
        datetime.fromisoformat(index["started"])
        .replace(tzinfo=ZoneInfo("Europe/Berlin"))
        .timestamp()
    )
    c = f.Canon26(db.root, corner_cutoff=cutoff).closure(key)
    st = f.FS1Store.from_catalog(db, key, unit)
    p = ("8/13", z)
    assert " ".join(p) not in load(src / "nodes.json")
    t = time.perf_counter()
    m, info = c.integrate(p, 35, own=True)
    time_direct = time.perf_counter() - t
    saved, report = st.at(p, details=True)
    with ctx.workprec(345):
        e = _error(m, saved)
    if e < 25:
        raise ArithmeticError((key, p, e))
    return dict(
        key=key,
        digits=35,
        point=p,
        assigned=len(c.targets),
        coefficients=sum(map(len, m.values())),
        direct=time_direct,
        historical_boundary=c.boundary_sha256,
        kind=report["chart"],
        steps=info[0]["steps"],
        agreement=e,
    )


if __name__ == "__main__":
    for key, z in [
        ("R0431.0", "3/8"),
        ("V0422.0", "7/20"),
        ("R0650.0", "3/8"),
        ("R0650.0", "39/100"),
    ]:
        result = run(key, z)
        print(result, flush=True)
        with Path(sys.argv[1]).open("a") as out:
            print(json.dumps(result), file=out)
