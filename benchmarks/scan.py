"""Time one cold and many warm full heavy-set queries. Run in a fresh process."""

from fractions import Fraction as Q
import time, json, statistics, resource, sys
from pathlib import Path
import frobint as fi
from corpus import errors


def scan(n=100, packed=None):
    unit = "SR2_8o13"
    t = time.perf_counter()
    db = fi.Canon26()
    s = fi.MasterSet.load(packed) if packed else fi.MasterSet(db, unit)
    unit = s.unit
    setup = time.perf_counter() - t
    p, q, _ = s.stores[0].pieces[0]
    assert all(st.pieces[0][:2] == (p, q) for st in s.stores)
    t = time.perf_counter()
    m = s.at(q)
    first = time.perf_counter() - t
    ref = {}
    for st in s.stores:
        path = db.root / "FS1/work/stores" / st.key / unit
        node = json.loads((path / "nodes.json").read_bytes())[" ".join(map(str, q))]
        for g in st.targets:
            ref[g] = node["M"][g]
    e = errors(m, ref)
    assert e["scaled_digits"] > 25 and e["master_digits"] > 25, e
    print(len(s.stores), setup, first, e, flush=True)
    stats = []
    singular = 0
    for j in range(1, n + 1):
        point = tuple(a + (b - a) * Q(j, n + 1) for a, b in zip(p, q))
        t = time.perf_counter()
        vals, details = s.at(point, details=True)
        stats.append(time.perf_counter() - t)
        if set(vals) != set(m) or any(set(vals[g]) != set(m[g]) for g in m):
            raise ArithmeticError("unexpected master orders")
        singular += sum(v["chart"] == "sing" for v in details.values())
    result = dict(
        start=list(map(str, p)),
        end=list(map(str, q)),
        unit=unit,
        packed_bytes=Path(packed).stat().st_size if packed else None,
        stores=len(s.stores),
        seconds_setup=setup,
        seconds_first=first,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        queries=n,
        singular_chart_hits=singular,
        median=statistics.median(stats),
        p95=sorted(stats)[int(0.95 * (len(stats) - 1))],
        seconds=sum(stats),
        **e,
    )
    print(result, flush=True)
    return result


if __name__ == "__main__":
    result = scan(packed=sys.argv[2] if len(sys.argv) > 2 else None)
    with Path(sys.argv[1]).open("x") as out:
        print(json.dumps(result, indent=2), file=out)
