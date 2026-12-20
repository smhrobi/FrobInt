"""The two implementations of the singular charts (first engine: t = c + s^2 with sign tracking;
present engine: generalised power series with continued logarithms) must agree."""
import common, sys, importlib
import frobint as new
old = importlib.import_module("frobint_ref_sqrtcharts")
from flint import acb, ctx
D = int(sys.argv[1]) if len(sys.argv) > 1 else 60
ctx.prec = int(3.33 * D) + 300
p1 = [10, 7, 1]; p2 = [21, 10, 1]; q4 = [0, 36, 49, 14, 1]; s6 = [-36, 0, 49, 0, -14, 0, 1]
rads = [p1, p2, q4, s6, [1, 0, -1]]
nfail = 0; n = 0
def words(m):
    return [
        ([m.root(0), m.rat(-1), m.rat(0), m.root(1)], ["1/2", 2]),
        ([m.comb(-1, 2), m.root(2)], [0, "1/2"]),
        ([m.comb(2, 2), m.rat(-1), m.root(2)], [0, 3]),
        ([m.root(3), m.rat("3/2"), m.comb(-2, 1), m.root(3)], [0, "1/2"]),
        ([m.root(4), m.rat(0), m.root(2)], [0, 1]),
        ([m.root(4), m.comb(0, 2), m.root(0)], [-1, 1]),
        ([m.root(2), m.rat(1), m.root(4)], ["1/3", "inf"]),
        ([m.comb(0, 2), m.root(3), m.rat(-4)], ["-3", ("1", "2"), "5/2"]),
    ]
for (wn, path), (wo, _) in zip(words(new), words(old)):
    for bow in ("below", "above"):
        a = new.G(wn, path, radicands=rads, digits=D, bow=bow)[0]
        b = old.G(wo, path, radicands=rads, digits=D, bow=bow)[0]
        d = common.log10abs(a - b) - max(0.0, common.log10abs(a))
        n += 1
        if d > -D + 3:
            nfail += 1
            print("FAIL", path, bow, a, b)
print("two engines: %d comparisons, %d failures (digits %d)" % (n, nfail, D))
sys.exit(1 if nfail else 0)
