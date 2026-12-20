"""Optional SIDIS example. Supply the R0650.0 factored table as argument."""
import sys
import frobint as fi
from flint import ctx

s = fi.CombSurface.load(sys.argv[1])
xs = ["1/4", "1/2"]
zs = ["1/5", "2/5", "4/5"]
j = s.labels.index(("R0650.0", "-1"))
v = s.at_grid(xs, zs)
a = s.array_grid(xs, zs)
with ctx.workdps(40):
    print(v[0][0]["R0650.0"]["-1"])
print(a.shape, a[0, 0, j])
assert a.shape == (2, 3, 22)
