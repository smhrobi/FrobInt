"""Optional SIDIS example. Requires matching canon26 data and native worker."""
from fractions import Fraction as Q
import frobint as fi
from flint import ctx

c = fi.Canon26().closure("R0431.0")
z = Q(86689575, 777671397173)
run = c.sample_vertical(["2/7", "1/100", z], digits=40)
print(run.agreement[z], run.seconds)
with ctx.workdps(40):
    print(run.values[z]["R0431.0"]["0"])
