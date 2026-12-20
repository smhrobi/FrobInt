"""Run with python examples/quickstart.py after installing the Python package."""
from flint import acb, ctx
import frobint as fi

with ctx.workdps(55):
    value, info = fi.G([fi.rat(0), fi.rat(1)], [0, "1/2"], digits=40)
    expected = acb(2).log()**2 / 2 - acb.pi()**2 / 12
    print("G(0,1;1/2) =", value)
    print("Continuation steps =", len(info.steps))
    assert abs(value - expected).upper() < 1e-39

    # Lists of polynomial coefficients start with the constant term.
    p = [1, 0, "-4/3", 0, "1/3"]
    period, _ = fi.G([fi.root(0)], [0, 1], radicands=[p], digits=40)
    print("K(1/3) =", period)
    assert abs(period - (acb(1)/3).elliptic_k()).upper() < 1e-39
