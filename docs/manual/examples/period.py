"""Supply an elliptic period through its equation and two initial values."""
from flint import acb, ctx
import frobint as fi

with ctx.workdps(80):
    a = acb(1)/4
    k = a.elliptic_k()
    kp = (a.elliptic_e() - (1-a)*k)/(2*a*(1-a))
    ode = ([[-1], [4, -8], [0, 4, -4]], "1/4", [k, kp])
    letter = fi.ker([1], [1], hols=[(0, 1, 1)])
    out = fi.evaluate([], [letter], fi.word_rows([0]),
                      ["1/4", "2/3"], digits=40, hol=[ode])
    ref = (acb(2)/3).elliptic_k() - k
    print(out.values[-1])
    assert abs(out.values[-1] - ref).upper() < 1e-38
