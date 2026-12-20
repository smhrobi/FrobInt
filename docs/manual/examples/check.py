"""Check the same continued function with different steps and precisions."""
from flint import acb, ctx
import frobint as fi

args = ([], [fi.rat(1)], fi.word_rows([0]), [0, 2])
with ctx.workdps(90):
    v = fi.evaluate(*args, digits=40, bow="below").values[-1]
    w = fi.evaluate(*args, digits=60, theta=0.2, guard_bits=96,
                    bow="below").values[-1]
    error = abs(v-w).upper()/max(1, abs(w).lower())
    print(error)
    assert error < 1e-38
    assert abs(w - acb(0, 1)*acb.pi()).upper() < 1e-58
