"""Run from the FrobInt source root with engine_py on PYTHONPATH."""
from flint import acb, ctx
import frobint as fi

letters = [fi.rat(0), fi.rat(1)]
rows = fi.word_rows([0, 1])
r = fi.evaluate([], letters, rows, [0, "1/2"], digits=40)
with ctx.workdps(50):
    value = r.values[-1]
    reference = acb(2).log()**2 / 2 - acb.pi()**2 / 12
    print(value)
    assert abs(value - reference).upper() < 1e-38

words = [[0, 1], [1, 0, 1]]
rows, indices = fi.trie_rows(words)
r = fi.evaluate([], letters, rows, [0, "1/2"], digits=40)
with ctx.workdps(50):
    print([r.values[j] for j in indices])
    assert abs(r.values[indices[0]] - value).upper() < 1e-38

p = [1, 0, "-4/3", 0, "1/3"]
r = fi.evaluate([p], [fi.root(0)], fi.word_rows([0]),
                [0, 1], digits=40)
with ctx.workdps(50):
    print(r.values[-1])
    assert abs(r.values[-1] - (acb(1)/3).elliptic_k()).upper() < 1e-38
