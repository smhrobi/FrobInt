"""Requires the native worker. Writes only inside a temporary directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from flint import acb, ctx
import frobint as fi
from frobline import as_acb

w = fi.compile_words([], [fi.rat(-1)], fi.word_rows([0, 0]),
                     [0, 1], digits=40, selected=[2])
points = ["1/4", "1/2", "3/4"]
with ctx.workdps(50):
    print(w.at("1/2")[0])
    print(w.many(points))
    ref = (acb(3)/2).log()**2 / 2
    assert abs(w.at("1/2")[0] - ref).upper() < 1e-38
with TemporaryDirectory() as d:
    name = Path(d) / "word.fiw"
    w.save(name)
    other = fi.WordExpansion.load(name)
    print(other.array(points))
    with ctx.workdps(50):
        assert abs(other.many(points)[1][0] - ref).upper() < 1e-38

rows = [[], [(0, [1], [0, 1])]]
with fi.RationalLine.from_matrix(rows, selected=[1]) as line:
    r = line.sample([1, 0], -1, ["-1/4", "1/8", 1],
                    digits=40, side=1)
    high, match = line.checked([1, 0], -1, 1, 40, side=1)
    with ctx.workdps(50):
        print(as_acb(r.values[1][1]))
        print(as_acb(high.values[1]), match)
        assert abs(as_acb(high.values[1]) + acb(0, 1)*acb.pi()).upper() < 1e-38
