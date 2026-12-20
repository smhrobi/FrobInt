"""Independent checks for FrobInt's compiled output APIs, including deliberately bad inputs."""

import common  # noqa: F401
import unittest
from fractions import Fraction as Q
import tempfile
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np
import frobint as f
from frobcharts import aq, _error
from frobline import as_acb


class CompiledTests(unittest.TestCase):
    def setUp(self):
        old = ctx.prec
        ctx.prec = 300
        self.addCleanup(setattr, ctx, "prec", old)
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "example"

    def test_scc_complex_and_factored_denominators(self):
        # A nontrivial strongly connected real pair on top of a constant block.
        # The final row integrates 18/(1+t) + 1/(1+t)^10. The imaginary
        # input feeds just one earlier row on a real segment.
        import math

        rows = [[], [], [(0, [1], [1]), (3, [-1], [1])], [(2, [1], [1])]]
        poly = [math.comb(10, j) for j in range(11)]
        rows.append([(0, [1], [1, 1])] * 18 + [(0, [1], poly)])
        with f.RationalLine.from_matrix(rows) as line:
            for t in (Q(1, 3), Q(1, 2), Q(2, 3)):
                r, err = line.checked([1, (0, 1), 0, 0, 0], 0, t, 40)
                self.assertGreater(err, 39)
                x = aq(t)
                ref = [
                    1,
                    acb(0, 1),
                    x.sin(),
                    1 - x.cos(),
                    18 * (1 + x).log() + (1 - (1 + x) ** -9) / 9,
                ]
                for a, b in zip(r.values, ref):
                    self.assertLess(abs(as_acb(a) - b), arb("1e-40"))

    def test_factored_complex_detour(self):
        # Across zero the contour is above the real axis. The other
        # denominator never vanishes on the contour.
        import math

        poly = [math.comb(8, j) * 2 ** (8 - j) for j in range(9)]
        with f.RationalLine.from_matrix([[], [(0, [1], [0, 1])] * 12 + [(0, [1], poly)]]) as line:
            r, _ = line.checked([1, 0], -1, 1, 39, side=1)
            ref = acb((1 - arb(3) ** -7) / 7, -12 * arb.pi())
            self.assertLess(abs(as_acb(r.values[1]) - ref), arb("1e-39"))

    def test_repeated_words_and_reload(self):
        w = f.compile_words(
            [], [f.rat(-1)], f.word_rows([0, 0]), [0, 1], digits=41, selected=[2, 1]
        )
        w.save(self.path)
        self.assertRaises(FileExistsError, w.save, self.path)
        r = f.WordExpansion.load(self.path)
        xs = [0, Q(1, 3), Q(2, 3), 1]
        a = r.many(xs)
        raw = r.array(xs)
        for i, x in enumerate(xs):
            log = (1 + aq(Q(x))).log()
            self.assertLess(abs(a[i][0] - log**2 / 2), arb("1e-41"))
            self.assertLess(abs(a[i][1] - log), arb("1e-41"))
            self.assertLess(abs(raw[i, 0] - float(log**2 / 2)), 1e-14)
        self.assertRaises(ValueError, r.at, 2)
        self.assertRaises(ValueError, r.array, [-1, 0])
        self.assertRaises(TypeError, r.at, 0.2)
        buf = bytearray(self.path.read_bytes())
        buf[-12] ^= 1
        self.path.write_bytes(buf)
        self.assertRaises(ValueError, f.WordExpansion.load, self.path)

    def test_holonomic_and_reverse(self):
        h = ([[1], [0], [1]], 0, [1, 0])
        w = f.compile_words(
            [],
            [f.ker([1], [1], hols=[(0, 0, 1)])],
            f.word_rows([0]),
            [0, 1, 0],
            digits=40,
            hol=[h],
            selected=[1],
        )
        self.assertLess(abs(w.at("1/3")[0] - (arb(1) / 3).sin()), arb("1e-40"))
        args = ([], [f.rat(0)], f.word_rows([0]))
        self.assertRaises(ValueError, f.compile_words, *args, [-1, 1])
        v = f.compile_words(*args, [-1, 1, 2], digits=40, bow="above")
        self.assertLess(abs(v.at(2)[1] - acb(arb(2).log(), -arb.pi())), arb("1e-40"))
        self.assertRaises(ValueError, f.compile_words, *args, [1, 2], selected=[8])
        self.assertRaises(ValueError, f.compile_words, *args, [1, 1])

    def test_spectral_generic(self):
        class Series:
            key = "analytic"
            start = (Q(1, 5), Q(1, 3))
            end = (Q(2, 5), Q(2, 3))

            def at(self, point):
                x, z = map(aq, point)
                return {"a": {"-1": acb(x * z, x.sin()), "0": acb(x.exp())}}

        src = Series()
        s = f.SpectralLine.build(src, digits=33, n=32)
        s.save(self.path)
        r = f.SpectralLine.load(self.path)
        pts = [(Q(j, 100), Q(j, 60)) for j in range(20, 41)]
        arr = r.array(pts)
        for i, p in enumerate(pts):
            values = src.at(p)
            self.assertGreater(_error(values, r.at(p)), 33)
            self.assertLess(abs(arr[i, 0] - complex(values["a"]["-1"])), 1e-14)
        self.assertRaises(ValueError, r.at, ("1/5", "2/3"))
        self.assertRaises(ValueError, r.array, [("1/10", "1/6")])
        buf = bytearray(self.path.read_bytes())
        buf[-1] ^= 1
        self.path.write_bytes(buf)
        self.assertRaises(ValueError, f.SpectralLine.load, self.path)
        self.assertRaises(ValueError, f.SpectralLine.build, src, n=5)

        class Broken(Series):
            def at(self, point):
                y = super().at(point)
                if point[0] == self.start[0]:
                    y["a"]["0"] += 1
                return y

        self.assertRaises(ArithmeticError, f.SpectralLine.build, Broken(), digits=33, n=32, depth=0)


if __name__ == "__main__":
    unittest.main()
