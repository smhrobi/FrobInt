"""Independent checks for FrobInt's compiled output APIs, including deliberately bad inputs."""

import common  # noqa: F401
import unittest
from fractions import Fraction as Q
import tempfile
from pathlib import Path
import os

from flint import acb, arb, ctx
import numpy as np
import frobint as f
from frobspectral import aq
from frobcharts import _error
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
        self.assertRaises(ValueError, f.SpectralLine.load, self.path, expected=self.path)
        self.assertRaises(ValueError, f.SpectralLine.build, src, n=5)

        class Broken(Series):
            def at(self, point):
                y = super().at(point)
                if point[0] == self.start[0]:
                    y["a"]["0"] += 1
                return y

        self.assertRaises(ArithmeticError, f.SpectralLine.build, Broken(), digits=33, n=32, depth=0)


@unittest.skipUnless(
    os.environ.get("FROBINT_TEST_STORES"), "requires local prepared SIDIS snapshots"
)
class SnapshotTests(unittest.TestCase):
    def setUp(self):
        self.home = Path(os.environ["FROBINT_TEST_STORES"])

    def test_segment_and_fallback(self):
        src = self.home / "SR2_8o13_first.fis"
        seg = f.SpectralLine.load(self.home / "SR2_8o13_first.fic", expected=src)
        self.assertEqual(len(seg.labels), 1341)
        self.assertEqual(len(seg.at(("8/13", "3/8"))), 349)
        p = ("8/13", Q(5, 13) + Q(1, 10**9))
        standalone = f.SpectralLine.load(self.home / "SR2_8o13_first.fic")
        self.assertRaises(ValueError, standalone.at, p)
        val = seg.at(p)
        # Near a centre the source itself has wider balls. The fallback must
        # preserve both the midpoints and radii, even at low source accuracy.
        with ctx.workprec(290):
            direct = seg._original.at(p)
            for g, k in seg.labels:
                a, b = val[g][k], direct[g][k]
                self.assertTrue(a.is_finite())
                self.assertEqual(a.mid(), b.mid())
                self.assertEqual(a.real.rad(), b.real.rad())
                self.assertEqual(a.imag.rad(), b.imag.rad())
        self.assertRaises(ValueError, seg.at, ("8/13", "5/13"))
        self.assertRaises(
            ValueError, f.SpectralLine.load, self.home / "elliptic280.fic", expected=src
        )
        self.assertEqual(seg.array([p]).shape, (1, 1341))

    def test_surface(self):
        s = f.CombSurface.load(self.home / "R0597.0.fis2")
        self.assertEqual(len(s.labels), 34)
        pts = [("1/10", "1/100"), ("49/50", "9999/10000"), ("7/10", "3/8"), ("1/10", "1/100")]
        a = s.array(iter(pts))
        self.assertEqual(a.shape, (4, 34))
        self.assertEqual(s.array([]).shape, (0, 34))
        for i, (x, z) in enumerate(pts):
            y, e = s.at((x, z), details=True)
            self.assertEqual(len(y), 14)
            self.assertEqual(set(e), set(y))
            ref = np.asarray([complex(y[g][o]) for g, o in s.labels])
            self.assertLess(float(np.max(abs(a[i] - ref) / np.maximum(1, abs(ref)))), 2e-13)
        self.assertRaises(ValueError, s.array, [("1/2", "1")])
        self.assertRaises(ValueError, s.at, ("1/20", "1/4"))
        self.assertRaises(ValueError, s.at, ("1/2", "1"))

    def test_rectangles(self):
        for key, m in [("R0431.0", 13), ("R0650.0", 6)]:
            p = f.TensorPatch.load(self.home / (key + ".fip"))
            y = p.at(("3/5", "3/10"))
            self.assertEqual(len(y), m)
            a = p.array([("3/5", "3/10")])
            self.assertLess(
                np.max(abs(a[0] - np.asarray([complex(y[g][o]) for g, o in p.labels]))), 1e-9
            )
            self.assertRaises(ValueError, p.at, ("1/2", "3/10"))
            self.assertRaises(ValueError, p.array, [("3/5", "1/2")])


if __name__ == "__main__":
    unittest.main()
