"""Independent analytic checks and negative controls for FrobInt 2.6."""

import common  # noqa: F401
import unittest
from fractions import Fraction as Q
import frobint as f
from frobline import as_acb, agreement, _plan
from flint import ctx, arb, acb


class LineTests(unittest.TestCase):
    def setUp(self):
        self.prev = ctx.prec
        ctx.prec = 420

    def tearDown(self):
        ctx.prec = self.prev

    def close(self, x, y, n=40):
        self.assertTrue(abs(x - y) < arb(10) ** (-n) * max(arb(1), abs(y)), (x, y))

    def test_constant_matrix_and_reuse(self):
        # y'=Ay with A^2=-I.
        with f.RationalLine.from_matrix([[(1, [-1], [1])], [(0, [1], [1])]], selected=[1]) as line:
            for a, b in [(0, 1), (1, -1)]:
                run, err = line.checked([1, 0], a, b, digits=60, save=True)
                self.close(as_acb(run.values[0]), acb(b - a).cos(), 60)
                self.close(as_acb(run.values[1]), acb(b - a).sin(), 60)
                self.assertGreaterEqual(err, 60)
                self.assertEqual(list(run.charts[0][2]), [1])

    def test_rational_and_complex_initial(self):
        with f.RationalLine.from_matrix([[(0, ["1/3"], [1, 1])]]) as line:
            r, _ = line.checked([("2/7", "-2")], 0, 1, 65)
            self.close(as_acb(r.values[0]), acb(arb(2) / 7, -2) * acb(2) ** (arb(1) / 3), 65)
            self.assertRaises(ArithmeticError, line.transport, [0], 0, -1)
            self.assertRaises(TypeError, line.transport, [1], 0, 0.5)
            self.assertRaises(ValueError, line.transport, [1, 2], 0, 1)
            self.assertRaises(ValueError, line.transport, [acb("nan")], 0, 1)
            self.assertRaises(ArithmeticError, agreement, [["nan", 0]], [[1, 0]])

    def test_very_sparse_gap(self):
        # Tail-only heuristics that look at 3-8 coefficients miss y'=t^94 y.
        with f.RationalLine.from_matrix([[(0, [0] * 94 + [1], [1])]]) as line:
            r, e = line.checked([1], 0, 1, 35)
            self.close(as_acb(r.values[0]), (acb(1) / 95).exp(), 35)

    def test_poles_both_sides_and_directions(self):
        # Integrate 1/u around the origin. A +i detour from -1 to 1 gives -i*pi.
        with f.RationalLine.from_matrix([[], [(0, [1], [0, 1])]]) as line:
            for s in (1, -1):
                for b in (-1, 1):
                    r, _ = line.checked([1, 0], -b, b, 48, side=s)
                    self.close(as_acb(r.values[1]), -acb(0, b * s) * acb.pi(), 48)

    def test_many_real_poles_and_off_axis_pair(self):
        rows = [[], [(0, [1], [0, 1]), (0, [1], [-1, 10]), (0, [1], [1, 10000])]]
        # 1/(1+10000*x^2) has poles +/-i/100. The contour must stay below +i/100.
        rows[1].append((0, [1], [1, 0, 10000]))
        with f.RationalLine.from_matrix(rows) as line:
            run, _ = line.checked([1, 0], -1, 1, 45, side=1)
            y = (acb(9) / 11).log() / 10 + (acb(10001) / 9999).log() / 10000 + acb(100).atan() / 50
            y -= acb(0, 1) * acb.pi() * (1 + arb(1) / 10 + arb(1) / 10000)
            self.close(as_acb(run.values[1]), y, 45)

    def test_affine_pullback(self):
        # y'= (2+3*t)*(5-2*t) y, integral from 0 to 1 is 27/2.
        term = [[[1, 1, "1"]], [[0, 0, "1"]]]
        with f.RationalLine(1, [term], [(0, 0, 0, 1)], axis="t", affine=(2, 3, 5, -2)) as l:
            r, _ = l.checked([1], 0, 1, 40)
            self.close(as_acb(r.values[0]), (acb(27) / 2).exp())

    def test_large_direction_weights(self):
        scale = 10**40 + 7
        term = [[[0, 0, "1"]], [[0, 0, "1"]]]
        weights = [(0, 0, 0, -scale), (1, 0, 0, 2 * scale)]
        with f.RationalLine(2, [term], weights, factor=Q(1, scale)) as line:
            r, _ = line.checked([1, 0], 0, 1, 40)
            self.close(as_acb(r.values[0]), acb(-1).exp())
            self.close(as_acb(r.values[1]), 2 * (1 - acb(-1).exp()))

    def test_cancel_and_fail_closed(self):
        with f.RationalLine.from_matrix([[(0, [0, 1], [0, 1])]]) as line:
            self.assertFalse(line.poles)
            r, _ = line.checked([1], 0, 1, 35)
            self.close(as_acb(r.values[0]), acb(1).exp(), 35)
        with self.assertRaises(ArithmeticError):
            with f.RationalLine.from_matrix([[(0, [1], [0])]]):
                self.fail("zero denominator accepted")
        with self.assertRaises(ValueError):
            with f.RationalLine.from_matrix([[]], selected=[2]):
                self.fail("out-of-range selection")
        self.assertRaises(ArithmeticError, _plan, Q(0), Q(1), [complex(1.0)], 1, 0.31)

    def compare_word(self, rads, letters, rows, path, **options):
        old = f.evaluate(rads, letters, rows, path, digits=48, **options)
        fast = f.fast_evaluate(rads, letters, rows, path, digits=40, **options)
        self.assertEqual(len(fast.values), len(old.values))
        for x, y in zip(fast.values, old.values):
            self.close(x, y, 39)
        return fast

    def test_lift_trie_and_roots(self):
        rows, idx = f.trie_rows([[0, 1, 0], [1, 0], [1, 1]])
        r = self.compare_word([[1, 0, 1]], [f.root(0), f.rat(-1)], rows, [0, "1/4", "1/2"])
        self.assertGreater(r.dimension, len(rows))
        self.close(r.values[idx[2]], (acb(3) / 2).log() ** 2 / 2)

    def test_lift_matrix_adjoint_and_holonomic(self):
        mat = ([[0, -1], [1, 0]], [1], 0, [[1, 0], [0, 1]])
        adj = (*mat, True)
        hol = ([[1], [0], [1]], 0, [1, 0])
        letters = [
            f.ker([1], [1], hols=[(0, 1, 1)], mats=[(0, 0, 0, 1), (1, 0, 1, 1)]),
            f.ker([1], [1, 1], mats=[(0, 1, 0, 2)]),
        ]
        result = self.compare_word(
            [], letters, f.word_rows([1, 0]), [0, "1/2"], hol=[hol], mat=[mat, adj]
        )
        self.close(result.values[1], -((acb(1) / 2).sin() ** 3) / 3)

    def test_lift_refusals(self):
        args = ([], [f.ker([1], [1], hols=[(0, 0, -1)])], f.word_rows([0]), [0, "1/2"])
        self.assertRaises(ValueError, f.fast_evaluate, *args, hol=[([[-1], [1]], 0, [1])])
        self.assertRaises(
            ValueError, f.fast_evaluate, [], [f.rat(-1)], f.word_rows([0]), [0, 1], max_states=1
        )
        self.assertRaises(ValueError, f.fast_evaluate, [], [f.rat(-1)], [[(0, [(0, 1)])]], [0, 1])

    def test_planted_change(self):
        with f.RationalLine.from_matrix([[(0, [1], [1])]]) as line:
            a = line.transport([1], 0, 1, 50)
            b = line.transport([Q(1) + Q(1, 10**18)], 0, 1, 50)
            self.assertLess(agreement(a.values, b.values), 19)


if __name__ == "__main__":
    unittest.main()
