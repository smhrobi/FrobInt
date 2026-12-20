"""Dense continuation, cancellation, reference comparisons and grid integrity."""

import tempfile
import unittest
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from unittest.mock import patch

import common  # noqa: F401
import frobint as f
from flint import acb, arb, ctx
from frobline import as_acb
from frobcharts import aq
from frobsample import sample


class DenseTests(unittest.TestCase):
    def setUp(self):
        old = ctx.prec
        self.addCleanup(setattr, ctx, "prec", old)
        ctx.prec = 420

    def close(self, x, y, digits=33):
        self.assertLess(abs(x - y), max(arb(1), abs(y)) * arb(10) ** (-digits))

    def test_poles_and_dense_output(self):
        with f.RationalLine.from_matrix([[], [(0, [1], [0, 1])]], selected=[1]) as line:
            pts = [Q(i, 60) for i in range(-95, 96) if i] + [Q(1, 10000), Q(-1, 5000), 1]
            for side in (-1, 1):
                for start in [-1, 1]:
                    run = line.sample([1, 0], start, pts, side=side, sparse=side == 1, digits=39)
                    self.assertEqual(run.detours, 1)
                    self.assertEqual(set(run.values), set(pts))
                    self.assertEqual(run.attempts, 2)
                    for x, vals in run.values.items():
                        expected = acb(
                            abs(aq(x)).log(), 0 if x * start > 0 else start * side * arb.pi()
                        )
                        self.close(as_acb(vals[1]), expected, 38)
            after = line.transport([1, 0], 1, 2, 35)
            self.close(as_acb(after.values[1]), arb(2).log())

    def test_delayed_and_tiny_inputs(self):
        with f.RationalLine.from_matrix([[(0, [0] * 94 + [1], [1])]], selected=[0]) as line:
            r = line.sample([1], 0, [Q(1, 2), 1], digits=36, sparse=True)
            self.close(as_acb(r.values[1][0]), (acb(1) / 95).exp())
        with f.RationalLine.from_matrix(
            [[], [(0, [0] * 20 + [21 * 10**90], [1])]], selected=[1]
        ) as line:
            r = line.sample([("1e-90", "-1e-170"), 0], 0, [1], digits=38, sparse=True)
            out = as_acb(r.values[1][1])
            self.close(out.real, 1)
            self.close(out.imag * arb(10) ** 80, -1)

    def test_shifted_endpoint(self):
        # A naive double-precision polynomial shift loses about 80 decimal
        # places here, more than the entire working precision.
        d = 20
        den = [(-1) ** i * comb(d, i) for i in range(d + 1)]
        with f.RationalLine.from_matrix([[], [(0, [1], den)]], selected=[1]) as line:
            a, b = 1 - Q(1, 10000), 1 - Q(1, 20000)
            expected = aq(Q(20000 ** (d - 1) - 10000 ** (d - 1), d - 1))
            for sparse in (True, False):
                r = line.sample([1, 0], a, [b], digits=35, sparse=sparse)
                self.close(as_acb(r.values[b][1]), expected)
            self.close(as_acb(line.transport([1, 0], a, b, 35).values[1]), expected)

    def test_invalid_requests(self):
        with f.RationalLine.from_matrix([[(0, [1], [0, 1])]], selected=[0]) as line:
            for start, pts in [(1, [0]), (0, [0]), (-1, [1, "1e-20"])]:
                self.assertRaises(ArithmeticError, line.sample, [1], start, pts)
            self.assertRaises(ValueError, line.sample, [1], 1, [])
            self.assertRaises(TypeError, line.sample, [1], 1, [1.2])
            self.assertRaises(ValueError, line.sample, [1], 1, [2], ratio=0.8)
            self.assertRaises(ValueError, line.sample, [1], 1, [2], side=0)
            self.assertRaises(ValueError, line.sample, [], 1, [2])
            r = line.sample(["2/3"], 1, [1])
            self.assertEqual(r.steps, 0)
            self.close(as_acb(r.values[1][0]), aq(Q(2, 3)))
        with f.RationalLine.from_matrix([[]]) as line:
            self.assertRaises(ValueError, line.sample, [1], 1, [2])

    def test_detour_avoids_off_axis_poles(self):
        rows = [[], [(0, [1], [0, 1]), (0, [1], [1, 0, 10000])]]
        with f.RationalLine.from_matrix(rows, selected=[1]) as line:
            r = line.sample([1, 0], -1, [-2, 1], digits=40, side=1, sparse=True)
            self.close(as_acb(r.values[1][1]), acb(100).atan() / 50 - acb(0, 1) * acb.pi())

    def test_repeated_checks(self):
        with f.RationalLine.from_matrix([[], [(0, [1], [0, 1])]], selected=[1]) as line:
            pts = [-2, 1, Q(-1, 2), 1, -1]
            r = line.checked_sample([1, 0], -1, iter(pts), digits=37)
            self.assertEqual(len(r.passes), 2)
            self.assertEqual(set(r.values), set(pts))
            self.assertGreaterEqual(min(r.agreement.values()), 37)
            self.close(r.values[1][1], -acb(0, 1)*acb.pi())
            self.close(r.values[Q(-1, 2)][1], -arb(2).log())
            self.assertRaises(ArithmeticError, line.checked_sample, [1, 0], -1, [0])
            self.assertRaises(ValueError, line.checked_sample, [1, 0], -1, [])

    def test_recompute_after_disagreement(self):
        with f.RationalLine.from_matrix([[]], selected=[0]) as line:
            def responses(seq):
                for v in seq:
                    yield sample(line, [v], 0, [0])
            with patch("frobsample.sample", side_effect=responses([1, 2, 2])):
                checked = line.checked_sample([1], 0, [0])
                self.assertEqual(len(checked.passes), 3)
                self.assertFalse(checked.passes[-1]["sparse"])
            with patch("frobsample.sample", side_effect=responses([1, 2, 3, 4])):
                self.assertRaises(ArithmeticError, line.checked_sample, [1], 0, [0])

    def test_mesh_queries(self):
        # A nonconstant tensor and repeated coordinates exercise both
        # contraction orders, both edge tiles and the panel seam.
        from math import cos, pi

        import numpy as np
        from frobsurface import CombSurface

        xs = [Q(str(0.5 - 0.35 * cos(k * pi / 16))) for k in range(17)]
        data = [
            dict(
                a=a,
                b=b,
                n=12,
                xs=list(map(str, xs)),
                key="test",
                bits=120,
                labels=[["T", "0"]],
                vertical_digits=21,
                error=0,
                files={},
                coeff=[[[i << 110, j << 110] for j in range(12)] for i in range(17)],
            )
            for a, b in [("1/10", "1/2"), ("1/2", "9/10")]
        ]
        s = CombSurface(data)
        x = [xs[0], Q(11, 20), xs[-1], xs[0]]
        z = [Q(9, 10), Q(1, 2), Q(1, 10), Q(3, 10), Q(7, 20), Q(2, 5)]
        r = s.at_grid(x, z)
        ref = np.empty((4, 6, 1), dtype=complex)
        for i, u in enumerate(x):
            for j, v in enumerate(z):
                a = r[i][j]["T"]["0"]
                b = s.at((u, v))["T"]["0"]
                self.assertEqual(a.mid(), b.mid())
                self.assertEqual(a.real.rad(), b.real.rad())
                self.assertEqual(a.imag.rad(), b.imag.rad())
                ref[i, j, 0] = complex(b)
        arr = s.array_grid(iter(x * 17), iter(z * 27))
        np.testing.assert_allclose(arr, np.tile(ref, (17, 27, 1)), atol=2e-14)
        self.assertEqual(s.at_grid(x, []), [[]] * 4)
        self.assertEqual(s.array_grid([], z).shape, (0, 6, 1))
        for func in (s.array_grid, s.at_grid):
            self.assertRaises(ValueError, func, [0], z)
            self.assertRaises(ValueError, func, x, [1])
            self.assertRaises(TypeError, func, [0.25], z)
        data[1]["boundary"] = "unmatched"
        self.assertRaises(ValueError, CombSurface, data)

    def test_factored_surface(self):
        from math import cos, pi

        import numpy as np
        from frobsurface import CombSurface

        # Known Laurent orders proportional to (2x)^3 and (2x)^-1.
        xs = [Q(str(0.5 - 0.35 * cos(k * pi / 16))) for k in range(17)]
        labels = [["A", "0"], ["B", "-1"]]
        blocks = [
            [[round((2 * x) ** 3 * 2**120), 0, 0, round(2**120 / (2 * x))]]
            + [[0] * 4 for _ in range(11)]
            for x in xs
        ]
        p = dict(
            a="1/10",
            b="9/10",
            n=12,
            xs=list(map(str, xs)),
            key="toy",
            bits=120,
            labels=labels,
            vertical_digits=21,
            error=0,
            files={},
            source="export",
            boundary="boundary",
            coeff=blocks,
        )
        s = CombSurface([p])
        obj = s.factored([3, -1])
        self.assertEqual(obj.powers, (3, -1))
        self.assertRaises(ValueError, obj.factored, [3, -1])
        self.assertRaises(ValueError, s.factored, [1])
        self.assertRaises(ValueError, s.factored, [1, 65])
        x = [Q(1, 3), Q(1, 5), Q(2, 3)]
        z = [Q(1, 3), Q(4, 5), Q(3, 8), Q(1, 2)]
        many = obj.at_grid(x, z)
        ref = np.empty((3, 4, 2), dtype=complex)
        for i, u in enumerate(x):
            for j, v in enumerate(z):
                out = obj.at((u, v))
                for k, ((m, t), val) in enumerate(
                    zip(labels, (aq((2 * u) ** 3), acb(0, aq(1 / (2 * u)))))
                ):
                    self.close(out[m][t], val)
                    self.assertEqual(many[i][j][m][t].mid(), out[m][t].mid())
                    ref[i, j, k] = complex(val)
        np.testing.assert_allclose(obj.array_grid(x, z), ref, rtol=1.0e-14)
        np.testing.assert_allclose(
            obj.array([(a, b) for a in x for b in z]), ref.reshape(-1, 2), rtol=1.0e-14
        )
        self.assertEqual(obj.array([]).shape, (0, 2))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "direct.fis2"
            obj.save(path)
            self.assertEqual(CombSurface.load(path).powers, obj.powers)
            self.assertRaises(FileExistsError, obj.save, path)
            raw = path.read_bytes()
            path.write_bytes(raw.replace(b"Comb-2", b"Comb-1"))
            self.assertRaises(ValueError, CombSurface.load, path)


    def test_surface_from_function(self):
        def fn(point):
            x, z = map(aq, point)
            u, v = (x / (1 - x)).log(), (z / (1 - z)).log()
            return {"F": {"0": acb(u * v, u + v)}}

        nodes = [Q(i, 6) for i in range(1, 6)]
        s = f.CombSurface.build(fn, nodes, [("1/6", "1/2"), ("1/2", "5/6")], n=14)
        a = Q(3, 11)
        b = Q(7, 11)
        self.close(s.at((a, b))["F"]["0"], fn((a, b))["F"]["0"], 21)
        self.assertRaises(ValueError, f.CombSurface.build, fn, nodes, [(0, 1)])
        self.assertRaises(ValueError, f.CombSurface.build, fn, nodes[::-1], [(a, b)])

        def discontinuity(point):
            return {"F": {"0": acb(int(point[1] > Q(1, 2)))}}
        self.assertRaises(ArithmeticError, f.CombSurface.build, discontinuity, nodes,
                          [(a, b)], n=12)

    def test_tensor_function(self):
        def fn(point):
            x, z = map(aq, point)
            return {"F": {"0": acb(x*x - z, x*z)}}

        patch = f.TensorPatch.build(fn, [-1, 2], [1, -1], nx=10, nz=8, digits=27)
        pts = [(Q(1, 3), Q(3, 5)), (1, 1), (-1, -1)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "patch.fip"
            patch.save(path)
            patch = f.TensorPatch.load(path)
        v = patch.array(pts)
        for i, p in enumerate(pts):
            want = fn(p)["F"]["0"]
            self.close(patch.at(p)["F"]["0"], want, 27)
            self.assertLess(abs(v[i, 0] - complex(want)), 1e-14)
        self.assertRaises(ValueError, patch.at, (4, 0))
        self.assertRaises(ValueError, f.TensorPatch.build, fn, [1, 1], [0, 1])


if __name__ == "__main__":
    unittest.main()
