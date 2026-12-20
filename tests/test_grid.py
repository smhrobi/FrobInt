"""Dense continuation, cancellation, reference comparisons and grid integrity."""

import os
import tempfile
import unittest
from copy import deepcopy
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from unittest.mock import patch

import common  # noqa: F401
import frobint as f
from flint import acb, arb, ctx
from frobgrid import (
    FitError,
    _mesh,
    _seed_hash,
    _write,
    build_vertical,
    compare_verticals,
)
from frobline import as_acb
from frobsample import checked_vertical
from frobsidis import load
from frobspectral import aq


class Toy:
    base = (Q(1, 2), Q(2, 7))
    n = 2
    key = "toy"
    decode_terms = {("T", 0): (0, [(1, 0, 0)])}
    targets = {"T"}
    initial = [1, 3]
    boundary_sha256 = "boundary"
    sha256 = "export"

    def axis(self, ax, fixed, selected):
        # y_1'=y_0 along X and zero along B
        return f.RationalLine.from_matrix(
            [[], [(0, [1], [1])] if ax == "x" else []], selected=selected
        )

    def decode(self, state, p, own=False):
        return {"T": {"0": state[1]}}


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
        obj = Toy()
        r = checked_vertical(obj, ["2/7", "1/10000", "99/100"], digits=32)
        self.assertGreaterEqual(min(r.agreement.values()), 32)
        self.assertEqual(len(r.passes), 2)
        for v in r.values.values():
            self.close(v["T"]["0"], 3)
        with patch.object(obj, "decode", side_effect=[{"T": {"0": acb(i)}} for i in (0, 1, 1)]):
            r = checked_vertical(obj, ["1/5"], digits=32)
            self.assertEqual(len(r.passes), 3)
            self.assertFalse(r.passes[-1]["sparse"])
        with patch.object(obj, "decode", side_effect=[{"T": {"0": acb(i)}} for i in range(4)]):
            self.assertRaises(ArithmeticError, checked_vertical, obj, ["1/5"])

    def test_grid_checkpoints(self):
        obj = Toy()
        xs = [Q(i, 60) for i in range(1, 58)]
        spine = f.build_spine(obj, xs)
        first = f.build_grid_line(obj, xs, spine, 0, verify=True)
        self.assertLess(first["verification"]["error"], 1e-21)
        self.assertEqual(first["samples"], 461)
        self.assertEqual(compare_verticals(first, first), 0)
        lines = [
            dict(first, i=i, x=str(x), seed=_seed_hash(spine["states"][str(x)]))
            for i, x in enumerate(xs)
        ]
        # Populate exact constant series for all remaining verticals.
        for i in range(1, 57):
            lines[i]["panels"] = [
                dict(p, coeff=[[int((2 + 2 * xs[i]) * (1 << 120)), 0], *p["coeff"][1:]])
                for p in first["panels"]
            ]
        surface = f.assemble_grid(obj, xs, spine, lines)
        self.close(surface.at((xs[-1], "1/3"))["T"]["0"], aq(2 + 2 * xs[-1]))
        self.assertRaises(ValueError, f.assemble_grid, obj, xs, spine, lines[:-1])
        for key, bad in [
            ("seed", "bad"),
            ("boundary", "bad"),
            ("source", "bad"),
            ("vertical_digits", 25),
            ("i", 7),
        ]:
            copy = [dict(lines[0], **{key: bad}), *lines[1:]]
            self.assertRaises(ValueError, f.assemble_grid, obj, xs, spine, copy)
        bad = deepcopy(first)
        bad["panels"][0]["error"] = 1.0e-20
        self.assertRaises(ValueError, f.assemble_grid, obj, xs, spine, [bad, *lines[1:]])
        self.assertRaises(ValueError, f.build_grid_line, obj, xs, dict(spine, worst=12), 0)
        self.assertRaises(ValueError, f.build_grid_line, obj, xs, spine, -1)
        with patch("frobgrid.build_vertical", side_effect=FitError(1, 2, 3.0e-19)) as mock:
            with self.assertRaisesRegex(ArithmeticError, "Residual repeated"):
                f.build_grid_line(obj, xs, spine, 2)
            self.assertEqual(mock.call_count, 2)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "run" / "spine.json"
            _write(p, spine)
            self.assertRaises(FileExistsError, _write, p, dict(spine, states={}))
            self.assertEqual(load(p), spine)
            self.assertEqual(list(p.parent.iterdir()), [p])

    def test_mesh_queries(self):
        # A nonconstant tensor and repeated coordinates exercise both
        # contraction orders, both edge tiles and the panel seam.
        from math import cos, pi

        import numpy as np
        from frobsurface import CombSurface

        xs = [Q(str(0.5 - 0.35 * cos(k * pi / 56))) for k in range(57)]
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
                coeff=[[[i << 110, j << 110] for j in range(12)] for i in range(57)],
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
        xs = [Q(str(0.5 - 0.35 * cos(k * pi / 56))) for k in range(57)]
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
        c = Toy()
        c.decode_terms = {("A", 0): (3, []), ("B", -1): (-1, [])}
        s = CombSurface([p])
        obj = s.factored(c)
        self.assertEqual(obj.powers, (3, -1))
        self.assertRaises(ValueError, obj.factored, c)
        self.assertRaises(ValueError, s.factored, type("Wrong", (Toy,), dict(sha256="other"))())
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

    @unittest.skipUnless(os.environ.get("FROBINT_TEST_STORES"), "requires local surfaces")
    def test_cancelled_order(self):
        from frobsurface import CombSurface

        path = Path(os.environ["FROBINT_TEST_STORES"]) / "R0650.0-factored.fis2"
        if not path.exists():
            self.skipTest("requires factored R0650.0")
        s = CombSurface.load(path)
        # Rapid variation near a zero of a subleading Laurent coefficient.
        x, z = "0.76", "0.914"
        pos = s.labels.index(("R0650.0", "-1"))
        v = complex(s.at((x, z))["R0650.0"]["-1"])
        for val in (s.array_grid([x], [z])[0, 0, pos], s.array([(x, z)])[0, pos]):
            self.assertLess(abs(val - v) / max(1, abs(v)), 2.0e-13)

    def test_moved_check(self):
        pts, work, moved = _mesh([("1/10", "1/2", 16)], [complex(0.5)])
        self.assertEqual(moved, ["1/2"])
        self.assertEqual(len(pts), 23)
        self.assertNotIn(Q(1, 2), pts)
        self.assertFalse(set(work[0][-2]).intersection(work[0][-1]))
        result = build_vertical(Toy(), Q(1, 2), [1, 3], fit_digits=18)
        self.assertEqual(result["bits"], 120)
        self.assertEqual(result["vertical_digits"], 18)

    @unittest.skipUnless(os.environ.get("FROBINT_CANON26"), "requires local canon26")
    def test_direct_and_sampled(self):
        c = f.Canon26().closure("R0431.0")
        r = c.sample_vertical(["3/8"], digits=35)
        self.assertEqual(set(r.values[Q(3, 8)]), set(c.targets))
        v, _ = c.integrate(("8/13", "3/8"), digits=35, own=True)
        for g, row in v.items():
            for k, w in row.items():
                self.close(r.values[Q(3, 8)][g][k], w)
        self.assertRaises(ValueError, c.sample_vertical, [0])


if __name__ == "__main__":
    unittest.main()
