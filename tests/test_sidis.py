"""Optional integration checks against the local SIDIS exports and stored charts."""

import common  # noqa: F401
import unittest
import os
import tempfile
from pathlib import Path
from flint import ctx
import frobint as f
from frobcharts import _error


@unittest.skipUnless(os.environ.get("FROBINT_CANON26"), "requires local canon26")
class SIDISTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = f.Canon26()
        cls.cl = cls.db.closure("R0431.0")
        cls.p = ("8/13", "3/8")

    def test_inventory(self):
        heavy = self.db.heavy_targets()
        self.assertEqual(len(set(heavy)), 349)
        self.assertEqual(len(self.db.heavy_targets("elliptic / eps-singular")), 280)
        self.assertEqual(len(self.cl.targets), 13)
        self.assertEqual(self.cl.boundary_report()["raw_components"], 0)
        self.assertEqual(self.cl.n, 144)

    def test_diagonal_and_axes(self):
        q = ("3/5", "3/10")
        a, _ = self.cl.integrate(q, 40)
        b, _ = self.cl.integrate(q, 40, [("3/5", "2/7")])
        with ctx.workprec(400):
            self.assertGreater(_error(a, b), 39)
            self.assertEqual(sum(map(len, a.values())), 143)
        self.assertRaises(ValueError, self.cl.axis, "t", 0)

    def test_boundary_response(self):
        from fractions import Fraction as Q

        c = self.cl
        initial = list(c.initial)
        fraction = Q(1, 10**8)
        changes = {
            k: (fraction * Q(r[0] or 0), fraction * Q(r[1] or 0)) for k, r in c.s["raw_P"].items()
        }
        p = ("8/13", "20092326051/72744693431")
        shift, _ = c.boundary_response(p, 35, changes=changes)
        values, _ = c.integrate(p, 35, own=True)
        with ctx.workprec(340):
            recovered = {g: {k: z * 10**8 for k, z in row.items()} for g, row in shift.items()}
            self.assertGreater(_error(recovered, values), 35)
        self.assertEqual(c.initial, initial)
        self.assertRaises(KeyError, c.boundary_response, p, changes={"no": (1, 0)})
        self.assertRaises(ValueError, c.boundary_response, p, changes=changes, seed=3)
        self.assertRaises(ValueError, c.boundary_response, p)

    def test_expansion(self):
        old = ctx.prec
        with tempfile.TemporaryDirectory() as d:
            e = self.cl.expand(("8/13", "17/40"), 35)
            p = Path(d) / "test.fi"
            e.save(p)
            other = f.Expansion.load(p, expected=self.cl)
            v, _ = self.cl.integrate(self.p, 35, own=True)
            with ctx.workprec(400):
                self.assertGreater(_error(other.at(self.p), v), 35)
            self.assertRaises(ValueError, other.at, ("7/13", "3/8"))
            self.assertRaises(ValueError, other.at, ("8/13", "1/2"))
            self.assertRaises(FileExistsError, e.save, p)
            self.assertRaises(
                ValueError, f.Expansion.load, p, expected=self.db.closure("R0431.0", patch=False)
            )
            buf = bytearray(p.read_bytes())
            buf[24] ^= 1
            q = Path(d) / "corrupt.fi"
            q.write_bytes(buf)
            self.assertRaises(ValueError, f.Expansion.load, q)
        self.assertEqual(ctx.prec, old)

    def test_projected_and_packed(self):
        old = ctx.prec
        with tempfile.TemporaryDirectory() as d:
            v = f.MasterSet(self.db, "SR2_8o13", keys=["R0431.0", "R0650.0"])
            p = Path(d) / "two.fis"
            v.save_segment(p, self.p)
            g = f.MasterSet.load(p, expected=self.db)
            self.assertEqual(len(g.owners), 19)
            for z in ("3/8", "39/100", "2/7"):
                point = ("8/13", z)
                with ctx.workprec(400):
                    self.assertGreater(_error(v.at(point), g.at(point)), 38)
            self.assertRaises(ValueError, g.at, ("8/13", "5/13"))
            self.assertRaises(ValueError, g.at, ("7/13", "3/8"))
            self.assertRaises(ValueError, g.at, ("8/13", "1/2"))
            buf = bytearray(p.read_bytes())
            buf[31] ^= 4
            q = Path(d) / "corrupt.fis"
            q.write_bytes(buf)
            self.assertRaises(ValueError, f.MasterSet.load, q)
            self.assertRaises(ValueError, self.db.closure, "R0431.0", [])
        self.assertEqual(ctx.prec, old)

    def test_reduced_targets(self):
        v = f.MasterSet(self.db, "SR2_8o13", keys="R0431.0", targets="R0431.0")
        w = v.at(self.p)
        self.assertEqual(list(w), ["R0431.0"])
        m, _ = self.cl.integrate(self.p, 35, own=True)
        with ctx.workprec(400):
            self.assertGreater(_error(w, {"R0431.0": m["R0431.0"]}), 30)
        self.assertRaises(
            ValueError, f.MasterSet, self.db, "SR2_8o13", keys="R0431.0", targets=["R0650.0"]
        )


if __name__ == "__main__":
    unittest.main()
