# SPDX-License-Identifier: GPL-3.0-or-later
"""Adapter for the canon26 exports. Does not read the recorded solution
values at the query points. Local input files are read-only.
"""

from __future__ import annotations
from collections import defaultdict
from functools import cached_property
from pathlib import Path
from fractions import Fraction as Q
import hashlib
import json
import math
import os
import time
from flint import acb, arb, ctx, fmpq

if __package__:
    from .frobline import Line, as_acb, _r
else:
    from frobline import Line, as_acb, _r


def load(path):
    with open(path, "rb") as f:
        return json.load(f)


def aq(value):
    v = Q(value)
    return arb(fmpq(v.numerator, v.denominator))


def _read_export(path):
    """Keep the big coefficient table as slices, without creating a Python
    list, string and three integers for each of millions of monomials."""
    data = Path(path).read_bytes()
    signature = hashlib.sha256(data).hexdigest()
    marker = b'"rational_functions":['
    i = data.find(marker)
    j = data.find(b'],"lower_envelope"', i)
    if i < 0 or j < 0:
        doc = json.loads(data)
        return doc, doc["system"]["rational_functions"], signature
    i += len(marker)
    doc = json.loads(data[:i] + data[j:])
    arrays = []
    raw = memoryview(data)
    while i < j:
        # A zero numerator in the next rational function may be an empty list.
        k = data.find(b"]]],[", i, j)
        k = j if k < 0 else k + 3
        arrays.append(raw[i:k])
        i = k + 1
    return doc, arrays, signature


def _patch(s, corner, gpl):
    """Match the FS1 per-component boundary selection at (8/13, 2/7)."""
    original = s["raw_P"]
    sources = {}
    for key, v in original.items():
        m, o = key.rsplit(",", 1)
        if (
            str(v[0]).strip() in ("0", "0.0")
            and str(v[1]).strip() in ("0", "0.0", "")
            and not Q(v[2] or "0")
        ):
            sources[key] = "zero"
        elif (m, o) in corner:
            d, name, parts = corner[m, o]
            re, im = parts
            err = 10 ** (-d) * max(abs(float(re)), abs(float(im or 0)), 1e-300)
            original[key] = [re, im or "0", "%.3e" % err, *v[3:]]
            sources[key] = name
        elif (m, o) in gpl:
            re, im, err, team = gpl[m, o]
            diff = abs(complex(float(re), float(im)) - complex(float(v[0]), float(v[1] or 0)))
            if diff <= 5 * (err + float(v[2] or 0)) + 1.0e-25 * abs(float(v[0])):
                original[key] = [re, im, "%.3e" % max(err, 1.0e-300), *v[3:]]
                sources[key] = team
            else:
                sources[key] = "raw_P"
        else:
            sources[key] = "raw_P"
    return sources


class Canon26:
    """Load shared metadata once, then construct one or more closures."""

    def __init__(self, root=None, *, corner_cutoff=None):
        self.root = Path(root or os.environ["FROBINT_CANON26"])
        self.corner_cutoff = corner_cutoff
        self.paths = {}
        with (self.root / "FI1/classes.tsv").open() as f:
            next(f)
            for line in f:
                k, path, *_ = line.rstrip().split("\t")
                self.paths[k] = path
        self.own = load(self.root / "F1/work/assign.json")["own"]
        self.need = {}
        self.classes = {}
        self.lowest = {}
        with (self.root / "finite_needs.tsv").open() as f:
            next(f)
            for line in f:
                fields = line.rstrip().split("\t")
                self.need[fields[0]] = int(fields[4])
                self.classes[fields[0]] = fields[5]
                self.lowest[fields[0]] = int(fields[2])
        self.block = {}
        for rec in load(self.root / "all_blocks.json"):
            for m in rec["members"]:
                self.block[m] = rec["members"]

    @cached_property
    def heavy(self):
        return load(self.root / "FS1/work/jobs_roll_meta.json")["heavy"]

    def targets(self, key):
        return [m for m in self.own["work/" + self.paths[key]] if m in self.need]

    def heavy_targets(self, kind=None):
        """Return the heavy assigned masters, optionally filtered by finite_needs.cls."""
        return [
            m
            for k in self.heavy
            for m in self.targets(k)
            if kind is None or self.classes[m] == kind
        ]

    @cached_property
    def corner(self):
        best = {}
        for path in sorted((self.root / "FI/sys").glob("canon_*_cornerP.json")):
            if self.corner_cutoff is not None and path.stat().st_mtime > self.corner_cutoff:
                continue
            d = load(path)
            if d.get("point") != ["8/13", "2/7"]:
                continue
            dg = float(d.get("digits_certified", 0))
            for m, row in d["values"].items():
                for o, v in row.items():
                    if (m, o) not in best or dg > best[m, o][0]:
                        best[m, o] = dg, path.name, v
        return best

    @cached_property
    def gpl(self):
        best = {}
        for team in ("C2", "C4", "C6"):
            p = self.root / team / "VALUES/P.jsonl"
            if not p.exists():
                continue
            with p.open() as f:
                for line in f:
                    doc = json.loads(line)
                    e = doc["eps"]
                    for i, re in enumerate(e["re"]):
                        k = doc["id"], str(e["lo"] + i)
                        im = (e.get("im") or ["0"] * len(e["re"]))[i]
                        err = float((e.get("err") or ["0"] * len(e["re"]))[i])
                        if k not in best or err < best[k][2]:
                            best[k] = re, im, err, team
        return best

    def closure(self, key, targets=None, patch=True):
        return Closure(self, key, targets, patch)


class Closure:
    def __init__(self, catalog, key, targets=None, patch=True):
        self.key = key
        self.path = catalog.root / "F1/work" / catalog.paths[key]
        doc, functions, self.sha256 = _read_export(self.path)
        self.s = s = doc["system"]
        if s["closure"] != key or s["base"] != ["8/13", "2/7"]:
            raise ValueError("unexpected export base or key")
        self.base = tuple(map(Q, s["base"]))
        self.own = catalog.targets(key)
        if isinstance(targets, str) and targets != "all":
            targets = [targets]
        self.targets = (
            self.own
            if targets is None
            else list(s["target_M"])
            if targets == "all"
            else list(targets)
        )
        if not self.targets:
            raise ValueError("no requested masters")
        full = [tuple(t) for t in s["states"]]
        index = {v: i for i, v in enumerate(full)}
        self.full = index
        if len(index) != len(full):
            raise ValueError("repeated state")
        self.sources = (
            _patch(s, catalog.corner, catalog.gpl) if patch else {k: "raw_P" for k in s["raw_P"]}
        )
        self.boundary_sha256 = hashlib.sha256(
            json.dumps(s["raw_P"], sort_keys=True).encode()
        ).hexdigest()
        parents = defaultdict(set)
        for i, axis, j, k, *rest in s["matrices"]:
            if axis not in ("x", "z") or len(rest) > 1 or not 0 <= k < len(functions):
                raise ValueError("matrix and coefficient table do not agree")
            parents[i].add(j)
        for i, (m, o) in enumerate(full):
            for m2 in catalog.block[m]:
                if (m2, o) in index:
                    parents[i].add(index[m2, o])
        todo = []
        for m in self.targets:
            top = catalog.need.get(m, doc.get("tops", {}).get(m))
            if top is None:
                raise ValueError(f"{m} has no requested order")
            for h, w, _ in s["target_M"][m]["terms"]:
                for o in range(s["lower_envelope"][h], int(top) - w + 1):
                    if (h, o) in index:
                        todo.append(index[h, o])
        keep = set()
        while todo:
            v = todo.pop()
            if v not in keep:
                keep.add(v)
                todo.extend(parents[v] - keep)
        self.keep = sorted(keep)
        self.n = len(keep)
        remap = {k: i for i, k in enumerate(self.keep)}
        self.states = [full[i] for i in self.keep]
        self.index = {t: i for i, t in enumerate(self.states)}
        self.edges = {"x": [], "z": []}
        for i, ax, j, k, *weight in s["matrices"]:
            if i in keep:
                self.edges[ax].append((remap[i], remap[j], k, int(weight[0]) if weight else 1))
        self.functions = functions
        self.decode_terms = {}
        self.decode_funcs = {}
        names = {h for h, o in self.states}
        for m, meta in s["target_M"].items():
            if any(h not in names for h, w, f in meta["terms"]):
                continue
            for k in meta["orders"]:
                row = [
                    (self.index.get((h, o)), k - w - o, f)
                    for h, w, f in meta["terms"]
                    for o in range(s["lower_envelope"][h], k - w + 1)
                    if (h, o) in index
                ]
                if any(i is None for i, j, f in row):
                    continue
                self.decode_terms[m, k] = (int(meta["power_2x"]), row)
                for i, j, f in row:
                    if f not in self.decode_funcs:
                        v = functions[f]
                        self.decode_funcs[f] = (
                            json.loads(bytes(v)) if isinstance(v, memoryview) else v
                        )
        if set(self.targets) - {m for m, k in self.decode_terms}:
            raise ValueError("missing requested master")
        if targets is None and any(
            (m, k) not in self.decode_terms
            for m in self.targets
            for k in range(catalog.lowest[m], catalog.need[m] + 1)
        ):
            raise ValueError("incomplete assigned Laurent orders")
        self.initial = self.start()

    def boundary_report(self):
        """Inventory input estimates. These do not bound propagated errors."""
        used = {key for i in self.keep for a, key in self.s["initial_transformation"][i] if Q(a)}
        raw = sorted(k for k in used if self.sources[k] == "raw_P")
        return dict(
            components=len(used),
            raw_components=len(raw),
            raw_keys=raw,
            largest_raw_abs_error=max(
                (float(self.s["raw_P"][k][2] or 0) for k in raw), default=0.0
            ),
            sha256=self.boundary_sha256,
        )

    def start(self, raw=None):
        if raw is None:
            raw = self.s["raw_P"]
        p = {k: tuple(Q(x or "0") for x in r[:2]) for k, r in raw.items()}
        return [
            tuple(
                sum((Q(a) * p[k][j] for a, k in self.s["initial_transformation"][i]), Q(0))
                for j in (0, 1)
            )
            for i in self.keep
        ]

    def _line(self, parts, **kwargs):
        ids = {}
        edges = []
        for ax, scale in parts:
            if not scale:
                continue
            for i, j, k, w in self.edges[ax]:
                f = ids.setdefault(k, len(ids))
                edges.append((i, j, f, w * scale))
        return Line(self.n, [self.functions[f] for f in ids], edges, **kwargs)

    def axis(self, ax, fixed, selected=()):
        """fixed is z' on x legs and x' on z legs. Coordinates integrated
        by the native line are X=2 x' or B=1-z', respectively."""
        if ax not in ("x", "z"):
            raise ValueError("unknown axis")
        return self._line(
            [(ax, 1)],
            axis=ax,
            selected=selected,
            fixed=1 - _r(fixed) if ax == "x" else 2 * _r(fixed),
            factor=Q(1, 2) if ax == "x" else -1,
        )

    def segment(self, p, q, selected=()):
        x, z = map(_r, p)
        u, v = map(_r, q)
        if (x, z) == (u, v):
            raise ValueError("empty segment")
        if z == v:
            return self.axis("x", z, selected), 2 * x, 2 * u, 1
        if x == u:
            return self.axis("z", x, selected), 1 - z, 1 - v, -1
        dx, dz = u - x, v - z
        den = math.lcm(dx.denominator, dz.denominator)
        return (
            self._line(
                [("x", int(dx * den)), ("z", int(dz * den))],
                axis="t",
                selected=selected,
                affine=(2 * x, 2 * dx, 1 - z, -dz),
                factor=Q(1, den),
            ),
            Q(0),
            Q(1),
            1 if dx > 0 else -1,
        )

    def decode(self, state, p, own=False):
        X, B = 2 * _r(p[0]), 1 - _r(p[1])
        if X <= 0:
            raise ValueError("the SIDIS decoder needs positive x'")
        log = (aq(X * Q(13, 16))).log() * 3
        local = {}

        def evaluate(fid):
            if fid not in local:
                n, d = self.decode_funcs[fid]

                def val(poly):
                    return sum((Q(w) * X**a * B**b for a, b, w in poly), Q(0))

                local[fid] = aq(val(n) / val(d))
            return local[fid]

        x = aq(X)
        out = {}
        if isinstance(state, dict):
            y = state
        else:
            y = [as_acb(w) if not isinstance(w, acb) else w for w in state]
        weights = {}
        scale = {}
        for (m, k), (power, terms) in self.decode_terms.items():
            if own and m not in self.targets:
                continue
            if power not in scale:
                scale[power] = x**power
            u = acb(0)
            for i, j, f in terms:
                if (f, j) not in weights:
                    weights[f, j] = evaluate(f) * log**j / math.factorial(j)
                u += y[i] * weights[f, j]
            out.setdefault(m, {})[str(k)] = u * scale[power]
        return out

    def sample_vertical(self, zs, *, digits=40, own=True, sparse=True, guard=26):
        """Check all requested z' at the starting x', returning the higher precision pass."""
        if __package__:
            from .frobsample import checked_vertical
        else:
            from frobsample import checked_vertical
        return checked_vertical(self, zs, digits=digits, own=own, sparse=sparse, guard=guard)

    def expand(self, point, digits=35, waypoints=(), guard=26, own=True):
        """Compile the last pole-free real segment of this path for repeated queries."""
        if __package__:
            from .frobcharts import Expansion
        else:
            from frobcharts import Expansion
        return Expansion.build(self, point, digits, waypoints, guard, own)

    def _walk(self, endpoints, digits, checked, guard, initial=None):
        start = self.base
        y = self.initial if initial is None else initial
        report = []
        for endpoint in endpoints:
            end = tuple(map(_r, endpoint))
            if start == end:
                continue
            t0 = time.perf_counter()
            obj, a, b, side = self.segment(start, end)
            with obj as line:
                if checked:
                    result, err = line.checked(y, a, b, digits, side, guard=guard)
                else:
                    result = line.transport(y, a, b, digits, side, guard=guard)
                    err = None
                y = result.values
                report.append(
                    dict(
                        line.stats,
                        steps=result.steps,
                        bits=result.bits,
                        tail_log2=result.worst_tail_bits,
                        agreement=err,
                        total=time.perf_counter() - t0,
                    )
                )
            start = end
        return start, y, report

    def boundary_response(
        self,
        point,
        digits=35,
        waypoints=(),
        *,
        seed=None,
        changes=None,
        checked=True,
        own=True,
        guard=26,
    ):
        """Transport a change at P through the linear system without changing the nominal state.
        Provide either changes={raw_key: (real, imag)} or a seed for the FS1 random-sign
        diagnostic on unpatched errors. The result is a shift, not an error bound.
        """
        import random

        if (seed is None) == (changes is None):
            raise ValueError("specify either a seed or explicit changes")
        raw = self.s["raw_P"]
        if seed is not None:
            rng = random.Random(int(seed))
            changes = {
                key: (repr(float(v[2] or 0) * rng.choice((-1, 1))), "0")
                for key, v in raw.items()
                if self.sources[key] == "raw_P"
            }
        if set(changes) - set(raw):
            raise KeyError("unknown boundary component")
        if any(not isinstance(v, (list, tuple)) or len(v) != 2 for v in changes.values()):
            raise ValueError("use (real, imaginary) pairs of exact numbers")
        delta = {key: tuple(map(_r, changes.get(key, (0, 0)))) for key in raw}
        start, y, report = self._walk(
            [*waypoints, point], digits, checked, guard, initial=self.start(delta)
        )
        with ctx.workprec(int((digits + guard + 30) * math.log2(10))):
            return self.decode(y, start, own), report

    def integrate(self, point, digits=35, waypoints=(), checked=True, own=False, guard=26):
        """Straight path unless explicit waypoints are supplied. Standard +i
        physical-coordinate detours. Ordinary endpoints only."""
        start, y, report = self._walk([*waypoints, point], digits, checked, guard)
        with ctx.workprec(int((digits + guard + 30) * math.log2(10))):
            return self.decode(y, start, own), report
