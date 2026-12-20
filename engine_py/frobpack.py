# SPDX-License-Identifier: GPL-3.0-or-later
"""A portable projection of an existing FS1 segment. No pickle on reload."""

from __future__ import annotations

import gzip
import json
import hashlib
from pathlib import Path
from fractions import Fraction as Q
from collections import OrderedDict
from flint import ctx

if __package__:
    from .frobstore import FS1Store, MasterSet, _Tile, _compile, _legacy
    from .frobcharts import _error
else:
    from frobstore import FS1Store, MasterSet, _Tile, _compile, _legacy
    from frobcharts import _error

_MAGIC = b"FrobInt-Projected-FS1-1\n"


def _poly(p):
    return [[int(a), int(b), str(c)] for (a, b), c in p.to_dict().items()]


def _hash(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def _project(src, st):
    doc = {k: src[k] for k in ("a", "b", "E_before", "rads_roots")}
    doc["charts"] = []
    for tile in src["charts"]:
        out = {k: v for k, v in tile.items() if k not in ("mat", "Y", "seconds")}
        out["projected_h"] = {str(a): tile["Y"][a] for a in sorted(st.need_h)}
        out["projected_mat"] = {}
        for s, i, j in sorted(st.need_mat):
            matrix = tile["mat"][src["aux"][s][0]]
            value = matrix[i][j] if tile["kind"] == "reg" else matrix.get(f"{i},{j}", [])
            out["projected_mat"][f"{s},{i},{j}"] = value
        doc["charts"].append(out)
    return doc


def _pack(st, which):
    p, q, file = st.pieces[which]
    src = _legacy(st.path / file)
    if [tuple(map(Q, src[x])) for x in ("a", "b")] != [p, q]:
        raise ValueError("inconsistent piece")
    return dict(
        key=st.key,
        targets=st.targets,
        bits=st.bits,
        file=file,
        hashes={v: _hash(st.path / v) for v in (file, "decode.pkl.xz")},
        terms=[[m, k, p, row] for (m, k), (p, row) in st.decode_terms.items()],
        funcs=st.decode_funcs,
        direct=st.direct,
        gauges=st.gauges,
        base=[[a, [[f, str(e)] for f, e in row]] for a, row in st.base_ids.items()],
        rf=[[_poly(n), _poly(d)] for n, d in st.rationals],
        factors={f: _poly(p) for f, p in st.factors.items()},
        matrix=st.matrix,
        rad=st.rad,
        piece=_project(src, st),
    )


def _intkeys(d):
    return {int(i): s for i, s in d.items()}


def _unpack(data):
    st = FS1Store.__new__(FS1Store)
    st.path = None
    st.cache_size = 1
    st.key = data["key"]
    st.targets = data["targets"]
    st.bits = data["bits"]
    if not 64 <= st.bits <= 8192:
        raise ValueError("invalid precision")
    st.decode_terms = {(m, k): (p, row) for m, k, p, row in data["terms"]}
    st.decode_funcs = _intkeys(data["funcs"])
    st.direct = _intkeys(data["direct"])
    st.gauges = _intkeys(data["gauges"])
    st.base_ids = {a: tuple((f, Q(e)) for f, e in row) for a, row in data["base"]}
    st.powers = {fe for row in st.base_ids.values() for fe in row}
    st.matrix = {int(i): [(tuple(idx), j) for idx, j in row] for i, row in data["matrix"].items()}
    st.need_mat = {idx for row in st.matrix.values() for idx, i in row}
    st.need_h = set(st.base_ids) | {i for row in st.matrix.values() for _, i in row}
    st.rad = _intkeys(data["rad"])
    st.rationals = [(_compile(n), _compile(d)) for n, d in data["rf"]]
    st.factors = {int(f): _compile(p) for f, p in data["factors"].items()}
    pc = data["piece"]
    file = data["file"]
    p, q = [tuple(map(Q, pc[x])) for x in ("a", "b")]
    st.pieces = [(p, q, file)]
    st.cache = OrderedDict()
    with ctx.workprec(st.bits):
        for tile in pc["charts"]:
            if tile["kind"] == "sing":
                tile["reps"] = _intkeys(tile["reps"])
        st.cache[file] = [_Tile(tile, pc, st) for tile in pc["charts"]]
    return st


def pack(stores, path, point):
    """Project the piece covering point in each store. Check at three
    interior locations before writing. Requires trusted FS1 files."""
    if len(point) != 2:
        raise ValueError("point must contain x' and z'")
    if __package__:
        from .frobline import _r
    else:
        from frobline import _r
    point = tuple(map(_r, point))
    doc = dict(unit=stores.unit, point=list(map(str, point)), data=[])
    for st in stores.stores:
        with ctx.workprec(st.bits):
            _, _, file = st._tile(point)
            which = next(i for i, (_, _, v) in enumerate(st.pieces) if v == file)
            blob = _pack(st, which)
            trial = _unpack(json.loads(json.dumps(blob, allow_nan=False)))
            a, b, _ = st.pieces[which]
            for p in (
                tuple(x + t * (y - x) for x, y in zip(a, b)) for t in (Q(1, 6), Q(1, 2), Q(5, 6))
            ):
                score = _error(st.at(p), trial.at(p))
                if score < 28:
                    raise ArithmeticError(f"packing discrepancy for {st.key} at {p}")
            doc["data"].append(blob)
    raw = json.dumps(doc, allow_nan=False, separators=(",", ":")).encode()
    encoded = _MAGIC + hashlib.sha256(raw).digest() + gzip.compress(raw, 1, mtime=0)
    with Path(path).open("xb") as f:
        f.write(encoded)


def open_pack(path, *, expected=None):
    """Load a packed line. Optionally compare its source files with a catalogue."""
    raw = Path(path).read_bytes()
    if not raw.startswith(_MAGIC):
        raise ValueError("not a projected FS1 store")
    start = len(_MAGIC)
    body = gzip.decompress(raw[start + 32 :])
    if raw[start : start + 32] != hashlib.sha256(body).digest():
        raise ValueError("corrupt projected store")
    doc = json.loads(body)
    group = MasterSet.__new__(MasterSet)
    group.unit = doc["unit"]
    group.owners = {}
    group.stores = []
    for blob in doc["data"]:
        st = _unpack(blob)
        if expected is not None:
            for name in (group.unit, st.key, *blob["hashes"]):
                if not name or Path(name).name != name or name == "..":
                    raise ValueError("invalid identifier")
            root = expected.root / "FS1/work/stores" / st.key / group.unit
            if not set(st.targets) <= set(expected.targets(st.key)) or any(
                _hash(root / n) != digest for n, digest in blob["hashes"].items()
            ):
                raise ValueError(f"changed FS1 input for {st.key}")
            if any(
                (g, k) not in st.decode_terms
                for g in st.targets
                for k in range(expected.lowest[g], expected.need[g] + 1)
            ):
                raise ValueError("missing required orders in packed segment")
        for m in st.targets:
            if m in group.owners:
                raise ValueError("duplicate master")
            group.owners[m] = st.key
        group.stores.append(st)
    if not group.stores:
        raise ValueError("empty pack")
    return group
