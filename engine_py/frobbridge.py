# SPDX-License-Identifier: GPL-3.0-or-later
"""Opt-in operations for the persistent Mathematica process.

All identifiers are local to one process. No expression from a file or a
request is evaluated as Python. Only numerical result strings go to the
Mathematica number parser.
"""

from __future__ import annotations

import json
from pathlib import Path
from uuid import uuid4

from flint import ctx

if __package__:
    from .frobwords import WordExpansion, compile_words
    from .frobspectral import SpectralLine
    from .frobsurface import CombSurface
    from .frobpatch import TensorPatch
else:
    from frobwords import WordExpansion, compile_words
    from frobspectral import SpectralLine
    from frobsurface import CombSurface
    from frobpatch import TensorPatch

_handles = {}


def _register(obj):
    key = uuid4().hex
    if isinstance(obj, WordExpansion):
        labels = list(obj.indices)
        dimensions = 1
    else:
        labels = list(obj.labels)
        dimensions = 2
    # The 57-line vertical tolerance alone does not measure x interpolation.
    digits = 16 if isinstance(obj, CombSurface) else obj.digits
    result = dict(Handle=key, Columns=labels, Dimensions=dimensions, Digits=digits)
    if dimensions == 1 and "word_columns" in obj.data:
        cols = obj.data["word_columns"]
        if not cols or any(type(i) is not int or not 1 <= i <= len(labels) for i in cols):
            raise ValueError("invalid word map")
        result["WordColumns"] = cols
    _handles[key] = obj
    return result


def _values(obj, msg):
    dimensions = 1 if isinstance(obj, WordExpansion) else 2
    labels = obj.indices if dimensions == 1 else obj.labels
    columns = msg.get("columns")
    if columns is None:
        columns = list(range(1, len(labels) + 1))
    if not columns or any(type(i) is not int or not 1 <= i <= len(labels) for i in columns):
        raise ValueError("invalid column selection")
    d = msg["digits"]
    if type(d) is not int or not 1 <= d <= getattr(obj, "digits", 16):
        raise ValueError("output precision exceeds compiled setting")
    out = []
    with ctx.workdps(d + 16):
        for p in msg["points"]:
            if dimensions == 1:
                if not isinstance(p, str):
                    raise ValueError("expected a list of exact coordinates")
                row = obj.at(p)
                values = [row[i - 1] for i in columns]
            else:
                if not isinstance(p, list) or len(p) != 2:
                    raise ValueError("expected coordinate pairs")
                row = obj.at(p)
                values = [row[g][k] for g, k in (labels[i - 1] for i in columns)]
            if not all(v.is_finite() for v in values):
                raise ArithmeticError("nonfinite compiled result")
            for v in values:
                out.append(v.real.mid().str(d + 5, radius=False))
                out.append(v.imag.mid().str(d + 5, radius=False))
    return " ".join(out)


def _process(msg, parse_request):
    action = msg["action"]
    if action == "compile":
        data = parse_request(msg["request"])
        if data["init_logs"] or data["series"] is not None:
            raise ValueError("compile regular words with ordinary initial data")
        ids = msg["indices"]
        column = {i: j for j, i in enumerate(dict.fromkeys(ids), 1)}
        expansion = compile_words(
            data["radicands"],
            data["letters"],
            data["rows"],
            data["path"],
            digits=data["digits"],
            hol=data["hol"],
            init=data["init"],
            bow=data["bow"],
            guard=max(26, int(data["guard_bits"] * 0.30103) + 1),
            selected=list(column),
        )
        expansion.data["word_columns"] = [column[i] for i in ids]
        return _register(expansion)
    if action == "open":
        path = Path(msg["file"])
        with path.open("rb") as f:
            kind = f.readline(64)
        cls = {
            WordExpansion.magic: WordExpansion,
            b"FrobInt-Chebyshev-1\n": SpectralLine,
            b"FrobInt-Comb-1\n": CombSurface,
            b"FrobInt-Comb-2\n": CombSurface,
            b"FrobInt-rectangle-1\n": TensorPatch,
        }.get(kind)
        if cls is None:
            raise ValueError("expected compiled words or a .fic, .fip or .fis2 file")
        if msg.get("source"):
            if cls is not SpectralLine:
                raise ValueError("only a spectral line accepts a source file")
            return _register(cls.load(path, expected=msg["source"]))
        return _register(cls.load(path))
    key = msg["id"]
    if key not in _handles:
        raise ValueError("closed or expired FrobInt handle")
    obj = _handles[key]
    if action == "save":
        obj.save(msg["file"])
        return True
    if action == "close":
        del _handles[key]
        return True
    raise ValueError("unsupported operation")


def dispatch(text, parse_request):
    # Avoid per-number JSON serialisation in the repeated evaluation path.
    if text.startswith("BATCH "):
        _, key, d, which, *xs = text.split()
        if key not in _handles:
            raise ValueError("closed or expired FrobInt handle")
        obj = _handles[key]
        if isinstance(obj, WordExpansion):
            points = xs
        else:
            if len(xs) % 2:
                raise ValueError("expected coordinate pairs")
            points = [xs[i : i + 2] for i in range(0, len(xs), 2)]
        cols = None if which == "*" else [int(c) for c in which.split(",")]
        return _values(obj, dict(columns=cols, digits=int(d), points=points))
    return json.dumps(
        _process(json.loads(text), parse_request), allow_nan=False, separators=(",", ":")
    )
