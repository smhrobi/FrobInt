# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared precision, Taylor chart and checked storage utilities."""

import hashlib
import json
import math
from pathlib import Path
import zlib

from flint import arb, ctx, fmpq

if __package__:
    from .frobline import _r
else:
    from frobline import _r


def aq(value):
    """Convert exact coordinates without a double-precision intermediate."""
    v = _r(value)
    return arb(fmpq(v.numerator, v.denominator))


def _pack(run, a, b):
    chunks = []
    for c, h, values in run.charts:
        if c[1] or h[1]:
            raise ValueError("detour is outside the real chart")
        chunks.append([str((c[0] - a) / (b - a)), str(h[0] / (b - a)), values])
    return chunks


def _error(lhs, rhs):
    if set(lhs) != set(rhs) or any(set(lhs[m]) != set(rhs[m]) for m in lhs):
        raise ArithmeticError("different output labels")
    worst = arb(0)
    for m in lhs:
        for k, w in lhs[m].items():
            v = rhs[m][k]
            if not (w.is_finite() and v.is_finite()):
                raise ArithmeticError("nonfinite expansion")
            worst = max(worst, (abs(w - v) / max(arb(1), abs(v))).upper())
    return -float(worst.log() / arb(10).log()) if not worst.is_zero() else ctx.prec * math.log10(2)


def _save(path, magic, data):
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
    encoded = magic + hashlib.sha256(raw).digest() + zlib.compress(raw, 2)
    with Path(path).open("xb") as f:
        f.write(encoded)


def _load(path, magic):
    with Path(path).open("rb") as f:
        if f.read(len(magic)) != magic:
            raise ValueError("unrecognised expansion file")
        checksum = f.read(32)
        try:
            raw = zlib.decompress(f.read())
        except zlib.error as exc:
            raise ValueError("corrupt expansion file") from exc
    if hashlib.sha256(raw).digest() != checksum:
        raise ValueError("expansion checksum mismatch")
    return json.loads(raw)
