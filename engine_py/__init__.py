# SPDX-License-Identifier: GPL-3.0-or-later
"""Python interface to FrobInt, including optional native features on demand."""
from . import frobint as _engine
from .frobint import (
    G, HolAtom, MatAtom, Result, __version__, comb, evaluate, ker, num, rat,
    root, system_rows, trie_rows, word_rows,
)

__all__ = [
    "G", "HolAtom", "MatAtom", "Result", "__version__", "comb", "evaluate",
    "ker", "num", "rat", "root", "system_rows", "trie_rows", "word_rows",
]


def __getattr__(name):
    # Keep accelerated features lazy, as in the direct engine_py import.
    if name.startswith("_"):
        raise AttributeError(name)
    return getattr(_engine, name)
