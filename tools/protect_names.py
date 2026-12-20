#!/usr/bin/env python3
"""Prefix every internal lower-case symbol of mathematica/FrobInt.wl with 'fint$'.

The package lives in the Global` context, because its letters (sqrt, comb, ker, ...) are shared
with FrobGGPL 0.2.  A loop variable such as i, k or a in the package would then be the same symbol
as a user's parameter i, k or a, and Table/Do/Sum would overwrite it.  After this script no
internal symbol has a name that a user would type.  The script changes nothing in strings, in
comments, in message names (FrobInt::letter) and in the public names.  It can be run again after
every edit of the file.

usage: protect_names.py [--check] [file]      --check: exit status 1 if the file is not protected
"""
import re, sys, os

KEEP = {"sqrt", "comb", "nsqrt", "ncomb", "ker", "dlog", "form"}
IDENT = re.compile(r"[A-Za-z$][A-Za-z0-9$]*")


def protect(src):
    out = []
    i, n = 0, len(src)
    changed = 0
    while i < n:
        c = src[i]
        if src.startswith("(*", i):                       # comment, may be nested
            depth, j = 1, i + 2
            while j < n and depth:
                if src.startswith("(*", j):
                    depth += 1; j += 2
                elif src.startswith("*)", j):
                    depth -= 1; j += 2
                else:
                    j += 1
            out.append(src[i:j]); i = j
        elif c == '"':                                    # string
            j = i + 1
            while j < n and src[j] != '"':
                j += 2 if src[j] == "\\" else 1
            out.append(src[i:j + 1]); i = j + 1
        elif src.startswith("\\[", i):                    # named character
            j = src.index("]", i) + 1
            out.append(src[i:j]); i = j
        else:
            m = IDENT.match(src, i)
            if m and not (i > 0 and (src[i - 1].isdigit() or src[i - 1] == "`")):
                tok = m.group(0)
                after_msg = src[max(0, i - 2):i] == "::"
                if tok[0].islower() and tok not in KEEP and not tok.startswith("fint") and not after_msg:
                    out.append("fint$" + tok); changed += 1
                else:
                    out.append(tok)
                i = m.end()
            else:
                out.append(c); i += 1
    return "".join(out), changed


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--check"]
    fn = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "mathematica", "FrobInt.wl")
    src = open(fn).read()
    new, changed = protect(src)
    if "--check" in sys.argv:
        print("protected" if changed == 0 else "%d unprotected names" % changed)
        sys.exit(0 if changed == 0 else 1)
    open(fn, "w").write(new)
    print("%d names protected in %s" % (changed, fn))
