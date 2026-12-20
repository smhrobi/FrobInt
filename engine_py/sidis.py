# SPDX-License-Identifier: GPL-3.0-or-later
"""Query FrobInt SIDIS systems from the shell or keep a line open for stdin."""

import argparse
import json
import sys
from pathlib import Path
from flint import ctx

if __package__:
    from . import frobint as fi
else:
    import frobint as fi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", help="canon26 directory (default FROBINT_CANON26)")
    sub = parser.add_subparsers(dest="command", required=True)
    spec = sub.add_parser("compile", help="compile a .fis or .fi to a checked Chebyshev segment")
    spec.add_argument("input", type=Path)
    spec.add_argument("file", type=Path)
    spec.add_argument("--digits", type=int, default=32)
    spec.add_argument("--nodes", type=int, default=52)
    comb = sub.add_parser("surface", help="compile a completed FS1 comb")
    comb.add_argument("key")
    comb.add_argument("file", type=Path)
    comb.add_argument("--range", nargs=2, action="append", metavar=("ZMIN", "ZMAX"))
    comb.add_argument("--nodes", type=int, default=62)
    comb.add_argument("--digits", type=int, default=21)
    patch = sub.add_parser("rectangle", help="build a local 2D patch from the rational system")
    patch.add_argument("key")
    patch.add_argument("file", type=Path)
    patch.add_argument("limits", nargs=3, metavar="BOUND", help="xmin xmax zend (z starts at 2/7)")
    patch.add_argument("--nx", type=int, default=30)
    patch.add_argument("--nz", type=int, default=26)
    patch.add_argument("--digits", type=int, default=22)
    vertical = sub.add_parser("vertical", help="checked z' samples at the boundary x'")
    vertical.add_argument("key")
    vertical.add_argument("z", nargs="+", help="one or more exact z' values")
    vertical.add_argument("--digits", type=int, default=40)
    vertical.add_argument("--full", action="store_true", help="all decodable Laurent orders")
    vertical.add_argument(
        "--unpruned", action="store_true", help="use full recurrence on every pass"
    )
    vertical.add_argument(
        "--corner-cutoff", type=float, help="Unix timestamp for corner file selection"
    )
    for name in ("solve", "expand", "pack", "stored", "query"):
        p = sub.add_parser(name)
        if name in ("solve", "expand"):
            p.add_argument("key")
            p.add_argument("--via", nargs=2, action="append", default=[], metavar=("X", "Z"))
            p.add_argument("--digits", type=int, default=35)
            p.add_argument(
                "--full", action="store_true", help="all decodable orders in the dependency cone"
            )
        if name in ("pack", "stored"):
            p.add_argument("unit")
            p.add_argument("--key", action="append")
            p.add_argument(
                "--elliptic", action="store_true", help="only the elliptic / eps-singular class"
            )
        if name in ("pack", "query", "expand"):
            p.add_argument("file", type=Path)
        if name in ("query", "stored"):
            p.add_argument("point", nargs="*", metavar="COORD")
            p.add_argument("--print-digits", type=int, default=32)
        else:
            p.add_argument("point", nargs=2, metavar="COORD")
        if name == "query":
            p.add_argument(
                "--corner-cutoff", type=float, help="Unix timestamp for direct comb verification"
            )
            p.add_argument(
                "--source",
                type=Path,
                help="original .fis or .fi for spectral verification and fallback",
            )
            p.add_argument(
                "--verify", action="store_true", help="compare source fingerprints with canon26"
            )
        if name == "solve":
            p.add_argument("--single", action="store_true", help="skip second transport")
    args = parser.parse_args()
    action = args.command
    if action == "compile":
        segment = fi.SpectralLine.build(args.input, digits=args.digits, n=args.nodes)
        segment.save(args.file)
        print(
            json.dumps(
                dict(coefficients=len(segment.labels), digits=segment.digits, file=str(args.file))
            )
        )
        return
    if action == "vertical":
        from fractions import Fraction

        c = fi.Canon26(args.root, corner_cutoff=args.corner_cutoff).closure(args.key)
        sampled = c.sample_vertical(
            args.z, digits=args.digits, own=not args.full, sparse=not args.unpruned
        )
        report = c.boundary_report()
        report.pop("raw_keys")
        diag = dict(
            key=c.key,
            source=c.sha256,
            boundary=report,
            passes=sampled.passes,
            agreement={str(k): v for k, v in sampled.agreement.items()},
            seconds=sampled.seconds,
        )
        print(json.dumps(diag, allow_nan=False), file=sys.stderr)
        for z in args.z:
            emit([str(c.base[0]), z], sampled.values[Fraction(z)], args.digits)
        return
    if action != "query":
        db = fi.Canon26(args.root)
    if action == "rectangle":
        a, b, z = args.limits
        s = fi.TensorPatch.from_closure(
            db.closure(args.key), (a, b), z, digits=args.digits, nx=args.nx, nz=args.nz
        )
        s.save(args.file)
        print(
            json.dumps(
                dict(
                    coefficients=len(s.labels),
                    key=s.key,
                    checked=s.data["checked"],
                    max_scaled_error=s.data["max_scaled_error"],
                    file=str(args.file),
                )
            )
        )
        return
    if action == "surface":
        if args.range:
            s = fi.CombSurface.build(db, args.key, args.range, n=args.nodes, digits=args.digits)
        else:
            s = fi.CombSurface.from_catalog(db, args.key, digits=args.digits, n=args.nodes)
        s.save(args.file)
        print(json.dumps(dict(coefficients=len(s.labels), key=s.key, file=str(args.file))))
        return
    if action in ("solve", "expand"):
        c = db.closure(args.key)
        summary = c.boundary_report()
        summary.pop("raw_keys")
        print(json.dumps(dict(boundary=summary)), file=sys.stderr)
        if action == "expand":
            e = c.expand(args.point, args.digits, args.via, own=not args.full)
            e.save(args.file)
            print(
                json.dumps(
                    dict(
                        key=c.key,
                        masters=len(e.masters),
                        agreement=e.data["agreement"],
                        samples=e.data["samples"],
                        file=str(args.file),
                    )
                )
            )
            return
        vals, log = c.integrate(
            args.point, args.digits, args.via, checked=not args.single, own=not args.full
        )
        print(json.dumps(log), file=sys.stderr)
        emit(args.point, vals, args.digits)
        return
    if action in ("pack", "stored"):
        selected = None
        if args.elliptic:
            selected = [
                m
                for k in args.key or db.heavy
                for m in db.targets(k)
                if db.classes[m] == "elliptic / eps-singular"
            ]
        store = fi.MasterSet(db, args.unit, keys=args.key, targets=selected)
        if action == "pack":
            store.save_segment(args.file, args.point)
            print(json.dumps(dict(unit=store.unit, masters=len(store.owners), file=str(args.file))))
            return
    else:
        with args.file.open("rb") as f:
            kind = f.readline(64)
        if args.corner_cutoff is not None and (
            not args.verify or kind not in (b"FrobInt-Comb-1\n", b"FrobInt-Comb-2\n")
        ):
            parser.error("--corner-cutoff requires --verify with a surface")
        if args.source and kind != b"FrobInt-Chebyshev-1\n":
            parser.error("--source is only for compiled spectral lines")
        if kind == b"FrobInt-Chebyshev-1\n":
            if args.verify and not args.source:
                parser.error("--verify needs --source for a spectral line")
            store = fi.SpectralLine.load(args.file, expected=args.source)
            if args.verify:
                db = fi.Canon26(args.root)
                with args.source.open("rb") as f:
                    is_interval = f.readline(64) == b"FrobInt-interval-1\n"
                if is_interval:
                    key = fi.Expansion.load(args.source).key
                    store._original = fi.Expansion.load(args.source, expected=db.closure(key))
                else:
                    store._original = fi.MasterSet.load(args.source, expected=db)
        elif kind in (b"FrobInt-Comb-1\n", b"FrobInt-Comb-2\n"):
            store = fi.CombSurface.load(
                args.file,
                expected=fi.Canon26(args.root, corner_cutoff=args.corner_cutoff)
                if args.verify
                else None,
            )
        elif kind == b"FrobInt-rectangle-1\n":
            store = fi.TensorPatch.load(args.file)
            if args.verify:
                store = fi.TensorPatch.load(
                    args.file, expected=fi.Canon26(args.root).closure(store.key)
                )
        elif kind == b"FrobInt-interval-1\n":
            store = fi.Expansion.load(args.file)
            if args.verify:
                store = fi.Expansion.load(
                    args.file, expected=fi.Canon26(args.root).closure(store.key)
                )
        else:
            store = fi.MasterSet.load(
                args.file, expected=fi.Canon26(args.root) if args.verify else None
            )
    if not 1 <= args.print_digits <= 1000:
        parser.error("--print-digits must be in [1,1000]")
    points = [args.point] if args.point else (s.strip().split() for s in sys.stdin if s.strip())
    for p in points:
        if len(p) != 2:
            parser.error("provide x' and z' or one pair per line on stdin")
        emit(p, store.at(p), args.print_digits)


def emit(point, vals, n):
    with ctx.workdps(n + 16):
        data = {
            g: {
                k: [v.real.mid().str(n, radius=False), v.imag.mid().str(n, radius=False)]
                for k, v in row.items()
            }
            for g, row in vals.items()
        }
        print(
            json.dumps(dict(point=point, M=data), separators=(",", ":"), allow_nan=False),
            flush=True,
        )


if __name__ == "__main__":
    main()
