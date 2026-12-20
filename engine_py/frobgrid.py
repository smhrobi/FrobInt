# SPDX-License-Identifier: GPL-3.0-or-later
"""Build SIDIS CombSurface lines directly from a horizontal starting vector."""

import math
import time
from fractions import Fraction as Q

from flint import arb, arb_mat, ctx, fmpz_mat

if __package__:
    from .frobline import _r, as_acb
    from .frobsample import sample
    from .frobspectral import _dct, _err, _flat, _orders, _round, _weights, aq
    from .frobsurface import _inverse, _logit
else:
    from frobline import _r, as_acb
    from frobsample import sample
    from frobspectral import _dct, _err, _flat, _orders, _round, _weights, aq
    from frobsurface import _inverse, _logit

PANELS = (
    ("1/100", "1/30", 44),
    ("1/30", "1/10", 42),
    ("1/10", "1/5", 40),
    ("1/5", "2/7", 34),
    ("2/7", "9/20", 38),
    ("9/20", "7/10", 46),
    ("7/10", "9/10", 48),
    ("9/10", "99/100", 52),
    ("99/100", "9999/10000", 62),
)


def _mesh(panels, poles):
    """Include the original seven held-out tests per interval. A check
    exactly at a pole is moved to the interior and recorded separately."""
    pts = set()
    work = []
    moved = []
    for a, b, n in panels:
        a, b = _r(a), _r(b)
        if not 0 < a < b < 1 or not 12 <= n <= 160:
            raise ValueError("invalid logit panel")
        u, v = _logit(a), _logit(b)

        def z(t):
            return _inverse(u + aq(t) * (v - u))

        dct, nodes = _dct(n, ctx.prec)
        train = [z(t) for t in nodes]
        test = [a, b, *(z(Q(j, 19)) for j in (1, 5, 9, 13, 18))]
        for j in (0, 1):
            if any(p.imag == 0 and abs(float(1 - test[j]) - p.real) <= 1e-12 for p in poles):
                moved.append(str(test[j]))
                test[j] = z(Q(1 + 95 * j, 97))
        if len(set(train + test)) != n + 7:
            raise ArithmeticError("insufficient resolution for independent checks")
        pts.update(train + test)
        work.append((a, b, n, u, v, dct, train, test))
    return sorted(pts), work, moved


class FitError(ArithmeticError):
    """Large residual at a held-out point, with the offending panel."""

    def __init__(self, a, b, error):
        self.panel = (a, b)
        self.error = error
        super().__init__(f"line fit failed on {a}..{b}, error {error:.6g}")


def _storage_bits(digits):
    # Keep coefficients compatible with the 21-digit comb even for diagnostics.
    return math.ceil((max(21, digits) + 15) * math.log2(10))


def _fit(work, decoded, labels, bits, digits):
    panels = []
    for a, b, n, u, v, dct, train, test in work:
        mat = dct * arb_mat([_flat(decoded[p], labels) for p in train])
        coeff = [[_round(mat[i, j], 1 << bits) for j in range(mat.ncols())] for i in range(n)]
        w = fmpz_mat([_weights(n, 2 * (_logit(p) - u) / (v - u) - 1, bits) for p in test])
        check = w * fmpz_mat(coeff)
        scale = arb(2) ** (-2 * bits)
        err = max(
            _err([check[i, j] * scale for j in range(mat.ncols())], _flat(decoded[p], labels))
            for i, p in enumerate(test)
        )
        if err > 10.0 ** (-digits):
            raise FitError(a, b, err)
        panels.append(dict(a=str(a), b=str(b), n=n, coeff=coeff, error=err))
    return panels


def build_vertical(
    c,
    x,
    initial,
    *,
    index=None,
    digits=30,
    fit_digits=21,
    guard=26,
    panels=PANELS,
    ratio=0.56,
    sparse=True,
):
    """Transport in B=1-z', on the physical +i0 side, then fit assigned masters."""
    t0 = time.perf_counter()
    x = _r(x)
    if not 0 < x < 1 or not 12 <= fit_digits <= 40 or not fit_digits + 5 <= digits <= 550:
        raise ValueError("invalid vertical coordinate or precision")
    sel = sorted(
        {i for (m, k), (_, terms) in c.decode_terms.items() if m in c.targets for i, j, f in terms}
    )
    bits = _storage_bits(fit_digits)
    with c.axis("z", x, sel) as line, ctx.workprec(max(216, bits + 85)):
        pts, work, moved = _mesh(panels, line.poles)
        result = sample(
            line,
            initial,
            1 - c.base[1],
            [1 - p for p in pts],
            digits=digits,
            side=-1,
            guard=guard,
            sparse=sparse,
            ratio=ratio,
        )
        t1 = time.perf_counter()
        with ctx.workprec(max(ctx.prec, result.bits + 32)):
            values = {
                1 - b: c.decode({i: as_acb(w) for i, w in row.items()}, (x, 1 - b), own=True)
                for b, row in result.values.items()
            }
        labels = _orders(values[pts[0]])
        data = _fit(work, values, labels, bits, fit_digits)
    return dict(
        key=c.key,
        i=index,
        x=str(x),
        labels=labels,
        bits=bits,
        digits=digits,
        vertical_digits=fit_digits,
        boundary=c.boundary_sha256,
        source=c.sha256,
        panels=data,
        moved_checks=moved,
        steps=result.steps,
        complex_steps=result.complex_steps,
        detours=result.detours,
        attempts=result.attempts,
        tail_log2=result.tail_log2,
        working_bits=result.bits,
        samples=len(pts),
        sparse=sparse,
        ratio=ratio,
        series_s=result.series_seconds,
        transport_s=t1 - t0,
        fit_s=time.perf_counter() - t1,
    )


def build_spine(c, xs, *, digits=34, guard=26):
    """Compute each horizontal branch once per precision, keeping all states.
    The second pass uses different steps and the full recurrence. Every
    sample is checked against the first before seeding any verticals.
    """
    if __package__:
        from .frobline import agreement
    else:
        from frobline import agreement
    t = time.perf_counter()
    xs = list(map(_r, xs))
    if not 5 <= digits <= 510 or not xs or xs != sorted(set(xs)) or not 0 < xs[0] <= xs[-1] < 1:
        raise ValueError("expected ordered, distinct physical x coordinates")
    a = 2 * c.base[0]
    with c.axis("x", c.base[1], range(c.n)) as line:
        points = [2 * x for x in xs]
        lo = sample(
            line, c.initial, a, points, digits=digits, guard=guard, ratio=0.625, side=1, sparse=True
        )
        hi = sample(
            line,
            c.initial,
            a,
            points,
            digits=digits + 10,
            guard=guard + 16,
            ratio=0.52,
            side=1,
            sparse=False,
        )
    states = {}
    log = []
    for x in xs:
        row = [hi.values[2 * x][i] for i in range(c.n)]
        err = agreement([lo.values[2 * x][i] for i in range(c.n)], row, hi.bits)
        if err < digits:
            raise ArithmeticError(f"horizontal checks agree to only {err:.2f} digits at x={x}")
        log.append([str(x), round(err, 3)])
        states[str(x)] = row
    return dict(
        key=c.key,
        digits=digits,
        source=c.sha256,
        boundary=c.boundary_sha256,
        log=log,
        worst=min(pair[1] for pair in log),
        states=states,
        steps=[lo.steps, hi.steps],
        seconds=time.perf_counter() - t,
    )


def _grid(db):
    if __package__:
        from .frobsidis import load
    else:
        from frobsidis import load
    xs = list(map(_r, load(db.root / "FS1/work/comb57/xs.json")["xs"]))
    if len(xs) != 57 or xs != sorted(set(xs)) or not 0 < xs[0] < xs[-1] < 1:
        raise ValueError("invalid 57-line grid")
    return xs


def _check_spine(c, xs, sp):
    if sp["boundary"] != c.boundary_sha256:
        raise ValueError(
            "boundary changed. Rebuild the spine or replay the recorded inputs with --corner-cutoff"
        )
    if (
        not 5 <= sp["digits"] <= 510
        or sp["key"] != c.key
        or sp["source"] != c.sha256
        or sorted(map(_r, sp["states"])) != xs
        or any(len(row) != c.n for row in sp["states"].values())
        or not math.isfinite(sp["worst"])
        or sp["worst"] < sp["digits"]
    ):
        raise ValueError("incorrect or insufficiently checked starting data")


def _seed_hash(row):
    import hashlib
    import json

    return hashlib.sha256(json.dumps(row, separators=(",", ":"), default=str).encode()).hexdigest()


def build_line(c, xs, sp, index, *, digits=30, fit_digits=21, full=False, verify=False):
    """Use a checked spine, rerun failed fits at higher precision and
    optionally compare two fitted polynomials at 129 points per panel.
    A reproducible fit failure stops escalation. More working digits
    cannot resolve an interpolation error or improve the initial data.
    """
    _check_spine(c, xs, sp)
    if (
        not 0 <= index < len(xs)
        or not 12 <= fit_digits <= 40
        or not fit_digits + 5 <= digits <= 500
    ):
        raise ValueError("invalid line index or precision")
    x = xs[index]
    seed = sp["states"][str(x)]
    start = time.perf_counter()
    failures = []
    previous = None
    for j in range(3):
        try:
            d = digits + 16 * j
            if sp["digits"] < fit_digits + 4:
                raise ValueError("inadequate spine precision for requested fit")
            result = build_vertical(
                c,
                x,
                seed,
                index=index,
                digits=d,
                fit_digits=fit_digits,
                ratio=(0.625, 0.52, 0.49)[j],
                sparse=not full and (j == 0 or (j == 1 and previous is not None)),
            )
            if verify:
                high = build_vertical(
                    c,
                    x,
                    seed,
                    index=index,
                    digits=d + 16,
                    fit_digits=fit_digits,
                    guard=42,
                    ratio=0.47,
                    sparse=False,
                )
                err = compare_verticals(result, high)
                if err > 10.0 ** (-fit_digits):
                    raise ArithmeticError(f"line verification error {err:.3g}")
                result["verification"] = dict(error=err, digits=d + 16, ratio=0.47, sparse=False)
            result.update(
                total_s=time.perf_counter() - start, retries=failures, seed=_seed_hash(seed)
            )
            return result
        except ArithmeticError as exc:
            failures.append(str(exc))
            if (
                isinstance(exc, FitError)
                and previous is not None
                and exc.panel == previous.panel
                and math.isclose(exc.error, previous.error, rel_tol=1.0e-5)
            ):
                raise ArithmeticError(
                    f"{exc}. Residual repeated at {d} digits. Check boundary data and interpolation."
                ) from exc
            previous = exc if isinstance(exc, FitError) else None
            if j == 2:
                raise


def compare_verticals(a, b, *, count=129):
    """Worst component-scaled difference of two fits on an independent
    logit grid including both ends. This compares the two polynomials.
    Their endpoints may be moved checks in the original direct data.
    """
    if (
        count < 2
        or (a.get("source") and b.get("source") and a["source"] != b["source"])
        or any(a[k] != b[k] for k in ("key", "x", "boundary", "bits"))
        or (
            list(map(tuple, a["labels"])) != list(map(tuple, b["labels"]))
            or len(a["panels"]) != len(b["panels"])
        )
    ):
        raise ValueError("incompatible lines")
    bits = a["bits"]
    with ctx.workprec(max(216, bits + 85)):
        scale = arb(2) ** (-2 * bits)
        worst = 0.0
        for p, q in zip(a["panels"], b["panels"]):
            if any(p[k] != q[k] for k in ("a", "b", "n")):
                raise ValueError("incompatible panel geometry")
            w = fmpz_mat(
                [_weights(p["n"], aq(Q(2 * i, count - 1)) - 1, bits) for i in range(count)]
            )
            u = w * fmpz_mat(p["coeff"])
            v = w * fmpz_mat(q["coeff"])
            for i in range(count):
                worst = max(
                    worst,
                    _err(
                        [u[i, j] * scale for j in range(u.ncols())],
                        [v[i, j] * scale for j in range(v.ncols())],
                    ),
                )
        return worst


def assemble(c, xs, sp, lines):
    """Validate a complete set of 57 compatible lines before assembly."""
    if __package__:
        from .frobsurface import CombSurface
    else:
        from frobsurface import CombSurface
    _check_spine(c, xs, sp)
    if len(xs) != 57 or xs != sorted(set(xs)) or len(lines) != 57:
        raise ValueError("57 distinct lines required")
    labels = [(m, str(k)) for (m, k) in c.decode_terms if m in c.targets]
    ordered = sorted(lines, key=lambda r: r["i"])
    bits = ordered[0]["bits"]
    digits = min(r["vertical_digits"] for r in ordered)
    if (
        not 12 <= digits <= 40
        or bits != _storage_bits(digits)
        or sp["digits"] < max(r["vertical_digits"] for r in ordered) + 4
    ):
        raise ValueError("unexpected vertical precision")
    for i, (r, x) in enumerate(zip(ordered, xs)):
        if (
            r["key"] != c.key
            or r["i"] != i
            or r["x"] != str(x)
            or r["boundary"] != c.boundary_sha256
            or r["source"] != c.sha256
            or r["bits"] != bits
            or not 12 <= r["vertical_digits"] <= 40
            or _storage_bits(r["vertical_digits"]) != bits
            or list(map(tuple, r["labels"])) != labels
            or r["digits"] < r["vertical_digits"] + 5
            or r["seed"] != _seed_hash(sp["states"][str(x)])
            or tuple((p["a"], p["b"], p["n"]) for p in r["panels"]) != PANELS
            or any(not 0 <= p["error"] <= 10.0 ** (-r["vertical_digits"]) for p in r["panels"])
        ):
            raise ValueError(f"inconsistent or failed vertical {i}")
    return CombSurface(
        [
            dict(
                key=c.key,
                xs=list(map(str, xs)),
                labels=labels,
                bits=bits,
                vertical_digits=digits,
                a=a,
                b=b,
                n=n,
                coeff=[r["panels"][j]["coeff"] for r in ordered],
                error=max(r["panels"][j]["error"] for r in ordered),
                files={},
                source=c.sha256,
                boundary=c.boundary_sha256,
                moved_checks=[r["moved_checks"] for r in ordered],
            )
            for j, (a, b, n) in enumerate(PANELS)
        ]
    )


def _write(path, obj):
    import json
    import os
    import tempfile
    from pathlib import Path

    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
        try:
            json.dump(obj, f, separators=(",", ":"), allow_nan=False)
            f.flush()
            os.link(f.name, path)
        finally:
            Path(f.name).unlink(missing_ok=True)


def _parallel_lines(args, spine, indices):
    """Use a fresh Python process per job. Each has a separate FLINT context
    and a native line worker. A failed job leaves successful checkpoints intact.
    """
    import os
    import subprocess
    import sys
    from concurrent.futures import ThreadPoolExecutor
    from pathlib import Path

    options = ["--digits", str(args.digits), "--fit-digits", str(args.fit_digits)]
    if args.full:
        options.append("--full")
    if args.verify:
        options.append("--verify")
    if args.corner_cutoff is not None:
        options += ["--corner-cutoff", str(args.corner_cutoff)]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def worker(i):
        cmd = [
            sys.executable,
            str(Path(__file__).resolve()),
            "line",
            args.key,
            str(i),
            str(spine),
            str(args.folder),
            *options,
        ]
        return i, subprocess.run(cmd, env=env).returncode

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        failed = [i for i, rc in pool.map(worker, indices) if rc]
    if failed:
        raise ArithmeticError(f"unfinished lines {failed}. Successful checkpoints kept.")


def main():
    import argparse
    from pathlib import Path

    if __package__:
        from .frobsidis import Canon26, load
    else:
        from frobsidis import Canon26, load
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="task", required=True)
    for task in ("spine", "line", "assemble", "build"):
        s = sub.add_parser(task)
        s.add_argument("key")
        s.add_argument(
            "--corner-cutoff", type=float, help="replay corner files as of this Unix timestamp"
        )
        if task == "build":
            s.add_argument(
                "--workers", type=int, default=1, help="independent vertical processes (default 1)"
            )
        if task == "line":
            s.add_argument("index", type=int)
        if task in ("spine", "line"):
            s.add_argument("spine", type=Path)
        if task != "spine":
            s.add_argument("folder", type=Path)
        if task in ("assemble", "build"):
            s.add_argument("out", type=Path)
            s.add_argument(
                "--factor", action="store_true", help="interpolate with known x powers removed"
            )
            if task == "assemble":
                s.add_argument("--spine", type=Path)
        if task in ("spine", "line", "build"):
            s.add_argument("--digits", type=int, default=34 if task == "spine" else 30)
        if task in ("line", "build"):
            s.add_argument(
                "--fit-digits",
                type=int,
                default=21,
                choices=range(12, 41),
                metavar="12..40",
                help="required digits in held-out vertical checks, default 21",
            )
            s.add_argument("--full", action="store_true", help="disable sparse products")
            s.add_argument(
                "--verify",
                action="store_true",
                help="compare fits with higher precision unpruned transport",
            )
    args = p.parse_args()
    if args.task == "build" and not 1 <= args.workers <= 57:
        p.error("expected 1 to 57 workers")
    if args.task in ("line", "build") and not args.fit_digits + 5 <= args.digits <= 500:
        p.error("transport needs at least five digits beyond the fit target and at most 500")
    db = Canon26(corner_cutoff=args.corner_cutoff)
    xs = _grid(db)
    c = db.closure(args.key)
    if args.task == "spine":
        if args.spine.exists():
            raise FileExistsError(args.spine)
        sp = build_spine(c, xs, digits=args.digits)
        _write(args.spine, sp)
        print("SPINE", c.key, sp["seconds"], sp["worst"], flush=True)
        return
    if args.task != "line" and args.out.exists():
        raise FileExistsError(args.out)
    folder = args.folder
    spine = getattr(args, "spine", None) or folder / "spine.json"
    if args.task == "build" and not spine.exists():
        _write(spine, build_spine(c, xs, digits=max(34, args.digits + 4)))
    sp = load(spine)
    _check_spine(c, xs, sp)
    if args.task in ("line", "build"):
        pending = []
        for i in [args.index] if args.task == "line" else range(57):
            path = folder / f"line_{i:02d}.json"
            if path.exists():
                if args.task == "line":
                    raise FileExistsError(path)
                row = load(path)
                if (
                    row["digits"] < args.digits
                    or row["vertical_digits"] < args.fit_digits
                    or (args.verify and not row.get("verification"))
                    or (args.full and row["sparse"])
                    or row["seed"] != _seed_hash(sp["states"][str(xs[i])])
                ):
                    raise ValueError(f"existing line {i} does not meet requested settings")
                continue
            pending.append(i)
        if args.task == "build" and args.workers > 1 and pending:
            _parallel_lines(args, spine, pending)
            pending = []
        for i in pending:
            path = folder / f"line_{i:02d}.json"
            row = build_line(
                c,
                xs,
                sp,
                i,
                digits=args.digits,
                fit_digits=args.fit_digits,
                full=args.full,
                verify=args.verify,
            )
            _write(path, row)
            print(
                "LINE",
                c.key,
                i,
                round(row["total_s"], 3),
                row["steps"],
                max(p["error"] for p in row["panels"]),
                flush=True,
            )
    if args.task in ("assemble", "build"):
        obj = assemble(c, xs, sp, [load(folder / f"line_{i:02d}.json") for i in range(57)])
        if args.factor:
            obj = obj.factored(c)
        obj.save(args.out)
        print("SURFACE", args.out, "vertical digits", obj.data[0]["vertical_digits"], flush=True)


if __name__ == "__main__":
    main()
