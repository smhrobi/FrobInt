# FrobInt 2.7.0rc1 user guide

See [GRID.md](GRID.md) for 2.7 continuation, accuracy and Cartesian scans. [SPEED.md](SPEED.md) covers the earlier 2.6 interfaces. Import from this copy in a fresh process.

| Work to do | Entry point | Inputs needed |
|---|---|---|
| Check new points on the SIDIS vertical | `closure.sample_vertical` or `sidis.py vertical` | System exports, metadata, starting values and native solver |
| Build a direct surface | `python -m frobgrid build` | Same inputs and the 57 horizontal coordinates |
| Scan a Cartesian grid | `CombSurface.at_grid` or `CombSurface.array_grid` | A plain or factored `.fis2` table |
| Scan a compiled line or surface | `SpectralLine`, `TensorPatch`, `CombSurface` | `.fic`, `.fip` or `.fis2` and NumPy for batch mode |
| Reuse an iterated integral | `compile_words`, `WordExpansion` | Supported words and a regular final leg |
| Scan a line already expanded in FS1 | `MasterSet.at` or `sidis.py query` | A projected `.fis` file or the original FS1 stores |
| Compute new SIDIS points and expansions | `Canon26.closure`, `integrate`, `expand` | System exports, metadata, boundary values, native solver |
| Evaluate other rational systems or supported words | `RationalLine` or `fast_evaluate` | Your equations or letters and the native solver |

The [benchmark report](BENCHMARKS.md) separates costs of computing new solutions, preparing a file and querying a file. The [master list](benchmarks/results/targets.tsv) identifies the measured subset.

## Build from source

Tested on Linux with Python 3.12, python-flint 0.9.0, g++ 14.2, FLINT 3.6, GMP and MPFR. The native program needs development headers and libraries, including FLINT's `nfloat.h`. Use a matching FLINT installation for the headers and linked library. Reading standalone `.fis` or `.fi` files requires only Python and python-flint. Run in the source directory.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-fast.txt
export PYTHONPATH="$PWD/engine_py"
make -C accelerator FLINT_PREFIX=/path/to/flint-prefix
python tests/test_fast.py
python tests/test_compiled.py
python tests/test_grid.py
```

The prefix contains `include/flint` and `lib`. Omit it if your compiler finds these libraries. The executable normally lives at `accelerator/frob-line`. Override with `FROBINT_LINE`. Set `FROBINT_CANON26` to the project directory containing `F1`, `FI`, `FI1`, `FS1`, `finite_needs.tsv` and `all_blocks.json` for new SIDIS computations or input verification. Keep the project's boundary sources available. The file readers expect the December 2026 canon26 schema. The source distribution excludes local SIDIS inputs, local caches and machine-specific settings.

## Repeated SIDIS evaluations

Coordinates are **(x′, z′)**. Supply integers, Fraction objects, rational strings or decimal strings. Python floats are rejected. Keep the loaded object alive across a scan. The result is a dictionary indexed first by master name and then by Laurent order as a string. Each value is a complex python-flint `acb`.

```python
import frobint as fi
from flint import ctx

s = fi.MasterSet.load("local/elliptic280.fis")
for z in ("3/8", "39/100"):
    values = s.at(("8/13", z))
    print(len(values), sum(map(len, values.values())))  # 280 1110
    with ctx.workdps(40):
        master = next(iter(values))
        print(master, values[master])
```

`s.at(point, details=True)` also returns per-system chart information. For repeated runs of a physics job, verify the sources first with `fi.MasterSet.load(path, expected=fi.Canon26())`. This checks the FS1 files used, master assignments and required orders. A packed snapshot retains the boundary choice of the source store. New boundary information elsewhere in the project does not update a snapshot.

The shell equivalent reads one pair per line and emits one JSON object per line. Each complex value under `M` is a pair of decimal strings `[real, imaginary]`. The display defaults to 32 digits. `--print-digits` controls formatting. Add `--verify` to check against local inputs.

```bash
printf '8/13 3/8\n8/13 39/100\n' | python engine_py/sidis.py query local/elliptic280.fis
```

### Prepared examples in the working copy

| File under `local/` | Masters | Orders in total | From | To |
|---|---:|---:|---|---|
| `elliptic280.fis` | 280 | 1,110 | (8/13, 2/7) | (8/13, 321709829461/765480786533) |
| `SR2_8o13_first.fis` | 349 | 1,341 | (8/13, 2/7) | (8/13, 321709829461/765480786533) |
| `P01_oblique.fis` | 349 | 1,341 | (73/684, 507/1535) | (203/1889, 183/406) |
| `R0431.0.fi` | 13 | 51 | (8/13, 2/7) | (8/13, 17/40) |
| `R0650.0.fi` | 6 | 22 | (8/13, 2/7) | (21/40, 2/7) |

Each file covers a **line segment**. For `P01_oblique.fis` try the midpoint `276749/2584152 486747/1246420`. Off-line coordinates, extrapolation and unresolved singular centres raise errors. Both sides of a singular chart can be evaluated where the stored continuation defines them. Avoid the centres themselves, including z′ = 1/3 and 5/13 on the first shared segment. Limits at such points need separate analysis. A combined query fails if a requested system cannot supply the point.

### Build a projected file from existing FS1 expansions

```bash
python engine_py/sidis.py pack SR2_8o13 new280.fis 8/13 3/8 --elliptic
python engine_py/sidis.py pack SR2_8o13 new349.fis 8/13 3/8
python engine_py/sidis.py pack P01 oblique.fis 276749/2584152 486747/1246420
python engine_py/sidis.py stored SR2_8o13 8/13 3/8 --key R0431.0
```

The given point identifies one existing piece per system. The shared domain is their intersection. The packer compares the projected result against the unpacked reader at three interior locations per piece before writing. `.fis` stores compressed JSON and a SHA-256 integrity check. Files are created exclusively. Use trusted sources, especially the original FS1 compressed pickle files.

For an entire line with several pieces, keep `fi.MasterSet(db, "SR2_8o13")` open. Pass `keys=["R0431.0"]` or `targets=["R0431.0"]` to select systems or individual masters. `db.heavy_targets("elliptic / eps-singular")` lists the 280 targets. `fi.FS1Store(directory)` exposes the full decoded output of a single original store. The reader keeps the needed gauge entries, powers and terms for the requested masters, caches common evaluations and skips the adjoint and inverse operations used during propagation.

## Fresh SIDIS solutions

```python
import frobint as fi

db = fi.Canon26()
c = db.closure("R0431.0")
print(c.boundary_report())
values, legs = c.integrate(("8/13", "3/8"), digits=40, own=True)
print(legs)
expansion = c.expand(("8/13", "17/40"), digits=40)
expansion.save("new.fi")
again = fi.Expansion.load("new.fi", expected=c)
at_z = again.at(("8/13", "3/8"))
```

```bash
python engine_py/sidis.py solve R0431.0 8/13 3/8 --digits 40
python engine_py/sidis.py expand R0431.0 example.fi 8/13 17/40 --digits 40
python engine_py/sidis.py query example.fi 8/13 3/8 --verify
```

The direct route uses the rational system and its boundary data at P = (8/13, 2/7). It does not read answers at the requested points. The default Python `integrate` returns all decodable orders in the retained dependency set. Use `own=True` for just the assigned masters. The CLI and `expand` default to assigned outputs. `--full` includes dependencies. Optional `waypoints=[(x1,z1), ...]` or repeated `--via X Z` specify an explicit route. Check the physical sheet before comparing different routes.

`expand` stores only the **final pole-free real segment** following any waypoints. It computes two Taylor partitions and compares decoded results at their endpoints and midpoints. The file contains the selected state series, decoder and system and boundary fingerprints. This is a new expansion computed from the equations. Use `.fis` for existing FS1 pieces that include generalised singular charts.

## How the acceleration works

The matrix-letter construction writes the original state in a moving basis, schematically \(Y=T\Phi h\). For SIDIS only the action on the supplied initial vector is needed. The solver transports \(Y\) directly. It avoids building the full fundamental matrix, its adjoint and the resulting products of letters. This also handles coupled K3 blocks whenever the exported differential system closes over rational functions.

On a segment the solver substitutes the affine coordinates into the rational functions **before** cancelling factors and clearing denominators row by row. Identical polynomials share storage. For \(u=c+hs\), let \(D_{i,k}\) and \(P_{ij,k}\) denote the coefficients of the shifted row denominator and numerators in powers of \(s\). The update is

\[
 (n+1)D_{i,0}Y_{i,n+1}
 = h\sum_j\sum_{k=0}^n P_{ij,k}Y_{j,n-k}
 - \sum_{k=1}^n D_{i,k}(n+1-k)Y_{i,n+1-k}.
\]

The inner sums use only nonzero edges and the available polynomial degrees. The C++ worker uses FLINT real or complex dot products at a chosen multiprecision working precision. The mathematical idea of solving the rational system directly also occurs in the project's Track A code. This implementation specialises the equations to the requested line and shares the same engine with FrobInt words.

For real endpoints the planner isolates the square-free denominator roots, then chooses steps using floating-point distances. It may group real poles in a common detour when its rectangle excludes nonreal poles. Ordinary x′ legs use the upper side in \(X=2x'\). Ordinary z′ legs use the lower side in \(B=1-z'\). Oblique paths use the sign of the x′ displacement in the line parameter. For a prescribed physical route, specify the waypoints and check against an independently known branch. Unresolved pole separations and singular endpoints are unsupported by the new direct solver.

## Other iterated integrals

```python
import frobint as fi

r = fi.fast_evaluate([], [fi.rat(-1)], fi.word_rows([0, 0]), [0, 1], digits=40)
print(r.values[-1])                   # log(2)^2 / 2
print(r.dimension, r.reports)

# y' = y / (2 (1+u)), y(0) = 1. Polynomial coefficients ascend in u.
with fi.RationalLine.from_matrix([[(0, ["1/2"], [1, 1])]]) as line:
    run, agreement = line.checked([1], 0, 1, 40)
    print(run.values[0], agreement)    # sqrt(2), as real and imaginary strings
```

`fast_evaluate` differentiates products and builds only the states reachable from the requested primitives. It supports regular real rational paths, rational coefficients and powers with positive initial bases, and nonnegative powers of matrix entries, adjoint entries and scalar holonomic derivatives. Product spaces may grow rapidly. The default cap is 10,000 states. For singular base points, `local=True`, inverse powers of atom entries, general quotients or unsupported coefficients, use the general `evaluate` function. Examples of mixed atoms and branches are in [the analytic tests](tests/test_fast.py).

## Accuracy and scope

- Direct checked transport repeats the solve with higher precision, higher order and different candidate step sizes. Both runs can choose the same partition on a short path. The series check examines at least the last eight coefficients and at least one more coefficient than the maximum polynomial degree. The worker caps both precision in bits and series order at 4,096. `--single` omits the second solve.
- Numerical agreement tests assess transportation from the given data. They do not bound propagated boundary uncertainty, possible errors common to both decoders or physical sheet choices. `acb` output contains rounded numerical values. Its radius does not include all those effects. Use `ctx.workdps` for subsequent high-precision arithmetic and separate processes for concurrent work.
- Use `boundary_report()` before claiming precision. The largest quoted raw input error in the audit was 0.00321 in V0434.0. The [benchmark report](BENCHMARKS.md) gives measured sensitivities.

### Changes in the boundary values

The transport and decoder are linear in the supplied starting vector. To test a revised value, transport its difference using the same system and path. The returned dictionary is the **change** in the outputs. Add it to the nominal result at sufficient precision. This is another solve with a different starting vector. It leaves the nominal state and existing files untouched. Rebuild any snapshots used for later work from consistent input data.

```python
c = fi.Canon26().closure("V0434.0")
p = ("8/13", "20092326051/72744693431")
shift, legs = c.boundary_response(p, changes={"V0434.0,0": ("0.00321", "0")})
probe, legs = c.boundary_response(p, seed=11)
```

`changes` maps raw boundary keys to exact real and imaginary parts. All unspecified changes are zero. With `seed` instead, the solver uses FS1's reproducible random signs on the quoted errors of the unpatched raw inputs. These are diagnostic probes. They cannot establish a rigorous error bound.
