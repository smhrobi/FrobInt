# FrobInt 2.7.0rc1 for N³LO SIDIS

The new solver samples many points on a single continuation path, with separate upper and lower detours around poles. It also builds reusable two-dimensional tables directly from rational differential systems. The most useful additions for small z′ are exact recentering near the endpoint and comparison of two complete continuations from the original starting vector.

See the [installation instructions](FAST.md) and [raw measurements](benchmarks/v27/). Local examples and research data are separate from the source distribution. Rebuild the C++ executable when upgrading. The new sampling protocol requires a matching Python client and binary. The original Mathematica evaluator and the older stored tables remain usable.

## Choose a calculation

| Need | Entry point | What it returns |
|---|---|---|
| New physical values at the base x′ | `closure.sample_vertical(zs)` | Checked multiprecision results at all requested z′ |
| New line through any regular rational base | `RationalLine.sample(initial, start, points)` | Selected complex states, with transport diagnostics |
| A table for a complete system | `python -m frobgrid build` | Restartable line files and a compiled surface |
| Individual interpolated values | `surface.at((x,z))` | Master and Laurent-order dictionaries of complex balls |
| Cartesian scans at the stored precision | `surface.at_grid(xs,zs)` | Nested lists in input order with the same arithmetic as `.at` |
| Cartesian scans in double precision | `surface.array_grid(xs,zs)` | A complex128 tensor indexed by x′, z′ and column |
| Unstructured scans in double precision | `surface.array(points)` | A complex128 matrix in input order |

Use exact decimal or rational strings, integers or Python Fraction coordinates. Check `surface.labels` for the order of the columns. For the new SIDIS tables the domain is 0.1 ≤ x′ ≤ 0.98 and 0.01 ≤ z′ ≤ 0.9999. The small-z′ checks below 0.01 used direct integration. Never extrapolate the surface there.

### Direct evaluation

```python
from fractions import Fraction as Q
import frobint as fi
from flint import ctx

c = fi.Canon26().closure("V0435.0")
end = Q(86689575, 777671397173)
run = c.sample_vertical(["2/7", "1/100", end], digits=40)
print(run.agreement[end], run.seconds)
print(run.passes)
with ctx.workdps(40):
    print(run.values[end]["V0435.1"]["0"])
```

This interface starts at (8/13, 2/7). It sorts and deduplicates the requested z′ coordinates internally. The dictionaries use exact fractions as keys. The CLI writes one JSON result per input coordinate in the original order, including repeated points. Its diagnostics and boundary report go to standard error.

```bash
python engine_py/sidis.py vertical R0431.0 2/7 3/8 39/100 --digits 40
python engine_py/sidis.py vertical V0435.0 86689575/777671397173 --digits 40 --full
```

By default, the closure returns the assigned masters. Use `own=False` in Python or `--full` on this command for every decodable coefficient in the dependency system. Use `sparse=False` or `--unpruned` to disable term pruning for every pass. For general paths and arbitrary x′, use `closure.integrate` with the appropriate waypoints. The boundary vector and the choice of path are part of the calculation.

For a new rational system, the following example integrates 1/u from −1 around the upper side of the origin. Its value at 1 is −iπ.

```python
from frobint import RationalLine
from frobline import as_acb
from flint import ctx

rows = [[], [(0, [1], [0, 1])]]
with RationalLine.from_matrix(rows, selected=[1]) as line:
    run = line.sample([1, 0], -1, ["-1/4", "1/8", 1], digits=40, side=1)
    with ctx.workdps(45):
        print(as_acb(run.values[1][1]))
    print(run.steps, run.detours, run.complex_steps, run.tail_log2)
```

The general sampler uses a tail check and one path per direction. It defaults to full products. Each output contains decimal string pairs for the selected indices. Use two precisions and different step ratios to assess a new system. The SIDIS helper automates that comparison after decoding. It first runs at D and D+10 with different working precision and contour steps. On disagreement it uses the full recurrence at D+26 and, if needed, D+48. Failed agreement raises an exception. Very high orders, near-coincident singularities or invalid paths can fail earlier. A tail check cannot establish input accuracy.

### Build and resume a surface

Run these commands from the source root with the environment in [FAST.md](FAST.md). Use one native worker per CPU allocated for the build. Keep BLAS thread counts at one when running multiple processes.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m frobgrid build R0431.0 work431 R0431.0-factored.fis2 --workers 2 --factor
python benchmarks/grid_gate.py R0431.0-factored.fis2 check431.json
```

The build first computes a checked horizontal line at z′ = 2/7, called the spine. It then constructs the 57 vertical lines independently. Repeat the command with the same working directory after interruption. Successful JSON checkpoints are retained. Output files are created exclusively. Existing files are checked against the requested settings and individual starting vectors. The final assembly checks the system, input fingerprints, coordinates, labels, dimensions, line indices, seed hashes and residuals. After an input change, use a new directory or explicitly replay the original catalogue. A stronger verification request needs newly verified lines.

For external schedulers, run the three steps separately. In this example the checked spine uses the standard FF1/FS1 node list. The line number is zero-based. Supply all indices 0 to 56 before assembly.

```bash
python -m frobgrid spine R0650.0 work650/spine.json
python -m frobgrid line R0650.0 20 work650/spine.json work650 --verify
python -m frobgrid assemble R0650.0 work650 result650.fis2 --factor
```

* `--digits` defaults to 34 for a standalone spine and 30 for a vertical. A combined build selects at least 34 for its spine. The spine retains the higher-precision full recurrence.
* `--fit-digits` defaults to **21** for vertical checks. Seven points per panel are separate from the Chebyshev training nodes. A check at a panel end within the pole-resolution tolerance moves to 1/97 or 96/97 of its logit interval. The line records those moves. Singular points themselves are never direct reference values.
* An unsuccessful fit triggers a higher precision attempt with different steps. A repeated residual stops further escalation. The code never reduces the requested accuracy automatically. The 19-digit R0650.0 diagnostic used an explicitly lower threshold and the same 120-bit coefficient storage. For that experiment run `build` with `--fit-digits 19`. The worst vertical fit and external surface accuracy are separate quantities.
* `--full` on a grid command disables sparse products for verticals. `--verify` adds a higher-precision unpruned vertical, then compares the two fits at 129 coordinates per panel. This test is sensitive to transport changes. Both fits share their training mesh. Test external points as well.
* `--factor` removes the known power of 2x′ from each decoded order before horizontal interpolation and restores it at the query. It requires a matching system export. The new format uses the header `FrobInt-Comb-2` so older readers will reject it. Omit the option for conventional `FrobInt-Comb-1` tables. Both are readable by the 2.7 Python, CLI and Mathematica interfaces.
* The spine and line commands can use a checked FF1 spine with matching input hashes. Existing FF1 vertical files lack the per-seed metadata required by the 2.7 assembler. Do not mix different generations of inputs. Use `--corner-cutoff UNIX_SECONDS` to select historical corner files by modification time. The stored boundary fingerprint must still match. A cutoff cannot recover a replaced or deleted file.

### Repeated scans

```python
import frobint as fi
from fractions import Fraction as Q

s = fi.CombSurface.load("R0650.0-factored.fis2")
xs = [Q(i, 100) for i in range(10, 99)]
zs = [Q(j, 100) for j in range(1, 100)]
grid = s.array_grid(xs, zs)
col = s.labels.index(("R0650.0", "-1"))
print(grid.shape, grid[0, 0, col])
values = s.at_grid(xs[:4], zs[:4])
print(values[0][0]["R0650.0"]["-1"])
```

Use a single loaded object for many calls. `.array_grid` tiles the matrix products. `.at_grid` reorders exact integer products along the shorter dimension. The returned grid can still be large, so send subsets of x′ if necessary. The double-precision path for factored surfaces reevaluates cancellation-prone entries with the reverse contraction order and wider arithmetic where available. Use `.at` or `.at_grid` for accuracy-sensitive work. A ball radius describes the final arithmetic and excludes transport, input and interpolation error.

## What changed in the solver

The native worker accepts multiple rational evaluation positions on a real Taylor step. It evaluates selected states by Horner's rule without transferring entire coefficient arrays to Python. Each bypass is constrained by the nearest requested sample and other poles. The complex path preserves the chosen side. For the SIDIS convention z′ + i0, B = 1 − z′ passes below the poles. The worker does not infer a value at a singular centre.

For 1/2 < Re(u) ≤ 1, the solver translates every integer polynomial exactly to the variable u − 1 and subtracts one from the rational centre before converting to the working precision. For example, near B = 1 the evaluation of (1 − B)²⁰ in expanded form loses many digits to cancellation. The translated polynomial is a single monomial. The worker caches both polynomial representations for one precision and one continuation. Powers of the step are shared across polynomials.

The accelerated grid and checked SIDIS paths enable an empirical sparse recurrence. In a completed predecessor block, only trailing products more than eight bits below working precision relative to that series' own peak can be discarded. Real and imaginary peaks are tracked separately. A strongly connected block can stop only after retained input terms arrive and a full local recurrence window becomes negligible. Large scale separations, unstable recurrences and cancellations still require validation. A synthetic delayed term at degree 94, a tiny amplified input, a near-endpoint pole of order 20 and both contour orientations are covered in [the tests](tests/test_grid.py).

## Measured results on the shared host

The comparisons use single-thread workers. Work totals sum elapsed times across workers. They are approximate core-hour equivalents. Elapsed time and load varied on the shared host. Separate verification, unsuccessful exploratory fits and the development experiments are excluded from the build-time totals. There is no full 32-system surface timing.

| Measurement | Previous | 2.7 release build | Improvement |
|---|---:|---:|---:|
| R0650.0 vertical 20 including fits | 649.0 s | 114.56 s | 5.67× |
| R0650.0 vertical 28 including fits | 650.0 s | 105.59 s | 6.16× |
| Same two verticals combined | 1,299.0 s | 220.15 s | **5.90×** |
| V0435.0 small-z′ branch, 21 points and two passes | 677.57 s | 335.06 s | **2.02×** |

The vertical comparison used fresh runs of the QCD FF1 driver on FrobInt 2.6.0rc2, the same FF1 horizontal vectors, D = 30, the same nine panels, the same training nodes and seven separate checks per panel. The optimized lines used 214 and 186 steps and bypassed 12 and 11 real poles. An additional D = 46 run with full products took 669.05 and 595.62 seconds. Comparing fitted polynomials at 129 points per panel gave maximum scaled differences of 1.72 × 10⁻²² against FF1 and 1.73 × 10⁻²² against those unpruned runs. [Release results](benchmarks/v27/lines-shipping.json) and [earlier timing](benchmarks/v27/lines.json) retain the separate costs.

The old small-z′ measurement comes from the FF1 log. On V0435.0, at z′ = 86689575/777671397173, two-pass agreement rose from 19.86 to **52.36 digits**. Agreement with the stored FS1 solution rose from 38.71 to **51.36 scaled digits**. The unchanged historical driver with only recentering reached 53.49 self-agreement digits at the endpoint in a 738.88 second run. The new full branch compares 643 coefficients at each of 21 nodes. See the [baseline](benchmarks/v27/edge-baseline.json) and [release replay](benchmarks/v27/edge-shipping.json). Both use the historical starting mask. These are numerical comparisons for fixed inputs.

### Small-z′ coverage

The [complete branch replay](benchmarks/v27/endpoints/summary.json) passed the 40-digit target for all **32 heavy systems** on each of 21 points of SR2_8o13 branch 1. This covers 349 assigned masters including the 280 classified as elliptic or singular in epsilon. There are 1,341 assigned Laurent orders per point, hence 28,161 assigned comparisons. Counting overlapping dependencies gives 202,503 comparisons. The weakest two-pass agreement was 46.093 digits on V0322.0. The weakest per-order agreement with the saved FS1 data was 42.670 scaled digits on R0637.0 at the smallest z′. Every run used the first two passes. Total elapsed time summed across single-thread runs was 2,308 seconds. A two-pass check tests numerical consistency under a fixed input convention. Physical starting constants can have larger errors.

Recheck the recorded reference fingerprints, schemas and result thresholds with `python benchmarks/endpoint_suite.py benchmarks/v27/endpoints --check-only`. Run with a fresh destination and without `--check-only` for a new integration. Each endpoint file contains per-node statistics and provenance, with no master values.

### Full 57-line grids

| System | Assigned masters / orders | Sum of 57 verticals | Horizontal input | Worst original vertical residual | Worst per-order discrepancy after factoring |
|---|---:|---:|---:|---:|---:|
| R0431.0 | 13 / 51 | 444.94 s | 24.39 s, new | 1.32 × 10⁻³⁵ | 3.44 × 10⁻²¹ |
| R0650.0 | 6 / 22 | 6,328.28 s | 694.60 s, reused FF1 | 9.95 × 10⁻²⁰ | 2.15 × 10⁻¹⁷ |

The R0650.0 verticals span 626 pole bypasses and 11,277 Taylor steps. The sum is **1.76 worker-hours** or **1.95** including the recorded historical horizontal cost. The previous 9.5 core-hour figure for this system was a projection based on two lines. No end-to-end speedup is inferred from that projection. The R0431.0 build took about 0.131 worker-hours, including the horizontal solve and initial file assembly.

Each factored surface was compared with 218 FS1 and 80 further FF1 points inside the domain. In total these checks cover 15,198 R0431.0 and 6,556 R0650.0 coefficients. FS1 and FF1 points use separate computations, with some shared inputs. The FS1 data helped select the representation. FF1 supplies an additional check. The worst per-order R0650.0 error against FF1 was 4.26 × 10⁻¹⁸ or less. The original unfactored R0650.0 surface had a worst per-order discrepancy of 2.43 × 10⁻¹⁶ against FS1. Its worst master-scaled discrepancy was 4.02 × 10⁻¹⁷. The corresponding factored per-order maximum was 2.15 × 10⁻¹⁷. A per-order discrepancy divides the absolute difference by max(1, magnitude of that reference order). The master metric uses the largest reference order of that master with the same unit floor.

**Limits of the R0650.0 fit.** Of 57 lines, 48 passed the 21-digit vertical test, six reached 20 and three reached 19. The 19-digit table is a diagnostic with a separately measured surface error. On line 53 the same panel gave 6.88 × 10⁻²¹ at D = 30 and D = 46. Some alternative polynomial orders passed the seven standard checks but failed 30 more probes. The original sampling mesh was retained. The factored representation improves interpolation across x′ and leaves the vertical fit classification unchanged. A later boundary update reduced the error of line 37 from 9.95 × 10⁻²⁰ to 5.88 × 10⁻²⁰. Both values exceed 10⁻²¹. The existing surface uses the original inputs throughout. [Line 53 tests](benchmarks/v27/panel53.json) and [line 37 replay](benchmarks/v27/boundary37.json) give details.

### Warm scan performance

| Factored surface | Complex128, 128 × 127 points | Speed vs same pairs in a batch | Multiprecision, 32 × 32 points | Speed vs scalar calls |
|---|---:|---:|---:|---:|
| R0431.0 | 35.83 ms | 13.90× | 573.77 ms | 6.03× |
| R0650.0 | 20.96 ms | 16.27× | 283.54 ms | 8.99× |

The double-precision figures are medians of five warm runs. Against 397 multiprecision samples per grid the maximum scaled errors were 1.14 × 10⁻¹⁴ and 2.11 × 10⁻¹⁴ or less, respectively. All 52,224 and 22,528 multiprecision results matched the scalar midpoints and radii on the 32 × 32 grids. Those timings are medians of three runs. Scan times exclude solving, fitting and opening the file.

## Reproduction and follow-up

```bash
python tests/test_grid.py
python benchmarks/edge.py replay.json --key V0435.0
python benchmarks/endpoint_suite.py new-endpoints --workers 2
python benchmarks/corpus.py --short --vertical --replay --out short.jsonl
python benchmarks/grid_gate.py R0650.0-factored.fis2 gate.json
python benchmarks/grid_scan.py R0650.0-factored.fis2 scan.json
python benchmarks/grid_precise.py R0650.0-factored.fis2 precise.json
```

The short comparison tested one ordinary point on each of 32 systems with 9,643 outputs including overlapping dependencies, reaching at least 49.93 scaled digits against FS1. A full endpoint replay uses the 21 points of branch 1 of SR2_8o13. The benchmark scripts need the original catalogue, saved references and machine-specific environment. The analytic subset of the tests runs without any SIDIS catalogue.

Before switching a live calculation, pin the input catalogue, compare a sample of new systems to independent references, and retain separate checkpoints for different precision targets. Extend the two-dimensional checks beyond these two systems, especially near pole intersections and zeros of Laurent coefficients. Budget separately for small-z′ extensions below 0.01 and for any boundary improvements. The projected 200 core-hours for all blocks has yet to be retimed with this version.
