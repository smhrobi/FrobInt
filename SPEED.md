# FrobInt 2.6.0rc2 · Repeated integrals and N³LO SIDIS

The fastest path depends on whether you need a new integral, a scan of a known line or an interpolation in two variables. The [build guide](FAST.md) covers installation and the general evaluator. The [original benchmark report](BENCHMARKS.md) explains the master assignments, starting values and 2.5 comparisons. [Raw rc2 records](benchmarks/rc2/) include the timings and validation results.

## Repeating the line benchmarks

For standalone integrals, skip to [Python and Mathematica examples](#new-words-in-python-and-mathematica). The SIDIS measurements use external data. For the line example below, place the corresponding stored expansion and compiled line in a local directory named `local/`. Install the dependencies described in [FAST.md](FAST.md) and run from the project root.

```python
from fractions import Fraction as Q
import frobint as fi
from flint import ctx

line = fi.SpectralLine.load("local/elliptic280.fic", expected="local/elliptic280.fis")
points = [("8/13", Q(3,8) + Q(j,100000)) for j in range(500)]
values = line.at(points[0])
g, k = line.labels[0]
with ctx.workdps(35):
    print(g, k, values[g][k])
fast = line.array(points)
print(fast.shape)  # (500, 1110)
```

- `.at` returns complex python-flint values indexed by master and Laurent order. The order keys are strings. Use sufficient precision for subsequent arithmetic. `.array` returns a NumPy complex128 matrix with columns in `.labels` order. Use it for scans that tolerate double precision. Chunk large scans to control memory.
- Use rational numbers, integers or strings for coordinates. Supply points exactly on the designated line or inside the rectangle. Extrapolation is refused.
- The optional `expected` argument checks the SHA-256 of the supplied expansion. It also enables lazy fallback to that file in small excluded neighborhoods around singular centres. Loading that original for the first time can take several seconds and about a gigabyte of memory. Without the source, such points raise an exception.
- To check against live SIDIS inputs as well, run `python engine_py/sidis.py query local/elliptic280.fic 8/13 3/8 --source local/elliptic280.fis --verify`. This reads the original store. For direct rectangles and the 57-line surface use `python engine_py/sidis.py query FILE X Z --verify`. Rebuild if sources or starting values change. Use trusted files.
- The fast line covers x′ = 8/13 and z′ from 2/7 to 321709829461/765480786533. The guard extends 2⁻²⁰ on either side of six centres in the unit line parameter. Avoid the exact singular points, including z′ = 1/3 and 5/13. The original store can also lose accuracy very close to a centre. In the 349-master test at 5/13 + 10⁻⁹ the fallback reproduced the original midpoints and radii exactly, but the balls alone limited the comparison to about 28 scaled digits.

## New words in Python and Mathematica

Compile an iterated integral once, then evaluate the whole regular final leg of the path. This example returns log²(1 + x)/2.

```python
import frobint as fi
w = fi.compile_words([], [fi.rat(-1)], fi.word_rows([0, 0]), [0, 1], digits=40, selected=[2])
print(w.at("1/2")[0])
print(w.many(["1/4", "1/2", "3/4"]))
w.save("example.fiw")
restored = fi.WordExpansion.load("example.fiw")
print(restored.array(["1/4", "1/2", "3/4"]))
```

`selected` uses zero-based state indices. The compiler differentiates products of supported atoms and lifts them to a rational system. It keeps two checked integrations for comparison during compilation and saves the higher-precision Taylor coefficients for the requested outputs. Inputs have the [same restrictions as fast_evaluate](FAST.md#other-iterated-integrals). An earlier leg may detour around poles. The final interval must be ordinary and free of crossings. Use `evaluate` for singular endpoints, general quotients, local Frobenius data, or cases with excessive lifted dimension.

Run from the root of the source tree in a fresh Mathematica kernel after building the native worker. The second example requires the optional prepared SIDIS line.

```wl
dir = Directory[];
$FrobIntPython = FileNameJoin[{dir, ".venv", "bin", "python"}];
Get[FileNameJoin[{dir, "mathematica", "FrobInt.wl"}]];
h = FrobIntCompile[{{ker[EllipticK[t]], ker[EllipticK[t]], -1}, {-1,-1}},
                   {t, 1/4, 3/4}, "Digits" -> 35];
FrobIntAt[h, {1/3, 1/2, 2/3}]
FrobIntClose[h];
s = FrobIntOpen[FileNameJoin[{dir, "local", "elliptic280.fic"}]];
Take[s["Columns"], 2]
FrobIntAt[s, {{8/13, 3/8}, {8/13, 39/100}}, {1, 2}]
FrobIntClose[s];
FrobIntQuit[];
```

`FrobIntAt` takes a list of exact integer or rational coordinates for words, or a list of exact pairs for SIDIS. The optional column list is one-based. Without it, words come back in the requested order including duplicates. Save words with `FrobIntSave[h, path]` and reload with `FrobIntOpen[path]`. For line fallback use `FrobIntOpen[file, original]`. A handle lives only in the current Python worker. All writers require a new output path. The notebook interface returns decimal midpoints with nominal display precision. For error diagnostics retain the Python values.

| General test | One-time compilation | Repeated original calls | Reused expansion | Warm speedup |
|---|---:|---:|---:|---:|
| [Python, 23 points, 40 digits](benchmarks/rc2/words.json) | 59.7 ms | 82.1 ms | 1.14 ms | 71.7× |
| [Mathematica, 64 points, 35 digits](benchmarks/rc2/words-wl.json) | 400 ms | 642 ms | 5.31 ms | 121× |

The [Python test](benchmarks/words.py) uses a third-order hypergeometric period with parameters (1/2, 1/2, 1/2, 1, 1) twice in a word with a rational letter. The maximum absolute difference over four outputs was 3.05 × 10⁻⁵¹ or smaller. The [Mathematica example](benchmarks/words.m) uses two words including two elliptic letters, with a maximum midpoint difference of 1.87 × 10⁻³⁷. It includes notebook process communication and compares the median of three original scans against five calls to the compiled batch interface. Compilation can outweigh the gain for a small number of points.

## SIDIS results on lines

The campaign contains 349 assigned masters in 32 heavy systems. The closest match to the reported group of about 300 is the 280 tagged `elliptic / eps-singular`. The 12 systems containing K3 blocks own 150 masters. These groups overlap and have different definitions. See the [inventory](benchmarks/results/targets.tsv).

| Source | Masters / coefficients | Original median | Compiled median | Double batch per point | Comparisons | Worst scaled digits, high precision |
|---|---:|---:|---:|---:|---:|---:|
| [elliptic280](benchmarks/rc2/elliptic280.json) | 280 / 1,110 | 22.28 ms | 3.13 ms | 98.0 µs | 197 | 32.07 |
| [SR2_8o13_first](benchmarks/rc2/SR2_8o13_first.json) | 349 / 1,341 | 25.90 ms | 3.66 ms | 114 µs | 197 | 32.07 |
| [P01_oblique](benchmarks/rc2/P01_oblique.json) | 349 / 1,341 | 37.65 ms | 2.37 ms | 274 µs | 167 | 35.19 |
| [R0431.0](benchmarks/rc2/R0431.0-line.json) | 13 / 51 | 0.856 ms | 0.215 ms | 16.3 µs | 137 | 39.78 |
| [R0650.0](benchmarks/rc2/R0650.0-line.json) | 6 / 22 | 0.714 ms | 0.153 ms | 15.2 µs | 137 | 39.79 |

Each row compares a saved `.fis` or `.fi` against its compiled `.fic` at the same 100 interior points. The checks include endpoints, additional random points and probes near centre exclusions where applicable. The double timings are medians of three warm 1,024-point batches, excluding file opening, input construction, JSON printing and consumer code. The worst scaled double discrepancy across the five rows was 2.74 × 10⁻¹⁵. The measurements use the prepared [intervals](FAST.md#prepared-examples-in-the-working-copy).

Compiling the first three files took 29.7, 33.1 and 5.60 seconds from existing stores. The 280-master file shrank from 102.0 MB to 4.09 MB. Loading fell from 8.11 to 0.192 seconds. The 349-master vertical and oblique files open in 0.229 and 0.045 seconds. These times exclude computing the original stores and checking live inputs.

The compiler approximates decoded outputs using piecewise Chebyshev polynomials. It tries a smooth panel, then subdivides failed fits and uses log distance on either side of troublesome centres. Systems with the same partition share matrix products. The scalar path contracts fixed-point integer coefficients with FLINT. The batch path uses double-precision polynomial matrices. Independent sampling tests convergence empirically. A very narrow feature between samples could still escape detection.

## Direct solves from the boundary

The native C++ solver visits strongly connected components in dependency order, skips unused real or imaginary channels and groups terms with a shared denominator when that reduces polynomial products. For a common denominator D and group denominator Dg, it forms the sum of numerator products within the group before multiplying by D/Dg. Large systems also compare candidate step sizes by estimated series work. Checks repeat the solve with higher order and precision.

| System containing K3 | Full masters / coefficients | FrobInt 2.5 with FS1 adapter | rc1 | rc2 | 2.5 / rc2 | Scaled digits vs 2.5 |
|---|---:|---:|---:|---:|---:|---:|
| [R0431.0](benchmarks/rc2/reductions/R0431.0.json) | 37 / 143 | ≈19.12 s | 1.393 s | 0.976 s | 19.6× | 45.99 |
| [R0650.0](benchmarks/rc2/reductions/R0650.0.json) | 151 / 484 | ≈145.34 s | 13.648 s | 6.075 s | 23.9× | 51.97 |

Both comparisons request 40 digits and include system setup through decoding. The 2.5 timer sums rounded adapter stages. Bypassing the moving-basis setup accounts for a large part of that gain. See [timing details](BENCHMARKS.md#new-solves-from-the-boundary). Direct solves return dependencies as well as assigned masters. Building the two ordinary expansions with saving took 1.28 and 6.21 seconds. Longer Taylor steps raised the cost of raw `.fi` lookups to 1.54 and 0.82 ms in the 5,000-point test. For repeated lookups, use `.fic`. The line tests above use the earlier saved `.fi` snapshots.

All [32 systems](benchmarks/rc2/verified.jsonl) reproduced the historical short-path point at (8/13, 20092326051/72744693431) with a 35-digit request. Total measured time fell from 87.55 to 52.63 seconds. The minimum agreement over 9,643 comparisons was 49.93 scaled digits, counting shared dependencies once per system. On [two longer paths](benchmarks/rc2/crossings.jsonl) ending at z′ = 321709829461/765480786533 the times fell from 35.0 to 23.3 seconds for V0324.0 and from 403 to 280 seconds for V0435.0. That 779-state system still takes minutes to integrate across poles.

## Two-dimensional evaluations

```python
import frobint as fi
patch = fi.TensorPatch.load("local/R0650.0.fip")
print(patch.labels[0], patch.at(("3/5", "3/10")))
print(patch.array([("3/5", "3/10"), ("5/8", "7/23")]).shape)  # (2, 22)
surface = fi.CombSurface.load("local/R0597.0.fis2")
values, changes = surface.at(("7/10", "3/8"), details=True)
```

| Prepared table | Masters / coefficients | Build | Median `.at` | Batch per point | Validation |
|---|---:|---:|---:|---:|---|
| [R0431.0.fip](benchmarks/rc2/R0431.0-rectangle.json) | 13 / 51 | 15.26 s | 0.952 ms | 18.1 µs | ≥36.21 scaled digits on three diagonals |
| [R0650.0.fip](benchmarks/rc2/R0650.0-rectangle.json) | 6 / 22 | 148.51 s | 0.738 ms | 15.4 µs | ≥36.27 scaled digits on three diagonals |
| [R0597.0.fis2](benchmarks/rc2/surface.json) | 14 / 34 | 152.54 s | 3.32 ms | [24.1 µs](benchmarks/rc2/surface-batch.json) | 1.94 × 10⁻¹⁷ worst master-scaled difference on 61 held-out points |

**Direct K3 rectangles.** Both cover 29/50 ≤ x′ ≤ 16/25 and 2/7 ≤ z′ ≤ 8/25. The requested interpolation accuracy is 22 digits. The builder solves the horizontal system once in each required direction with all states retained. These expansions seed 30 vertical solves at rational nodes near Chebyshev nodes. The tensor fit uses the actual horizontal nodes and 26 vertical nodes. Four newly computed verticals supply 28 checks. The benchmark separately compares three direct diagonal integrations at (3/5, 3/10), (5/8, 7/23) and (7/12, 11/35). All paths share the underlying equations and boundary values. Timings use 150 scalar points and a 1,000-point batch. Double batches differed from scalar output by at most 1.07 × 10⁻¹⁵ on the sampled points. Use small regular regions with no singularities. The builder tests sampled paths and cannot exclude an unseen singular curve between them.

**Existing 57-line FS1 grid.** R0597.0 is a separate system without a K3 block. It was the only completed grid present during this experiment. Its surface covers 1/10 ≤ x′ ≤ 49/50 and 1/100 ≤ z′ ≤ 9999/10000 in nine vertical intervals. Construction time starts with the existing FS1 stores. It fits Chebyshev series in logit z′, then uses barycentric interpolation in logit x′ at the actual 57 nodes. The 21-digit vertical tolerance is a check on the line fits only. The optional `changes` compares 57 and 29 nodes and costs 4.87 ms total per point in a separate 220-point test. The 4,096-point double batches used five runs. Over 476 comparisons against the scalar evaluator, the maximum scaled discrepancy was 1.05 × 10⁻¹⁴. The original implementation also computes extra outputs, so its five timings in the record describe a different workload.

## Precision, scope and reproducibility

Scaled error is the largest |computed − reference| / max(1, |reference|) over the compared coefficients. Scaled digits are −log₁₀ of this number. For master-scaled comparisons the denominator is the largest magnitude among the reference orders of that master. No comparison establishes a uniform approximation bound or the precision of the physical answer. The scalar radii do not include fit errors, branch ambiguities or all boundary errors. In a [boundary sensitivity test](BENCHMARKS.md#precision-and-boundary-sensitivity), varying the uncertain starts for V0434.0 changed a result by 3.30 × 10⁻⁷ on the stated scale. Keep the original data and check precision before using a cancellation-sensitive observable.

Measurements were made on a shared AMD EPYC 9534 host on 19 December 2026 using one worker per job and single-threaded BLAS. The host also ran other production jobs. Timings are indicative. The release includes the [accelerator test record](benchmarks/rc2/tests.log), [general Python regressions](benchmarks/rc2/regression.log), [new Mathematica tests](benchmarks/rc2/tests-wl.log) and [original Mathematica regressions](benchmarks/rc2/regression-wl.log). Run from the source directory after the [build](FAST.md#build-from-source). Example output paths must be unused.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p trial2
python tests/test_fast.py
python tests/test_compiled.py
python benchmarks/words.py trial2/words.json
# Optional Mathematica tests. Set FROBINT_PYTHON to a working Python executable.
math -noinit -script tests/test_mma_fast.m
math -noinit -script benchmarks/words.m

# Requires canon26 and matching local stores for the snapshot tests.
export FROBINT_TEST_STORES="$PWD/local"
python tests/test_sidis.py
python tests/test_compiled.py
python benchmarks/corpus.py --short --replay --out trial2/short.jsonl
python benchmarks/corpus.py --replay --out trial2/crossings.jsonl V0324.0 V0435.0
python engine_py/sidis.py compile local/elliptic280.fis trial2/line.fic
python benchmarks/spectral.py local/elliptic280.fis trial2/line.fic trial2/line.json
python benchmarks/rectangle.py R0431.0 trial2/one.fip trial2/one.json
python benchmarks/rectangle.py R0650.0 trial2/two.fip trial2/two.json
python engine_py/sidis.py surface R0597.0 trial2/grid.fis2
python benchmarks/surface.py trial2/grid.fis2 trial2/grid.json
python benchmarks/surface_batch.py trial2/grid.fis2 trial2/batch.json
```

Use the [original comparison procedure](BENCHMARKS.md) to create 2.5 references and run `benchmarks/measure.py`. The historical replay depends on the boundary file timestamps and recorded component masks. Build the first three lines with the default 32 digits and 52 nodes, and the two `.fi` lines with `--digits 35 --nodes 56`. See [packing instructions](FAST.md#build-a-projected-file-from-existing-fs1-expansions) for raw FS1 inputs. The rectangle CLI equivalent is `python engine_py/sidis.py rectangle R0431.0 trial2/patch.fip 29/50 16/25 8/25 --nx 30 --nz 26 --digits 22`. Set `--print-digits 22` for a rectangle query or `--print-digits 16` for the R0597.0 surface. Printed digits are a formatting choice.

Full two-dimensional coverage of all 32 heavy systems, singular limits and validation of the final SIDIS observable remain open. Direct solves, compiled evaluations and production jobs are separate operations. This working copy does not replace the running campaign.
