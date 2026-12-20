# FrobInt 2.6.0rc1 on N³LO SIDIS

These are historical 2.6.0rc1 results. See the [2.7.0rc1 study](GRID.md) and [2.6.0rc2 measurements](SPEED.md) for compiled scans and two-dimensional tests. The original source archive preserves the rc1 code.

Measured 19 December 2026 on a shared AMD EPYC 9534 host, one worker per computation, with other production jobs running. Timings are wall seconds or milliseconds. Treat individual speed ratios as indicative. [Raw records](benchmarks/results/) include inputs and boundary fingerprints, timing conventions below and per-system checks. The local project exports are required to reproduce the physics tests.

## Which integrals?

The QCD campaign manifest `FS1/work/jobs_roll_meta.json` lists 32 heavy systems. Intersecting their assigned outputs in `F1/work/assign.json` with `finite_needs.tsv` gives **349 distinct masters**. All required orders were present at the tested nodes. [Inventory](benchmarks/results/targets.tsv) records the inclusive order range for each.

| Project label | Distinct masters | Laurent coefficients |
|---|---:|---:|
| elliptic / eps-singular | 280 | 1,110 |
| square-root | 58 | 194 |
| unscanned | 10 | 32 |
| rational | 1 | 5 |
| Total | 349 | 1,341 |

The first row is the closest match to the reported group of about 300. The labels describe different things. `FI1/classes.tsv` flags K3 blocks in 12 of these systems, which together own 150 masters. A master in such a system can be algebraic or belong to another block. The distribution includes coupled elliptic, cubic and K3 sectors. No claim is made that all 280 have K3 geometry.

## New solves from the boundary

The comparison uses production FS1's moving-basis adapter and the original FrobInt 2.5 evaluator at 40 requested digits versus 2.6 with its precision and step-size repeat enabled. Both start at (8/13, 2/7) and return the full decoded output retained by the adapter. Both systems contain K3 blocks. No stored target values enter the new solver.

| System | Outputs (masters / coefficients) | FrobInt 2.5 | Checked 2.6 | Repeat 2.6 | Speedup on first run | Minimum scaled digits versus 2.5 |
|---|---:|---:|---:|---:|---:|---:|
| R0431.0 | 37 / 143 | ≈19.12 s | 1.393 s | 1.375 s | 13.7× | 45.991 |
| R0650.0 | 151 / 484 | ≈145.34 s | 13.648 s | 12.885 s | 10.6× | 51.968 |

The old timing sums the rounded system construction, segment input, engine and decode timers, excluding imports and a small gap for initialising the basis at P. For R0650.0 these stages took 96.3, 12.9, 36.1 and 0.04 seconds. Much of the gain comes from bypassing the moving-basis construction. The new timer includes catalogue construction through decode. The methods have different guard precision policies. Single transports took 0.573 and 5.852 s in the first run. Checked solves are the default. See [R0431.0](benchmarks/results/R0431.0.json), [R0650.0](benchmarks/results/R0650.0.json) and the [repeats](benchmarks/results/repeat/).

**Coverage check.** For all 32 systems the solver reproduced the historical point (8/13, 20092326051/72744693431) with 35 digits requested. The 9,643 comparisons include shared dependencies counted in each system. The minimum scaled agreement was 49.931 digits, the minimum master-scaled agreement 50.126. The [first run](benchmarks/results/verified.jsonl) took 87.55 s summed over systems and the [repeat](benchmarks/results/repeat/verified.jsonl) 89.05 s. The same equations, boundary hashes and scores were obtained even as some live reference files grew. This is a **short path** with 30 one-step and two two-step final solves.

**Harder paths.** In an earlier [route experiment](benchmarks/results/route_experiment.jsonl), grouping real poles when clear of off-axis roots reduced the 779-state V0435.0 solve from 87 to 24 steps, about 1,106 to 403 seconds, at z′ = 321709829461/765480786533. Agreement with the stored endpoint was 56.54 scaled digits. The [earlier timings](benchmarks/results/early_routes.jsonl) preceded final strengthening of the series tail check. A fresh difficult crossing can still take minutes. V0435.0 is a mixed system with cubic and elliptic blocks.

## Stored expansions and repeated work

For the first two files x′ = 8/13 and z′ runs from 2/7 to 321709829461/765480786533. Both coordinates vary for P01. See [domains](FAST.md#prepared-examples-in-the-working-copy). Each row measures 100 distinct interior points after opening the file and evaluating one endpoint. The median and p95 refer to a complete in-process `MasterSet.at` evaluation per point, including decoding and chart selection. They exclude loading, JSON formatting and disk output. Endpoint agreement compares every output at the terminal node against stored FS1 node values. Each interior query also checked the complete output schema.

| Snapshot | Coefficients | Load and setup | Median | p95 | Endpoint scaled digits |
|---|---:|---:|---:|---:|---:|
| [elliptic280.fis](benchmarks/results/elliptic_scan.json) | 1,110 | 7.67 s | 23.92 ms | 53.88 ms | 51.39 |
| [SR2_8o13_first.fis](benchmarks/results/packed_scan.json) | 1,341 | 8.83 s | 26.81 ms | 54.11 ms | 51.39 |
| [P01_oblique.fis](benchmarks/results/oblique_scan.json) | 1,341 | 2.68 s | 33.28 ms | 42.08 ms | 48.35 |

The first two packs occupy 102.0 and 115.4 MB on disk and took about 0.88 and 1.00 GiB peak RSS respectively. The [unpacked reader](benchmarks/results/scan.json) for the full set took 41.77 s to initialise and 28.18 s on its first point, then 31.58 ms median. The snapshots reuse the team's already computed expansions. Their upstream integration cost is separate.

**Equal-output test against the FS1 production reader.** Both returned the full decoded masters without optional error propagation. In [56 interior comparisons](benchmarks/results/equal.jsonl), including both sides of z′ = 5/13 for R0650.0, minimum agreement was 44.87 scaled digits.

| System | Production median | 2.6 median | Speedup |
|---|---:|---:|---:|
| R0431.0 | 18.23 ms | 2.58 ms | 7.05× |
| R0650.0 | 42.54 ms | 6.39 ms | 6.66× |
| V0435.0 | 65.18 ms | 7.61 ms | 8.57× |

[Selecting only assigned masters](benchmarks/results/projected.jsonl) further reduces the work, so that comparison uses different output counts. Four [off-grid checks](benchmarks/results/holdout.jsonl) compared the accelerated reader with **fresh solves** at the same historical boundary choices. All 169 coefficients agreed to at least 51.98 scaled digits, including R0650.0 on both sides of a singular centre.

**New expansions from the equations.** For 5,000 distinct rational points on the two pole-free intervals, mean times per point were 0.803 ms (13 masters, 51 orders) and 0.673 ms (6 masters, 22 orders). The respective creation and save times were 1.86 s and 13.01 s with the closure already available. Loads took 0.152 s and 0.063 s. An interior comparison in each interval against the original 2.5 solves above gave 45.991 and 55.792 scaled digits. These are small projected outputs.

## Precision and boundary sensitivity

Scaled digits are \(-\log_{10}\max |v-r|/\max(1,|r|)\), with the maximum taken over the per-coefficient ratios. Master-scaled scores divide by the largest reference magnitude over orders of each master when nonzero. These checks assess agreement with the supplied reference. Both methods share the physical input, transformations and normalisation.

In an earlier, longer comparison, R0404.0, R0609.0, R0613.0 and R0637.0 showed **22–23 digits** of agreement using the then-current data. Restoring the historical selection of boundary components brought this to **61–65 digits**. [Boundary replay](benchmarks/results/boundary_replay.json) records both results. The historical replay filters corner files by the reference start time and checks the recorded coverage count and missing-component list. File timestamps can change. For archival use, preserve the actual input data with the recorded checksums.

The [boundary inventory](benchmarks/results/boundaries.jsonl) found 22 of 32 systems with at least one unpatched component in use. The largest quoted raw absolute error was 0.00321 for V0434.0, whose boundary magnitude was about 9,703. R0431.0 had no such components. R0650.0 had 108 of 556 with maximum quoted error \(3.87\times10^{-22}\).

The [sensitivity experiment](benchmarks/results/sensitivity.jsonl) uses two signed variations of the quoted raw errors, seeds 11 and 23, under the same linear system. It uses the current boundary selection and the short comparison point. The table shows the larger of the two maximum changes divided by the nominal per-coefficient scale. Each probe is a numerical experiment, without any guarantee of capturing the worst case.

| System | Largest scaled response |
|---|---:|
| V0434.0 | 3.30 × 10⁻⁷ |
| V0448.0 | 4.32 × 10⁻⁸ |
| R0614.0 | 1.11 × 10⁻⁹ |
| R0671.0 | 7.23 × 10⁻¹¹ |
| R0637.0 | 2.23 × 10⁻¹³ |
| R0650.0 (control) | 3.53 × 10⁻²⁴ |

For V0434.0 the largest change was in the finite term. Better input values for V0434.0 and V0448.0 should take priority when higher accuracy is required. The precision target supplied to the solver governs numerical integration. It cannot repair a low-precision start.

## Reproduction

Follow [the build guide](FAST.md). Use a fresh output directory and set `FROBINT_CANON26` to the local campaign. The integration checks read trusted project data. The original-run measurements also require the original FrobInt 2.5 source and the FS1 production adapter. The scripts intentionally use distinct output paths for references. The argument 36 to `original.py` becomes a request for 40 digits under the adapter's four-digit increment.

```bash
python tests/test_fast.py -v
python tests/test_sidis.py -v
python benchmarks/inventory.py trial/inventory
python benchmarks/corpus.py --short --replay --out trial/verified.jsonl
python benchmarks/stores.py --reference --full --n 18 --out trial/equal.jsonl R0431.0 R0650.0 V0435.0
python benchmarks/holdout.py trial/holdout.jsonl
python benchmarks/sensitivity.py trial/sensitivity.jsonl
python benchmarks/scan.py trial/scan.json local/elliptic280.fis

mkdir -p benchmarks/ref
old=/path/to/FrobInt-2.5/engine_py
PYTHONPATH="$old" python benchmarks/original.py R0431.0 8/13 2/7 8/13 321709829461/765480786533 36 benchmarks/ref/r431-40
PYTHONPATH="$old" python benchmarks/original.py R0650.0 8/13 2/7 2787186573/5269733200 2/7 36 benchmarks/ref/r650-40
python benchmarks/measure.py 431 trial/measured --count 5000
python benchmarks/measure.py 650 trial/measured --count 5000
```

The scan accepts a pack created by `sidis.py pack` in place of the local example. The local results cover two segments and selected other paths. Tests of new direct solves over all two-dimensional kinematics, singular limits, all production routes and propagated errors across the full calculation remain open. No live production jobs were replaced.

[Regression record](benchmarks/results/regression.log) covers 242 existing Python checks including 16 cross-engine comparisons, plus 115 GiNaC word comparisons. GiNaC left five other cases unevaluated. All evaluated comparisons passed. [Twelve fast solver checks](benchmarks/results/final_fast.log) and [six SIDIS integration tests](benchmarks/results/final_sidis.log) also passed. The Mathematica interface is unchanged and was not tested in this run.
