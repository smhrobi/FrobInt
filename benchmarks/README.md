# Reproducing the FrobInt benchmarks

Run the scripts from the root of a clean checkout after [installation](../README.md#installation). Record the commit, processor, compiler and versions of FLINT, Python, python-flint, NumPy and the Wolfram kernel as applicable. Run without other CPU-intensive jobs where possible.

```bash
source .venv/bin/activate
export PYTHONPATH="$PWD/engine_py"
export FROBINT_PYTHON="$PWD/.venv/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python docs/manual/examples/accuracy.py
```

## General evaluator

[accuracy.py](../docs/manual/examples/accuracy.py) checks a dilogarithm, an elliptic period and a simple pole at 30, 60 and 120 requested digits. It times 11 calls after a warm-up and compares with separately evaluated formulas at 180 digits. These tests run without the C++ worker.

## Repeated integrals

Build the [native worker](../README.md#optional-c-worker) before the next tests. Both scripts check numerical differences. Repeat each script in a fresh process five times to reproduce the manual's aggregation.

```bash
python benchmarks/words.py
math -noinit -script benchmarks/words.m
```

- [words.py](words.py) compares a depth-three hypergeometric word at 23 points, including all four suffix states. A separate 5,000-point measurement compares multiprecision and complex128 output.
- [words.m](words.m) compares two words at 64 points, including a product of elliptic periods. The timings include exchange with an already running Python process.

For $B$ identical batches with direct time $D$, setup time $S$ and compiled query time $Q$, the estimated gain is $BD/(S+BQ)$. A warm speedup $D/Q$ only applies after preparation. On singular intervals, or if the product system is very large, use the general evaluator and time that workload separately.

The [machine-readable results](../docs/manual/results/measurements.json) are the original 2.7.0rc1 measurements. The recorded archive digest identifies the source snapshot used for those runs. GitHub generates separate archives for each commit.

## Independent tests and physics applications

The [GiNaC test](../tests/test_ginac.py) reports how many cases GiNaC evaluated. Only those cases enter the discrepancy statistics. The [older timing scripts](../bench/) cover word lengths up to eight.

The [SIDIS study](../GRID.md) and its [release records](v27/) cover continuation through several poles, small-$z'$ stability and two-dimensional interpolation. Recomputing these results requires the corresponding external input data. The [earlier measurements](../BENCHMARKS.md) and [2.6.0rc2 report](../SPEED.md) document earlier solvers and timings. Keep workloads, branches, initial conditions, output orders and precision fixed when comparing runs.
