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

The [original timing series](../docs/manual/results/measurements.json) gives the five runs behind pages 16–17. The [additional checks](../docs/manual/results/checks.json) record a separate run of the Python word and the two examples below, including script digests. Wall times depend on the machine and other jobs.

### Independent check of the period

For $F(t)={}_3F_2(1/2,1/2,1/2;1,1;t)$, the script separately compiles the letter $F'(t)$ and integrates it from $1/4$ to each of the 23 endpoints. It evaluates $F(t)-F(1/4)$ using [Clausen's identity, DLMF 16.12.2](https://dlmf.nist.gov/16.12.E2) with $a=b=1/4$.

$$
F(t)={}_2F_1(1/4,1/4;1;t)^2.
$$

This check runs outside the timing loops. The largest observed absolute discrepancy was below $9.57\times10^{-70}$. The formula checks the period and derivative integration. The depth-three word has a separate comparison against direct evaluation. Both checks use FLINT arithmetic.

## Cancellation and interpolation

~~~sh
python docs/manual/examples/endpoint.py
python docs/manual/examples/rectangle.py
~~~

| Script | Measurement | Reference |
|---|---|---|
| [endpoint.py](../docs/manual/examples/endpoint.py) | Median of five checked batches after one warm-up, 80 endpoints, 40 requested digits. Requires the native worker. | Exact antiderivative of $(1-t)^{-20}$ evaluated at rational points. Maximum relative discrepancy below $1.26\times10^{-61}$. |
| [rectangle.py](../docs/manual/examples/rectangle.py) | One 24 by 24 fit, then the median of seven warm array queries on 4,225 points. Requires only the Python installation. | FLINT's dilogarithm at $xy$ compared with interpolation of $-G(0,1;xy)$. Maximum absolute discrepancies below $1.66\times10^{-22}$ for `at` and $4.45\times10^{-16}$ for `array`. |

Reference calculations are outside the timed regions. The rectangle script converts the reference to machine precision for the array comparison. The measured discrepancies apply to the sampled points. They do not certify a uniform interpolation error.

## Additional comparisons

The [GiNaC test](../tests/test_ginac.py) reports how many cases GiNaC evaluated. Only those cases enter the discrepancy statistics. The [older timing scripts](../bench/) cover word lengths up to eight.
