# FrobInt changes

## 2.7.0rc1

- Sample multiple positions during a single rational continuation and evaluate selected components inside the C++ worker.
- Translate polynomial coefficients exactly near the endpoint before rounding to reduce cancellation.
- Build and resume two-dimensional SIDIS tables. Evaluate Cartesian grids at stored precision or in double precision.
- Compare repeated transports and report fit discrepancies by Laurent order. See [measurements and limitations](GRID.md).
- Add a [user manual](docs/FrobInt.pdf), runnable examples, Python packaging, a top-level Wolfram loader and test targets for the source distribution.

## 2.6.0rc2

- Compile supported iterated integrals on a regular final interval and save checked Taylor expansions.
- Reuse compiled line and surface representations from Python and Wolfram Language. See the [performance report](SPEED.md).

## 2.6.0rc1

- Introduce the optional C++ rational transport worker and the Python interface to the SIDIS systems. See the [initial benchmarks](BENCHMARKS.md).

## 2.5 and earlier

- Support matrix-valued periods and initial data in local Frobenius bases.
- Evaluate iterated integrals along paths, including algebraic letters, holonomic kernels, local series, symbolic reductions and differential systems.

The package evolved from FrobGGPL. These entries describe the development history. The first GitHub source snapshot is 2.7.0rc1.
