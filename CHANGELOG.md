# FrobInt changes

## 2.7.0rc1

- Sample multiple positions during a single rational continuation and evaluate selected components inside the C++ worker.
- Translate polynomial coefficients exactly near the endpoint before rounding to reduce cancellation.
- Build two-dimensional tables from a callable and evaluate Cartesian grids at stored precision or in double precision.
- Check repeated transports at all requested points and retry with higher precision if necessary. See [validation and timing](benchmarks/README.md).
- Add a [user manual](docs/FrobInt.pdf), runnable examples, Python packaging, a top-level Wolfram loader and test targets for the source distribution.

## 2.6.0rc2

- Compile supported iterated integrals on a regular final interval and save checked Taylor expansions.
- Reuse compiled line and surface representations from Python and Wolfram Language.

## 2.6.0rc1

- Introduce the optional C++ worker for rational differential equations.

## 2.5 and earlier

- Support matrix-valued periods and initial data in local Frobenius bases.
- Evaluate iterated integrals along paths, including algebraic letters, holonomic kernels, local series, symbolic reductions and differential systems.

The package evolved from FrobGGPL. These entries describe the development history. The first GitHub source snapshot is 2.7.0rc1.
