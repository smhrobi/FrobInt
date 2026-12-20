# Contributing to FrobInt

Use a branch for each change. Keep calculation inputs small enough to share and review. For a numerical issue, include a complete reproducer and the expected value or identity whenever possible.

1. State the FrobInt version and commit, operating system, Python, python-flint, FLINT and Wolfram versions, and whether the native worker was used.
2. Specify the letters or equations, initial vector, exact waypoints, branch prescription, precision and order in the regulator.
3. Give the observed result and a comparison with a known value or a higher-precision calculation. State whether discrepancies are absolute, relative or scaled by a unit floor.
4. For performance results, report the machine, batch size, repeat count, output precision, setup time, query time and independent checks.

## Before opening a pull request

Install the dependencies using the [quick start](README.md#installation). Run `make check` for changes to the general evaluator. For changes to the native solver, also run `make check-native` and `make benchmark`. For the Wolfram interface, run `make check-wolfram` and, if the native worker is available, `math -noinit -script tests/test_mma_fast.m`.

Add an analytic or independently verified regression case when changing numerical behaviour. Include a point near a singularity or a cancellation when that is the reason for the change. Keep reference generation separate from the implementation being checked.

Do not commit credentials, private physics inputs, generated tables, working environments or machine-specific paths. Use synthetic data for public regressions. The optional SIDIS files stay outside version control.
