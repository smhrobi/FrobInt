# Fast evaluation and interpolation

[Installation](README.md#optional-c-worker) · [Examples](docs/manual/examples/) · [Timing and accuracy](benchmarks/README.md)

Choose the method according to what changes between queries.

| Task | Python entry point | Native worker |
|---|---|---|
| Solve a rational system at many real positions | `RationalLine.checked_sample` | Required |
| Integrate a supported word once | `fast_evaluate` | Required |
| Reuse one word on a regular final interval | `compile_words`, then `many` or `array` | Only when compiling |
| Fit a function on a line or rectangle | `SpectralLine.build` or `TensorPatch.build` | Only if the source needs it |
| Evaluate many Cartesian grids in the open unit square | `CombSurface.build`, then `at_grid` or `array_grid` | Only if the source needs it |

The [general evaluator](README.md#installation) runs with a Python installation alone. For development, you can use the source modules directly from the repository root with `export PYTHONPATH="$PWD/engine_py"` after installing [the dependencies](requirements-fast.txt). For native calls, build the executable and set `FROBINT_LINE` as shown in the [build instructions](README.md#optional-c-worker).

## Rational systems

Enter a matrix row as a list of triples `(column, numerator, denominator)`. Column numbers begin at zero. Polynomial coefficients run from the constant term upwards. This example solves $y'=y/[2(1+t)]$ with $y(0)=1$. At $t=1$ the result is $\sqrt{2}$.

~~~python
from fractions import Fraction as Q
from flint import ctx
import frobint as fi

rows = [[(0, ["1/2"], [1, 1])]]
with fi.RationalLine.from_matrix(rows, selected=[0]) as line:
    batch = line.checked_sample([1], 0, [Q(1, 3), Q(1, 2), 1], digits=40)
with ctx.workdps(45):
    print(batch.values[1][0])
print(len(batch.passes))
~~~

- `checked` solves for one endpoint and returns a run plus the number of matching digits. `checked_sample` checks the selected states at each requested position and returns values keyed by exact coordinates and row indices.
- The worker reuses steps for points in the same direction. It translates polynomial coefficients about each centre before rounding them. See the [pole example](docs/manual/examples/endpoint.py) for a case with severe cancellation.
- The comparison uses $|u-v|/\max(1,|v|)$. The solver changes precision and step ratio between passes. If necessary, `checked_sample` retries without pruning small terms. A failed comparison raises `ArithmeticError`. Pass `sparse=False` to disable pruning throughout.
- For `RationalLine` specify `side=1` to detour above a real pole or `side=-1` to go below. Use regular endpoints. Check the desired branch separately and verify input values. Agreement between runs cannot detect all shared errors.

## Words and periods

~~~python
import frobint as fi

rows = fi.word_rows([0, 0])
w = fi.compile_words([], [fi.rat(-1)], rows, [0, 1], digits=40, selected=[2])
print(w.many(["1/4", "1/2", "3/4"]))
~~~

The selected state gives $\log^2(1+t)/2$. For a single endpoint use `fi.fast_evaluate([], [fi.rat(-1)], rows, [0, 1], digits=40)`. The [period example](benchmarks/words.py) includes a third-order equation and an independent formula for its solution.

The native solver differentiates products and builds the states reachable from the requested primitives. It supports regular real rational paths, rational coefficients, powers with positive initial bases, and nonnegative powers of matrix entries, adjoint entries and scalar holonomic derivatives. The default limit is 10,000 states. For singular base points, local series, inverse entries or general quotients, use `fi.evaluate`. Compilation requires a pole-free final interval.

## Interpolation

The [rectangle example](docs/manual/examples/rectangle.py) computes $-G(0,1;xy)$ from exact input fractions. Its callback accepts `(x, y)` and returns a mapping of output names to orders to FLINT `acb` values. Keep labels consistent across all points.

| Representation | Input and accuracy checks |
|---|---|
| `SpectralLine.build(source)` | Supply rational coordinate pairs `source.start` and `source.end` and a method `source.at(point)`. Optional `centres` mark excluded positions as fractions of the segment. Evaluate directly in the excluded regions. |
| `TensorPatch.build(function, xrange, zrange)` | Fit a smooth rectangle and compare with the callback at 28 additional positions. Increase `nx` and `nz` or subdivide if the fit fails. |
| `CombSurface.build(function, xs, intervals)` | Use at least three increasing nodes strictly inside $(0,1)$ and vertical intervals inside the same range. Seven extra positions check each vertical fit. Test interpolation at independent horizontal coordinates as well. |

For a surface, `factored(powers)` removes a known $(2x)^k$ dependence per output before interpolation and restores it when querying. Supply one integer exponent per label. Always recheck the result at independent positions.

Use `at` for a single multiprecision result, `array` for NumPy `complex128` batches and the corresponding grid methods for Cartesian products on `CombSurface`. Increasing output precision cannot fix a poor fit. Use `ctx.workdps` for subsequent high-precision arithmetic and separate processes for concurrent work.

## Save and reopen

The [Python round-trip example](docs/manual/examples/reuse.py) saves a compiled word, reopens it and checks the result. Use `save(path)` and the class method `load(path)` for compiled words (`.fiw`), lines (`.fic`), rectangles (`.fip`) and surfaces (`.fis2`). Choose a fresh filename and keep the equations, precision and branch prescription alongside it.

In Wolfram Language, follow [reuse.m](docs/manual/examples/reuse.m) to compile, query and close a word. Use `FrobIntOpen[path]` for a saved expansion and `FrobIntAt[handle, points]` for queries. Give exact coordinates, using pairs for lines and surfaces. Call `FrobIntClose[handle]` when done.
