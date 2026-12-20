# FrobInt

**Iterated integrals and differential systems by Frobenius series**

[User manual (PDF)](docs/FrobInt.pdf) · [Wolfram notebook](examples/FrobInt.nb) · [Examples](examples/) · [Mathematical reference](docs/reference.md) · [Benchmarks](benchmarks/) · [Citation](CITATION.cff) · [GPL-3.0-or-later](LICENSE)

FrobInt evaluates iterated integrals along real and complex paths at a requested decimal precision. It handles multiple polylogarithms, algebraic letters and kernels built from periods satisfying linear differential equations. The Wolfram Language interface also differentiates symbolic words, reduces rational and square-root kernels and expands systems of master integrals in the dimensional regulator $\epsilon$.

**Version 2.7.0rc1** is a release candidate. The general evaluator runs in Python with FLINT. An optional C++20 worker accelerates rational systems and repeated evaluations on regular intervals. The [21-page manual](docs/FrobInt.pdf) includes the conventions, algorithms, examples and measured accuracy.

## A one-loop example

The ultraviolet pole cancels in the equal-mass bubble difference $B_0(s;m^2,m^2)-B_0(0;m^2,m^2)$. At $s=2m^2$, its finite part is $-\int_0^1 \log[1-2t(1-t)]\,\mathrm{d}t$. The inner logarithmic differential produces the logarithm because the polynomial equals one at the base point.

```wolfram
-FrobInt[{ker[1], dlog[1 - 2 t (1 - t)]}, {t, 0, 1}, "Digits" -> 40]
(* 2 - Pi/2 = 0.429203673205103380768678308360... *)
```

Open the [worked notebook](examples/FrobInt.nb) after installation, see the [derivation](examples/README.md#a-finite-two-point-function), or run [the Python example](examples/bubble.py) at three points below threshold.

## Letter conventions

A numerical letter $a$ means $\mathrm{d}t/(t-a)$. The leftmost letter is integrated last, over the outermost variable. These conventions give

$$
G(0,1;1/2)=\int_0^{1/2}\frac{\mathrm{d}t}{t}\int_0^t\frac{\mathrm{d}u}{u-1}
=-\operatorname{Li}_2(1/2)
=\frac{\log^2 2}{2}-\frac{\pi^2}{12}.
$$

In a Wolfram kernel with the package loaded, evaluate

```wolfram
FrobInt[{0, 1}, {t, 0, 1/2}, "Digits" -> 40]
```

In Python the second return value provides information about the continuation.

```python
from flint import ctx
import frobint as fi

with ctx.workdps(50):
    value, info = fi.G([fi.rat(0), fi.rat(1)], [0, "1/2"], digits=40)
    print(value)
```

Both answers begin with `-0.58224052646501250590265632015968`. The [Python](examples/quickstart.py) and [Wolfram](examples/quickstart.m) examples compare the result with the closed form and then evaluate an elliptic period.

## Installation

The commands below assume Bash and a checkout of this repository. The tested Linux configuration uses Python 3.12, python-flint 0.9.0, NumPy 2.5 and Wolfram 14.2.1. Python alone is sufficient for the first Python example.

```bash
git clone https://github.com/smhrobi/FrobInt.git
cd FrobInt
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/quickstart.py
```

The Python package also works outside the checkout. For development, the original source interface remains available with `export PYTHONPATH="$PWD/engine_py"`. The manual's examples use that layout. Keep the checkout for the Wolfram interface, C++ worker, tests and benchmark scripts.

### Wolfram Language

Start a fresh kernel with the repository root as its working directory. Set the interpreter before loading the package. If the kernel starts elsewhere, first use `SetDirectory` to select the checkout.

```wolfram
$FrobIntPython = FileNameJoin[{Directory[], ".venv", "bin", "python"}];
Get[FileNameJoin[{Directory[], "FrobInt.wl"}]];
FrobIntVersion
```

For the command-line scripts, set `export FROBINT_PYTHON="$PWD/.venv/bin/python"` in the shell that starts `math`. The interface starts a Python worker on demand. Call `FrobIntQuit[]` to close it. The functions live in the global context. Leave integration variables unassigned.

### Optional C++ worker

Use a C++20 compiler and matching FLINT headers and libraries, including `flint/nfloat.h`, GMP and MPFR. The tested toolchain uses g++ 14.2 and FLINT 3.6.0. If the compiler already sees the required headers and libraries, omit `FLINT_PREFIX`.

```bash
make native FLINT_PREFIX=/path/to/flint
export FROBINT_LINE="$PWD/accelerator/frob-line"
make check-native
```

The installed Python package finds the separately built worker through `FROBINT_LINE`. The source interface also looks in `accelerator/`. Rebuild the worker after changing versions. See the [native guide](FAST.md) for all input restrictions.

## Worked examples

### Elliptic periods and branch choices

```wolfram
p = (1 - t^2) (1 - t^2/3);
FrobInt[{sqrt[p]}, {t, 0, 1}, "Digits" -> 40]
(* EllipticK[1/3] = 1.73391688525793502508... *)

FrobInt[{1}, {t, 0, 2}, "Bow" -> "Below"]  (* +I Pi *)
FrobInt[{1}, {t, 0, 2}, "Bow" -> "Above"]  (* -I Pi *)
```

The letter `sqrt[p]` means $1/\sqrt{p(t)}$. Here the endpoint is an integrable branch point and $1/3$ is the elliptic parameter. For a pole on a segment the bypass is relative to the direction of travel. At a divergent endpoint, inspect `FrobIntSeries` and the finite-part prescription before interpreting the result.

### Differential equations in the dimensional regulator

For $\mathrm{d}g=\epsilon\,g\,\mathrm{d}t/(1+t)$ with $g(0)=1$, the solution is $(1+t)^\epsilon$. This example returns the first four coefficient vectors at $t=1$.

```wolfram
FrobIntSystem[{{{1}}}, {-1}, {1}, {t, 0, 1}, "Order" -> 3]
(* {{1}, {Log[2]}, {Log[2]^2/2}, {Log[2]^3/6}} numerically *)
```

[An elliptic two-component example](docs/manual/examples/first.m) uses `FrobIntSolve` with a nonzero rational matrix at order zero. [A Python example](docs/manual/examples/period.py) defines a period by a second-order differential equation and initial derivatives.

### Reuse an expansion

For many endpoints on the same regular final interval, compile the word once. This example evaluates $\log^2(1+x)/2$ on three points using the native worker.

```python
import frobint as fi
from flint import ctx

w = fi.compile_words([], [fi.rat(-1)], fi.word_rows([0, 0]),
                     [0, 1], digits=40, selected=[2])
with ctx.workdps(45):
    print(w.many(["1/4", "1/2", "3/4"]))
```

Python indexes states from zero. The selected state is the word of length two. `many` returns multiprecision values and `array` returns a NumPy `complex128` array. Use the general evaluator for singular endpoints or unsupported quotients. The [round-trip example](docs/manual/examples/reuse.py) saves and restores an expansion.

## Precision and performance

Use exact coordinates such as `"1/3"` in Python or `1/3` in Wolfram Language. Repeat difficult continuations at higher working precision with a different step ratio. A returned ball radius alone cannot account for every truncation, branch, interpolation or boundary-data error.

The following medians cover five runs on a shared AMD EPYC 9534 host. Each row compares two ways of evaluating the same batch in FrobInt. The two rows use different words. Direct evaluation starts each point from the base. The first-batch ratio includes building the expansion once.

| Batch | Direct | Build | Warm query | First-batch gain | Warm gain |
|---|---:|---:|---:|---:|---:|
| Python, 23 points, 40 digits | 75.547 ms | 51.524 ms | 1.079 ms | 1.44× | 70.0× |
| Wolfram, 64 points, 35 digits | 656.672 ms | 354.885 ms | 4.556 ms | 1.83× | 144.1× |

The largest observed absolute differences from direct evaluation were below $3.05\times10^{-51}$ and $1.87\times10^{-37}$ respectively. These are workload-specific consistency checks. See the [reproduction guide](benchmarks/README.md), [raw measurements](docs/manual/results/measurements.json) and manual pages 16–19 for the timing protocol and limits.

## Validation

From the checkout with the virtual environment active, choose the targets appropriate to your installation.

| Command | Coverage |
|---|---|
| `make check` | General evaluator, root tracking, scalar and matrix periods, analytic identities and example programs |
| `make check-native` | Native continuation, expansions, table operations and round trips |
| `make check-ginac` | Independent polylogarithm and infinity checks using GiNaC's `ginsh` |
| `make check-wolfram` | Symbolic operations and differential systems in fresh Wolfram kernels |
| `make benchmark` | Direct and repeated evaluations of a hypergeometric word |
| `make manual` | Rebuild the PDF with pdfLaTeX and latexmk |

The [SIDIS application](GRID.md) illustrates transport and tabulation for coupled master integrals. Its system exports, boundary inputs and prepared tables are external research data. The general examples and analytic tests run without them. Data-dependent tests skip when those inputs are absent.

## Package layout

| Directory | Contents |
|---|---|
| [mathematica/](mathematica/) | Wolfram Language interface, symbolic operations and compiled queries |
| [engine_py/](engine_py/) | Python evaluator, rational systems, continuation and storage |
| [accelerator/](accelerator/) | Optional C++20 worker and Makefile |
| [examples/](examples/) | Notebook, scripts and analytic reference values |
| [tests/](tests/) | Analytic, cross-implementation and regression checks |
| [benchmarks/](benchmarks/) | Reproduction scripts and measurement records |

## Author and citation

- [User manual](docs/FrobInt.pdf) and [LaTeX sources](docs/manual/)
- [General evaluator reference](docs/reference.md), [Wolfram syntax](examples/syntax.m) and [symbolic properties](examples/properties.m)
- [Changes](CHANGELOG.md) and [contribution guide](CONTRIBUTING.md)

Developed by Syed Mehedi Hasan. Please report bugs through [GitHub Issues](https://github.com/smhrobi/FrobInt/issues).

If you use FrobInt in research, cite **Syed Mehedi Hasan, FrobInt, version 2.7.0rc1**, [https://github.com/smhrobi/FrobInt](https://github.com/smhrobi/FrobInt), and record the commit used. Machine-readable metadata are available in [CITATION.cff](CITATION.cff). Please also cite the scientific methods and software dependencies relevant to your calculation, including [FLINT](https://flintlib.org/) and [python-flint](https://python-flint.readthedocs.io/).

## Licence

Copyright © 2026 Syed Mehedi Hasan.

FrobInt is free software. You may redistribute it and modify it under the [GNU General Public License](LICENSE) as published by the Free Software Foundation, either version 3 of the License or, at your option, any later version (SPDX `GPL-3.0-or-later`). FrobInt is distributed without any warranty. Separately installed dependencies retain their own licences.
