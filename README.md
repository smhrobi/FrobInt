# FrobInt

**Iterated integrals and differential systems by Frobenius series**

[Install](#installation) · [User manual (PDF)](docs/FrobInt.pdf) · [Mathematica](#wolfram-language) · [Examples](examples/) · [Benchmarks](benchmarks/) · [Citation](#authors-and-citation) · [GPL-3.0-or-later](LICENSE)

FrobInt evaluates iterated integrals along real and complex paths at a requested decimal precision. It handles multiple polylogarithms, algebraic letters and kernels built from periods satisfying linear differential equations. The Wolfram Language interface also differentiates symbolic words, reduces rational and square-root kernels and expands systems of master integrals in the dimensional regulator $\epsilon$.

**Version 2.7.0rc1** is a release candidate. The general evaluator runs in Python with FLINT. An [optional C++20 worker](#optional-c-worker) accelerates rational systems and repeated evaluations on regular intervals. Browse the [manual by topic](docs/) or try the [one-loop bubble](#a-one-loop-example).

## Installation

Use **Python 3.10 or later** with `venv` and `pip`. The first calculation needs only Python and the dependencies installed by `pip`. The commands below use Bash on Linux.

Clone the repository, or [download the ZIP](https://github.com/smhrobi/FrobInt/archive/refs/heads/main.zip), extract it and open the folder containing `pyproject.toml`. If you used the ZIP, skip the first two lines.

```bash
git clone https://github.com/smhrobi/FrobInt.git
cd FrobInt
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
python examples/quickstart.py
```

The [quick start](examples/quickstart.py) checks a dilogarithm and an elliptic period at 40 requested digits. Look for values beginning with **−0.582240526465** and **1.733916885257**. The brackets and `+/-` show FLINT's numerical uncertainty. The script raises an error if either check fails.

To try a Feynman integral, run `python examples/bubble.py`. At $s=2m^2$ the [subtracted bubble](examples/README.md#a-finite-two-point-function) starts with **0.429203673205**.

In a new shell, run `source .venv/bin/activate` from the repository root. You can then import `frobint` from any directory. Keep the checkout for the Wolfram interface, C++ worker, tests and benchmarks.

### Wolfram Language

After the Python installation, open [`examples/FrobInt.nb`](examples/FrobInt.nb) **in Mathematica** and evaluate the cells in order. Keep the notebook in `examples/` so it can locate `.venv`. The five checks should return `True`.

For your own notebook or a fresh kernel, first use `SetDirectory` to select the folder containing `FrobInt.wl`. Then evaluate

```wolfram
$FrobIntPython = FileNameJoin[{Directory[], ".venv", "bin", "python"}];
Get[FileNameJoin[{Directory[], "FrobInt.wl"}]];
FrobIntVersion
```

Expect `2.7.0rc1`. The interface starts a Python worker on demand. Call `FrobIntQuit[]` to close it. The functions live in the global context. Leave integration variables unassigned.

If you use the command line, run the [Wolfram check](examples/quickstart.m) in a fresh kernel from the repository root.

```bash
export FROBINT_PYTHON="$PWD/.venv/bin/python"
math -noinit -script examples/quickstart.m
```

### Optional C++ worker

Use a C++20 compiler and matching FLINT headers and libraries, including `flint/nfloat.h`, GMP and MPFR. The tested toolchain uses g++ 14.2 and FLINT 3.6.0. Replace `/path/to/flint` with the directory containing `include/` and `lib/`. If the compiler already finds these, omit the `FLINT_PREFIX` assignment.

```bash
make native FLINT_PREFIX=/path/to/flint
export FROBINT_LINE="$PWD/accelerator/frob-line"
make check-native
python docs/manual/examples/reuse.py
```

Set `FROBINT_LINE` again in new shells. Rebuild the worker after changing versions. See the [native guide](FAST.md) for supported inputs and the alternative source setup.

## A one-loop example

The ultraviolet pole cancels in the equal-mass bubble difference $B_0(s;m^2,m^2)-B_0(0;m^2,m^2)$. At $s=2m^2$, its finite part is $-\int_0^1 \log[1-2t(1-t)] \mathrm{d}t$. The inner logarithmic differential produces the logarithm because the polynomial equals one at the base point.

```wolfram
-FrobInt[{ker[1], dlog[1 - 2 t (1 - t)]}, {t, 0, 1}, "Digits" -> 40]
(* 2 - Pi/2 = 0.429203673205103380768678308360... *)
```

Open the [worked notebook](examples/FrobInt.nb) after installation, see the [derivation](examples/README.md#a-finite-two-point-function), or run [the Python example](examples/bubble.py) at three points below threshold.

## Letter conventions

A numerical letter $a$ means $\mathrm{d}t/(t-a)$. The leftmost letter is integrated last, over the outermost variable. These conventions give

$$
G(0,1;1/2)=\int_0^{1/2}\frac{\mathrm{d}t}{t}\int_0^t\frac{\mathrm{d}u}{u-1}
=-\mathrm{Li}_2(1/2)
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

For $\mathrm{d}g=\epsilon g \mathrm{d}t/(1+t)$ with $g(0)=1$, the solution is $(1+t)^\epsilon$. This example returns the first four coefficient vectors at $t=1$.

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
| `make manual` | Build `build/manual/main.pdf` with pdfLaTeX and latexmk |

Try [continuation near a pole](docs/manual/examples/endpoint.py) with the native worker or [interpolation of a dilogarithm](docs/manual/examples/rectangle.py) with Python alone. Both scripts construct their own inputs, compare every result with a separate formula and print timings. See [measurements and accuracy checks](docs/manual/results/checks.json).

## Troubleshooting

| What happened? | What to check |
|---|---|
| Creating the environment fails with `ensurepip` unavailable | Choose a Python installation with `venv` and `pip`, for example `python3.12 -m venv .venv` if installed. |
| Python cannot import `frobint` | Activate the environment and run `python -m pip install .` in the folder containing `pyproject.toml`. |
| Mathematica cannot start Python | Check that `FileExistsQ[$FrobIntPython]` returns `True` and that the Python quick start succeeds. Restart the kernel before changing interpreters. |
| A compiled example cannot find `frob-line` | [Build the worker](#optional-c-worker) and set `FROBINT_LINE` in the current shell. |

## Package layout

| Directory | Contents |
|---|---|
| [mathematica/](mathematica/) | Wolfram Language interface, symbolic operations and compiled queries |
| [engine_py/](engine_py/) | Python evaluator, rational systems, continuation and storage |
| [accelerator/](accelerator/) | Optional C++20 worker and Makefile |
| [examples/](examples/) | Notebook, scripts and analytic reference values |
| [tests/](tests/) | Analytic, cross-implementation and regression checks |
| [benchmarks/](benchmarks/) | Reproduction scripts and measurement records |

<a name="author-and-citation"></a>

## Authors and citation

- [User manual](docs/FrobInt.pdf) and [LaTeX sources](docs/manual/)
- [General evaluator reference](docs/reference.md), [Wolfram syntax](examples/syntax.m) and [symbolic properties](examples/properties.m)
- [Changes](CHANGELOG.md) and [contribution guide](CONTRIBUTING.md)

Developed by Taushif Ahmed and Syed Mehedi Hasan. Please report bugs through [GitHub Issues](https://github.com/smhrobi/FrobInt/issues).

If you use FrobInt in your research, please cite the following paper.

> Taushif Ahmed and Syed Mehedi Hasan, *Semi-Inclusive Deep-Inelastic Scattering at Third Order in QCD*, manuscript in preparation.

```bibtex
@unpublished{AhmedHasanSIDIS,
  author = {Ahmed, Taushif and Hasan, Syed Mehedi},
  title  = {Semi-Inclusive Deep-Inelastic Scattering at Third Order in {QCD}},
  note   = {Manuscript in preparation}
}
```

For reproducibility, report the FrobInt version and commit you used. The [citation metadata](CITATION.cff) include both the software and the paper.

Please also cite the scientific methods and software dependencies relevant to your calculation, including [FLINT](https://flintlib.org/) and [python-flint](https://python-flint.readthedocs.io/).

## Licence

Copyright © 2026 Syed Mehedi Hasan.

FrobInt is free software. You may redistribute it and modify it under the [GNU General Public License](LICENSE) as published by the Free Software Foundation, either version 3 of the License or, at your option, any later version (SPDX `GPL-3.0-or-later`). FrobInt is distributed without any warranty. Separately installed dependencies retain their own licences.
