# FrobInt user manual

[Read the PDF](../FrobInt.pdf) · [Browse by topic](../README.md) · [Install FrobInt](../../README.md#installation)

To rebuild the 2.7.0rc1 manual, run `make manual` from the repository root.
The output is `build/manual/main.pdf`. This leaves the distributed PDF unchanged.
To build the guide on its own, keep [examples/](examples/) beside the TeX files
and run the following command in `docs/manual/` with pdfLaTeX and latexmk installed.

~~~sh
latexmk -pdf -halt-on-error main.tex
~~~

## Running the examples

From the repository root, activate the environment created on page 2.
These five Python examples work without the C++ worker.

~~~sh
source .venv/bin/activate
python docs/manual/examples/first.py
python docs/manual/examples/period.py
python docs/manual/examples/check.py
python docs/manual/examples/accuracy.py
python docs/manual/examples/rectangle.py
~~~

With a Wolfram kernel, run each script in a fresh process.

~~~sh
export FROBINT_PYTHON="$PWD/.venv/bin/python"
math -noinit -script docs/manual/examples/first.m
math -noinit -script docs/manual/examples/letters.m
~~~

[Build the native worker](../../README.md#optional-c-worker) before running these
examples and benchmarks. The last two commands also need a Wolfram kernel.

~~~sh
export FROBINT_LINE="$PWD/accelerator/frob-line"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python docs/manual/examples/reuse.py
python docs/manual/examples/endpoint.py
python benchmarks/words.py
math -noinit -script docs/manual/examples/reuse.m
math -noinit -script benchmarks/words.m
~~~

## Performance data

The file `results/measurements.json` records the environment,
single-integral measurements and all five runs of each repeated-word
benchmark. Timings are in seconds. Use the medians described on pages 16–17
to reconstruct the tables. The direct evaluator, the expansion builder and
queries of an existing expansion measure different operations.

[Additional checks](results/checks.json) record the script digests, environment,
and measurements for the pole and rectangle on pages 18–19, together with a
separate test of the hypergeometric period. See the [reproduction guide](../../benchmarks/README.md)
for reference formulas, error definitions and the scope of each measurement.
