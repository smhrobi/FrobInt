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
These four Python examples work without the C++ worker.

~~~sh
source .venv/bin/activate
python docs/manual/examples/first.py
python docs/manual/examples/period.py
python docs/manual/examples/check.py
python docs/manual/examples/accuracy.py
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
python benchmarks/words.py
math -noinit -script docs/manual/examples/reuse.m
math -noinit -script benchmarks/words.m
~~~

## Performance data

The file `results/measurements.json` records the release digest, versions,
single-integral measurements and all five runs of each repeated-word
benchmark. Timings are in seconds. Use the medians described on pages 16–17
to reconstruct the tables. The direct evaluator, the expansion builder and
queries of an existing expansion measure different operations.

## Optional research inputs

The examples on pages 18–19 require data outside the public source archive.
For a vertical continuation, configure `FROBINT_CANON26` as described in [FAST.md](../../FAST.md).
The surface example only needs the corresponding prepared table.

~~~sh
python docs/manual/examples/vertical.py
python docs/manual/examples/surface.py R0650.0-factored.fis2
~~~

The public examples run independently of both optional inputs.
