# FrobInt user manual

This guide covers FrobInt 2.7.0rc1. The source compiles independently of FrobInt.
Use pdfLaTeX with `main.tex` as the root document. The listings read the programs
in `examples/` directly. Keep that folder alongside the TeX files.

~~~sh
latexmk -pdf -halt-on-error main.tex
~~~

## Running the examples

Use the FrobInt release tree with this directory at `docs/manual/`.
Start in the root of the package, create the Python environment described
on page 2 and select the examples for your installation.

~~~sh
export PYTHONPATH="$PWD/engine_py"
export FROBINT_PYTHON="$PWD/.venv/bin/python"
source .venv/bin/activate
python docs/manual/examples/first.py
python docs/manual/examples/period.py
python docs/manual/examples/check.py
python docs/manual/examples/accuracy.py
~~~

With a Wolfram kernel, run each script in a fresh process.

~~~sh
math -noinit -script docs/manual/examples/first.m
math -noinit -script docs/manual/examples/letters.m
~~~

Build the native worker as on page 2 before running these examples and release benchmarks.

~~~sh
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
For a vertical continuation, configure FROBINT_CANON26 as described in FAST.md.
The surface example only needs the corresponding prepared table.

~~~sh
python docs/manual/examples/vertical.py
python docs/manual/examples/surface.py R0650.0-factored.fis2
~~~

The public examples run independently of both optional inputs.
