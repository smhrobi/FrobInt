# The general evaluator runs without a compiler or Wolfram kernel.
PYTHON ?= python3
WOLFRAM ?= math
export PYTHONPATH := $(CURDIR)/engine_py
export FROBINT_PYTHON ?= $(shell $(PYTHON) -c 'import sys; print(sys.executable)')
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export MKL_NUM_THREADS := 1

.PHONY: help check native check-native check-ginac check-wolfram benchmark manual
help:
	@echo "make check           General Python evaluator and analytic examples"
	@echo "make native          Build the optional C++ worker (FLINT_PREFIX=...)"
	@echo "make check-native    Build and test the worker and saved expansions"
	@echo "make check-ginac     Compare with GiNaC using ginsh"
	@echo "make check-wolfram   Exercise the Wolfram interface in fresh kernels"
	@echo "make benchmark       Compare direct and reused integrals (needs native)"
	@echo "make manual          Build the user guide in build/manual/"

check:
	$(PYTHON) tools/protect_names.py --check
	$(PYTHON) tests/test_roots.py 60
	$(PYTHON) tests/test_pow.py 50
	$(PYTHON) tests/test_hol.py 40
	$(PYTHON) tests/test_two_engines.py 60
	$(PYTHON) tests/test_exact_tail.py 60
	$(PYTHON) tests/test_mat.py 40
	$(PYTHON) tests/test_local.py 40
	$(PYTHON) examples/quickstart.py
	$(PYTHON) examples/bubble.py
	$(PYTHON) docs/manual/examples/first.py
	$(PYTHON) docs/manual/examples/period.py
	$(PYTHON) docs/manual/examples/check.py
	$(PYTHON) docs/manual/examples/accuracy.py
	$(PYTHON) docs/manual/examples/rectangle.py

native:
	$(MAKE) -C accelerator frob-line

check-native: native
	$(PYTHON) tests/test_fast.py
	$(PYTHON) tests/test_compiled.py
	$(PYTHON) tests/test_grid.py
	$(PYTHON) docs/manual/examples/reuse.py
	$(PYTHON) docs/manual/examples/endpoint.py

check-ginac:
	$(PYTHON) tests/test_ginac.py 40 120
	$(PYTHON) tests/test_inf.py 50

check-wolfram:
	$(WOLFRAM) -noinit -script tests/test_notebook.m
	$(WOLFRAM) -noinit -script examples/quickstart.m
	$(WOLFRAM) -noinit -script docs/manual/examples/first.m
	$(WOLFRAM) -noinit -script docs/manual/examples/letters.m
	@set -e; for f in tests/test_mma.m tests/test_mma[2-9].m tests/test_mma10.m; do \
	  $(WOLFRAM) -noinit -script "$$f" --check; \
	done

benchmark: native
	$(PYTHON) benchmarks/words.py

manual:
	mkdir -p build/manual
	cd docs/manual && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=../../build/manual main.tex
