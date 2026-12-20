#!/usr/bin/env bash
set -euo pipefail
# the seal tests of FrobInt: random words of weight 1 to 8 over all kinds of kernels and special
# points; prints one line per run.  They take longer than run_all.sh.
cd "$(dirname "$0")"
python3 seal_engine.py 40 25 20261214 | tail -1
python3 seal_engine.py 40 25 777 | tail -1
python3 seal_engine.py 150 8 31 | tail -1
math -noinit -script seal_mma.m --check 2>&1 | tail -1
