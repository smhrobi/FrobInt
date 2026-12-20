#!/usr/bin/env bash
set -euo pipefail
# all tests of FrobInt; prints one line per test file
cd "$(dirname "$0")"
python3 test_ginac.py 40 120 | tail -2 | sed -n '1p'
python3 test_roots.py 60 | tail -1
python3 test_roots.py 400 | tail -1
python3 test_inf.py 50 | tail -1
python3 test_inf.py 300 | tail -1
python3 test_pow.py 50 | tail -1
python3 test_pow.py 200 | tail -1
python3 test_hol.py 40 | tail -1
python3 test_hol.py 150 | tail -1
python3 test_two_engines.py 60 | tail -1
python3 test_exact_tail.py 60 | tail -1
python3 test_exact_tail.py 200 | tail -1
python3 test_mat.py 40 | tail -1
python3 test_mat.py 200 | tail -1
python3 test_local.py 40 | tail -1
python3 test_local.py 200 | tail -1
python3 ../tools/protect_names.py --check | sed 's/^/names of the interface: /'
for f in test_mma.m test_mma2.m test_mma3.m test_mma4.m test_mma5.m test_mma6.m test_mma7.m test_mma8.m test_mma9.m test_mma10.m; do math -noinit -script "$f" --check 2>&1 | tail -1; done
