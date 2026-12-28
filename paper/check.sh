#!/bin/sh
# Audit the recorded data, not the wall clock or the interval arithmetic.
set -eu
cd "$(dirname "$0")/.."
python3 -IB paper/inputs.py
python3 -IB paper/benchmark/analyze.py
python3 -IB paper/coarsening/analyze.py --complete
python3 -B paper/density/compare.py
python3 -IB paper/preconditioning/analyze.py --complete
python3 -IB paper/archive.py --offline
python3 -IB paper/verification/analyze.py --arxiv --complete
python3 -IB paper/verification/analyze.py --complete
python3 -IB paper/tables.py
python3 -B paper/drivers/test.py
