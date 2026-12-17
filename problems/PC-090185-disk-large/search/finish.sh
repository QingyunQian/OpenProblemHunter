#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B replay.py
cp replayed/n*.txt .
for n in 6250 7500 8750 10000
do
  python3 -B improve.py "$n"
done
python3 -B pair.py
python3 -B merge.py
python3 -IB export_final.py
