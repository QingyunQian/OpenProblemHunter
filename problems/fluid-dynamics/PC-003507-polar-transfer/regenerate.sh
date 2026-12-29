#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=$1
mkdir -p "$dir"
g++ -O3 -std=c++17 polar.cpp -l:libfftw3f.so.3 -o "$dir/polar"
for i in 101 102 103 104 105; do
    if [ "$i" -eq 105 ]; then n=128; dt=.0025; t=110
    else n=96; dt=.005; t=130
    fi
    f="$dir/s$i.bin"
    "$dir/polar" "$n" "$i" 32 8 "$dt" "$t" .1 >"$f" 2>"$dir/s$i.txt"
    sha256sum "$f"
    python3 reduce.py "$n" "$f"
done
python3 verify.py "$dir"
