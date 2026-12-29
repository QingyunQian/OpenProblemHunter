#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$1
mkdir -p "$out"
g++ -O3 -std=c++17 spectra.cpp -l:libfftw3f.so.3 -o "$out/spectra"
for seed in 60 61; do
  for model in 'a 12 .4 0' 'b 16 .4 0' 'c 12 .7 0' 'd 12 .4 1.5' 'e 16 .4 1.5' 'f 12 .25 1.5' 'g 12 .4 2.4'; do
    set -- $model
    "$out/spectra" 160 "$seed" 64 "$2" .008 80 .2 "$3" "$4" > "$out/$1$seed.txt"
  done
done
for model in 'd 1.5' 'g 2.4'; do
  set -- $model
  "$out/spectra" 192 62 64 12 .004 60 .2 .4 "$2" > "$out/$1"62.txt
done
python3 verify.py "$out"
