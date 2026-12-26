#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Run in the directory containing gas.cpp and pack.py.
set -euo pipefail
g++ -std=c++17 -O3 -march=native -ffp-contract=off gas.cpp -o gas
mkdir -p series
for d in 8 16 24 32 48 64 96 128
do
  for b in 1 17 33
  do
    ./gas "$d" "$b" "$((b+16))" 256 > "series/$d-$b.dat"
  done
done
python3 -IB pack.py
python3 -IB check.py
