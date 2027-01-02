#!/bin/sh
set -eu
g++ -std=c++17 -O3 -Wall -Wextra factor.cpp -o factor
./factor 3 26.5 1.66666666666667 8 .025 12 6 1.24 1.31 .005 .0625 1 0 > factor.txt
./factor 3 26.5 1.66666666666667 8 .025 12 6 1.283 1.2832 .0002 .0625 1 0 > first.txt
./factor 3 26.5 1.66666666666667 8 .025 12 6 1.2966 1.2968 .0002 .0625 1 0 > second.txt
./factor 3 26.5 1.66666666666667 8 .025 12 6 1.25 1.25 .001 .0625 1 0 > control.txt
./factor 3.5 26.5 1.66666666666667 8 .025 12 6 1.25 1.25 .001 .0625 1 0 > stress.txt
python3 verify.py > check.txt
