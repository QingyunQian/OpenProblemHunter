#!/bin/sh
set -eu
mkdir -p positive
cp columns.txt positive/
cp positive-plan.txt positive/plan.txt
sed -e 's/if(!n||n>17)return;/if(!n||n>18)return;/' -e 's/^ abort();/ exit(0);/' classical.cpp >positive/control.cpp
cd positive
g++ -std=c++20 -O3 -march=native control.cpp -o control
./control
