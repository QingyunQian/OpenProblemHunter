#!/bin/sh
set -eu
g++ -std=c++17 -O3 -Wall -Wextra bubble.cpp -o bubble
# fixed-inventory pressure scans, then independent refinement of the first crossings
run() { ./bubble 3 26.5 1.66666666666667 "$@"; }
run 8 .05 7 3 1.240 1.312 .001 .0625 1 0 > soft.txt
run 8 .05 7 3 1.240 1.312 .001 .068 1 0 > hard.txt
run 8 .05 7 3 1.240 1.312 .001 .0625 1 1 > cut.txt
for name in fine modes; do
 if [ "$name" = fine ]; then deg=8; step=.025; else deg=12; step=.045; fi
 run "$deg" "$step" 12 6 1.262 1.264 .0002 .068 1 0 > "${name}_pos.txt"
 run "$deg" "$step" 12 6 1.282 1.284 .0002 .0625 1 0 > "${name}_shape.txt"
 run "$deg" "$step" 12 6 1.295 1.298 .0002 .0625 1 0 > "${name}_ten.txt"
 run "$deg" "$step" 12 6 1.299 1.305 .0005 .0625 1 0 > "${name}_other.txt"
done
