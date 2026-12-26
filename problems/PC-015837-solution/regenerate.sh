#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Optional, large computation. From a CLEAN copy of the sources only.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=$(command -v python3)
compile() { g++ -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "$@"; }
if [[ -e q28.dat || -e cert2.dat || -e fine.dat || -d limits ]]; then
    echo "Use a clean directory with just sources to regenerate the data." >&2
    exit 1
fi
compile classical.cpp -o classical
compile -DEXTENDED classical.cpp -o extended
compile fine.cpp -o fine
compile pair.cpp -o pair
compile flux.cpp -o flux
compile -DADJACENT flux.cpp -o adjacent
compile verify.cpp -o verify
compile limit.cpp -o mean
compile spread.cpp -o spread

if [[ ! -f draws.bin ]]; then
    "$py" -IB memory.py draw
fi
for k in 280 290;do
    for n in 42 126;do "$py" -IB memory.py "$n" "$k"; done
done
./fine >fine.dat
./pair >pairc.dat
./adjacent 290 400000000 >adjacent.dat
"$py" -B pair.py pairq.dat
"$py" -B certify.py cert2.dat 42 54 70 90 98 126
for k in 280 290; do
    s=$((k/10))
    for kind in 0 1 2; do
        ./classical "$k" "$kind" > "c$((k))_$kind.dat"
    done
    ./extended "$k" 3 >"c$((k))_3.dat"
    ./flux "$k" 400000000 >"flux$k.dat"
    ./spread "$k" >"spc$k.dat"
    "$py" -B waves.py "0.$s" "q$s.dat"
    "$py" -B observe.py "$k" "observe$k.dat"
    "$py" -B rest.py "$k" "rest$k.dat"
    for part in twist packet long large; do
        "$py" -B profiles.py "$k" "$part" "$part$k.dat"
    done
    "$py" -B noise.py "$k" "noise$k.dat"
    "$py" -B spread.py "$k" "spq$k.dat"
    for id in 0 1; do
        bash limits.sh "$k" "$id"
    done
done
bash tables.sh
"$py" -IB check.py
