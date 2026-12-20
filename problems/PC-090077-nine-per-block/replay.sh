#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
run=$(mktemp -d)
cd "$run"
export OMP_NUM_THREADS=$(printenv OMP_NUM_THREADS || echo 8)
curl -fsSL https://raw.githubusercontent.com/unitaryfoundation/qldpc-challenge/9b3dbb293c4bb3af66eb51905a1c63b3833f20ea/codes/558-12-40.json -o code
python3 -B "$src/prepare.py"
python3 -B "$src/audit.py"
for prog in many eight; do
    g++ -std=c++17 -O3 -march=native -fopenmp "$src/$prog.cpp" -o "$prog"
done
for k in 4 5 6 7 8;do
    for side in 0 1;do
        echo "side $side"
        case $k in
        4|5) ./many "$k" 80 <"side$side";;
        6) ./many 6 58 <"side$side";;
        7) ./many 7 "$((60-2*side))" <"side$side";;
        8) ./eight 8 40 <"side$side";;
        esac
    done
done
