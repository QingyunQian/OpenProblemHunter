#!/usr/bin/env bash
# Run in a clean copy of the package. All temporary files stay in one subdirectory.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
mode=${1:-both}
case "$mode" in quick|primary|second|both) ;; *) exit 1 ;; esac
workers=${JOBS:-4}
[[ $workers =~ ^[1-9][0-9]*$ ]] || exit 1
out=$(mktemp -d ./replay.XXXXXXXX)
echo "Working directory $out" >&2
cp -- *.cpp *.py X.json Z.json "$out"/
cd "$out"
g++ -O3 -std=c++17 -march=native search.cpp -o search
g++ -O3 -std=c++17 -march=native -fopenmp prefixes.cpp -o prefixes_test
g++ -O3 -std=c++17 -march=native -fopenmp second.cpp -o second
python3 -B generate.py
sha256sum X Z
python3 -B controls.py
./search 12 0 1 < Z
./search 38 -1 1024 prefixes < X > serial.txt
./prefixes_test
if [[ ${1:-both} == quick ]]; then
    ./search 22 0 1 < X
    OMP_NUM_THREADS="$workers" ./second 22
    echo "Quick check only"
    exit 0
fi
if [[ $mode == both || $mode == primary ]]; then
    mkdir results
    seq 0 1023 | xargs -n1 -P "$workers" bash -ec '
        ./search 38 "$1" 1024 "results/$1.prefix" < X > "results/$1.txt"
        cmp prefixes "results/$1.prefix"
    ' worker
    python3 -B aggregate.py results shards.txt
    cmp shards.txt ../shards.txt
fi
if [[ $mode == both || $mode == second ]]; then
    OMP_NUM_THREADS="$workers" ./second 38
fi
