#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export PYTHONDONTWRITEBYTECODE=1
CXX="${CXX:-g++}"
FLAGS=(-std=c++17 -ffp-contract=off -O3)
if [[ "${EXTRA_CHECK:-0}" == "1" ]]; then
    FLAGS+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
fi
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
date -u
"$CXX" --version
python3 --version
python3 stationary.py
python3 near.py
"$CXX" "${FLAGS[@]}" checkangle.cpp -o "$tmp/checkangle"
PATH="$tmp:$PATH" python3 test-angle.py "$tmp/checkangle"
python3 interpolation.py > "$tmp/weights.hpp"
cp global.cpp angle.hpp "$tmp/"
"$CXX" "${FLAGS[@]}" -fopenmp "$tmp/global.cpp" -o "$tmp/glcert"
"$tmp/glcert"
python3 skeleton.py > "$tmp/skels" 2> "$tmp/descriptions"
"$CXX" "${FLAGS[@]}" certify-all.cpp -o "$tmp/allcert"
"$tmp/allcert" < "$tmp/skels" > "$tmp/report"
tail -2 "$tmp/report"
python3 coverage.py "$tmp/report" "$tmp/skels"
date -u
