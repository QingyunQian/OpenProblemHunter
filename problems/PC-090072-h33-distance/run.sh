#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp positive.sh "$work/"
cd "$work"
python3 -BIS instance.py >instance.txt
cmp instance.txt "$src/instance.txt"
python3 -BS makeplan.py >schedule.txt
for f in schedule.txt columns.txt heavy.txt plan.txt; do cmp "$f" "$src/$f"; done
g++ -std=c++20 -O3 -march=native heavy.cpp -o heavy
./heavy >heavy.log
cmp heavy.log "$src/heavy.log"
if [ "${1:-}" = --quick ]; then
    cp "$src/classical.log" .
else
    g++ -std=c++20 -O3 -march=native classical.cpp -o classical
    ./classical >classical.log
    cmp classical.log "$src/classical.log"
fi
python3 -BS audit.py >audit.txt
cmp audit.txt "$src/audit.txt"
sh positive.sh >positive.txt
cmp positive.txt "$src/positive.txt"
python3 -BS - <<'PY'
from instance import X
from pathlib import Path
v = list(map(int,Path('positive.txt').read_text().split()[4:]))
assert sorted(v)==sorted(33*(i//33)+(i+20)%33 for i in X)
PY
if [ "${1:-}" = --quick ]; then
    echo "PASS quick checks, omitting the classical 17 exclusion"
else
    echo "PASS d_X = d_Z = d = 18"
fi
