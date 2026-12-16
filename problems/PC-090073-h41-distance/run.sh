#!/bin/sh
set -eu
cd "$(dirname "$0")"
src=$PWD
sha256sum -c SHA256SUMS
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp *.cpp *.py positive.sh "$work/"
cp -R trace "$work/"
cd "$work"
python3 -BIS instance.py >instance.txt
cmp instance.txt "$src/instance.txt"
python3 -BS orbits.py >orbits.txt
cmp orbits.txt "$src/orbits.txt"
for f in columns.txt heavy.txt; do cmp "$f" "$src/$f"; done
python3 -BS mk.py 19 >schedule.txt
cmp schedule.txt "$src/schedule.txt"
cmp plan19.txt "$src/plan19.txt"
g++ -O3 -std=c++20 -march=native heavy.cpp -o heavy
./heavy >heavy.log
cmp heavy.log "$src/heavy.log"
if [ "${1:-}" = --quick ]; then
  cp "$src/classical.log" .
else
  g++ -O3 -std=c++20 -march=native classical.cpp -o classical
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
p=Path('positive.txt').read_text().split()
assert p[:4]==['CLASSICAL','WORD','24','support:']
assert sorted(map(int,p[4:]))==sorted(X)
PY
if [ "${1:-}" = --quick ]; then
  echo "PASS quick mode (using archived classical counters)"
else
  echo "PASS 20 <= d_X = d_Z = d <= 24"
fi
