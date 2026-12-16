#!/bin/sh
set -eu
cd "$(dirname "$0")"
src=$PWD
sha256sum -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.cpp *.py isd.log three.log "$tmp/"
cd "$tmp"
python3 -BIS instance.py > instance.txt
for f in columns.txt heavy.txt instance.txt; do cmp "$f" "$src/$f"; done
python3 -BS mk.py 12 >schedule.txt
cmp schedule.txt "$src/schedule.txt"
cmp plan12.txt "$src/plan12.txt"
for f in classical small mid; do
  g++ -std=c++20 -O3 -march=native "$f.cpp" -o "$f"
  "./$f" >"$f.log"
  cmp "$f.log" "$src/$f.log"
done
for f in audit checkmixed classes; do
  python3 -BS "$f.py" >"$f.txt"
  cmp "$f.txt" "$src/$f.txt"
  cat "$f.txt"
done
echo "PASS H41 logical reduction through weight 24"
