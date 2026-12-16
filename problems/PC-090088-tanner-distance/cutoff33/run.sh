#!/bin/sh
set -eu
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
sha256sum -c SHA256SUMS
python3 -IS graph.py "$tmp/graph612.txt" "$tmp/witness.txt"
python3 -IS schedule.py >"$tmp/schedule.txt"
cmp schedule.txt "$tmp/schedule.txt"
g=$tmp/graph612.txt
python3 -IS small.py --quick --graph "$g"
python3 -IS nine_audit.py "$g"
python3 -IS ten_audit.py "$g"
python3 -IS eleven.py "$g"
if [ "${1:-full}" = quick ]; then
  echo "Audits passed. Exclusion searches skipped."
  exit 0
fi
test "${1:-full}" = full
python3 -IS small.py --graph "$g"
for f in nine ten eleven; do
  "${CXX:-g++}" -std=c++20 -O3 -march=native -fopenmp "$src/$f.cpp" -o "$tmp/$f"
  "$tmp/$f" "$g" >"$tmp/$f.txt" 2>"$tmp/$f.raw"
  cmp "$tmp/$f.txt" "$src/$f.txt"
  case "$f" in
    nine) check=nine_audit.py; stored=nine_records.txt ;;
    ten) check=ten_audit.py; stored=ten.trace ;;
    eleven) check=eleven.py; stored=eleven.trace ;;
  esac
  sort "$tmp/$f.raw" >"$tmp/fresh"
  sort "$stored" >"$tmp/saved"
  cmp "$tmp/fresh" "$tmp/saved"
  python3 -IS "$check" "$g" "$tmp/$f.raw"
done
echo "PC-90088 PASS both sectors through 33. Distance in [34,40]."
