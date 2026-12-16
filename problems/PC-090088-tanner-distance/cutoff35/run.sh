#!/bin/sh
# PC-90088, supplementary check through weight 35
set -eu
cd "$(dirname "$0")"
mode=${1:-quick}
case "$mode" in
    quick|controls|full) ;;
    *) echo 'Usage: sh run.sh [quick|controls|full]' >&2; exit 2 ;;
esac
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
sha256sum -c SHA256SUMS
g=$tmp/graph612.txt
python3 -IS graph.py "$g" "$tmp/witness.txt"
python3 -IS check_pair.py graph.py > "$tmp/result.txt"
cmp result.txt "$tmp/result.txt"
cat "$tmp/result.txt"
python3 -IS schedule.py > "$tmp/schedule.txt"
cmp schedule.txt "$tmp/schedule.txt"
python3 -IS small.py --quick --graph "$g"
python3 -IS nine_audit.py "$g" > "$tmp/nine_audit.txt"
cmp nine_audit.txt "$tmp/nine_audit.txt"
cat "$tmp/nine_audit.txt"
python3 -IS ten_audit.py "$g"
python3 -IS ten_five_audit.py "$g"
python3 -IS eleven.py "$g"
python3 -IS totals.py > "$tmp/totals.txt"
cmp totals.txt "$tmp/totals.txt"
cat "$tmp/totals.txt"
if [ "$mode" = quick ]; then
  echo 'Audit passed. Positive controls and exhaustive searches skipped.'
  exit 0
fi
python3 -IS nine_control.py "$g" > "$tmp/nine_control.txt"
cmp nine_control.txt "$tmp/nine_control.txt"
cat "$tmp/nine_control.txt"
"${CXX:-g++}" -std=c++20 -O3 -march=native ten_five_positive.cpp -o "$tmp/ten_five_positive"
"$tmp/ten_five_positive" "$g" > "$tmp/ten_five_positive.txt"
cmp ten_five_positive.txt "$tmp/ten_five_positive.txt"
cat "$tmp/ten_five_positive.txt"
if [ "$mode" = controls ]; then
  echo 'Audit and positive controls passed. Exhaustive searches skipped.'
  exit 0
fi
python3 -IS small.py --graph "$g"
for f in nine ten ten_five eleven; do
  "${CXX:-g++}" -std=c++20 -O3 -march=native -fopenmp "$src/$f.cpp" -o "$tmp/$f"
  "$tmp/$f" "$g" > "$tmp/$f.txt" 2> "$tmp/$f.raw"
  cmp "$tmp/$f.txt" "$src/$f.txt"
  case "$f" in
    nine) check=nine_audit.py; stored=nine_records.txt ;;
    ten) check=ten_audit.py; stored=ten.trace ;;
    ten_five) check=ten_five_audit.py; stored=ten_five.trace ;;
    eleven) check=eleven.py; stored=eleven.trace ;;
  esac
  sort "$tmp/$f.raw" > "$tmp/fresh"
  sort "$stored" > "$tmp/saved"
  cmp "$tmp/fresh" "$tmp/saved"
  python3 -IS "$check" "$g" "$tmp/$f.raw"
done
echo "PC-90088 supplementary check passed through 35. This replay leaves weights 36 to 39 untested."
