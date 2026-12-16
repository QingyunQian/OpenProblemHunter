#!/bin/sh
# All reproduction steps use a temporary directory. Keep assertions enabled.
set -eu
cd "$(dirname "$0")"
src=$PWD
mode=all
jobs=1
if [ "$#" -gt 0 ]; then
    case "$1" in
        --quick) mode=quick;;
        ''|*[!0-9]*) echo "Usage: sh run.sh [--quick | workers]" >&2; exit 2;;
        *) jobs=$1; test "$jobs" -ge 1 && test "$jobs" -le 32 || exit 2;;
    esac
fi
sha256sum -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp *.py *.cpp small.sh small-[LR][78].txt "$tmp/"
cd "$tmp"
python3 -BIS instance.py > instance.txt
cmp instance.txt "$src/instance.txt"
cmp gen8.txt "$src/gen8.txt"
python3 -BS confirm.py > witness.txt
cmp witness.txt "$src/witness.txt"
cat witness.txt
python3 -BS recover.py > recover.txt
cmp recover.txt "$src/recover.txt"
python3 -BS large_input.py > dat
cmp dat "$src/dat"
python3 -BS schedule30.py > schedule30.txt
cmp schedule30.txt "$src/schedule30.txt"
python3 -BIS small.py > small-audit.txt
cmp small-audit.txt "$src/small-audit.txt"
cat small-audit.txt
python3 -BIS positive.py > positive.txt
cmp positive.txt "$src/positive.txt"
tail -1 positive.txt
if [ "$mode" = quick ]; then
    echo "PASS input, witnesses, schedule, rank, transcript and positive-control checks only."
    echo "The exhaustive lower bounds require the full run."
    exit 0
fi
g++ -std=c++20 -O3 -march=native x_search.cpp -o x_search
./x_search X 0 < gen8.txt > X-left.txt
cmp X-left.txt "$src/X-left.txt"
cat X-left.txt
g++ -std=c++20 -O3 -march=native large.cpp -o large
./large 30 < dat > large30.txt
cmp large30.txt "$src/large30.txt"
echo "Z connected supports with at least nine occupied vertices on each side verified."
sh small.sh "$jobs"
echo "PASS d_Z = d = 31 and d_X >= 40"
