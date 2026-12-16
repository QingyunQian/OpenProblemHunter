#!/bin/sh
# PC-90107. Complete replay of the weight-30 Z exclusion with at most
# eight active vertices on a specified side. Run in the case directory.
set -eu
cd "$(dirname "$0")"
jobs=${1:-1}
case "$jobs" in ''|*[!0-9]*) echo 'The worker count must be an integer.' >&2; exit 2;; esac
test "$jobs" -ge 1 && test "$jobs" -le 32 || { echo 'Use 1 through 32 workers.' >&2; exit 2; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++20 -O3 -march=native bound30.cpp -o "$tmp"/small
for part in L7 R7 L8 R8
do
    case "$part" in L*) side=0;; R*) side=1;; esac
    case "$part" in *7) mode=0;; *8) mode=1;; esac
    i=0
    pids=""
    while test "$i" -lt "$jobs"
    do
        "$tmp"/small "$i" "$jobs" 1225 "$mode" "$side" < gen8.txt > "$tmp/$part-$i" &
        pids="$pids $!"
        i=$((i+1))
    done
    ok=1
    for pid in $pids; do wait "$pid" || ok=0; done
    test "$ok" = 1 || exit 1
    LC_ALL=C sort -n "$tmp/$part"-* > "$tmp"/ordered
    cut -d' ' -f1-7 "$tmp"/ordered > "$tmp"/deterministic
    cmp "$tmp"/deterministic "small-$part.txt"
    echo "$part verified."
done
python3 -BIS small.py
