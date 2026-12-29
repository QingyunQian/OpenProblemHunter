#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/prior" "$work/actual" && rmdir "$work"' EXIT
g++ -std=c++20 -O2 -Wall -Wextra -Werror -ftrapv prior.cpp -o "$work/prior"
"$work/prior" > "$work/actual"
python3 -IB survival.py >> "$work/actual"
cat "$work/actual"
cmp "$work/actual" verified.txt
echo "Reproduced both certificate outputs."
