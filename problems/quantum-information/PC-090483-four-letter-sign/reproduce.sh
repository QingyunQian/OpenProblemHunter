#!/bin/sh
# One remote CPU, no third-party packages.
set -eu
base=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
echo "Working directory $work"
cd "$work"
g++ -std=c++17 -O2 -ftrapv "$base/strong.cpp" -o strong
./strong > cells 2> checked.txt
python3 -IB "$base/integrate.py" < cells >> checked.txt
cat checked.txt
cmp checked.txt "$base/checked.txt"
echo 'Matched the recorded certificate output.'
