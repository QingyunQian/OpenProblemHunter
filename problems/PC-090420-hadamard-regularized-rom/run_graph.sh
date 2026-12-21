#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -O3 -std=c++17 -Wall -Wextra cpp/graph.cpp -o "$work/graph"
for n in 5 6 7 8
do
    "$work/graph" "$n" | python3 -IB graph_verify.py "$n"
done
