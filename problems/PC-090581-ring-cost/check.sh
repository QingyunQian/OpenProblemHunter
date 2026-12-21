#!/bin/sh
set -eu
cd "$(dirname "$0")"
exe=$(mktemp ./ring-check.XXXXXXXX)
trap 'rm -f "$exe"' EXIT
g++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra "$@" verify.cpp -o "$exe"
"$exe"
