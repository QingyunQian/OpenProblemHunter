#!/bin/sh
set -eu
GENG=${GENG:-geng}
g++ -std=c++17 -O3 certificate.cpp -o certificate
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for n in 3 4 5 6 7 8 9 10 11 12; do
 m=$((n+4))
 if [ "$m" -lt 14 ]; then m=14; fi
 if [ "$n" -le 8 ]; then m=$((n*(n-1)/2)); fi
 "$GENG" -qC "$n" "0:$m" > "$tmp"
 printf 'n=%d m<=%d input=%d ' "$n" "$m" "$(wc -l < "$tmp")"
 ./certificate < "$tmp"
done
