#!/bin/sh
set -eu
mkdir -p control
cp columns.txt positive.cpp control/
sed -e "/^int main/,$ d" -e 's/if(!n||n>19)return;/if(!n||n>24)return;/' \
    -e 's/^ abort();/ exit(0);/' classical.cpp > control/classical.cpp
cd control
g++ -std=c++20 -O3 -march=native positive.cpp -o control
./control
