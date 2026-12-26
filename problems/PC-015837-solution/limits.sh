#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Run once in a fresh directory for each K and id, with id = 0 or 1.
set -eu
k=$1
id=$2
[[ $k == 280 || $k == 290 ]]
[[ $id == 0 || $id == 1 ]]
mkdir -p limits
run() {
    w=$1
    m=$2
    j=$3
    name=limits/$k-$w-$j-$id.dat
    seed=$((8725860000000000 + k*1000000000 + w*100000 + j*100 + id))
    if [[ -s $name ]]; then
        [[ $(wc -l < "$name") -eq $((m+1)) ]] || exit 1
        return
    fi
    ./mean "$k" "$w" "$m" "$j" "$seed" > "$name.working"
    [[ $(wc -l < "$name.working") -eq $((m+1)) ]]
    mv "$name.working" "$name"
    echo "Saved $name"
}
run 48 65536 15
run 35 32768 15
run 0 32768 15
run 0 2048 22
run 35 2048 22
run 48 4096 24
