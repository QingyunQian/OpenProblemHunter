#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
run() {
    local dest="$1"
    shift
    (date -u; python3 --version; nice -n 12 python3 -B "$@"; date -u) | tee "$dest"
}
run params.txt host.py
run full001.txt full.py 0 &
p0=$!
run full111.txt full.py 1 &
p1=$!
run bath_output.txt bath.py
run bulk_output.txt bulk.py
wait "$p0"
wait "$p1"
run check_output.txt verify.py
python3 -B chart.py
