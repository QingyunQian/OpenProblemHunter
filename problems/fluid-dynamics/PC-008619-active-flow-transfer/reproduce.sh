#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
# sh reproduce.sh OUTPUT_PARENT [full|smoke]
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
py=${PYTHON:-python3}
src=$(CDPATH= cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
out=$(mktemp -d "$1/ttsh.XXXXXXXX")
echo "writing to $out"
run_case() {
    key=$1
    shift
    "$py" -B "$src/evolve.py" "$out/$key" "$@" > "$out/$key.log"
    "$py" -B "$src/collect.py" "$out/$key" "$out/$key.npz"
}
case "${2:-full}" in
    full)
        run_case c 320 12.8 .0004 40731 -6 20 .05
        run_case d 480 20 .0004 61453 -6 12 .05
        "$py" -B "$src/verify.py" "$out/c.npz" "$out/d.npz" ;;
    smoke)
        run_case smoke 96 3.84 .0004 40731 -6 4.4 .05
        "$py" -B - "$out/smoke.npz" <<'PY'
import numpy as np,sys
d=np.load(sys.argv[1])
p=d['budget'][::8,1][:,d['shells']]
assert p.shape[0]==2 and np.allclose(d['tri'][...,:3].sum(-1),p[:,:,None],atol=2e-9)
print('miniature conservation test passed')
PY
        ;;
    *) echo 'expected full or smoke' >&2; exit 2 ;;
esac
