#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# From the directory containing the raw .dat files.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p tables
python3 -B - <<'PY'
import reduce_data as r,limit,spread,memory_check
data=r.all_tables()
data['limits']=limit.all_limits()
data['spreading']=spread.table(data['timeline'])
data['memory']=memory_check.verify()
for n,x in data.items():
    print(n,len(x))
    r.save('tables/'+n,x)
PY
python3 -IB chart.py
