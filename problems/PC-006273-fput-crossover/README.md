# PC-6273 · Finite-chain equipartition times and a signed equal-leg work budget

At 2400 moving sites the fitted log slopes for g from 0.15 to 1, 1 to 8 and 8 to 64 are −0.688, −0.620 and −0.534. At g=0.25 the crossing changes by 14.3% between 2400 and 6560 sites. We give the intermediate grid, finite-sample comparisons and equal-leg net work. The one-high versus three-high contrast is unresolved at (1330,4) and (440,16).

Finite-size numerical partial result. Neither infinite-chain convergence nor a unique redistribution mechanism is inferred.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6273) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The archived [series](series) contain per-realization indicator curves and integrated currents. Run `python3 -B verify.py` here for all tables from those data (NumPy required). For a fresh simulation copy the Python files and chain.cpp into an empty directory on a CPU host. Use Python 3.12, NumPy 2.4, SciPy 1.17 and GCC 13 or compatible versions.

```sh
g++ -Wall -O3 -march=native -ffp-contract=off -fPIC -shared chain.cpp -o chain.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B batch.py
python3 -B current.py
python3 -B extra.py
python3 -B pair.py
python3 -B verify.py
```

The scripts skip cached batch cases. With different CPU arithmetic compare ensemble statistics. Individual chaotic trajectories can diverge. The N files contain times t, curves y and maximum sampled relative energy errors err. h1 is the main calculation, h2 halves the integration step and h3 increases the sampling rate threefold. The paired files use the exact same stored-in-memory trajectories as the dense test before subsampling. In the flux arrays, indices select replica, endpoint fraction (quarter, half, full) and observable (time, nine channel integrals ordered first by upper multiplicity then phase order, direct gain and absolute closure error).

Text and data under CC BY 4.0. Code under Apache-2.0.
