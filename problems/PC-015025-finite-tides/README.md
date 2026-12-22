# PC-15025 · Resolved tidal resonances in six equal-mass experiments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15025) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Independent integration](independent.txt) · [Rotating variables](integrate.cpp) · [Inputs, matches and convergence](verify.py) · [Inertial variables](alternative.py)

This is a conditional partial benchmark. Hybrid labels identify response markers at the stated coupling scales. Stellar viability is unverified. [Common-advance control](common.txt) and [code](common.py) separate two effects in the original impulse comparison. At nominal Q1 the threshold for distinguishing the finite and sharp templates rises from 242.75 to 417.64 when their late slopes match.

The six TSVs contain the resolved phase curves at integer frequencies. Each row of the results tables in proof.md is a separate single-mode experiment exciting both components. The detectability thresholds apply to the specified noise model and fixed intrinsic parameters.

Reproduce on a CPU with GCC 13, Python 3.12, NumPy and SciPy.

```sh
g++ -Wall -O3 -std=c++17 integrate.cpp -o integrate
export OPENBLAS_NUM_THREADS=1
python3 -Bu verify.py
python3 -Bu alternative.py
python3 -Bu common.py
```

The first script regenerates the TSVs. Text and numerical results are CC BY 4.0, code is Apache-2.0. Source publications retain their own terms.
