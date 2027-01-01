# Research record for PC-15861

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [original research log](https://github.com/QingyunQian/OpenProblemHunter/blob/bc3d9793f0c4c085b5c673c295d3af2ef7e28ef6/problems/quantum-information/PC-015861-hbn-single-nucleus-coherence/log.md) records the first investigation. Results from that version are superseded where the review identified errors. The attached session file is historical.

Quantitative model scenarios for residual dephasing and their sensitivities. Without a validated bath dynamics model, convergence and the actual defect and field parameters, an intrinsic experimental ceiling and unique dominant interaction remain open.

## 2027-01-01 07:24:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15949#issuecomment-8252432665)

Matched the hopping equation, quadrupole weights, single-bath comparisons and tilt ablation to the released code. Recomputed an alternate hopping law and rate multipliers. Added nested-radius simulations for eight isotope baths at each of two tilts and archived their curves. Withdrew unsupported calibration, stalled-run and higher-order claims.

From this directory use a C++17 OpenMP compiler, Python, NumPy and SciPy. The last command alone reruns the small and single-bath checks and reads the archived ensemble and rate outputs. To regenerate those files first, use the complete sequence below.

```sh
g++ -O3 -std=c++17 -fopenmp src/hbn_nuclear_cce.cpp -o model
OMP_NUM_THREADS=5 ./model --ensemble > traces.txt
OMP_NUM_THREADS=5 ./model --rates > rates.txt
python3 ensemble.py
PC015861_THREADS=3 python3 verify_all.py
```

[Individual magnitudes](traces.txt) · [Rate sweep](rates.txt) · [Crossings](ensemble.py)
