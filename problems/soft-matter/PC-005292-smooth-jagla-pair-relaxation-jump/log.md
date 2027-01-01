# Research record for PC-5292

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [original research log](https://github.com/QingyunQian/OpenProblemHunter/blob/08fadddf47aa74f7f7fe26ab972a0e61c9361945/problems/soft-matter/PC-005292-smooth-jagla-pair-relaxation-jump/log.md) records the first investigation. Results from that version are superseded where the review identified errors. The attached session file is historical.

New fixed-density first-shell measurements of both pair functions and an audit of the prior candidate. A reproducible anomalous vitrification path has yet to be demonstrated.

## 2027-01-01 07:20:49 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16006#issuecomment-8253979754)

Replaced the self-test-only program with executable SJ and KA dynamics and F± measurement. Ran both seeds at every retained state, archived curves, checked their crossings independently, and flagged weak minima and censored times. Re-evaluated the historical control BIC and corrected its absolute-jump test. Withdrew the sharp-jump claim.

Run in this directory with Python 3, NumPy, SciPy and an OpenMP-enabled C++17 compiler. The final command alone replays the stored data. For a fresh run use an empty `rep` directory and the following commands. Floating-point trajectories can diverge across builds.

```sh
python3 states.py > states.dat
mkdir -p rep
g++ -march=native -O3 -fopenmp -std=c++17 src/sj_kablj_md.cpp -o pairs
OMP_NUM_THREADS=5 ./pairs < states.dat
LC_ALL=C awk 'FNR==1{printf "## "} {print}' rep/*.txt > replay_curves.txt
python3 verify_all.py
```

[Raw decay curves](replay_curves.txt) · [State inputs](states.py) · [Simulation](src/sj_kablj_md.cpp)
