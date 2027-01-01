# PC-5292 · First-shell pair relaxation in a smooth Jagla liquid and a binary Lennard-Jones control

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of supercooled liquids following non-crossover pair-relaxation trajectories toward the glass transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-005292/)

**Partial result**

A fresh two-seed calculation at 41 temperature-density points resolves the first-shell observable near the proposed jump. The two differences γτ(0.232) − γτ(0.236) are 0.01481 and 0.00765. At 0.240 the first minimum is 1.365 and the two ratios differ by 0.04671. This sample does not establish a sharp jump. A historical control also favours a step under the original fit criterion.

The archived N = 1000 auto-shell estimates sometimes use the outer shell. They are excluded from the physical claim. The original trajectory generator could not be recovered. The replacement implementation, both control and target runs, inputs and all 82 pairs of decay curves are provided. These are independent smaller systems with finite observation windows.

[Revised analysis](proof.md) · [Reproduction](verify_all.py) · [Output](verification_output.txt) · [Log](log.md)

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

The original trace is retained as a historical development record. The revised analysis and scope here supersede its conclusions.

## Sources

- H.-L. Tian, C. Zhang, L. Zhang, H.-B. Sun, and H.-R. Gong, Pair-relaxation dynamics across the supercooled liquid regime and glass transition: https://arxiv.org/abs/2506.06957
- J. Luo, L. Xu, C. A. Angell, H. E. Stanley, and S. V. Buldyrev, Physics of the Jagla model as the liquid-liquid coexistence line approaches horizontal: https://arxiv.org/abs/1204.6107
- U. R. Pedersen, T. B. Schroder, and J. C. Dyre, Phase diagram of Kob-Andersen-type binary Lennard-Jones mixtures (Phys. Rev. Lett. 120, 165501, 2018): https://arxiv.org/abs/1803.08956
- S. Higuchi, D. Kato, D. Awaji, and K. Kim, Connecting thermodynamic and dynamical anomalies of water-like liquid-liquid phase transition in the Fermi-Jagla model: https://arxiv.org/abs/1709.03224
- D. Coslovich and G. Pastore, Dynamics and energy landscape in a tetrahedral network glass-former: direct comparison with models of fragile liquids: https://arxiv.org/abs/0906.1684
- A. Ikeda and K. Miyazaki, Glass transition of the monodisperse Gaussian core model (Phys. Rev. Lett. 106, 015701, 2011): https://arxiv.org/abs/1008.2597
- Y. Goswami and S. Sastry, Liquid-liquid phase transition in supercooled silicon: https://arxiv.org/abs/2205.13841
