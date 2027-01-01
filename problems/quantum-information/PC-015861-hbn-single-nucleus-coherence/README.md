# PC-15861 · Nuclear echo in hBN with a nonrelaxing electron, rate sensitivity and isotope-bath sampling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Single-nucleus coherence in hBN beyond the electron relaxation limit](https://openrsi.foundation/openrsi-physics/commons/p/PC-015861/)

**Partial result**

In a 3 T axial point-dipole diffusion model of a fixed electron in natural bulk hBN, the ¹³C echo crosses 1/e at 7.28 ms for the CBON geometry. Removing the abundance and spin factor in the hopping rate gives 11.27 ms. The model attributes 99.8% of the baseline decay exponent near crossing to ¹¹B. In a separate 71.8 mT tilted-field pair-cluster calculation with eight baths, the 12 Å mean-magnitude crossings are 1.58 ms at 2° and 0.402 ms at 5°. The small-angle result remains radius sensitive.

The two geometries' similar axial predictions follow largely from the shared point-dipole approximation. The rate factor is a modelling choice. No seven-spin calibration or confidence interval is claimed. The mean echo and mean of individual crossings are reported separately.

[Revised analysis](proof.md) · [Reproduction](verify_all.py) · [Output](verification_output.txt) · [Log](log.md)

From this directory use a C++17 OpenMP compiler, Python, NumPy and SciPy. The last command alone reruns the small and single-bath checks and reads the archived ensemble and rate outputs. To regenerate those files first, use the complete sequence below.

```sh
g++ -O3 -std=c++17 -fopenmp src/hbn_nuclear_cce.cpp -o model
OMP_NUM_THREADS=5 ./model --ensemble > traces.txt
OMP_NUM_THREADS=5 ./model --rates > rates.txt
python3 ensemble.py
PC015861_THREADS=3 python3 verify_all.py
```

[Individual magnitudes](traces.txt) · [Rate sweep](rates.txt) · [Crossings](ensemble.py)

The original trace is retained as a historical development record. The revised analysis and scope here supersede its conclusions.

## Sources

- X. Gao, S. Vaidya, K. Li, Z. Ge, S. Dikshit, S. Zhang, P. Ju, K. Shen, Y. Jin, Y. Ping, and T. Li, Single nuclear spin detection and control in a van der Waals material, Nature 643, 943-949 (2025): https://doi.org/10.1038/s41586-025-09258-7 and https://arxiv.org/abs/2409.01601 (including Supplementary Information Tables S1, S4-S7)
- X. Gao, Z. Ge, S. Dikshit, S. Vaidya, P. Ju, and T. Li, Room-temperature quantum entanglement in a van der Waals material (2025): https://arxiv.org/abs/2509.23170
- T. Vogl, V. Ivady, I. J. Luxmoore, and H. L. Stern, Defects in hexagonal boron nitride for quantum technologies: a perspective, 2D Materials 13, 023001 (2026): https://doi.org/10.1088/2053-1583/ae566e and https://arxiv.org/abs/2510.04344
- J. Lee, H. Park, and H. Seo, First-principles theory of extending the spin qubit coherence time in hexagonal boron nitride, npj 2D Materials and Applications 6, 60 (2022): https://doi.org/10.1038/s41699-022-00336-2
- M. Ye, H. Seo, and G. Galli, Spin coherence in two-dimensional materials, npj Computational Materials 5, 44 (2019): https://doi.org/10.1038/s41524-019-0182-3
- A. Tarkanyi and V. Ivady, Understanding Decoherence of the Boron Vacancy Center in Hexagonal Boron Nitride (2025): https://arxiv.org/abs/2505.03292
