# Reproduction and controls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Use a clean working copy with PySCF 2.11.0, NumPy and SciPy with support for the GMRES rtol keyword. Keep one thread per job for consistency. From this directory on a CPU server run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 paths.py '6-31g*' > paths_log
python3 refined.py '6-31g*' 0 1 2 3 4 5 > refined.txt
python3 stability.py '6-31g*' 0 1 2 3 4 5 > stability.txt
python3 derivatives.py '6-31g*' 0 1 2 3 4 5 > corrected.txt
python3 displaced.py '6-31g*' -1 0 4 > displaced0.txt
python3 displaced.py '6-31g*' 1 3 > displaced1.txt
python3 displaced.py '6-31g*' 2 5 > displaced2.txt
python3 compare.py > comparisons.txt
```

The first command generating coordinates writes a local NPZ. The first two mode arrays printed in [paths_log](paths_log) precede sign fixing. The stored arrays used for every derivative have the sign convention in the [paper](submission/solution.md). The last command prints them and verifies twofold rotation parity, coverage of all modes and the displaced sample count. To recheck the arithmetic against archived logs just generate coordinates and run the comparison. The direct test columns use the refined property called pv. The raw value precedes occupied-space refinement and energy is the parity-conserving SCF total.

[Primary prediction](refined.txt) and [stencil variation](stability.txt) differ only in step. [Earlier diagnostic](corrected.txt) also omits the fixed-Fock residual correction. The words half and full in the output denote inner and outer stencil estimates. Partial denotes the zero-tangent curvature. Matrix-element cancellation in light molecules amplifies solver roundoff, so expect platform variation in small residuals and low digits. Each result is a finite-model calculation.

The workflow never reads the displaced files during prediction. The reference runs never read predictions. Numerical refinements were made during the check, so the comparison is a convergence and consistency test. No statistically blind validation is claimed.
