# PC-13647 · Compression and cancellation in a conditional turbulence ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013647/)

A forced 48³ Fourier simulation with 32 perturbed members measures the covariance eigenframe, component work and stress–strain misalignment as the enstrophy-matched Gaussian scale moves from the dissipative end through the resolved forward-transfer range. Cross products of disjoint groups test finite-ensemble contamination.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

With Python 3, NumPy 2.2.6 and SciPy 1.15.3, run `python -IB verify.py` for the bundled summary checks. To reproduce from scratch on Linux with g++ (tested with 13.3.0) and the FFTW single-precision shared library `libfftw3f.so.3`, run `python -IB verify.py --full --save rerun.json`. This builds [the integrator](ensemble.cpp), uses a temporary directory and needs about 600 MB of scratch disk and a single CPU core. Allow tens of minutes depending on load. For retained snapshots use `python -IB verify.py --from-directory SNAPSHOT_DIRECTORY --save analysis.json`. To create a persistent directory of raw states, compile with `g++ -std=c++17 -O3 -march=native -fno-math-errno ensemble.cpp -o solve -l:libfftw3f.so.3` and run `./solve` there. Default arguments are 32 perturbations, 12 output intervals, step refinement factor one and 14 spin-up intervals. All snapshots are deterministic given the numerical build. [The reduced output](statistics.json) records analyzed snapshot hashes and the values used for each diagnostic.

## References

- [Vela-Martín, The uncertainty cascade in isotropic turbulence](https://doi.org/10.1017/jfm.2025.10685)
- [Ge, Rolland and Vassilicos, The production of uncertainty in three-dimensional Navier–Stokes turbulence](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CF8F386F2EF2EE088CFE6CBE6E2857EE/S0022112023009679a.pdf/production_of_uncertainty_in_threedimensional_navierstokes_turbulence.pdf)
- [Ge, Rolland and Vassilicos, two-point uncertainty transfers](https://arxiv.org/pdf/2507.07314)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
