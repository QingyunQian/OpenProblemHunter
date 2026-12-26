# PC-11590 · Within-raster dose estimation and initial-phase recovery on a virtual glass film

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11590) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

On a defined simulated radiation-sensitive specimen, a single-raster estimator selected by count thinning reduces mean relative phase error from 0.55076 to 0.11366 under mismatched damage. High-frequency Fourier cosine rises from 0.97701 to 0.99327. The same selection chooses zero damage on all twelve negative controls.

Exposure varies across each footprint. The test changes damage strength, spread and dwell integration between generator and estimator. Both fits receive identical electrons. An oracle gain control separates structural recovery from contrast rescaling.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. See [reference output](trace/check.txt). Compare the rounded means and paired wins. Optimizer tolerances and random number libraries may affect final digits.

Solution for the explicitly simulated specimen, with known probe and positions. No experimental validation, resolution claim on real material or universal guarantee.

## Sources

[Dose diffusion](https://doi.org/10.1111/jmi.13351), [space-time ptychography](https://doi.org/10.1038/s41467-026-75092-8), [electron ptychography](https://doi.org/10.1038/s41467-024-52403-5), [fractionated acquisition](https://doi.org/10.21203/rs.3.rs-7482155/v1).
