# PC-13824 · A rotated initial double couple reproduces the joint onset exponent and predicts angular coherence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013824/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

In synthetic 100 Hz vertical records a common random-axis rotation of the initial double couple by 26° gives a joint exponent 0.455 (catalogue SD 0.012) after the onset, noise, radiation and geometry cuts, near the reported 0.463. The unrotated control gives 0.864. Independent ray rotations give 0.454 but reverse the prediction for a split-station angular coherence score, demonstrating why the exponent cannot identify a unique cause.

## Reproduction

Run `python3 -IB verify.py` on one CPU with NumPy 2.2.6 and SciPy 1.15.3. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1. Synthetic catalogues are generated from fixed seeds. No waveform downloads are needed.

## Sources and scope

[Ide and Yoshida, Sections 2–4 and Figs. 3–4](https://link.springer.com/article/10.1186/s40623-025-02357-9) supply the target, joint fit, signal processing and orientation hypothesis. See also the problem's comparisons to [Trugman et al.](https://doi.org/10.1029/2021GL095022) and [Kobayashi et al.](https://doi.org/10.1093/gji/ggv263) on high-frequency source and path effects.

Full answer to the sufficiency question by synthetic experiment. This does not identify the true cause uniquely. Random picks, geometry, amplitudes and propagation are modeled. The synthetic marginal slope differs from the published simple regression. The rotation scale is conditional on the noise and selection model.

Text and original data CC BY 4.0. Code Apache-2.0.
