# PC-1564 · Oriented complex saddle cycles for a two-valley reversal pulse and a direct 35-line test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1564) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A commensurate field reversal converts the full causal two-band current into three periodic cycles. An explicit damping homotopy selects the excitation, return and recombination saddles with their orientations. Both inequivalent excitation valleys contribute.

Across 35 lines the leading Gaussian approximation has relative amplitude error 0.09025. Finite-frequency saddle-arc weights agree with an independent causal integration to below 1e-9 in relative amplitude norm. Dropping the weaker valley gives 0.51362 error, and adding the powers incoherently gives 1.55483 relative power error.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Output](trace/check.txt) includes all intensities, the amplitude tolerance and the ablation errors.

A worked solution for one crystal and driver, coherent low-excitation interband current. The precise quadrature agreement belongs to the integrated arcs. A Gaussian saddle sum alone misses some destructive minima. No general-purpose solver for arbitrary bands is claimed.

## Sources

[Solid HHG tutorial](https://arxiv.org/abs/2111.08669), [prior complex saddle analysis](https://doi.org/10.1063/5.0292209).
