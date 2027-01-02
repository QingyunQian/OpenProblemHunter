# Verification notes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The calculation uses the same parameters on both unobscured epithelial intervals. The nominal cell length ratio is 2, and the input stress strength ratio parameter is 1. The first output includes changes in length, activation of each stress term, chamber gap, finite optical slice, and orientational screening. The large value of the strength parameter approximates the pinned-only limit. The measurement inputs and source locations appear in the [paper](submission/solution.md).

In [spectra.py](spectra.py) the wave number regression is uniform in log wave number. Each set of three numbers for a fit reports the decay exponent, maximum absolute natural-log residual and endpoint secant exponent. For the second geometry mass is the optional inverse orientational correlation length in inverse micrometers.

[mesh.py](mesh.py) compares a closed moment evaluation with adaptive integration. It then evaluates mean spectral power per vector in a disk of Fourier modes, sums in 24 logarithmic bins per window and divides by the actual widths. The independent channel test is a tridiagonal discretization of the forced Stokes problem. The output reports the recovered length and slopes for the sheet, maximum relative discrepancy and slope for the chamber. The two computations test numerical implementation. Model uncertainty is separate.
