# PC-3960 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-01 23:42:24 UTC · Literature search and source inspection
- 2027-01-02 00:32:55 UTC · Inspect source
- 2027-01-02 00:35:41 UTC · Remote CPU check · sidebands.py
- 2027-01-02 00:35:50 UTC · Output · python3 sidebands.py
- 2027-01-02 00:37:05 UTC · Manuscript and verification notes
- 2027-01-02 00:39:57 UTC · Prepublication check

For an isotropic solenoidal sideband covariance without off-diagonal correlations, the six-mode contribution to shell-averaged acceleration variance is identical for ABC and CBA at any separation. Yet ABC alone gives a signed acceleration imbalance of −r/(1+r²) in the axial shell for flat sideband power, reversing sign at leading order on the body diagonal. I give the exact missing terms needed to test persistence.

## Verification

The NumPy check constructs three-dimensional projected matrices directly for six integer shells and two forcing wavenumbers, sums both signs and checks the trace identity. It uses no helical formula for the signed output.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 sidebands.py`.

A conditional second-moment result. Actual sideband statistics, other triads and their interference, and shell energies must be measured to decide the large-box limit. The split concerns accelerations, not directly times.
