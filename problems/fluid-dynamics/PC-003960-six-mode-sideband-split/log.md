# Revision log · PC-3960

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:58:52 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19235#issuecomment-8295960405)

I restricted the null in the summary and proof to matched reflection-symmetric non-helical sidebands. I also derived the helical covariance correction for both total and signed output. The first-shell diagonal power ratio can differ from unity at leading order. The time-budget test now subtracts that difference before assigning any residual. The revised code checks 60 shell and covariance combinations.

NumPy is required. The code contracts complex Hermitian input covariances directly in three dimensions for six complete shells, two separations and five helicity fractions including both realizability endpoints. It compares the positive-curl trace and signed trace to the formulas, checks linear-polarization trace independence and tests the axial ratio.

Run from this directory.

```sh
python3 sidebands.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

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
