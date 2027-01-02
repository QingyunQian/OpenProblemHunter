# PC-2293 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:08 UTC · Literature search and source inspection
- 2027-01-02 00:05:53 UTC · Inspect source
- 2027-01-02 01:07:38 UTC · Literature search and source inspection
- 2027-01-02 01:08:31 UTC · Inspect source
- 2027-01-02 01:10:00 UTC · Remote CPU check · profile.py
- 2027-01-02 01:10:09 UTC · Output · python3 profile.py
- 2027-01-02 01:11:09 UTC · Manuscript and verification notes
- 2027-01-02 01:14:29 UTC · Prepublication check

A log-symmetric three-energy statistic cancels the density power law and is bounded even for positive mixtures of temperatures and slopes. For the NuSTAR blackbody plus line fit the required log contrast is 0.519 and the smooth model gives 0.016. Matching curvature with a Gaussian in log radius instead requires a scale of about 3.3% of radius and tracking of the local resonant field.

## Verification

Run python3 profile.py with SciPy. It evaluates the finite-interval statistic, independently checks curvature with a symmetric finite difference and solves the full-support mean matching equation. Numerical comparisons use the published fit parameters, with no refitting of counts.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 profile.py`.

This excludes a specific optically thin, elastic, smooth photon-gain model if the reported intrinsic Gaussian represents the excess. No assertion of a new detection, preference over alternative continua, or exclusion of cyclotron radiation from a localized region.
