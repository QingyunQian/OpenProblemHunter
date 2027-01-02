# PC-15535 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:44:28 UTC · Literature search and source inspection
- 2027-01-02 01:07:38 UTC · Literature search and source inspection
- 2027-01-02 01:07:53 UTC · Remote CPU check · line_tied.py
- 2027-01-02 01:08:01 UTC · Output · python3 line_tied.py
- 2027-01-02 01:09:13 UTC · Manuscript and verification notes
- 2027-01-02 01:10:19 UTC · Prepublication check

I construct two stationary solutions with the same complete single-end velocity autocorrelation, geometry and unit magnetic Prandtl number. One has Q proportional to Rm⁻¹ asymptotically, the other a positive limiting input in the reduced equations. The latter stores energy proportional to Rm. I give the transport kernel and the small-scale current requirement if stored energy instead remains bounded.

## Verification

Run python3 line_tied.py with SciPy and NumPy. Direct quadrature of the averaged driver covariance followed by a geometric tail sum is checked against 1,099 individual echoes at each diffusivity. The printed storage ratios omit the fixed dimensional factors.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 line_tied.py`.

A controlled comparison within reduced MHD with an integrable transverse flow. It provides a null test for heating scans. It cannot establish the large-Rm law for a chaotic three-dimensional braid with tearing, or justify a diverging fluctuation amplitude at fixed guide field.
