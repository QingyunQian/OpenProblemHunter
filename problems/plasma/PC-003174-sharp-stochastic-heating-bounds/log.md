# PC-3174 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:44:22 UTC · Literature search and source inspection
- 2027-01-02 00:48:50 UTC · Inspect source
- 2027-01-02 00:53:44 UTC · Inspect source
- 2027-01-02 01:01:05 UTC · Literature search and source inspection
- 2027-01-02 01:02:01 UTC · Remote CPU check · envelopes.py
- 2027-01-02 01:02:12 UTC · Output · python3 envelopes.py
- 2027-01-02 01:03:16 UTC · Manuscript and verification notes
- 2027-01-02 01:10:10 UTC · Prepublication check

For each speed and cross-helicity bin I derive the exact minimum and maximum activation at fixed second and third absolute moments and maximum amplitude. Both extremes have two-point realizations. An example with β⊥=0.09 has at least 350,000-fold rms enhancement but under 8.9% activation. I give conditions converting these into heating fractions and matched-flux range-extension tests.

## Verification

Run python3 envelopes.py with NumPy and SciPy. Nine moment and beta combinations are checked with linear programs on supports including both extremizers and 321 uniform grid points. Values agree within 10⁻⁷ in activation. The last three rows test the analytic scaling alternatives.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 envelopes.py`.

Conditional bounds within the adopted diffusion formula. The numerical examples are synthetic. They require an independent heating budget and a genuine support cap for the upper bound. Which branch kinetic turbulence follows is unresolved.
