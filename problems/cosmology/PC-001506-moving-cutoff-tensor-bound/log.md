# PC-1506 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:07 UTC · Literature search and source inspection
- 2027-01-02 00:32:54 UTC · Inspect source
- 2027-01-02 00:41:44 UTC · Remote CPU check · window.py
- 2027-01-02 00:41:54 UTC · Output · python3 window.py
- 2027-01-02 00:42:55 UTC · Manuscript and verification notes
- 2027-01-02 00:53:38 UTC · Prepublication check

I give a sharp one-variable bound retaining Hubble evolution. The extremizer has the fastest allowed exponential decrease of the field speed. For a 50 e-fold control interval, unit exponential slope and initial effective cutoff 0.001 in reduced Planck units, the ceiling moves from r=0.04970 to 0.10177 when the allowed log-speed decline per e-fold changes from zero to 0.02.

## Verification

The accompanying scalar root calculation uses expm1 for the continuous constant-speed limit, checks whether the cap binds first, and prints the integrated field distance. The log constraint retains the negative quadratic Hubble term.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

The cutoff is a conditional assumption, not a proved universal consequence of quantum gravity. Sharpness concerns the specified control interval and leading pivot formula. These are theoretical ceilings, not observational confidence bounds.
