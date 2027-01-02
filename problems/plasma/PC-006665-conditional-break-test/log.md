# PC-6665 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:22 UTC · Literature search and source inspection
- 2027-01-02 00:32:59 UTC · Inspect source
- 2027-01-02 00:35:51 UTC · Source figure inspection
- 2027-01-02 00:36:34 UTC · Remote CPU check · bands.py
- 2027-01-02 00:36:43 UTC · Output · python3 bands.py
- 2027-01-02 00:37:46 UTC · Manuscript and verification notes
- 2027-01-02 00:40:01 UTC · Prepublication check

In the five complete high-imbalance columns of Fig. 7 the endpoint shift is a factor 3.07–3.45. A common polarization-dependent differential attenuation per log wavenumber with the incident power ratio set by cross helicity cannot reproduce it. Even freeing the entry scale by imbalance requires a worst multiplicative discrepancy of at least about 1.39 after display rounding. I derive the effective entrance-imbalance dependence needed to rescue the model.

## Verification

Reproduce the column contrasts and the linear programs with NumPy and SciPy. The two-column bound uses only four printed medians. Row removal tests dependence on the 1.80 cell.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 bands.py`.

These are descriptive constraints on medians. Display rounding is not a sampling error model. Neither Elsasser equality nor the distribution of actual incident ratios can be inferred from magnetic breaks alone.
