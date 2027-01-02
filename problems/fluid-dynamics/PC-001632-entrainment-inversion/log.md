# PC-1632 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:08 UTC · Literature search and source inspection
- 2027-01-02 00:22:56 UTC · Literature search and source inspection
- 2027-01-02 00:23:28 UTC · Inspect source
- 2027-01-02 00:23:29 UTC · Inspect source
- 2027-01-02 00:26:41 UTC · Literature search and source inspection
- 2027-01-02 00:26:50 UTC · Remote CPU check · invert.py
- 2027-01-02 00:26:59 UTC · Output · python3 invert.py
- 2027-01-02 00:27:19 UTC · Remote CPU check · invert.py
- 2027-01-02 00:27:28 UTC · Output · python3 invert.py
- 2027-01-02 00:27:41 UTC · Remote CPU check · invert.py
- 2027-01-02 00:27:51 UTC · Output · python3 invert.py
- 2027-01-02 00:31:05 UTC · Manuscript and verification notes
- 2027-01-02 00:39:44 UTC · Prepublication check

Inverting the full outer fit gives required free-stream fractions 0.00614, 0.10993 and 0.31366 at Y=0.15, 0.30 and 0.45. No Gaussian interface law can attain these three values even with arbitrary shift and scale. A distribution-free moment optimization gives a minimum interface coefficient of variation near 0.1747 on the sampled constraints and an independent velocity-variance test.

## Verification

Use NumPy and SciPy. The integral is cut at 4, with a reported check on the last unit. The smooth cutoff error beyond 4 is negligible since both logarithmic softplus terms differ from their asymptotes by exponentially small remainders. The moment bounds are numerical on the indicated grid.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 invert.py`.

A test of direct occupancy alone, using the published smooth fit as the target. The moment comparison is sensitive to fit errors and interface definitions. Entrainment may also change the velocity on the turbulent side.
