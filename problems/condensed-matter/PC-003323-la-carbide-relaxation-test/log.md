# PC-3323 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:04:11 UTC · Literature search and source inspection
- 2027-01-02 00:05:54 UTC · Inspect source
- 2027-01-02 00:22:53 UTC · Literature search and source inspection
- 2027-01-02 01:07:38 UTC · Literature search and source inspection
- 2027-01-02 01:08:31 UTC · Literature search and source inspection
- 2027-01-02 01:08:33 UTC · Inspect source
- 2027-01-02 01:11:42 UTC · Remote CPU check · relaxation.py
- 2027-01-02 01:11:51 UTC · Output · python3 relaxation.py
- 2027-01-02 01:12:37 UTC · Manuscript and verification notes
- 2027-01-02 01:14:34 UTC · Prepublication check

I derive a finite-frequency softening ceiling for a three-dimensional damped mode. If a uniform mode keeps its own static susceptibility constant, softening alone at fixed damping and stiffness cannot cause the rise. A nonuniform mode can yield a twofold increase in a specified example. Two excess relaxation measurements predict a third with no unknown amplitude in this model.

## Verification

Run python3 relaxation.py with SciPy. Direct radial integration checks the complex-root formula at twelve parameter pairs including a zero gap at finite frequency. The script evaluates the cooling ratios and reconstructs the third-frequency value from the first two at three different gaps.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 relaxation.py`.

The mechanism is a conditional model test. There is no material-specific determination of the pairing channel or extraction of a gap from a measured relaxation curve. The constant total shift need not mean constant susceptibility for an individual mode.
