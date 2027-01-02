# PC-3597 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:44:25 UTC · Literature search and source inspection
- 2027-01-02 00:48:49 UTC · Literature search and source inspection
- 2027-01-02 00:49:03 UTC · Remote CPU check · cluster.py
- 2027-01-02 00:49:13 UTC · Output · python3 cluster.py
- 2027-01-02 00:49:32 UTC · Inspect source
- 2027-01-02 00:50:26 UTC · Manuscript and verification notes
- 2027-01-02 00:53:45 UTC · Prepublication check

Yes in this sense. Covariant zero modes and a form bound on mixing give a two-sided energy enclosure without a mass fit. In the three-particle relative angular sector of the 1/3 Laughlin polynomial the two levels split by 0.15561313 g/ℓ in the limit. Already at cyclotron energy 30 g/ℓ the unprojected splitting lies between 0.14479 and 0.15747 g/ℓ.

## Verification

Run python3 cluster.py with NumPy and SciPy. It integrates the five Coulomb matrix elements independently, checks the two-particle m=1 to 3 difference against 3√π/32, tests generalized eigenvector residuals and prints the bounds at three cyclotron gaps. The matrix formulas define the exact bracket. The printed decimals use floating point.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 cluster.py`.

This answers the stated existence question with finite-system excitation energies. No claim of a thermodynamic activation gap, a quasiparticle pole mass or convergence of a loop expansion around uniform statistical flux. The projection and Coulomb pseudopotentials are established ingredients. The explicit leakage enclosure is the control here.
