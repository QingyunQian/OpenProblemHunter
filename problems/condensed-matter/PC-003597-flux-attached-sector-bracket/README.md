# A spectral bracket in the microscopic statistical gauge field and a three-particle Coulomb splitting

PC-3597 · [Band-mass-independent controlled approximation for microscopic Chern-Simons quantum Hall field theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-003597/) · **full solution**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Yes in this sense. Covariant zero modes and a form bound on mixing give a two-sided energy enclosure without a mass fit. In the three-particle relative angular sector of the 1/3 Laughlin polynomial the two levels split by 0.15561313 g/ℓ in the limit. Already at cyclotron energy 30 g/ℓ the unprojected splitting lies between 0.14479 and 0.15747 g/ℓ.

This answers the stated existence question with finite-system excitation energies. No claim of a thermodynamic activation gap, a quasiparticle pole mass or convergence of a loop expansion around uniform statistical flux. The projection and Coulomb pseudopotentials are established ingredients. The explicit leakage enclosure is the control here.

The existence question for an intra-level scale. I work at fixed particle number in a partially filled lowest Landau level, for either attachment parity, retaining the singular statistical connection.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 cluster.py with NumPy and SciPy. It integrates the five Coulomb matrix elements independently, checks the two-particle m=1 to 3 difference against 3√π/32, tests generalized eigenvector residuals and prints the bounds at three cyclotron gaps. The matrix formulas define the exact bracket. The printed decimals use floating point.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 cluster.py`.

## Sources

[Official statement for PC-3597](https://openrsi.foundation/openrsi-physics/commons/p/PC-003597/)

- [Microscopic mass issue in the hierarchy and CFT review](https://arxiv.org/abs/1601.01697)
- [Hamiltonian reformulation and scale separation, Murthy and Shankar](https://arxiv.org/abs/cond-mat/9702098)
- [Sodemann and MacDonald on Landau-level mixing and effective interactions](https://arxiv.org/abs/1302.3896)
