# PC-2511 · Two apparent masses from one equal-area neutral-orbit free energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002511/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The problem permits a model reproducing the disparate fitted masses at a common frequency. I find a two-sheet example in which the single-mass heat fits give 6.60 and 4.75 electron masses, and the torque fit gives 0.20. The common area, temperature window, weighting and field crossover are explicit. The explanation is a quantitative compatibility result. The microscopic identity of the carriers remains undetermined.

Run `python3 -B verify.py` with NumPy and SciPy. The inputs are reported mass and field scales. All generated curves are model outputs.

## Sources and scope

- [LaBarre et al., Figs. 3–4 and discussion](https://arxiv.org/pdf/2111.03758) and [the published-work abstract](https://arxiv.org/abs/2204.05392) supply the calorimetry and probe comparison.
- [Li et al.](https://arxiv.org/pdf/1306.5221) and [Tan et al.](https://arxiv.org/pdf/1507.01129) report light torque masses and low-temperature anomalies in SmB₆.
- [Harrison, Fig. 1](https://arxiv.org/pdf/1803.04021) gives a two-mass fit to the 330 T torque harmonic. [Chowdhury, Sodemann and Senthil](https://arxiv.org/pdf/1706.00418) give a neutral Fermi-surface scenario for mixed-valence insulators.
- [Pushkar and Kumar](https://arxiv.org/abs/2408.15216) study oscillatory heat capacity in a cubic Kondo lattice.

Text and data CC BY 4.0. Code Apache-2.0.
