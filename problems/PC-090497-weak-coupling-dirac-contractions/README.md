# PC-90497 · Uniform strict contraction monotonicity for weak Dirac molecules on compact Bohr-scale ranges

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Fix positive weights and 0 < d < D. For charges g times these weights, initial pair distances in [d/g,D/g] and any contraction, the drop of the first Dirac gap eigenvalue is at least c g^2 times the sum of the decreases of the squared distances in Bohr units, for all sufficiently small g. Both constants are uniform over these pairs of configurations. This includes collinear and coplanar rank changes. The proof allows collisions in the contracted configuration.

A weak-coupling theorem, with no effective threshold claimed. Neither the full charge interval nor all length scales at a fixed coupling are covered. In particular, the limit with all physical positions fixed as g tends to zero is outside the hypothesis.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The proof is analytic. The standard-library check uses rational Schur complements for 70 networks and verifies Gram estimates in 120 examples of ranks at most three. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-90497](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90497)
- [Problem proposal and context](https://github.com/OpenRSI-Foundation/physics-commons/issues/3733)
- [Esteban, Lewin and Séré, Conjecture 3](https://arxiv.org/abs/2203.13484)
- [Distinguished extensions and min-max formulas](https://arxiv.org/abs/2003.04004)
- [Lieb, nonrelativistic comparison](https://doi.org/10.1088/0022-3700/15/3/002)
- [Ammari and Qiu, concentration comparison](https://arxiv.org/abs/2610.28193)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
