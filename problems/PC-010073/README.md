# PC-10073 · Two excluded regions for the global qutrit statistical-strength search

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10073) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A common-pivot mean squared overlap deficit at most 1/200 on one party excludes improvement on DKZ for any opposite measurements. Separately, a total-variation collar of radius 1/4000 about all shared-line strategies has strength below 0.057 bits even with arbitrary correlated settings.

I bound all four divergences using one common local comparator in each case. The second exclusion treats arbitrary qubit measurements inside the common plane and survives perturbations off that locus. The proof includes a basis-projector distance criterion.

## Reproduction

Run `python3 verify.py` using the standard library. Its two conclusions are recorded in [check.txt](trace/check.txt).

Partial result. The unrestricted global optimum is not determined. Natural logs are converted to bits before the benchmark comparison.

## Sources

[OQP 27B statistical strength, Theorem 3 and direct-sum background](https://raw.githubusercontent.com/anshM123/IQOQI-OQP-27/main/clauses/kl-divergence/THEOREM.md), [original collection](https://arxiv.org/abs/quant-ph/0504166).
