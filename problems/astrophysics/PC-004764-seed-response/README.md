# PC-4764 · Conditional timing tests and positive-source ambiguity for 3C 279

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004764/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13451#issuecomment-8203705868) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c7f0351e9fb7f12ced7d46345c0372492a72389f/problems/astrophysics/PC-004764-seed-response)

**Partial result.** Meyer et al. report chi-squared per degree of freedom of 1.67–2.26 for one profile per group, relate this to the small errors and draw no energy-dependence conclusion. Rescaling those errors gives lower ratio corners of 0.94 to 0.79. The timing data do not discriminate the seed fields here.

The common-response diagnostic does not model the joint measurement likelihood, cooling cascades or a resolved multizone source.

The observational ambiguity is established in the literature. I retain the positive injection construction and give a dispersion sensitivity check, withdrawing the event-level exclusion and the minimum feeding claim.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004764/)

[Dotson et al.](https://arxiv.org/abs/1209.2053), [Acharyya et al.](https://arxiv.org/abs/2011.01073), [Meyer et al.](https://arxiv.org/pdf/1902.02291), [Paliya](https://arxiv.org/abs/1507.03073), [H.E.S.S. Collaboration](https://arxiv.org/abs/1906.04996)

Text and data CC BY 4.0. Code Apache-2.0.
