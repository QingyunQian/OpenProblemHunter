# PC-2767 · Kinetic phase mixing of a single electron-scale helical field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002767/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14133#issuecomment-8209734980) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f4ec35cd81c02099045145e47a2a06137e1d880a/problems/cosmology/PC-002767-helical-kinetic-decay)

**Partial result.** Two prescribed kinetic preparations show transient phase mixing and an exact nondecaying alternative under fixed helical symmetry. The correlation length is fixed by construction.

One mode only, over about 34–42 hours in the evolving examples. There is no test of a fluid stopping rule, broadband decay or matching to a collisional regime.

I withdraw the proposed contradiction to a fluid estimate. The initial state is force-free and lies at electron scale. The controlled comparison concerns the particle distribution only.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with Python standard library and g++ and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002767/)

[Durrer and Neronov, termination-line question following Eq. 110](https://arxiv.org/pdf/1303.7121), [Cai, Zhou and Mizuno, nonhelical 2D kinetic decay](https://arxiv.org/abs/2607.13406), [NRL Plasma Formulary, p. 28](https://www.math.ualberta.ca/~bowman/m655/NRL_Formulary.pdf), [canonical-momentum construction of Vlasov equilibria](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/from-onedimensional-fields-to-vlasov-equilibria-theory-and-application-of-hermite-polynomials/2CDFCEE5FBB9E0591821701402F32EC3).

Text and data CC BY 4.0. Code Apache-2.0.
