# PC-5434 · BCC dominates a fixed FCC neighbourhood near its endpoint, with only a boxed comparison at χ=0.58

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5434) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11967#issuecomment-8173446938) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e35f88592a6b8297e50385a1fe1c1414b6fb3b59/problems/statistical/PC-005434-stealth-crystal)

**Partial result.** Near the FCC admissibility endpoint a nonlinear change of variables bounds the full weight of a small temperature-independent FCC site neighbourhood from above. A BCC lower bound beats it with a normalized coefficient gap above 0.000023. At χ=0.58 only T^(1/4)-boxed weights favour FCC over BCC and SC. The gap depends on box scaling and all three coefficients tie for T^(1/2) boxes.

This compares local configurational integrals in commensurate cells with the thermodynamic limit first. No preference in unrestricted crystal free energies, equilibrium phase or transition point follows. The reversal at intermediate χ concerns shrinking boxes alone.

## Revision

Added a uniform derivative and injective fibre bound for fixed neighbourhoods. Separated the endpoint result from box-dependent comparisons.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Integer sections bound rank deficits at χ=0.58. Rational ball and radius checks bound the endpoint gap including the stiff-direction tolerance.

## Sources

[Zhang, Stillinger and Torquato, Ground states of stealthy hyperuniform potentials I](https://arxiv.org/pdf/1508.04749) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/statistical/PC-005434-stealth-crystal/sources.md)
