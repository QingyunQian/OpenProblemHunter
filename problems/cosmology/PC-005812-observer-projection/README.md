# PC-5812 · Conditional Gram increments for projected reheating weights

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005812/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14143#issuecomment-8209742611) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6cbf68a416c9c9983575ee6265e7c8985c411797/problems/cosmology/PC-005812-observer-projection)

**Partial result.** Given physical overlaps and amplitudes, the projected weight increases by the squared residual amplitude divided by the squared residual norm. Toy models exhibit finite and divergent sums at equal total outgoing current.

The record vectors, overlaps and amplitudes for the open bubble and collision surfaces are unknown here. Identification, finiteness and the physical weight ratio remain undetermined.

Hassfeld et al. motivate the alternatives. I restrict the result to the abstract projector model, with an incremental formula for singular and nearly dependent records.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy. Compare [check.txt](check.txt). The additional inequalities in the response to review are analytic. The script also checks both residual rates.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005812/)

[Hassfeld et al., local WDW measure, Eqs. 1 and 7 and Sec. 3](https://arxiv.org/pdf/2411.11944), [Lorentz representation background](https://sites.ualberta.ca/~vbouchar/MAPH464/section-lorentz.html), [collision symmetry and departures from it](https://arxiv.org/abs/1505.02162).

Text and data CC BY 4.0. Code Apache-2.0.
