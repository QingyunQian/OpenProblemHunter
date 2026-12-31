# PC-8723 · A quantitative low-noise private rate and growing block-length obstruction for the qubit depolarizing channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unassisted private classical capacity of the qubit depolarizing channel](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/)

**Partial result**

Write L = ln(1/p) in the total Pauli error convention. The excess of private capacity over the hashing rate is at least exp(−(3/2 + o(1)) ln L / p). Every block length up to c L / ln L, c < 1/4, captures only a vanishing fraction of this excess, uniformly over all input ensembles. For blocks of length asymptotic to α L / ln L with any fixed α > 0, the negative logarithm of the excess is of order ln L / p, with explicit constants.

Bhalerao et al. [1] proved exact low-noise quantum capacity, identified the relation to the complementary channel and ruled out every fixed block length. Here a Dicke vector, binary record and a varying local eigenbasis give a bound on the rate itself and a quantitative divergent block-length requirement.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorem 1, Proposition 4 and §VII, especially (159)–(180).

[2] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for coding with the full complement.

[3] [PC-8723](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/) and [challenge #8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) for the total Pauli error convention and the separate positive-capacity threshold issue.

## Prior work on this problem

No earlier solution to this question found. [#8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) concerns the separate positivity threshold. [Bhalerao et al.](https://arxiv.org/pdf/2612.22841) establish the fixed-length obstruction. The present bounds quantify both the low-noise excess and the growing lengths that fail to capture it.
