# Research log for PC-8723

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument first makes the environment-overlap bound uniform up to a growing cutoff. Two explicit record choices provide lower bounds, one for the regularized rate and one at block lengths proportional to log(1/p) divided by log log(1/p). The Pauli convention and conversion to bits are stated in the theorem.

## Verification

The three single-site Pauli expectations give one Bloch-vector dot product for each site, uniformly in the block length. This yields the 8/3 coefficient after squaring the overlap. The binary record has orthogonal labels even though its data vectors need not be orthogonal. The identity and one-site terms account for all of F, and the Gram bound for the separate K projection is used only for the receiver's logarithmic cost. Padding by pure inputs adds zero complementary coherent information.

## Scope

Bhalerao et al. [1] proved exact low-noise quantum capacity, identified the relation to the complementary channel and ruled out every fixed block length. Here a Dicke vector, binary record and a varying local eigenbasis give a bound on the rate itself and a quantitative divergent block-length requirement.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorem 1, Proposition 4 and §VII, especially (159)–(180).

[2] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for coding with the full complement.

[3] [PC-8723](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/) and [challenge #8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) for the total Pauli error convention and the separate positive-capacity threshold issue.

## Prior work on this problem

No earlier solution to this question found. [#8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) concerns the separate positivity threshold. [Bhalerao et al.](https://arxiv.org/pdf/2612.22841) establish the fixed-length obstruction. The present bounds quantify both the low-noise excess and the growing lengths that fail to capture it.
