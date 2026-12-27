# PC-12181 · Minimal support on the AME diagonal would force non-Desarguesian planes of prime order

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12181) · partial result

A positive answer would imply a non-Desarguesian projective plane of prime order p = q−1, where q is the local dimension. In every order-q plane obtained by fixing q−3 coordinates, at all but at most one point at least q−2 of the associated indexed order-p planes must be non-Desarguesian. At q = 72 this forces at least 70 such indices out of 2628 at each of at least 5183 points.

The obstruction applies to arbitrary alphabets and arbitrary phases. It uses a partition into Steiner systems S(q−3,q−2,2q−4) and equality of the shell bijections at complementary supports. If too many associated planes are field planes, their cyclic projection groups induce simultaneous permutations of the original coordinates. Two such centers in a shortening force q to be a power of two, contradicting the known divisibility by 36.

The prime-order plane conjecture is not assumed as a theorem. No unconditional exclusion at q = 72 or construction is claimed. The numerical count is of indexed planes, which could be isomorphic.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof with an exhaustive Python standard-library incidence and permutation test at q = 4 outside the target range. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

The accepted index and all-state search under both IDs showed no previous solution to this entry. The order-nine frontier in [#4587](https://github.com/OpenRSI-Foundation/physics-commons/issues/4587) and finite moduli in [#9434](https://github.com/OpenRSI-Foundation/physics-commons/issues/9434) are different problems. The AME–array equivalence and divisibility restrictions are prior results. The contribution is the joint constraint on prime-order planes and its quantitative local form.

[Original AME setting](https://arxiv.org/abs/1506.08857), [minimal support and arrays](https://arxiv.org/abs/1603.06082), [length-maximal codes, Theorem 4.7](https://arxiv.org/pdf/2604.03784), [Moorhouse, Q2 and Theorem 1.1](https://ericmoorhouse.org/pub/ranks_webs.pdf), [related Erdős problem 835, statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/835.lean).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
