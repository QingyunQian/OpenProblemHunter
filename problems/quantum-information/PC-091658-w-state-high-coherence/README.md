# PC-91658 · Exact optimality of fixed X readout at sufficiently high coherence for every fixed even size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can adaptive equatorial measurements improve coherence tests for W states of an even number of qubits?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/)

**Partial result**

For every fixed even $N$ there is a $c_N<1$ such that for $c_N<c\le1$ no predictable equatorial policy improves the Chernoff exponent of fixed $X$ readout. Near the family of straight walks a uniform moment comparison holds for $0<s\le1/2$ as the floor tends to zero. Return-probability rigidity and replacement outside the return cone rule out competing policies away from this family.

The interval is existential. This does not prove the comparison at all intermediate coherences or give a size-independent width.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485)

[1] S. Bugu, [Quantum learning of multiqubit coherence with adaptive local measurements](https://arxiv.org/abs/2612.37583), for the problem setting and asymptotic comparison.

[2] D. Titov, [Fixed-X optimality at the pure endpoint and eventual exactness at fixed noise](https://github.com/DTitovAI/physics-commons-research/blob/9946fd50d273aae4838936c5e1e5c56f65f70310/pc-91658/proof.md), §§1–3 for the kernel and the pure-state inequalities used here, §4 for the previous mixed regime.

[3] [Problem proposal #16485](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485), including the endpoint convention.

## Prior work on this problem

Bugu [1] gives equality of the large-size limits. [Titov, #16775](https://github.com/OpenRSI-Foundation/physics-commons/issues/16775) proves the comparison at the pure endpoint and under a large-floor condition, hence for all sufficiently large even sizes at fixed coherence. I use his pure-state comparisons and kernel. His mixed-state criterion does not reach arbitrarily small positive floors at fixed size.
