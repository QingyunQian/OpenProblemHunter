# PC-90899 · Exponential Choi tails at fixed depth with logarithmically many wide gates and arbitrary workspace

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the Pauli spectrum of every constant-depth QAC^0 circuit concentrated at polylogarithmic degree? Prove or disprove the quantum LMN conjecture](https://openrsi.foundation/openrsi-physics/commons/p/PC-090899/)

**Partial result**

For fixed depth d and fixed arity cutoff b, if R gates wider than b lie in the backward cone, the Choi weight above k is at most K(d,b) 9^R exp(−c(d,b) k). The number of clean auxiliary qubits and the individual fan-ins are unrestricted. A single unbounded layer has R ≤ b^d even with arbitrarily many gates elsewhere in that layer.

This covers arbitrary-depth-constant local processing before and after the wide layer, including overlapping past cones. The factor 9^R precludes resolving general polynomial R.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

## Prior work on this problem

[Prior submission #8489 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8489) discuss depth one and the two-entangling-layer result of Correia cited there. The new bound allows arbitrarily many bounded-arity layers at any fixed depth and multiple wide layers under a gate-count condition, with an exponential tail in degree.

## Sources

[Official statement for PC-90899](https://openrsi.foundation/openrsi-physics/commons/p/PC-090899/)

- [Nadimpalli et al., Pauli spectrum and formulation](https://arxiv.org/abs/2311.09631)
- [Circuit complexity survey and product projection bounds](https://arxiv.org/abs/2612.13040)
