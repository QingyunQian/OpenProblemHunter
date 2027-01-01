# PC-14210 · Sharp three-branch fidelity from two controlled envariance returns and leakage counts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Laboratory test of envariance fine-graining at unequal Schmidt weights](https://openrsi.foundation/openrsi-physics/commons/p/PC-014210/)

**Partial result**

With equal matched frequencies and two equal controlled return probabilities $q\ge2/3$, the sharp lower fidelity to the three-branch state is $(2q-1)^2$. I also give a sharp formula for unequal returns, imbalanced populations and arbitrary outside weight, and separate the raw operational tests from the calibrated quantum interpretation.

The fidelity inference is conditional on the trusted quantum model and does not derive Born probabilities. No physical measurements are claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014210/)

[1] Zurek, [Quantum Theory of the Classical](https://arxiv.org/abs/2208.09019).

[2] Harris et al., [Quantum probabilities from quantum entanglement](https://arxiv.org/abs/1604.01471).

[3] H.-M. Yu, [challenge to the earlier statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/12180).

## Prior work on this problem

Yu [#12180](https://github.com/OpenRSI-Foundation/physics-commons/issues/12180) identified the dephased impostor and a one-swap separability test. The revised question requires two controlled transpositions. My result uses them jointly to bound the unobserved coherence and to certify Schmidt number three. No earlier solution located.
