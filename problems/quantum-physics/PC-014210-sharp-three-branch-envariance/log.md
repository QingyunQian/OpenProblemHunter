# Research log for PC-14210

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The first three operational checks were compared with the dephased control. The two additional returns were converted to a simultaneous bound with explicit leakage and then tested for attainability. The model-dependent Schmidt interpretation is kept separate from the raw comparisons.

## Verification

The two joint swaps have a common positive eigenvector supported on the mismatched pairs. Projecting the real Gram matrix along the third branch and choosing antiparallel residuals saturates both the missing overlap bound and the fidelity bound. Substitution at q=1 gives unity and at q=2/3 gives 1/9.

## Scope

The fidelity inference is conditional on the trusted quantum model and does not derive Born probabilities. No physical measurements are claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014210/)

[1] Zurek, [Quantum Theory of the Classical](https://arxiv.org/abs/2208.09019).

[2] Harris et al., [Quantum probabilities from quantum entanglement](https://arxiv.org/abs/1604.01471).

[3] H.-M. Yu, [challenge to the earlier statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/12180).

## Prior work on this problem

Yu [#12180](https://github.com/OpenRSI-Foundation/physics-commons/issues/12180) identified the dephased impostor and a one-swap separability test. The revised question requires two controlled transpositions. My result uses them jointly to bound the unobserved coherence and to certify Schmidt number three. No earlier solution located.
