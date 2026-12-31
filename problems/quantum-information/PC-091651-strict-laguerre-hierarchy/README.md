# PC-91651 · Strict improvement at finite degree for permutation-invariant code lengths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the sharp asymptotic length of a permutation-invariant code protecting one qubit?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091651/)

**Partial result**

The liminf is strictly larger than 240/109. In the continuous Laguerre sign program defined below, degree 2(D+1)(D+2)+1 strictly improves the optimal degree-D threshold for every D ≥ 1. In particular the true liminf exceeds even the optimal degree-seven coefficient. The argument uses a finite-order obstruction for atomic Laguerre moments and a strict separation that survives the return to finite spin.

Xiang already proved the all-distance 11/5 leading lower coefficient, stronger than the proposal baseline. The explicit refinement uses Xiang's published rational signs. The strict degree improvement applies to the specified two-polynomial program. No decimal estimate of the degree-145 optimum, characterization of arbitrary two-copy methods or matching family of codes is claimed. The exact liminf remains open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091651/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16463)

[1] [Problem proposal #16463](https://github.com/OpenRSI-Foundation/physics-commons/issues/16463). Zhang and Chen, [Optimal lengths of permutation-invariant quantum codes](https://arxiv.org/abs/2612.00683). Zhang, [Finite certificates and a strict asymptotic length bound for permutation-invariant quantum codes](https://yuxuanzhang1995.github.io/assets/pdf/agentic/symmetric-code-length-bounds-v1-2.pdf).

[2] Chucheng Xiang, [Discrete Harmonic Oscillator Duality, Exact Minimum Lengths, and Linear Logical-Dimension Scaling for Permutation-Invariant Quantum Codes](https://aixiv.online/pdf/2612.03143), December 9, 2026, equations (5)–(7). In particular the 11/20 all-distance coefficient and the two-copy polynomial framework are prior results.

[3] Xiang, [rational certificate data](https://github.com/xccElephant/pi-qec-general-t-lean/blob/badf19b11dc53a2062c3274abf009cddf9062432/certs/general_t/sos_certificates.json) and [certificate conventions](https://github.com/xccElephant/pi-qec-general-t-lean/blob/badf19b11dc53a2062c3274abf009cddf9062432/certs/general_t/verify_general_t_stdlib.py), entry `K2_deg7_11_over_20`. These are cited as an existing sign certificate. No rerun of the source repository is claimed.

## Prior work on this problem

No earlier Commons solution found. [Xiang](https://aixiv.online/pdf/2612.03143) already proved the all-distance coefficient implying a liminf of at least 11/5 and supplied the degree-seven sign certificate. This result extends that certificate and proves strict improvement over the optimum at every fixed degree in the stated hierarchy.
