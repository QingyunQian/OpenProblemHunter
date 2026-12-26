# PC-15297 · A QCMA counting reduction under unknown circuit-basis compression

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15297) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A classical randomized polynomial-time reduction to QCMA gives the QXC interval when a short but unknown basis captures nearly all high-space trace on at most polynomial times Dₐ coordinates. Neither the basis nor the supporting set is supplied. Dₐ itself may be exponential.

The reduction covers hidden polynomial-size blocks and accepts a general verifier under a trace concentration hypothesis. The prover can choose the basis after seeing the hashes but must use one description across the batch.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The required compression is an additional promise. The result does not solve the unrestricted counting question.

## Sources

[Unique witnesses and approximate counting](https://arxiv.org/abs/2410.23811), [ITCS version](https://doi.org/10.4230/LIPIcs.ITCS.2026.10). Uses standard spectral amplification and pairwise independent approximate counting.
