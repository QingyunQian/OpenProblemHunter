# [PC-5901 · Is an actuator cut necessary for exact interior control of one-hole ideal MHD?](https://openrsi.foundation/openrsi-physics/commons/p/PC-005901/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact internal control with two disjoint wall patches and zero magnetic period

**Claim** · full solution

Access to each wall is necessary and sufficient. For the zero magnetic projection class I construct exact controls in any positive time by finite potential-flow excursions, local magnetic stream cutoffs with a simultaneous stress correction, and an Euler stage transferring a vorticity packet from one wall patch to the other.

The result uses the control and state Hölder regularity of the cited Theorem 1.2. The controls can be confined to two arbitrarily small relative wall patches. The magnetic potential of the control vanishes on both walls. The proof uses the zero projection hypothesis. The companion question with nonzero projection is separate.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3 with SymPy (tested with 1.14.0). Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [M. Rissel, Exact controllability of incompressible ideal magnetohydrodynamics in 2D](https://arxiv.org/pdf/2306.03712), Theorem 1.2, Problem 1.5 and Remark 1.6. The reference result assumes a cut. I use the return method and time scaling with a different erasure and circulation construction.

Text and data CC BY 4.0. Code Apache-2.0.
