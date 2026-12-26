# [PC-15595 · Quadrupolar tidal susceptibility of a quantum black hole in a coherent mass superposition](https://openrsi.foundation/openrsi-physics/commons/p/PC-015595/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A phase-sensitive two-time tidal sum rule for coherent black-hole mass levels

**Claim** · full solution

The response kernel is a sum of spin-two amplitude Gram matrices with a center-time beat and a relative-time sine. A static input gives half the sum of the two signed inverse gaps at each shared intermediate level. The interference can survive at a shifted output frequency, vanishes for orthogonal transition vectors and is not fixed by inclusive rates. Diagonal restriction recovers the Kim–Shim rate sum.

The response is conditional on the coherent preparation, with the same leading electric, negligible-recoil pole matching as the reference. Independent local subtraction coefficients are identified separately. The finite-duration kernel does not require a static limit or a numerical model for black-hole microstates.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Kim and Shim, Eqs. (29), (33), (37)–(39) and note 68](https://arxiv.org/pdf/2011.03337) for the normalization, rate matching and question.
- [Chakraborty and Pani, Tidal Response of Compact Objects](https://arxiv.org/abs/2604.08679) for the broader context.

Text and data CC BY 4.0. Code Apache-2.0.
