# [PC-3371 · Finite-radius bounds on hyperbolic conformal partial waves](https://openrsi.foundation/openrsi-physics/commons/p/PC-003371/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scalar leakage reverses the finite-radius spin-two reflection bound in weakly coupled AdS₃

**Claim** · full solution

After contact normalization the reflected-minus-physical squared modulus is a signed sum over primary pairs. In two boundary dimensions the leading spin-two projection of a scalar block is negative. Repulsive weak Φ⁴ theory splits the lowest two-particle scalar from the spin-two primary, giving a strict violation near threshold even with subthreshold trimming.

The signed criterion and the spectral failure test are exact. The physical realization uses standard weak-coupling continuity and first-order perturbation of isolated low AdS levels. The coupling is kept fixed and small before taking s down to 4. No uniform statement in the flat-space limit is made.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and mpmath. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [QFT in AdS instead of LSZ, Eqs. (3)–(7), (19)–(26) and note 37](https://arxiv.org/pdf/2210.15683) for the radial variables, contact factors, trimming and the original question. [Flat-space partial waves](https://arxiv.org/abs/2312.02273) for context.
- [Kraus, Megas and Sivaramakrishnan, Sec. 4.1](https://arxiv.org/pdf/2004.08635) for the first-order spin-zero contact shift. [Closing the loop on Φ⁴ in AdS₃](https://arxiv.org/abs/2606.06589) for the interacting model.

Text and data CC BY 4.0. Code Apache-2.0.
