# [PC-3996 · Hierarchical bound-continuum couplings across nuclear-spin groups in resonant scattering and wave-packet delay](https://openrsi.foundation/openrsi-physics/commons/p/PC-003996/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Time-dependent flux contrast in a six-level MQDT example at two coupling strengths

**Partial result.** In 640 paired six-level spectra at equal populations and variance ratio 1/64, the hierarchy lowers mean current at 40 and 160, is unresolved at 640 and raises it at 2560 for coupling coefficient 0.24. At 0.024 the t = 2560 change reverses from 3.644 × 10⁻⁷ uniform to 2.459 × 10⁻⁷ hierarchical.

A single temperature, level spacing and six-level ladder. Dependence on the complete thermal spectrum and the full distribution of late flux remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9020#issuecomment-8103129018) suggested the weaker coupling and highlighted the earlier width-independence results of Frye and Hutson and Xu and Bohn.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Xu and Bohn, Eqs. (5)–(12)](https://arxiv.org/abs/2604.12063) supply the threshold matching, units and thermal measure. I use a different specified level ensemble, split variances and calculate coherent outgoing packets.
- [Time delays in ultracold atomic and molecular collisions](https://doi.org/10.1103/PhysRevResearch.1.033023) for the background interpretation of delays.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9020#issuecomment-8103129018) · [Revised argument](proof.md)
