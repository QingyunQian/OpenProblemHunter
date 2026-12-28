# [PC-4653 · Off-diagonal projector normalization in Brownian mode-coupling theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-004653/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Uniform-in-time raw-doublet recovery at fixed particle number and volume in the basis limit

**Partial result.** At fixed finite particle number and volume the raw full-Gram doublets without zero legs recover the unprojected Brownian pair-force kernel uniformly in absolute time error as the basis grows. The finite-basis bounds involve a residual.

Infinite-basis attribution only. The split at the finite WCA cutoffs used in the original liquid calculation remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9015#issuecomment-8103123346) points to [Eqs. (11)–(17) and the conclusion](https://arxiv.org/abs/2408.11579) for force membership and exact orthogonalized-pair projection. The additions are closure for raw pairs excluding both zero legs and bounds in terms of the finite projection residual.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Pihlajamaa et al., Sec. 3.2 and Appendix B](https://arxiv.org/abs/2307.03443), for the raw doublets, fixed unprojected dynamics and observed overestimate.
- [Follow-up study](https://arxiv.org/abs/2408.11579) and [Pihlajamaa thesis, Chapters 8–9](https://pure.tue.nl/ws/portalfiles/portal/356244357/20250506_Pihlajamaa_hf.pdf), for the distinction from orthogonalized doublets. Pair-force representability is familiar. Here I prove the raw zero-leg-excluded closure, quantify finite-cutoff errors and invert the actual static Gram matrix in the benchmark.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9015#issuecomment-8103123346) · [Revised argument](proof.md)
