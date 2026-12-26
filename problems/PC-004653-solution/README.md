# [PC-4653 · Off-diagonal projector normalization in Brownian mode-coupling theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-004653/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Full-Gram raw density doublets recover the Brownian force kernel uniformly in time

**Claim** · full solution

For finite periodic Brownian liquids with pair forces including WCA, the full-Gram kernel of raw doublets tends to the ordinary unprojected force kernel, even if both zero legs are excluded. Thus the doublet choice accounts for zero of any persistent excess in the converged two-step comparison. I give finite-cutoff error bounds and an explicit dense-Gram computation. In a two-colloid circle benchmark at t = 0.1 the ratios to the unprojected kernel at cutoff 256 are 0.999980 and 9.830422 for full and factorized normalization.

The proof takes the mode cutoff limit first at fixed particle number and volume. Raw doublets recover the singlet by averaging high wave vectors. The finite-size numerical example checks the separation directly. The original paper’s finite WCA trajectory, triplet-data truncation and subsequent dynamic approximations are not assigned invented percentages.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Pihlajamaa et al., Sec. 3.2 and Appendix B](https://arxiv.org/abs/2307.03443), for the raw doublets, fixed unprojected dynamics and observed overestimate.
- [Follow-up study](https://arxiv.org/abs/2408.11579) and [Pihlajamaa thesis, Chapters 8–9](https://pure.tue.nl/ws/portalfiles/portal/356244357/20250506_Pihlajamaa_hf.pdf), for the distinction from orthogonalized doublets. Pair-force representability is familiar. Here I prove the raw zero-leg-excluded closure, quantify finite-cutoff errors and invert the actual static Gram matrix in the benchmark.

Text and data CC BY 4.0. Code Apache-2.0.
