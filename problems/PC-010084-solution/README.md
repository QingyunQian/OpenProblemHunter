# [PC-10084 · Sharp Sobolev regularity of the sine–Gordon drift shift](https://openrsi.foundation/openrsi-physics/commons/p/PC-010084/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp sine–Gordon shift regularity including almost sure failure at the Sobolev endpoint

**Claim** · full solution

For 0 < β² < 6π the set of Sobolev exponents of this terminal shift is almost surely exactly (−∞, 2 − β²/(4π)). In fact the local energy of a second difference, multiplied by the critical power of the inverse step, converges in probability to a strictly positive deterministic limit wherever the cutoff is active. For β = 0 the shift vanishes.

The proof retains the entire nonlinear phase at leading order. It uses the force estimates in the specified FBSDE construction. The lower bound follows from spatial decorrelation and a positive Gaussian mixture for the limiting neutral covariance. No independence of the phase and the free field is assumed. Includes separate numerical checks of the limit formula.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Gubinelli and Meyer, The FBSDE approach to sine-Gordon up to 6π](https://arxiv.org/abs/2401.13648), especially (2.3)–(2.4), (3.6), Lemmas 3.6 and 3.12, the proof of Proposition 3.13(a), (4.1), Lemma 4.1 and the discussion of Theorem 4.6.

Text and data CC BY 4.0. Code Apache-2.0.
