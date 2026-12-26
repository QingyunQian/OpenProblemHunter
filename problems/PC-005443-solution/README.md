# [PC-5443 · Exact coincidence of the zero-temperature Franz-Parisi potential and two-point complexity lower-energy boundary at their local maximum](https://openrsi.foundation/openrsi-physics/commons/p/PC-005443/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact saddle map for the Franz–Parisi peak and the stationary lower edge

**Claim** · full solution

Within the stated 1RSB slice and RS complexity calculations the peak equality holds. The breaking parameter becomes the energy multiplier and the short susceptibility fixes the neighbor’s radial shift by the semicircle resolvent. All transverse equations and zero complexity then hold identically. The remaining longitudinal multiplier equation is precisely minus the derivative of the constrained potential, hence vanishes at its peak. This works in both examples and gives q ≈ 0.59090975 for the mixed peak.

The result is analytical in the replica framework asked for. It uses the physical gapped branch and does not claim a rigorous thermodynamic limit of random counts. The accompanying calculation independently checks all nine derivatives, both peak curvatures and the radial maximum in the mixed case.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Kent-Dobias, Arrangement of nearby minima and saddles in the mixed spherical energy landscapes](https://arxiv.org/abs/2306.12779), especially Appendices A and C, Eqs. (43), (84) and Fig. 10. I used the conditional Gaussian field to write the saddle in different coordinates.

Text and data CC BY 4.0. Code Apache-2.0.
