# [PC-3996 · Hierarchical bound-continuum couplings across nuclear-spin groups in resonant scattering and wave-packet delay](https://openrsi.foundation/openrsi-physics/commons/p/PC-003996/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A nuclear-spin coupling hierarchy changes delayed flux while mean packet and thermal delays barely move

**Claim** · full solution

Using the same threshold MQDT matching for 640 paired six-level spectra, I find that a 64-fold variance contrast at equal group populations changes the thermal mean by 0.00110 ± 0.00273 and the spatial-centroid delay by 0.00664 ± 0.01817 in ℏ/(kBT). Yet the late outgoing flux at scaled time 2560 increases from 1.36 to 3.10 times 10⁻⁷. I give the full energy-to-packet map, distribution quantiles, population scan, bandwidth check and a phase-winding quadrature for arbitrarily narrow lines.

The quoted uncertainties are paired Monte Carlo standard errors. This is a specified finite jittered spectrum with fixed total expected strength and common Gaussian draws. It illustrates a model-dependent time profile and does not assign a molecular lifetime from a universal delay.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Xu and Bohn, Eqs. (5)–(12)](https://arxiv.org/abs/2604.12063) supply the threshold matching, units and thermal measure. I use a different specified level ensemble, split variances and calculate coherent outgoing packets.
- [Time delays in ultracold atomic and molecular collisions](https://doi.org/10.1103/PhysRevResearch.1.033023) for the background interpretation of delays.

Text and data CC BY 4.0. Code Apache-2.0.
