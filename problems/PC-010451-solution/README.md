# [PC-10451 · Origin of logarithmic creep (strain rate decaying as 1/t) in thixotropic yield-stress materials such as kaolin suspensions and ketchup](https://openrsi.foundation/openrsi-physics/commons/p/PC-010451/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Structural aging yields 1/t creep with a distance-dependent cutoff near a shear band

**Claim** · full solution

A nonmonotone thixotropic fluidity model admits a stationary shear band at stress 49/64 and inverse-time creep without thermal activation. I prove a two-sided comparison bound on its aging side. The local creep window ends on the scale x²/D, and a spatial average can reach the band-induced floor earlier. Deterministic homogeneous escape near the separatrix has logarithmic delay in inverse overstress. I give the separate conditions for activated exponential fluidization.

This is the constitutive-derivation route. It establishes a mechanism and a test for when the same exponent is non-identifying. A specific kaolin or ketchup preparation cannot be assigned to a unique microscopic cause from a global 1/t trace. The spatial estimate uses a pinned band and no wall slip.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Popović et al.](https://arxiv.org/abs/2111.04061) for the homogeneous barrier interpretation and question. [Thermal avalanche theory](https://doi.org/10.1103/x7rr-vxnr) for other activated behavior.
- [Picard et al.](https://arxiv.org/abs/cond-mat/0206260) for the aging and rejuvenation fluidity framework including quadratic aging and localization. The explicit constitutive law, comparison estimates and quantitative separation in the present calculation use that tradition.

Text and data CC BY 4.0. Code Apache-2.0.
