# [PC-6668 · Emergence of an inverse-density power in waterbag content during turbulent plasma relaxation](https://openrsi.foundation/openrsi-physics/commons/p/PC-006668/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two binary Vlasov–Poisson families yield inverse and noninverse laws after filamentation

**Claim** · full solution

With weak transverse velocity diffusion ν, take t = ν^(−1/2), then ν → 0 at fixed positive level, then η → 0. From binary compact waterbags with the same nonlinear longitudinal plasma evolution I get a limiting density proportional to 1/[η log²(1/η)] asymptotically for one class and η^(1/p−1) for another, p > 1. Thus the stated ratio is c⁻¹ in the first case and c^(1/p−1) in the second.

The question allows a specified data class and smoothing limit. These are 3D separable solutions with a self-consistent longitudinal field and transverse shear filamentation, with anisotropic weak diffusion. No inference is made about generic 1D two-stream turbulence.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Relaxation to universal non-Maxwellian equilibria in a collisionless plasma](https://arxiv.org/abs/2409.01742), the numerical motivation and waterbag observable.
- [Universal fluctuation spectrum of Vlasov–Poisson turbulence](https://arxiv.org/abs/2503.17278) for related cascade context. The enhanced-diffusion estimate here is derived directly.

Text and data CC BY 4.0. Code Apache-2.0.
