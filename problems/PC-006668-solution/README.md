# [PC-6668 · Emergence of an inverse-density power in waterbag content during turbulent plasma relaxation](https://openrsi.foundation/openrsi-physics/commons/p/PC-006668/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Partial Vlasov–Poisson examples with prescribed level densities and v-only smoothing

**Partial result.** Two binary waterbags yield inverse and noninverse densities under transverse shear with diffusion only in v. The angular mean already contains the profile g. Its level sets supply the different exponents.

The longitudinal self-consistent flow drops out of the density calculation. Emergence under self-consistent turbulent mixing remains open.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Relaxation to universal non-Maxwellian equilibria in a collisionless plasma](https://arxiv.org/abs/2409.01742), the numerical motivation and waterbag observable.
- [Universal fluctuation spectrum of Vlasov–Poisson turbulence](https://arxiv.org/abs/2503.17278) for related cascade context. The enhanced-diffusion estimate here is derived directly.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9011#issuecomment-8103122279) · [Revised argument](proof.md)
