# PC-3163 · Phase mixing in a populated wave bath and a directional kurtosis test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can cascade waves explain the sub-ion plateau in solar-wind density kurtosis?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

**Partial result**

Projection after differential propagation through populated orthogonal modes gives an exact finite-path fourth moment and a large-path Gaussian residual. Under specified residence and linewidth scalings a bounded harmonic spread allows a finite phase budget, whereas fixed fractional KAW linewidth under critical balance gives continued decay. A common independent intensity preserves the directional ordering for super-Gaussian input.

A sufficient multimode mechanism for sub-ion suppression, rate predictions for two dispersive regimes, and a noise-controlled observational test.

This is a conditional theory with synthetic moment checks. The proposed mode separation and dephasing rates have not been measured here. A causal attribution for the MMS interval remains open.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

Python and NumPy suffice. The script prints finite-path moments for wrapped phase noise, checks a separate projection by summing all 256 sign patterns and the discrete input amplitudes, then checks the normalized angular invariant and low-frequency noise transfer. Rates and data are synthetic.

Run from this directory.

```sh
python3 projection.py
```

## Sources

[Official statement for PC-3163](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

- [Roberts et al., Fig. 9 and discussion of probe geometry](https://arxiv.org/pdf/2010.12240)

- [Howes et al., critical balance and sub-ion dispersion, Eqs. 2–5](https://arxiv.org/pdf/0707.3147)
- [Roberts et al. (2022), Appendix B on temporal and spatial noise, doi 10.1029/2021JA029483](https://pure.aber.ac.uk/ws/portalfiles/portal/75393311/JGR_Space_Physics_-_2022_-_Roberts_-_Scale_Dependent_Kurtosis_of_Magnetic_Field_Fluctuations_in_the_Solar_Wind_A.pdf)
