# All-orders phase average and a finite-band error bound for a reflective EMRI cavity

[PC-15034 · Identifying frequency-dependent surface reflectivity from tidal heating in extreme mass-ratio inspirals](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15034) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In a stable one-channel adiabatic cavity I obtain a closed phase average exact in the reflection amplitude, including interference and signed surface work. A lossless barrier restores the Kerr mean flux yet generally increases the secular phase. A uniform finite-band error bound survives a linear refit.

Sago and Tanaka already identified the secular effect at quadratic order. Here a ratio of two trigonometric polynomials permits exact averaging of the reciprocal flux and an explicit remainder test for a frequency-dependent reflector.

This treats an equilibrated circular equatorial harmonic away from floating orbits. It requires scattering data and detector derivatives to evaluate a real system. The superradiant check uses synthetic flux-normalized coefficients and a polynomial nuisance fit, with no LISA sensitivity claim.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Sago and Tanaka, Oscillations in the EMRI gravitational wave phase correction as a probe of reflective boundary of the central black hole](https://arxiv.org/abs/2106.07123)
- [Xia et al., Bayesian inference for tidal heating with extreme mass ratio inspirals, Eqs. (8) and (9)](https://arxiv.org/abs/2602.11039)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
