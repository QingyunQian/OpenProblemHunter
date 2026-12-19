# Sharp quadratic-tide bounds from the missing spectral moment at 8PN

[PC-15033 · Joint tidal phasing and parameter degeneracies in neutron-star binaries](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15033) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In a positive off-resonance spectral model the static term and two higher coefficients give a sharp interval for the missing dynamical coefficient and hence for the quadratic tide. Two modes suffice to realize either extreme. In a normalized example the allowed quadratic coefficient spans 0.90483 to 1 even at infinite precision on the four specified observables.

Use the shared 8PN column as a measurement of one combination. Intersect it with the order-three Hausdorff moment cone for the unresolved linear response. This gives an equation-of-state exclusion test without selecting a single effective mode.

This addresses a restricted adiabatic sector conditional on matched coefficients, a spectral band and independent information on the response curvature. Neither a realistic detector forecast nor a full spinning, dissipative waveform is claimed. The example uses synthetic dimensionless inputs.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Chakraborty and Pani, Tidal Response of Compact Objects, Eqs. (8.12) and (8.19)](https://arxiv.org/abs/2604.08679)
- [Valletta et al., Impact of dynamical, quadratic, and higher-order tidal effects on gravitational-wave observations of binary neutron stars](https://arxiv.org/abs/2611.14628)
- [Curto and Fialkow, Recursiveness, positivity, and truncated moment problems](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
