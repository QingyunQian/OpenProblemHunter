# A photon-mark test for barrier-controlled neutral trap renewal without intensity thresholds

[PC-12468 · Microscopic origin of power-law blinking dwell times in colloidal quantum dots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12468) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Two lagged photon statistics identify both the barrier-dependent optical contrast and the renewal rate distribution in a symmetric two-configuration trap model. An exponential barrier tail gives a quantitative relation between the duration exponent and the low-frequency noise exponent, with a finite-mean condition. With barrier index $1<a<2$ the density tail is proportional to $t^{-a-1}$ and the noise to $|\omega|^{a-2}$.

A polynomial in the photon delay makes its mean mark odd in the lifetime displacement. Renewal then removes all cross-interval contributions and a ratio of two Laplace measures identifies the optical contrast.

This is a conditional mechanism and an identifiability theorem. It needs calibrated pulsed excitation, a common lifetime midpoint, uncorrelated resets and adequate time resolution. No specific dot chemistry or experimental fit is inferred.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Podshivaylov and Frantsuzov, To Blink or not to Blink](https://arxiv.org/abs/2607.25478)
- [Lifetime blinking in nonblinking nanocrystal quantum dots](https://www.nature.com/articles/ncomms1916)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
