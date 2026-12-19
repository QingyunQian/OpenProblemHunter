# Separating shell thickness from conductivity by the curvature of the dipole response

[PC-14756 · Separate determination of the thickness and electrical conductivity of Europa’s subsurface ocean](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14756) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

The ratio of the quadratic induction coefficient to the squared linear coefficient is a strictly monotone function of the inner radius. I derive its inverse interval using two nonzero frequencies with a certified finite-frequency remainder.

The normalized curvature equals the expectation of the inverse cube of the larger of two random radii. A monotone coupling proves global uniqueness for the coefficient pair even when first-order induction measures only a weighted conductance.

An insulating core and overburden, constant permeability, uniform ocean conductivity and a corrected external field are assumed. The interval is conditional on data quality in a low-frequency regime. No thickness or conductivity measurement for Europa is claimed.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Exploring the Interior of Europa with the Europa Clipper](https://link.springer.com/article/10.1007/s11214-023-00990-y)
- [Induced magnetic moments from a nearly spherical ocean](https://pmc.ncbi.nlm.nih.gov/articles/PMC8819694/)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
