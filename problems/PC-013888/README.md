# A box-certified residual floor for a neutron-linear force in the Yb ion shift data

[PC-13888 · An electron–neutron fifth force in ytterbium isotope shifts](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13888) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

I bound the smallest additional isotope-dependent term required after fitting the mass shift, one unrestricted field-shift vector and an arbitrary neutron-linear amplitude. The bound holds throughout a rectangular enlargement of the quoted uncertainties and requires no charge-radius estimates or covariance assumptions. The residual norm remains at least 28,958 Hz even in the three-uncertainty box.

Multilinearity moves the worst determinant and a conservative volume bound to just 4096 corners despite uncertain masses and an uncertain reference line. The resulting bound is in raw transition hertz.

This tests a restricted isotope factorization using the two PTB lines. It cannot reject an additional force alongside nuclear effects or constrain a coupling without electronic coefficients and a nuclear budget. The error box has no assigned confidence level.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Door et al., Probing new bosons and nuclear structure with ytterbium isotope shifts, Table I](https://arxiv.org/abs/2403.07792)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
