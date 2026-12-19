# Moving the reduced boson peak at fixed quartic tail and fixed pinching stiffness

[PC-3256 · Quantitative relationship between the characteristic frequency of quasilocalized excitations and the boson peak frequency](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3256) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

An explicit positive coupled-mode family preserves the quartic coefficient, mode count, Debye coefficient and a dipole-response stiffness, yet moves the reduced maximum in either direction. I give the derivative of the peak shift and a separate formula for the intrinsic maximum. In the normalized construction the reduced and intrinsic squared peak frequencies have different first derivatives, −248/161109 and −41/14144.

A polynomial redistribution orthogonal to three moments preserves the two inverse moments in the Rayleigh quotient and the mode count. Two fixed hybridization factors preserve that cancellation even as the peak moves.

This is a counterexample to inference from those inputs alone within a harmonic spectral model. It does not demonstrate a particular interatomic glass or exclude tighter relations in a restricted ensemble.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Lerner and Bouchbinder, Low-energy quasilocalized excitations](https://arxiv.org/abs/2108.13859)
- [Boson peak in the vibrational spectra of glasses](https://doi.org/10.1103/PhysRevResearch.6.023053)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
