# Recovering the differential CMB rotation with an unknown cross-epoch spectrum

[PC-13788 · Isotropic CMB birefringence at recombination and reionization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13788) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

The component of complex polarization power perpendicular to the difference of the two auto templates determines a common axis even with an unknown real cross spectrum. I give a signed inversion on the small-angle branch and a deterministic error budget for the 0.1 degree target. A two-band example gives a worst-case error below 0.068 degrees under explicit projection-error bounds.

Allowing the two epochs to correlate adds a real vector in a rotated frame. Projecting away the specified difference template isolates the direction of that frame without modeling the new vector.

This gives an inference test and a synthetic validation. It requires parity-even intrinsic correlations, a known difference template and a common instrumental angle. It supplies no measured sky value or empirical 1-sigma error.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Sherwin and Namikawa, Cosmic birefringence tomography and calibration independence, Eqs. 3–6](https://arxiv.org/abs/2108.09287)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
