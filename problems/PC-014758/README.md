# A two-direction inverse for Ganymede with an affine external field on each pass

[PC-14758 · Separating permanent internal quadrupole moments from ocean induction in Ganymede’s magnetic field](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14758) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Four distinct radii on each of two nonparallel radial tracks suffice to separate all five quadrupole coefficients, an unknown permanent dipole and a complex scalar induction response under a phase-rank condition. I derive a noise amplification bound and show that one direction leaves two quadrupole degrees of freedom.

Fit the two radial decays jointly with independent constant and linear external fields. The angular inverse uses the trace constraint on the quadrupole and a difference of dipoles between phases.

The result concerns a frozen-phase observing design. It gives no Galileo or Juno estimate. Field changes during a pass, nonaffine currents and nonradial geometry must be included in the residual budget or the forward matrix.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Plattner et al., On Ganymede’s Magnetic Quadrupolar Strength](https://www.alainplattner.net/downloads/Plattner%2B2023.pdf)
- [A Review of Electromagnetic Induction on Planetary Bodies](https://pmc.ncbi.nlm.nih.gov/articles/PMC13194380/)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
