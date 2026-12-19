# A two-temperature conductivity contrast that bounds the width of a bulk energy filter

[PC-1911 · Sharp electron-energy filtering at barriers in three-dimensional bulk thermoelectrics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1911) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A signed contrast of chemical-potential derivatives cancels smooth quadratic backgrounds and yields a quantitative exclusion test for broad monotone filters. Its signed kernel gives a lower bound on the fraction of the conductance rise inside a specified energy window. At a trial energy, twice the positive error-corrected contrast is a lower bound on the rise within four thermal energies.

The derivative contrast suppresses an unknown polynomial bypass. Convexity in a transformed energy coordinate locates both the positive lobe and the maximum exactly.

This is a transport diagnostic with a frozen transport distribution, calibrated sweep and bounded background curvature. It does not demonstrate fabrication or infer the microscopic scattering rate from conductivity alone.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Garmroudi et al., Energy filtering-induced ultrahigh thermoelectric power factors in Ni3Ge](https://arxiv.org/abs/2501.04891)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
