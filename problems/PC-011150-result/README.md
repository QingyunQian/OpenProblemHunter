# PC-11150 · A parameter-free onset-speed bound excludes smooth diffusive cross-phase heating at the central squeezing estimates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of purity loss during long pulses of inverted-potential librational squeezing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11150)

**Partial result**. A conditional exclusion and data diagnostic for a heated auxiliary libration. Covers arbitrary initial thermal variance, diffusion coefficient and cross-phase strength, even beyond the small-phase expansion. Mechanical forces that change squeezing or displace the state during inversion remain open.

For an accumulated random rotation from integrated diffusing libration energy, the logarithmic loss of covariance anisotropy grows at most as duration to the fourth power. The 250 ns central values restrict the 300 ns uncertainty product to at most 3.18 under conservative trace and baseline ceilings. Fig. 2d suggests a much larger product. Merely increasing a constant cross-phase coupling cannot fix this onset discrepancy.

A central-value incompatibility in a specified transfer model. There are no raw joint error bars here, so this is not a statistical rejection. The auxiliary may itself become dynamically unstable or enter through a noncommuting torque. The result bounds covariance-inferred purity only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
