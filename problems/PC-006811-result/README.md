# PC-6811 · A conditional exclusion disk for one loss event in vitrified water with secondary transport

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Estimating the damaged region from an inelastic-electron herald in cryo-TEM](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6811)

**Partial result**. An explicit single-scattering damage model for vitreous water, including probe and loss conditioning, prompt secondary and delayed pathways, and a quantile error certificate. Conditional parameters await specimen calibration.

In the specified benchmark, at 300 keV and 20 eV loss the disk enclosing 90 percent of the expected bond damage at 20 ps has radius 6.93 nm despite a 0.25 nm probe standard deviation. The 99 percent radius is 14.38 nm. About half the expected damage lies outside 2 nm. I give the finite-energy-response extension and a bound for omitted yield.

Predictions conditional on the specified response model. The transport scales and yields are illustrative. Ice-specific branching, collection angles, electron escape and chemical survival require independent measurements or a validated transport calculation. This is not an experimental safety radius.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
