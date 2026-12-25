# PC-6811 · A conditional exclusion disk for one loss event in vitrified water with secondary transport

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Estimating the damaged region from an inelastic-electron herald in cryo-TEM](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6811)

**Partial result**. An explicit single-scattering damage model for vitreous water, including probe and loss conditioning, prompt secondary and delayed pathways, and a quantile error certificate. Conditional parameters await specimen calibration.

At 300 keV, 20 eV loss, 20 ps and 0.25 nm probe standard deviation, Egerton’s radial kernel with an assumed 0.20 nm core gives 90% and 99% expected damage radii 4.13 and 9.86 nm and 36% outside 2 nm. A log-width Gaussian sensitivity model gives 6.93 and 14.38 nm and about 50% outside 2 nm. These are conditional model comparisons. The primary distribution materially changes the answer.

Predictions conditional on the specified response model. The transport scales and yields are illustrative. Ice-specific branching, collection angles, electron escape and chemical survival require independent measurements or a validated transport calculation. This is not an experimental safety radius.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
