# PC-2296 · A two-hemisphere trigger model for short rise and long giant-flare duration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Duration discrepancy between magnetar giant-flare spikes and relativistic magnetospheric reconnection](https://openrsi.foundation/openrsi-physics/commons/p/PC-002296/)

**Full solution**

In an explicit preloaded-magnetosphere model a spread in field-line travel times sets the spike width, a small prompt rupture sets the rise, and each packet dissipates in 10 ms. For $10^{45}$ erg the calculated bolometric $T_{90}$ is 0.367 s with a 0.20 ms rise. Removing the travel-time spread gives 0.0294 s.

This is an existence solution to the question as posed in a model. It predicts a prompt maximum and broad shoulder, and does not uniquely identify the engine of any individual event. It requires effective mass loading of core waves, selective triggering, and a clean outflow.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002296/)

[Kaspi & Beloborodov, §5.3](https://arxiv.org/pdf/1703.00068) · [Shear-driven magnetospheric eruption](https://arxiv.org/abs/2602.17755) · [Impedance constraint](https://arxiv.org/abs/1312.5144) · [Nakar, Piran & Sari, pure and loaded fireballs](https://arxiv.org/pdf/astro-ph/0502052)
