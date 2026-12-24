# PC-8341 · A non-Gaussian direction improves both pulse divergences in sequential hetero-homodyne illumination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal probe for the fixed hetero-homodyne quantum-illumination sequential test](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8341)

**Negative result**. Independent repeated pulses and the exact joint likelihood of the return heterodyne record and matched idler homodyne. Common sufficiently small error bounds, fixed finite mode count and equal transmitted energy.

At $`M=1000`$, signal brightness $`n=10^{-3}`$, background $`N_B=99`$ and power reflectivity $`\kappa=10^{-4}`$, a perturbation in the total pair number amplitudes improves both directed relative entropies. The ensuing sequential test uses strictly fewer expected pulses than the TMSV benchmark for all sufficiently small common error tolerances.

The improvement can be extremely small. This result refutes universal exact minimization. It gives neither a better leading low-SNR constant nor a practical transmitter recommendation. The perturbation is within a pulse, with no correlation between pulses.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
