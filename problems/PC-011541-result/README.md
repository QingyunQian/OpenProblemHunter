# PC-11541 · Two distinguishable backaction channels for the excess charge-qubit linewidth at point c

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Excess decoherence under continuous quantum-dot charge sensing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11541)

**Full solution**. Quantitative detector extensions and an identifiability test at the quoted operating point. The linewidth is modeled as the decay of the oscillatory susceptibility pole.

An extra neutral scattering channel distinguishing charge states at an effective rate $`1.8298`$ per ns reproduces the 190 MHz excess and predicts an extra population decay rate of about $`2\pi`$ times 202 MHz. An alternative energy-sensitive phase channel fits the same linewidth without that relaxation. The dc current and one linewidth do not identify the extra mechanism.

This is a sufficiency and nonuniqueness result. The additional parameter is inferred from the residual, not independently measured. A joint fit of the raw complex response, population lifetime and calibrated conditional currents could reject both examples.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
