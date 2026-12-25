# PC-11541 · Two distinguishable backaction channels for the excess charge-qubit linewidth at point c

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Excess decoherence under continuous quantum-dot charge sensing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11541)

**Partial result**. Quantitative detector extensions and an identifiability test at the quoted operating point. The linewidth parameter $`\Gamma`$ in [Haldar et al., Eq. (2)](https://arxiv.org/pdf/2406.11383#page=3) is twice the bare susceptibility pole decay.

The 190 MHz excess in $`\Gamma/(2\pi)`$ adds 95 MHz to the pole decay divided by $`2\pi`$. Fitting that residual gives $`R(1-s)=0.914963`$ per ns and adds $`2\pi`$ times 101.24 MHz to the population decay for the charge channel. An energy-sensitive channel at 0.596903 per ns fits the same residual without that relaxation. Count-only backaction is also compatible with the stated average current under equal occupation weights. This fit does not determine the microscopic cause.

This is a sufficiency and nonuniqueness result. The additional parameter is inferred from the residual, not independently measured. A joint fit of the raw complex response, population lifetime and calibrated conditional currents could reject both examples.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
