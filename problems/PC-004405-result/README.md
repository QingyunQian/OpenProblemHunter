# PC-4405 · A wall endpoint correction to damped spectral flow and an exactly soluble avoided crossing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Balance of damped edge modes in passive topological photonic cavities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4405)

**Partial result**. The signed count for continuum coupled-mode generators with a compactified bulk and possibly unequal wall limits. The thermal inference can also be tested independently of this model.

For compression plus a decaying compact surface perturbation and a finite surface block, the signed flow is $`C+n_-(A_-)-n_-(A_+)`$. An explicitly coupled, passive wall cancels a unit flow by opening an avoided crossing. Such a wall has distinct high-momentum limits. The calculation does not establish its realizability as a Maxwell termination.

The theorem assumes norm limits, a pole-free finite-component bulk evolution symbol and a particular class of opaque terminations. The wall in the example has a direction-dependent response at infinity. The question for arbitrary physical Maxwell walls remains open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
