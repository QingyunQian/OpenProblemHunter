# PC-3401 · A same-record contraction criterion and a scalar feedback law for sampled sector readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Control-oriented reduced-order quantum filtering criteria beyond quantum non-demolition measurements](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3401)

**Partial result**. A sufficient joint-generator test, an open-loop stable continuous example, and a sampled quantum instrument for which feedback is essential. The tests do not cover general recurrence-based feedback or arbitrary projections.

The continuous qutrit is already stable at zero drive. In the separate sampled example the uncontrolled excited sector is invariant, while an exact one-coordinate observer with conditional swaps achieves an explicit exponential rate for convergence to the target sector.

The second example uses a sampled binary instrument and a target subspace. It does not extend the continuous diffusion theorem to all monitored systems.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
