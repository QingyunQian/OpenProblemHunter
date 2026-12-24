# PC-5593 · An order lambda squared negative eigenvalue on the naturally correlated Redfield domain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Weak-coupling positivity of the Redfield equation on Mori's naturally correlated domain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5593)

**Full solution**. Counterexample to the uniform little-o claim under the stated thermal and two-point integrability assumptions. The reservoir has a continuous distribution of two-level splittings.

A positive joint preparation cancels the transient for every nonnegative time. Nevertheless a nonsecular coherence feeds population at order $`\lambda^4`$ per unit time. At $`t=1000/\lambda^2`$ the negative part divided by $`\lambda^2`$ tends to a strictly positive constant exceeding 140.

This uses a thermal direct-integral reservoir. It has integrable correlations of the centered coupling as required, without a mixing assumption for arbitrary bath observables. The claim concerns the specified Redfield semigroup, not positivity of exact system evolution.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
