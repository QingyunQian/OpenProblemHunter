# PC-6810 · Sharp local information regions for multipass imaging with a damage budget at each pixel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multi-parameter dose-efficiency bounds of adaptive inter-pass wavefront modulation in multi-pass transmission electron microscopy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6810)

**Full solution**. Independent single electrons, coherent unitary controls, elastic phase masks with independent loss, unobserved inelastic channels, local unbiased contrasts at a calibrated point. Both with and without a lossless reference.

With coherent storage and an empty reference path the sharp simultaneous information supremum is diagonal with entries $`4d_j\eta_j/(1-\eta_j)^2`$. Without bypass I give convergent finite optimizations with an explicit tail error. Uniform multipass has a separate explicit matrix frontier. All comparisons charge the same per-pixel damage.

This is a local information bound. It assumes regular readout and expected budgets at the working point, excludes collective inputs and does not imply a global unbiased phase measurement. The reference assumption affects what can be attained.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
