# PC-6812 · Optimal adaptive diffraction masks and a strict finite-dose Bayes risk gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Adaptive phase-structured illumination surpassing random phase illumination in single-pass diffraction-plane TEM phase retrieval](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6812)

**Partial result**. An explicitly chosen weak-phase ensemble, with exact sequential optimality over phase-only masks and a quantitative gap to independent uniform random masks at every dose.

Partial result for $`N=2`$ only, with known magnitude $`\delta`$ and unknown sign. For relative phase equally likely to be $`\pm\delta`$, optimal mean squared error after $`m`$ electrons is $`\delta^2\cos^{2m}\delta`$. Every nonadaptive schedule is strictly worse for $`m\ge2`$. The gain over random masks has an explicit exponential lower bound. The general image with $`N-1`$ unknown relative phases remains open. The adaptive measurement and overlap law are due to Acín et al.

A finite Bayesian example with an informative prior. No universal advantage is asserted for unknown continuous images. The detector is ideal and the phase is estimated on a fixed unwrapped weak interval.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
