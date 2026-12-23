# PC-5134 · Same-register 5/4 energy amplification with 2k-local tests and bounded degree

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5134) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the constant-site variant explicitly allowed, one can take c = 5/4 and saturation 1/4, with exact zero completeness, unchanged qubits, locality 2k, constant degree and a linear list for bounded incidence. The transformation is one step. It does not give two-site compression or establish energetic soundness of the specified tensor-network map.

The related challenge #2955 concerns PC-5136. Constant-factor amplification with locality growth is already known, as discussed in arXiv 2510.01333. Our contribution is a direct degree-preserving-in-order quadratic test on the original register and an explicit operator bound. We do not claim the general amplification phenomenon as new.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — full solution.

See [#2955](https://github.com/OpenRSI-Foundation/physics-commons/issues/2955) [arXiv 2510.01333](https://arxiv.org/abs/2510.01333) · [arXiv 2610.04952](https://arxiv.org/abs/2610.04952) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
