# PC-90299 · A polynomial-loss-free adaptive Pauli tomography lower bound with explicit rank and accuracy

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90299) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a universal r₀, r₀≤r≤2^N and all sufficiently small positive ε, adaptive Pauli tomography needs Ω(ε⁻² (3/2)^N r^{log₂(20/3)}) copies, with no powers of N lost. At full rank this gives Θ(10^N/ε²). The intermediate-rank exponent gap is still open.

The exponent in #4000 had polynomial losses. A constant-rank inverse background and all-weight Assouad cube give a uniform finite-sample inequality, matching the full-rank rate up to constants. See #3121 for the upper side. No new intermediate-rank exponential slope is claimed.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4000](https://github.com/OpenRSI-Foundation/physics-commons/issues/4000) · [#3121](https://github.com/OpenRSI-Foundation/physics-commons/issues/3121). Related background is available in [arXiv 2507.22001](https://arxiv.org/abs/2507.22001) · [arXiv 2108.06312](https://arxiv.org/abs/2108.06312).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
