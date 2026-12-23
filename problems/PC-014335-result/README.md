# PC-14335 · Removing all Y letters with a single constant-gap code penalty

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14335) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The constant-gap normalized XZ problem is equivalent under deterministic gap-preserving reductions to the corresponding problem allowing every Hermitian Pauli string. This holds separately for lists and for samplers, without a locality assumption. We also give a randomized sampler-to-list reduction. This isolates the Pauli norm obstacle and does not prove QMA-hardness.

Our earlier challenge #2908 concerned the input convention. We use the updated distinct null output. We found no earlier solution issue. This reduction avoids a penalty per Y by representing every real Pauli with disjoint masks on the same code.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See [#2908](https://github.com/OpenRSI-Foundation/physics-commons/issues/2908) [arXiv 2403.13084](https://arxiv.org/abs/2403.13084) · [arXiv 2606.09588](https://arxiv.org/abs/2606.09588) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
