# PC-4810 · Complex Haar BosonSampling hardness via one bunched spectator output

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4810) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Yes under the all-occupation-vector multiplicative guarantee of PC-4810. For any fixed positive failure exponent and fixed computable quadratic mode scaling as in the question, the sampler would collapse PH. We use a highly collisional output, a small prescribed block and approximate counting. We do not obtain this conclusion for a promise limited to collision-free patterns.

This uses linear optics and approximate counting. Unlike an interpolation argument, it plants a small optical count test and puts all spectators in one output mode. Their common factorial and product factor cancel in the decision threshold. The related PC-4809 submission #5482 uses the same counting predicate on qubits. The optical planting and interference estimates here are separate.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — full solution.

See  [arXiv 1011.3245](https://arxiv.org/abs/1011.3245) · [arXiv 2411.04566](https://arxiv.org/abs/2411.04566) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
