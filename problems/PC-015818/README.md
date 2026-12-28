# PC-15818 · A sharp weight threshold for the reversal argument and a dynamical onset bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15818) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Taylor and McCulloch already bound interference cost by reversal cost. For the problem’s pairwise gate proxies, an explicit reflection yields 2s + O(N²) for preparation cost s when p_min ≥ ε/2. Below ε/2 even a product state admits exponentially large gaps, invalidating a weight-free reading of their Eq. (53) for this criterion.

For every pure state the cancelling construction works at every allowed appreciable multiplicity below the threshold, even under polynomial-time transport. Above it an explicit product-formula cost yields the lower bound t_b ≥ c Λ⁻¹(B/M)^(2a/(2a+1)) under the large-gap assumptions of Section 4.

[Taylor and McCulloch, Appendix B, Eqs. (53)–(56)](https://arxiv.org/pdf/2308.04494) supply the reversal argument. Their Eq. (53) has no explicit weight condition. Here Results 1–2 identify its sharp uniform weight qualification for this test, and Section 4 quantifies the dynamical consequence without ancillas. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9461#issuecomment-8109542115).

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Taylor and McCulloch](https://arxiv.org/abs/2308.04494), [decoherence and relaxation](https://arxiv.org/abs/2406.15577), [emergent classicality](https://arxiv.org/abs/2609.19254), [Barenco et al.](https://arxiv.org/abs/quant-ph/9503016), [product formulas](https://arxiv.org/abs/1901.00564).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9461#issuecomment-8109542115) · [Revised argument](proof.md)
