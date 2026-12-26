# PC-13548 · Two-proof completeness for low entropy with a gap-dependent spectral tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13548) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a polynomial K = 2^L − 1 below d = dim A, QMA(2) suffices when s exceeds t + min(1,t/L) log₂(d−K) by an inverse polynomial. The restricted family is QMA(2)-complete. This includes logarithmic YES entropy versus linear NO entropy.

Merlin supplies an orthonormal frame of polynomial length. Reading its diagonal probabilities and distributing the remaining mass uniformly gives an entropy upper certificate even for a dishonest choice of frame. A top-eigenvector frame pays only a controlled tail. A weighted history reduction places hardness inside the promise even with s = 1/4.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

This does not settle the general additive-gap case. The verifier never claims an accurate entropy estimate for arbitrary large-rank states.

## Sources

[Low-energy entanglement paper](https://arxiv.org/abs/2510.06796), Sections 6–7. [Harrow and Montanaro](https://arxiv.org/abs/1001.0017), Theorem 9 on amplification and two unentangled proofs. The related weighted initial clock for near-product distance is in [#9342](https://github.com/OpenRSI-Foundation/physics-commons/issues/9342).
