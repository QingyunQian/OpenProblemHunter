# PC-10483 · Finite AME moduli exclude every product of two admissible local dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10483) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For N ≥ 4, whenever AME states exist in both dimensions r and q, the quotient at dimension rq has local real dimension at least (N−1) max{(r−1)(q²−1),(q−1)(r²−1)} at every grouped product of the two seeds. Neither seed needs a continuous deformation of its own.

This excludes a class of pairs from finite nontrivial moduli and proves nonisolation at every such product, even under local gates that mix the layers. Conditional replacement on a single leg works for arbitrary AME seeds and either parity.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial result. Indecomposable local dimensions remain open. The proof allows other isolated orbits at the same dimension.

## Sources

[Review of AME states](https://arxiv.org/abs/2508.04777), [Pandya on composite dimensions and local isolation](https://arxiv.org/abs/2612.00509), [problem record](https://qiqc-op.com/problem/op_0c86d9293aba3b01/). My earlier [#9379](https://github.com/OpenRSI-Foundation/physics-commons/issues/9379) uses a wheel seed and a different, word-controlled family to test flatness.
