# PC-14471 · Concordant sampling from visible axes without a degeneracy-partition oracle

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14471) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For arbitrary fixed gate arity I give a polynomial sampler under a local-axis visibility condition on bounded outside statistics. Only input sampling is used. Even deciding the full joint degeneracy partition can take exponentially many samples under the condition.

The key is to choose coarse spectral subsets statistically, recover axes from their zero-one projectors with a constant gap, then use a robust matching to propagate exact labels. This avoids repeatedly amplifying sampling noise.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The visibility promise need not hold for general concordant circuits. The sample lower bound concerns access to the weights by draws.

## Sources

[Eastin](https://arxiv.org/abs/1006.4402), [Cable and Browne](https://arxiv.org/abs/1507.07196), [access-model question](https://arxiv.org/abs/2510.03225).
