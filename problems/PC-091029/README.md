# PC-91029 · Exact three-spin optimum, uniqueness and stability of the Ising ring thermometer

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91029) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For n = 3, C_3 = U_3 lies strictly between 1.705834422156 and 1.705834422157. All eight maximizers are local spin reversals of a single uniform h = J > 0 optimum. The deficit is locally quadratic in distance to this orbit.

The six independent fields and bonds give one log-parity constraint. Compactification excludes all diverging sequences. A branch comparison rules out splitting even one of the three tied levels, and leaves a strictly log-concave one-parameter problem on the allowed interval.

## Reproduction

Run `python3 verify.py` using the standard library for the [rational comparisons and bisection](trace/check.txt).

This settles n = 3. Equality for every n remains open here. The one-constraint reduction is specific to the triangle.

## Sources

[Abiuso et al., periodic chain comparison](https://arxiv.org/abs/2211.01934), [proposal #9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177), [proposers' asymptotic argument](https://github.com/DelicateNorman/ising-ring-thermometry/blob/9043954126cfaede96c99fcde7079a091d326245/proof.pdf).
