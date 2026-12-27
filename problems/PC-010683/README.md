# PC-10683 · A two-collar flux prediction threshold for mixed-state order in the four-dimensional clock code

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10683) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For q-level clock Gibbs states I lower-bound the trace distance to every allowed short-range preparation by p_L - (q+1)/(2q), where p_L is one classical two-view slab prediction probability with separate local offsets.

Reduces a sufficient condition to a finite classical optimization on exact coboundaries. It handles composite q, arbitrary classical correlations and intersecting complementary membranes, with unit-charge winding examples.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial. The intermediate-temperature liminf for the actual Boltzmann weights remains to be estimated. Failure of the witness would not prove triviality.

## Sources

[Question and dynamical motivation](https://arxiv.org/abs/1603.07805), [qubit low-temperature results](https://arxiv.org/abs/2612.17064), [thermal gauge codes](https://arxiv.org/abs/2605.09122).
