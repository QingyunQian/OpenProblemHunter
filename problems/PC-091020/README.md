# PC-91020 · First-passage coupling forces escape for arbitrary masks down to 51 percent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91020) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Escape holds for every allowed a and every deterministic mask array when 0.51 <= c < 0.75, including the proposed test c=3/5, a=17/20. More generally the sufficient condition is -log(1-c) > log(a/c)-1+2c/a.

Couple the backward response at first passage across a common index cut. A cardinality majority gives overlap of the stopped laws even when a single sampling mask retains less than half the response weight. Separate the regularity and superdiffusion exponents.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial. Condition (1) leaves a narrow region just above 1/2. No counterexample there is claimed.

## Sources

[Zhang and Cui, proposal #9140](https://github.com/OpenRSI-Foundation/physics-commons/issues/9140), [their proof, ``3,5–8](https://github.com/DelicateNorman/majority-memory/blob/2e06149adefa9ec2960ca77488463b576cc80ac3/proof.md), [Wang and Yang](https://arxiv.org/abs/2612.41078).
