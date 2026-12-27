# PC-1197 · A fourth-root obstruction to exponential pilot-wave relaxation on the full grid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1197) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For M=K^2 and K at least two, the cell entropy at return j is bounded below by c exp[-C(K+sqrt(K) j^(1/4))] uniformly in the phases. A true exponential tail to zero is impossible on the full mesh.

Gives a high-accuracy first-hitting-time lower bound and rules out exact cell equilibrium at any finite return. The key is cancellation of the first harmonic self-term of the far-field return map.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial. This small tail obstruction allows both zero liminf and positive residue. It does not predict the typical residue or saturation time at a positive plateau.

## Sources

[Abraham, Colin and Valentini](https://arxiv.org/abs/1310.1899), [related confinement question and earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9966).
