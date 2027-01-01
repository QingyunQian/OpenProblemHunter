# Research log for PC-6204

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The conditional state was computed before normalizing over stochastic arms. The false-ground factor was then minimized at fixed misclassification level and the fidelity test checked without discarding out-of-sector events.

## Verification

Final emitter patterns have orthogonal electron strings for different initial sites. The generating function at f=0 recovers the true yield. The logarithmic derivative gives a unique positive optimum. In the pair estimator, half the trials times the reciprocal pair count times N−1 gives the required coefficient 1/N for each exchange observable.

## Scope

The exact expression assumes iid arms and the specified diagonal readout. Additional interactions enter a sufficient trace-norm budget. Synchronization, readout and the electron witness have not been demonstrated here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006204/)

[1] Ran et al., [Heralded Generation of Multipartite Free-Electron W-State Entanglement](https://arxiv.org/abs/2605.17802), especially the local arm dynamics, weighted resources and detuning analysis.

## Prior work on this problem

Ran et al. [1] give the ideal herald law, including weighted and detuned examples. The added calculation includes fluctuating amplitudes and misclassified residual emitters and optimizes the resulting tolerance. No earlier Commons solution was located.
