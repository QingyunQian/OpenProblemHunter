# Research log for PC-5643

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The design uses fixed frames and a total outcome rule. I checked null and multiple-click cases, the extremal input criterion and the finite-sample decision rule separately from the prediction of optical performance.

## Verification

I independently checked the four signed phase offsets and the modulo-three deterministic bound. The loss diagonal is −2 times the probability of at least one arrival. The normalized negative score matrix has nonnegative two-by-two minors, leaving a single determinant test. The unequal transmission example gives a positive advantage at u=13/20 and a negative one at u=1. The concentration bound uses a score range of eight.

## Scope

Optical performance is a model prediction. The test keeps every clock frame without fair sampling and requires independent settings and locality. No measured p-value is reported.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005643/)

[1] Acín et al., [Quantum non-locality in two three-level systems](https://arxiv.org/abs/quant-ph/0111143).

[2] Vedovato et al., [Postselection-Loophole-Free Bell Violation with Genuine Time-Bin Entanglement](https://doi.org/10.1103/PhysRevLett.121.190401).

[3] Vijayadharan et al., [Postselection-loophole-free Bell test under strict spacetime constraints](https://arxiv.org/abs/2608.28190).

[4] Dekkers et al., [Observing High-dimensional Bell Inequality Violations using Multi-Outcome Spectral Measurements](https://arxiv.org/abs/2506.20796).

## Prior work on this problem

The CGLMP settings and nonmaximal-state advantage [1], active two-bin receivers [2,3] and spectral multi-outcome experiments [4] are precedents. I derive a three-bin source-design boundary accounting for the full null-assigned trial stream. No earlier Commons solution located.
