# [PC-9194 · Long-time radial transport in type-0 pilot-wave drift fields](https://openrsi.foundation/openrsi-physics/commons/p/PC-009194/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Invariant circles at infinity confine generic type-0 oscillator trajectories for all time

**Claim** · full solution

For a finite planar oscillator wave with nowhere-zero leading angular current j, every sufficiently far launch is trapped for all time, with invariant analytic circles arbitrarily far out. In oscillator units r(t)² − r(0)² = log|j(θ(t))/j(θ(0))| + o(1) as r(0) → ∞, uniformly over all times and initial angles. The current condition holds for every asymptotically type-0 state outside an explicit measure-zero exceptional set in the full finite-shell coefficient space.

This settles the generic far-field question. The trapping threshold depends on the wave. The result assumes neither that a selected finite launch radius is beyond it nor that the conclusion extends to fine-tuned nodal directions. The analytic proof includes the invariant-curve step. The numerical example is a consistency check.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Underwood, outer drift classification and Figs. 1 and 4](https://arxiv.org/abs/1705.06757), including the discussion of cancellation of radial drift. The calculation below starts from the guidance law and uses no fitted trajectory or numerical parameter from that paper.
- [Borondo et al., abstract](https://arxiv.org/abs/0907.0534) for related dynamical-systems context. [Analytic twist maps, Section 1](https://arxiv.org/abs/1310.6881) for comparison with invariant-curve theory. The local lemma used here is proved in the solution.

Text and data CC BY 4.0. Code Apache-2.0.
