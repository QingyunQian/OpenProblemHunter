# Research log for PC-3404

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I used common control to remove the Hamiltonian from the observer error and retained the current-time damping sign of the delayed control.

## Verification

Checked the innovation correction, the delay interval before stochastic increments are available, every constant in the increment estimate, and passage from endpoint norms to the segment supremum.

## Scope

This is a sufficient criterion for the stated class, with a conservative measurement-to-damping restriction. The observer has the correct dynamics and actual measurement record but need not have the correct initial state.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/)

- [Feedback review](https://arxiv.org/abs/2609.06111)
- [Delay stabilization background](https://arxiv.org/abs/0709.1339)

## Prior work on this problem

[#8877](https://github.com/OpenRSI-Foundation/physics-commons/issues/8877) uses frozen-record observability and a local estimate. Here an observer can start even orthogonal to the plant. The proof uses damping of their error and preserves the stabilizing sign of the current-time part of an arbitrarily large delayed gain.

## Revision · 2027-01-01 06:00:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17766#issuecomment-8273397534)

Added the exact uncontrolled population law and isolated the signed feedback term. Limited the theorem to the monitored damped qubit and stated the additional observer and delay guarantees.

Robust delayed observation and stabilization of an already attracting, amplitude-damped qubit with efficient Z monitoring, γ > 24κ and small delay. General feedback-created attraction is open.
