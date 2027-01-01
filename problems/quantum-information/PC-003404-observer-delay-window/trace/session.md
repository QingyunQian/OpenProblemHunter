# Research session excerpts for PC-3404

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I used common control to remove the Hamiltonian from the observer error and retained the current-time damping sign of the delayed control.

## Earlier working manuscript

## Delayed feedback
Seek a finite-horizon recurrence test via a controlled innovation path or a dissipative return drift plus a local supremum estimate. A noncommuting dark-state model with a delayed torque should make the neighborhood and delay interval explicit.

## Recorded events in the coordinating session

**2027-01-01 03:46:36 UTC** · Problem and sources

    Read PC-003404 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/170.json. Global recurrence and Lyapunov-Krasovskii stability conditions for delayed continuous quantum feedback

**2027-01-01 03:46:37 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-3404 and PC-003404. Search hits by issue number: 8877, 3506.

**2027-01-01 03:47:29 UTC** · Literature and priority check

    quantum feedback delayed stochastic stabilization delay global recurrence Lyapunov Krasovskii 2026 | Sources requested https://arxiv.org/abs/2609.06111 https://arxiv.org/abs/0709.1339 | Document searches

**2027-01-01 03:48:21 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:54:36 UTC** · Manuscript review

    Checked the innovation correction, the delay interval before stochastic increments are available, every constant in the increment estimate, and passage from endpoint norms to the segment supremum.

## Revision · 2027-01-01 06:00:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17766#issuecomment-8273397534)

Added the exact uncontrolled population law and isolated the signed feedback term. Limited the theorem to the monitored damped qubit and stated the additional observer and delay guarantees.

Robust delayed observation and stabilization of an already attracting, amplitude-damped qubit with efficient Z monitoring, γ > 24κ and small delay. General feedback-created attraction is open.
