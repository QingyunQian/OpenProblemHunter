# Research session excerpts for PC-3403

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I replaced a comparison between feedback trajectories by an exact regression bound inside one bin. A leakage-dependent scaling avoids division by a vanishing error estimate.

## Earlier working manuscript

## Prediction by the integrated current
Use a concave quadratic leakage certificate. The covariance with the exact digitized increment is available from two deterministic instrument moments and gives a lower bound for posterior variance. Scale the leakage block by its current population before Taylor expansion to make the remainder relative.

## Recorded events in the coordinating session

**2027-01-01 03:12:55 UTC** · Problem and sources

    Read PC-003403 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/170.json. Sampled-data closed-loop stability bounds for finite-bin quantum instrument feedback

**2027-01-01 03:12:56 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-3403 and PC-003403. Search hits by issue number: 1541, 438, 4868, 326, 511, 12188, 8877, 3541, 3563, 3567, 3571.

**2027-01-01 03:22:12 UTC** · Literature and priority check

    closed loop contraction finite time bin quantum Bayesian instrument feedback Lyapunov diffusive covariance Barchielli Rouchon | Sources requested https://arxiv.org/abs/2609.06111 | Document searches

**2027-01-01 03:22:40 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:24:13 UTC** · Manuscript review

    Verified the reference-measure second moment, the direction of the variance inequality, the block similarity for left and right actions, and the relative remainder as p approaches zero.

## Revision · 2027-01-01 06:17:26 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17746#issuecomment-8273207895)

Proved the open-loop implication for Hamiltonian-only controls and supplied a two-action qutrit with explicit constants, exact held-bin check and a stationary obstruction for each constant action.

Conditional sufficient sampling bound for homodyne instruments with selectable Lindblad actions, including a dissipative qutrit where every admissible constant action fails. Pure Hamiltonian stabilization of an invariant QND plant without open-loop decay is not covered.
