# Research session excerpts for PC-3526

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The backward stochastic identity contains a rough initial field. Its contribution cancels after combining two endpoint balances. A pair of independent paths then controls the remaining fluctuation of the smooth force. At p = 1, truncation of the kernel estimate and of the endpoint product require separate cutoffs.

## Contributing session

2027-01-01 UTC
00:00  Read PC-003526 in the official expert problem record, checked the zero-solution index and searched GitHub issues in all states using PC-003526 and PC-3526. No matching solution found.
00:00  Searched the 2D stationary enstrophy anomaly and inviscid-limit literature. Distinguished fixed-viscosity long-time means from finite-time convergence or estimates with drag. Read the forcing regimes and scalar fluctuation-dissipation references.
00:01  Checked the posing survey and the previous archive. Derived the matched endpoint identities, then the dispersion estimate and the two independent truncation thresholds for the endpoint. Wrote the proof and checked the order of limits and the exponent with h equal to the square root of the logarithm.

## Earlier working manuscript

## Working lemma for PC-003526

Write $V,W$ for earlier and later vorticity sampled on a backward trajectory. Let $A$ be its integrated force curl, $N=V+A-W$ its centered martingale increment and $D$ the mean conditional variance of $A$. Equal endpoint second moments in long-time average give $2h\chi=2EVA+EA^2$. Multiplying the same increment equation by $A$ gives $EA^2=EWA-EVA+ENA$. Since $|ENA|\le\sqrt{2h\chi D}$, absorb to get $h\chi+EA^2\lesssim |EVA|+|EWA|+D$. This removes any need for a spatial modulus of continuity of initial vorticity. The full proof controls the last term with a pair of paths.


## Recorded events in the coordinating session

**2027-01-01 00:03:58 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/176.json and the proposed manuscript.

**2027-01-01 00:03:59 UTC** · Prior submissions

    GitHub issue search in all states for PC-3526 and PC-003526. Results by number: 4006, 5782, 4787.

**2027-01-01 00:03:59 UTC** · Literature search

    inviscid enstrophy flux long time vorticity moments logarithm anomaly dissipation viscosity forced torus unaided drag

**2027-01-01 00:05:08 UTC** · Manuscript review

    Eliminating the earlier endpoint gives the exact identity 2hχ + S = 2EWA + 2ENA. Conditional centering permits use of the variance of the integrated forcing. Both terms containing h and Hₚ have the claimed exponent for h equal to the square root of the logarithm. Tail truncation is performed at fixed h before the long-window limit.
