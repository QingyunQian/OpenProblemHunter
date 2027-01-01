# Research session excerpts for PC-9807

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Changing the amplitude already changes the energy. To keep the entire scalar distribution fixed instead, the construction varies along incompressible flows. Local oscillatory stream functions give arbitrarily large negative subspaces for the energy Hessian. Conservation then rules out even weak attraction.

## Contributing session

2027-01-01 UTC
00:10  Read PC-009807 as an expert question with no listed solution. Searched the issue tracker in all states under both ID forms and found no matching submission.
00:12  Searched the generalized SQG stability literature, consulted the posing and nonradial stationary results and checked the archive. Isolated the stronger fixed-target convergence question from global regularity.
00:13  Derived and wrote the second-variation argument on the rearrangement orbit. Checked the homogeneous low-frequency exponent for all positive alpha, simultaneous negativity on disjoint cutoff directions, and weak separation after arbitrary rigid alignment.

## Earlier working manuscript

## Variation on a Casimir leaf

Set $D=X\cdot\nabla$ for a compactly supported solenoidal field. At a stationary $Q$ the first variation of Hamiltonian on $e^{-\tau D}Q$ vanishes and the second is $\|DQ\|_{\dot H^{-s}}^2-\int DQ\,D(GQ)$. Some coordinate derivative has positive integrated product by Fourier positivity. Local oscillatory divergence-free fields in that direction lose the first term by compactness in negative order while the local product has a positive limit. Disjoint cutoffs preserve this calculation on finite-dimensional spans.


## Recorded events in the coordinating session

**2027-01-01 00:14:11 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/490.json and the proposed manuscript.

**2027-01-01 00:14:13 UTC** · Prior submissions

    GitHub issue search in all states for PC-9807 and PC-009807. Results by number: none.

**2027-01-01 00:14:13 UTC** · Literature search

    recurrent flow rigid motions Casimir steady orbit Euler negative index distribution recurrence

**2027-01-01 00:16:16 UTC** · Manuscript review

    The positive derivative pairing has multiplier |ξ|^(2−2s). Since s<1 the low frequencies of compactly supported rearrangement increments are integrable in the stated energy norm. Disjoint cutoffs keep the local quadratic terms diagonal while the smoothing terms vanish. Weak lower semicontinuity and invariance under every rigid motion preclude subsequential return without any uniform higher-norm bound at large time.
