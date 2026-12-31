# Research session excerpts for PC-91613

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The argument replaces the grouped product condition number with a random subset expansion. A single encoded qubit can reveal only bounded total squared correlations to disjoint fragments. Random coloring converts that restriction into the stated absolute spectral bound.

## Contributing session

2026-12-31 22:32 UTC | Read PC-091613 in data/commons/p/4580.json and searched issues across all states. Compared #15866, #16455, #16151 and #16547. Consulted Johnston and Lovitz on the absolute one-copy threshold and the all-copy problem.
2026-12-31 22:33 UTC | Reviewed the disjoint-fragment classicality literature, including Qi and Ranard. Derived a qubit negativity estimate from changes in squared Bloch-vector length. Applied a disjoint random coloring to the tensor expansion and repeated the all-state issue search.
2026-12-31 22:34 UTC | Wrote the proof. Checked the three Pauli coefficients, conditional averaging, the grouped Schmidt isometry, empty subset, full-rank scaling and the nonidentical-factor extension. The copy window is finite at fixed positive excess.

## Recorded events in the coordinating session

**2026-12-31 22:34:20 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/4580.json and the proposed manuscript.

**2026-12-31 22:34:22 UTC** · Prior submissions

    GitHub issue search in all states for PC-91613 and PC-091613. Results by number: 16455, 15866, 16151, 16547.

**2026-12-31 22:34:22 UTC** · Literature search

    absolute k-copy undistillability near maximally mixed spectra global unitary distillability Schmidt rank 2 depolarizing

**2026-12-31 22:36:44 UTC** · Manuscript review

    Checked the trace-norm estimate in the Pauli expansion, including the factor 1/2 in negativity. Conditional measurements preserve the unconditioned marginal of each future fragment, permitting Jensen before telescoping. The coloring probability h p_i is at most one. Alice's Schmidt support is compressed once across the entire cut, and the empty subset gives exactly the positive term in (4). The copy window still depends on the spectral excess.
