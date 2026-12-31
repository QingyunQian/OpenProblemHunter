# Research session excerpts for PC-11493

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The key ordering is to choose a large finite cap first, allow a long but finite waiting window depending on it, and only then choose a late bounded snapshot. Compactness on stopped windows and dispersion of the gain error replace the preliminary cap-dependent local moment by one depending only on the snapshot bound. A second application of the frequency estimate closes the argument.

## Contributing session

2026-12-31 UTC
22:40  Read the official expert-verification PC-011493 statement and searched all submission states. Read the related #16479 result for PC-11494 and searched the large-data relaxation literature.
22:41  Consulted the pinned PC-11494 proof at ac9b7fb14aaf593c1dc48270fe75d6849d40a440, in particular the compactness and polynomial bounds. Checked Theorem 1.20, equations (1.27)–(1.28), of arXiv:2610.12093v3.
22:42  Checked the periodic free-transport rigidity reference in §4.1 and Goel's Zenodo v2 record. Repeated the issue search and identified the temporary-cap and repeated coercivity argument.
22:43  Wrote the bounded-subsequence proof. Checked the sliding-window length choice, order of the cap and late-time limits, Duhamel absorption and right extension under only local polynomial bounds.

## Recorded events in the coordinating session

**2026-12-31 22:43:49 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/574.json and the proposed manuscript.

**2026-12-31 22:43:50 UTC** · Prior submissions

    GitHub issue search in all states for PC-11493 and PC-011493. Results by number: 11493.

**2026-12-31 22:43:50 UTC** · Literature search

    Boltzmann large data mild solutions weighted exponential convergence subsequence t_n bounded torus relaxation polynomial restart He Jiang Kim Lee Park

**2026-12-31 22:44:43 UTC** · Manuscript review

    Checked the angular hypotheses against (1.2) and the terminal mixed second-moment hypothesis in (1.27) of He et al. v3. The late-window compactness argument uses entropy production only under a fixed finite temporary cap. The first damping constant may depend on that cap and only fixes a finite sliding length. The recovered moment and the second damping constant depend on the bounded subsequence, independently of the cap. The strict improvement and the short-time upward bound preclude a finite first exit. No uniform bound on the time gaps is used.
