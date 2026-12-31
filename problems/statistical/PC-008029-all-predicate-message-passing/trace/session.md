# Research session excerpts for PC-8029

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The Gaussian constrained bound transfers by replacing one full clause process at a time. A pulse approximation supplies the discrete dual with initial field. Its first active multiplier determines the restart for the delayed local messages. A separate gauge and deletion argument compares two distinct correlation conventions.

## Contributing session

2026-12-31 UTC
22:06  Read the official PC-008029 statement and cross-checked submissions for PC-8028, PC-8029, PC-8030 and PC-8031.
22:09  Read #16750 and #16984, Chen–Huang–Marwaha Definition 1.4, and Jones–Marwaha–Sandhu–Shi §6. Identified the difference between a fixed overlap parameter and uniform concentration.
22:10  Reviewed the finite-grid dual and the sparse one-clause response in the pinned #16750 manuscript. Compared the first inactive block in the presence of a linear field.
22:11  Constructed a finite restart at the first active time, with a separate Gaussian seed for the missing variance. Developed the exact-count parity example using a dropped fraction of clauses.
22:12  Wrote the uniform tree transfer, the lower bound without a continuum minimizer and the finite covariance recursion. Checked that the final sign has the required correlations with all past messages.
22:13  Checked the Fourier support and mask conditioning in the counterexample, the deterministic table selection, and the uniform tree comparison. Rechecked all issue states for PC-8029.

## Recorded events in the coordinating session

**2026-12-31 22:18:27 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/401.json and the proposed manuscript.

**2026-12-31 22:18:28 UTC** · Prior submissions

    GitHub issue search in all states for PC-8029 and PC-008029. Results by number: none.

**2026-12-31 22:18:28 UTC** · Literature search

    overlap concentration hardness sparse CSP all odd linear mixtures AMP extended dual spin glasses algorithm threshold random predicates

**2026-12-31 22:18:53 UTC** · Manuscript review

    I checked the whole-slot covariance with repeated indices, the two independent sources of variance at the restart, the last-column identity in the Gaussian score, and the deletion-mask calculation. Two independent masks can replace the selected tables at a cost of at most $1/n$ in the expected squared overlap. The event that all clauses are retained shows why the counterexample is excluded by uniform independent resampling.
