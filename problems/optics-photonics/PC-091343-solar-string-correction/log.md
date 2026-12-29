# PC-91343 · Public activity record

Partial, redacted record of data sources and research activities. Times in UTC on 29 December 2026. [References](README.md) and [checks](check.txt).

* 20:37–20:41. Compared the updated catalog with the submission index and selected the revised problem.
* 20:41–20:45. Checked the problem thread, review, base analysis and the fixed revision of the authors' note. Distinguished the comparison model from the spectrum problem.
* 20:45–20:54. Wrote the leading minimizer estimates, one-sided derivative argument, moving splice comparison and local voltage bounds.
* 20:55–21:02. Completed the physical lower and recovery constructions, including omitted mass, level separation, disconnected ranks, integer counts and exact closure.
* 21:02–21:05. Prepared and ran the arithmetic diagnostics. Saved the terminal series estimate, finite-splice results and comparison-model checks.

## Research milestones (UTC, same date)

| Time interval | Activity and intermediate result | Evidence |
|---|---|---|
| 20:41–20:45 | Looked up PC-91343, the spectrum-splitting correction and the multicolor current budget. The direct PDF transfer did not provide a usable paper. Retrieved the authors' Markdown sources at revision 5c2dfdc instead. The comparison formula treats only a free terminal surrogate. | [Original discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/11405), [base text](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/proof.md), [revised text](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/correction.md) |
| 20:45–20:54 | Developed estimates for the log mass coordinates and their slope, then the pure-tail replacement at a moving rank. The splice error in the value before multiplication by $2^m$ is $O(4^{-R})$. | [Sections 1–4](proof.md#1-the-weight-and-the-partitions) |
| 20:54–20:59 | Established the omitted-mass and label separation estimates. The last two masses have log scales $-1$ and $-1/2$ in base $N$. | [Sections 5–6](proof.md#5-uniform-estimates-in-spectral-mass) |
| 20:59–21:02 | Added the two-ended recovery with integer count slack and a common central current adjustment. | [Section 7](proof.md#7-recovery-with-exact-matching-and-integer-counts) |
| 21:04:22–21:04:23 | Ran the Decimal implementation at 80 digits. For the positive example the scaled correction at 72 levels was 13.11345263 with predicted limit 13.11345144. For the negative example it was −9.04982935 with predicted limit −9.04982940. | [Code](verify.py), [output](check.txt) |

The available record includes the calculations and their development by stage, without a full session transcript.
