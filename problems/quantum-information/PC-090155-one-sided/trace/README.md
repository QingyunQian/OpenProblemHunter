# Selected dated research records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial record of the work on 29 December 2026. Times below are UTC from the session clock or the remote command start. Text summarizes the associated work products and test output. The [work log](../log.md) links the sources.

| Time | Record |
| --- | --- |
| By 00:16:18 | The earlier two-sided path and projection files and the block theorem had been consulted. Preliminary cyclic tests gave rank 12 versus 9 simultaneously linear short Z rows at length 30, and rank 16 versus 12 at length 40. |
| 00:17–00:18 | Checked for public results on weight-four CSS checks and one-sided overlaps. Focused the statement on a single linear family and on clusters of exceptions. |
| 00:19:30 | The [cycle and local-window tests](../check.py) ran on Python 3.12.3. The four window counts were 448, 928, 544 and 448. The incident families had size one or three and were connected. |
| By 00:22:54 | The [main proof](../proof.md) recorded the short dependencies, connected-family pivot, breadth-first tree and cluster arguments, and Pauli reduction. |
| 00:23–00:25 | The [path proof](../paths.md) and [projection](../projection.md) recorded the repetition cases, extra-row deletion, and surviving low columns. |
| 00:25–00:26 | Checked the live problem and all-state submission search. The open problem requires arbitrary Pauli checks. |
| 00:27–00:30 | The [growing-distance test](../family.py) was added for a planar patch with a tree of attachments. The tests use disjoint logical representatives and direct short-support enumeration on the five smallest sizes. |
| 00:30:16 and 00:30:30 | The first attempts encountered a sibling import error in isolated mode and a support assertion caused by references to changing X rows. The test now stores the original pair sets independently. |
| 00:31:08 | The [final family run](../family.txt) passed through 8,588 qubits. The [window and cycle output](../checked.txt) was reproduced byte for byte. |

These are selected milestones and diagnostic records. No formal proof assistant was used.
