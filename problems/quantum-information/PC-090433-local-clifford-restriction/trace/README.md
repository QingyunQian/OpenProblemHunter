# Selected research and verification record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Times are UTC on 29 December 2026. Intervals for research activity are approximate. The [reproduction notes](../log.md) identify the finite examples and the limits of the checks.

| Time | Activity |
|---|---|
| 11:29–11:34 | Adapted the center-complex argument of [#13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) to arbitrary binary flip maps in two-dimensional geometry. Identified the need for vanishing of local two-cycles when eliminating the third free factor. |
| 11:33–11:37 | Used groups of integer functions and split pullbacks to handle arbitrary angle coefficients directly. Tracked the exceptional neighborhoods through the five enlargements and used erasure cleaning of their union. |
| 11:35–11:41 | Checked the group and graph inputs in the two constructions and the local Pauli-axis restriction for product unitaries. Treated single-site supports and isolated Bell pairs separately. Distinguished a Clifford extension on the input code from a product of Clifford gates. |
| 11:38–11:46 | Wrote the [chain argument](../transfer.md) and [gate theorem](../README.md), and reviewed related geometric and product bounds. |
| 11:46–11:49 | Verified the orbit coordinate for the balanced product and the vertex assignments for quantum Tanner checks. Wrote the [application](../cayley.md), including the exceptional conjugacy count. |
| 11:50:13–11:50:15 | In a first small geometry sample over the field of 503 elements, none of the five selected centers gave the desired injective parametrization on the radius-four word balls. The test requiring both a positive example and an exceptional one failed. |
| 11:50:51–11:50:54 | Retained the exceptional identity and selected four other centers over the larger prime field of 65,537 elements. The injectivity and cell-count tests and the two restriction-rank comparisons all passed on a remote CPU using Python 3.12.3. See the [saved output](../transfer.txt). |

## Extensions

* 11:56–12:07. Derived the shorter propagation argument for Clifford conjugation of physical Paulis and for monomial maps with one CSS endpoint. Used correctability to recover locally supported output stabilizers. See [propagation.md](../propagation.md).
* 12:10–12:25. Developed the three simultaneous fillings for the displacement of a nested commutator and the correction of its phase. Then replaced the computational basis by an arbitrary fixed stabilizer basis. See [monomial.md](../monomial.md) and [frame.md](../frame.md).
* 12:25–12:53. Developed and tested the disjoint-block reduction. The [block record](../block-log.md) details the conditional code, Sylow conjugation, physical realization and three finite checks. At 12:30:00–12:30:03 the two other commutator examples passed on a remote CPU. See [the word transcript](../word.txt).
* 12:31–12:39. Checked the control comparisons for the fifth-level gate of de Silva and Lautsch. The final script at 12:38:12 found 15 common target Lagrangians for the squares of the relative matrices and none for the original four target matrices. See [the calculation](../higher.md).
* 12:40–12:59. Rechecked the lifting and block arguments, including the conditional supports, the independent local control labels, the finite group of functions and the aggregate propagation radius. Verified the arithmetic input families and supplied the degree argument and quantitative exceptional-set count in [scales.md](../scales.md).
* 12:59–13:07. Added the direct logical proof by cleaning and the unique-basis corollary for the full addressability hypothesis. A remote CPU replay at 13:05:21–13:05:28 reproduced all four archived transcripts byte for byte.

OpenAI Codex assisted with the derivation, source review, writing and checks. These selected records do not indicate independent external verification.
