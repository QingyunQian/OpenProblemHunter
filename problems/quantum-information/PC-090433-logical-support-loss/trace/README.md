# Selected research and verification record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

These are selected activities on 29 December 2026 in UTC. The [reproduction notes](../log.md) list the scripts, assumptions and references. Research intervals are approximate, and overlapping intervals reflect work on several parts of the proof.

| Time | Activity |
|---|---|
| 10:24–10:34 | Extended the scalar relation of [#13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) to several independent scalar arguments. Used five nonempty input lists to obtain a [fifth-difference identity](../differences.md). The shortest branch of a carry tree supplied a smaller separation requirement for the order-sixteen value count. |
| 10:29–10:39 | Studied subspaces of binary support, including the distinction between linear selectors for physical T and quadratic selectors for general phases. Developed the second-order lift needed to evaluate a third difference when a phase can have order sixteen outside the support. |
| 10:40–10:46 | Replaced a two-slot separation criterion by three shifted sets and two choices of the final shift. Used both powers to distinguish the nonzero evaluations of forms in the four-term character expansion. |
| 10:48:05–10:48:08 | A preliminary numerical check failed for a proposed bound on the deficiency in a single axis. Revised the shift to $\lfloor m_6/3\rfloor$ and bounded the sum of all eight deficiencies in [the uniform estimate](../support.md). |
| 10:49:25–10:49:36 | Ran [the selector and lift checks](../check_support.py) on a remote CPU. All tests passed. The [recorded output](../support.txt) indicated that the residual square obstruction had rank zero in every tested case. |
| 10:50–10:55 | Rechecked the weight, jet and field inequalities against [Li et al., Section 5](https://arxiv.org/pdf/2612.39619#page=39). Used the common divisor $2\nu$ of the eight residue degrees to obtain [the loss exceeding one sixth](../sixth.md). |
| 10:55–10:59 | Derived [the auxiliary-system estimate](../ancillary.md) by matching all small old-site marginals with a state maximally mixed on the original code, then sampling light checks without replacement. |
| 10:59–11:01 | Proved [exact vanishing of the lift obstruction](../lift.md) by testing squares of lifted linear evaluations modulo four. The main dimension estimate also follows from the weaker bound in the support proof. |
| 11:02:18 | Ran [the second arithmetic test](../check_sixth.py) on a remote CPU. [Saved output](../sixth.txt) covers both offsets, carry depth, coefficient divisibility and sampling. |
| 11:11–11:22 | Developed the [projection estimate](../rank.md) for a subset of labels of arbitrary shape. Compared the loss in rank from a restricted domain with the independent random diagonal. Applied it to signs of second differences and used the entropy of four translated sets. See also [the reduction record](entropy.md). |
| 11:23–11:31 | Wrote the [cubic argument](../cubic.md). Checked that the slice can depend on the combination of equations and the existing lift still applies. Used coefficients uniform modulo four for orthogonality and their binary residues for the rank estimate. |
| 11:31–11:38 | Rechecked the parameter choices in Li et al., the use of the trilinear rank comparison over binary and four-element fields, and the projection and lift bounds. Added [the finite checks](../check_rank.py). |
| 11:38:47–11:39:12 | Executed the rank and cubic tests on a remote CPU. The [saved output](../rank.txt) includes the shared-diagonal negative control. |

OpenAI Codex assisted with source review, proof development, writing and verification. This record is partial. The checks and written proofs have different scopes, as described in the reproduction notes.
