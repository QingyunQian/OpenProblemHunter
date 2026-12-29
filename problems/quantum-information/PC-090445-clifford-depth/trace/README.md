# Selected dated activity and verification records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All times are UTC on 2026-12-29. The research intervals are approximate. This is a selected activity record. The mathematical results, exact finite checks and their outputs are linked from the [index](../README.md) and [verification log](../log.md).

| Time | Activity |
|---|---|
| Before 06:22 | Reviewed [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533), the Tanner inverse approach, previous submissions and the role of circuit size. Developed the simultaneous logical-label and correction identities at a threshold. Saved [the first tests](../threshold_checks.txt). |
| 06:22–06:36 | Used three formal symbols per wire to form a graph of mixed relations and separate triples with three large terms. Tested the incidence identity, spanning-tree corrections and counterexamples when cycles carry logical labels. |
| 06:36–07:08 | Developed a depth bound from formal Pauli path counts. Refined a single quadratic estimate to the maximum of six permuted quadratic forms. Checked the [exact cubic certificate](../check_depth.py), classified two-qubit symplectic maps and combined the suffix estimate with the rank bound. |
| 07:08–07:31 | Examined two geometric triangular circuits with cross couplings. Found a bounded-weight logical in an alternating construction and generalized the obstruction to sparse downward corrections and inner-layer cancellation. Saved [the two-pivot tests](../transfer_checks.txt). |
| 07:31–07:50 | Studied feedforward circuits on classical spaces and on their check variables. Derived the single-edge correction, the binary depth reduction and the any-depth bound by charging only active omitted edges. Replayed [the trajectory test](../check_quotient.py). |
| 07:50–08:00 | Extended the correction argument to general CSS check modifications. The full-kernel involution uses induction on the tail of each removed edge. Checked both directions and an omitted correction in [the deletion tests](../deletion_checks.txt). |
| 08:03–08:13 | Rechecked the earlier public issues and graph depth reduction references. Organized the proofs and ran a combined comparison of the six original tests on a remote CPU. |
| 08:13–08:18 | Added [the arbitrary Clifford wire-cut argument](../cuts.md), the induced syndrome code and a seventh test covering 460 syndrome sections. |
| 08:18:43–08:18:53 | The [seven-test driver](../replay.py) was run with Python 3.12.3 on a remote CPU. All seven saved outputs matched byte for byte. |
| 08:24–08:30 | Extended the [quadratic certificate](../depth.md) to a higher power by controlling the difference of the two normalized outputs near equality. Summing over gate positions gave the [size–depth tradeoff](../saturation.md). This extension uses the same finite certificate. |
| 08:30–08:45 | Added [the bidirectional estimate](../overlap.md) and tested the parity paths. A four-gate example requires reversing circuit time. |
| 08:53–09:02 | Studied the controlled-NOT and Hadamard subclass, identified a rank-one cost of changing axes, and used the equality conditions on three consecutive steps in both directions. Added the [frame test](../check_frames.py) and its [recorded output](../frames_checks.txt). |
| 09:05–09:21 | Developed cubic and quartic variants. The [quartic certificate](../check_power.py) was verified in the cubic ring with rational sign enclosures. The run at about 09:20 UTC checked 850 nodes. |
| 09:06–09:07 | Replayed the nine checks before adding the quartic script. All nine outputs agreed byte for byte. |
| 09:25–09:33 | Found the [periodic obstruction](../port_limit.md) to higher single-wire powers and checked its strict inequalities. |
| 09:50–09:55 | Combined the quartic estimate on selected incidences with quadratic losses on the remaining incidences in the [frame bound](../frames.md). |
| 09:54:57–09:55:20 | Replayed all ten saved outputs on a remote CPU. Independently compared each expanded quartic with the stated formula on the entire grid of five values per variable and recomputed the prefix margins in the periodic obstruction with rational arithmetic. |

OpenAI Codex assisted with research, proof development, implementation and writing. No independent external review is implied.
