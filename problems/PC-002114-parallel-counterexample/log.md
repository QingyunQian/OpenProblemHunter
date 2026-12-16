# PC-2114 · Selected research log

17 December 2026, China time (UTC+8). Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou). OpenAI GPT-6 via Codex assisted with derivation, verification, software and writing. Times are approximate. This is a curated account of the development and checks. A native session export is unavailable.

## 02:42–02:54 · Positive bounds

Read the public statement, searched the issue and contribution indexes, and compared [Cleve and May](https://arxiv.org/pdf/2602.00255#page=14), [May](https://arxiv.org/pdf/2605.02840#page=97), [Hasegawa and May](https://arxiv.org/pdf/2611.23378#page=10) and [Winter](https://arxiv.org/pdf/1507.07775#page=2). A pair of input tests with common Alice marginal and different Bob switches gives an entropy inequality. Applied the continuity estimate before tensoring, to avoid a noise penalty growing with length. The [earlier derivation and erasure-routing example](https://github.com/QingyunQian/OpenProblemHunter/blob/91badaa142e19224843f71dc66933e29b853786a/problems/PC-002114-noisy-parallel-correlation/log.md) left the general implication open.

## Around 02:58–03:03 · A channel separating one and two uses

Considered a switch between exact quantum return and a classical basis readout. The return branch forces a common outgoing message marginal, whereas the readout branch forces orthogonal joint supports. Two analyses converged on encoding two controls into complementary Pauli coordinates of one Bell state. The mixed switches were the critical cases. Sending Bob's measurement outcome permits Alice to erase the branch-dependent phase. In the Fourier case the correction needs both of Alice's inputs before the measured one is discarded.

A first converse used a disturbance estimate for projection onto a largest-eigenvalue vector. A sharper projector argument gives $2p^2\le1$ and extends to $2^n p^2\le1$ for $n$ copies. The [short proof](proof.md) uses this elementary estimate. For the exact single-use result, split the state into its dominant block and its orthogonal complement, compare their trace norms, and optimize the resulting scalar inequality. This gives $p\le2-\sqrt2$. A conjectured one-ebit single-use cost is ruled out by a construction attaining this larger Schmidt weight. Two constructions with message dimensions three and four were considered. The smaller one is in the [note](PC2114.pdf).

## Around 03:00–03:08 · Model and arithmetic checks

Compared the one-round timing and the equality on input matrices with the [registered formal target](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-002114/tests/verifier/lean/Challenge.lean#L99). It asks for the positive implication. No checker pass was attempted for that direction. Cross-checked the mixed-resource argument on arbitrary decompositions. Tested both protocols on every input matrix unit. Changing one sign in the return branch or omitting a controlled Fourier correction each caused two off-diagonal failures. Kept these tests as negative controls.

## 03:31 onward · Reproduction

Compiled the public note with Tectonic and inspected the seven rendered pages. Repeated the following commands on the release copies.

~~~sh
python3 -BIS single_audit.py
python3 -BIS channel_audit.py
~~~

[Recorded results](checks.txt) cover 16 one-use and 256 two-use matrix units. Both negative controls failed exactly twice as expected. Added a direct proof using the weaker projection bound so the refutation can be reviewed independently of the optimal single-use construction. No numerical search or unreported precision assumption enters the analytic result. A literature search cannot guarantee novelty.
