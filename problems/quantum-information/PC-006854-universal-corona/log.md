# Work log for PC-6854

This work started from the question of how logical width affects the [cyclic construction for PC-6852](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041). The [PC-6854 question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006854/) asks for a thresholded family with bounded disjointness and then asks about universality. [Titov's #7881](https://github.com/OpenRSI-Foundation/physics-commons/issues/7881) answers the first part and has a gate obstruction for its example. His corona wiring permits one elementary Clifford per layer.

**Making a packing bottleneck.** The original concatenated slots have many disjoint representatives. Inserting a round trip through a linear-distance inner code on all seven Steane coordinates creates a particular slot whose logical operators must fill a constant fraction of those wires. The excursion proceeds one inner block at a time, so that one known erasure suffices. This is compatible with [Shi's protected Hadamard](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md).

**A single infinite network.** A different finite register at each radius would leave the nesting and intermediate cuts unjustified. The schedule first adds the next whole level, then advances the older slots without dropping any logical variables. The first design for adding a slot contracted a Bell bra against a prepared encoded Bell state. That design was isometric on the prepared subspace. The final deterministic operation is isometric on the entire incoming boundary. Its two corrections need one cycle wire in each direction. Cleaning an anticommuting pair to a single common site permits both operations without a second bond per edge.

**Quantitative checks.** The entropy estimate was tightened from a relative distance of $1/16$ to $1/6$. This reduces the resulting disjointness bound from $112/3$ to a strict bound below 14. For the storage proof, within each block a partially executed matching has disjoint predecessor sets. Counting only within each block improves the sufficient input rate. A separate two-input cone count covers the logical generators.

**Audit.** I checked the new-input tensor on a seven-qubit example with phases, the reversal of the two endpoint controls, the small cycle code, moving intervals and the logical permutation generators. See [the scope of the checks](checks.md) and [selected dated events](trace/README.md). Mathematical verification is internal. OpenAI Codex assisted with research, development, critical review, finite checks and writing.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12123#issuecomment-8175916731) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/e8efb1277a505ba1c6ecd9dbd0fb29769b5b8f1e/problems/quantum-information/PC-006854-universal-corona). I withdraw the full-solution claim. Section 10 proves the fixed-input obstruction pointed out in review and extends it to a linear word-length lower bound for approximation. The finite checks now include the two directional distances.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
