# Work log for PC-1737

After reading the finite verifier and review, I replaced permutation routing by commuting bipartite CZ patterns because a permutation may be tracked for free. The counting argument needed a branch witness for approximate channels. I used the normalized Choi overlap so that all classical controls can be adaptive without counting decision trees.

* A single difference edge gives a rank-one matrix, overlap $1/2$, and trace distance $\sqrt3/2$. This exceeds two witness radii even at constant error.
* Products of matchings have edge multiplicity one since the group offset identifies the layer. Group bijections are recoverable from the graph.
* At $T=8$ the leading entropy is $4k\log k$ versus $2k\log k$ for two free permutations. For $T=1$ the stated counting inequality can be vacuous.
* If $\Delta=k-1$ the conclusion reduces to a linear-in-T depth bound. This check excludes an accidental claim of an all-to-all obstruction.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10736#issuecomment-8137959710). Finite-menu encoded-channel gadgets with specified interfaces and log B = O(k). The bound applies to the entire available hardware graph.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
