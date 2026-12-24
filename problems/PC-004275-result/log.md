# PC-4275 · Method and checks

I replaced each active star by its exterior coloring. The overlaps count common completions and define a smaller algebra at a chosen vertex. I used a first-vertex convention to avoid duplicate labels. Independent enumeration checks the two-by-two Gram blocks and the generated algebra dimension, and constructs a four-by-four frozen state.

The [earlier scope correction](https://github.com/QingyunQian/OpenProblemHunter/tree/e392ba1892808afc52181dd31f1200a785295524/problems/PC-004275-result) classified the first version as partial. It had no nondegenerate sector list. The present extension computes all labels for the zero-charge 4 by 4 torus and adds a general kernel formula.

I first enumerated the configuration graph and checked that it did not separate the sectors. A direct diagram search grew quickly. I switched to simultaneous corners of each sublattice, used weighted two-step and four-step returns to look for splitting, and separated two components via color-permutation symmetry. The numerical search alone did not resolve all multiplicities reliably. I reconstructed rational projection entries in integer frame coordinates. A separate exact verifier checks their intertwining, dimensions, seed ranks, cyclic generation and equivalences. For the kernel I used a proper coloring to make the generator ranges coordinate subspaces, then independently summed the subset counts.

The activity file includes exploratory commands and trials. Early tests can be wrong. In particular the parity of the number of matches does not count zero matches. The later independent-set sum corrects that diagnostic. Matrix-product spacing in some code excerpts is normalized. The output in output.txt belongs to the final checker.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77c28bcefd045112ec22c7644fff445d9d475602/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
