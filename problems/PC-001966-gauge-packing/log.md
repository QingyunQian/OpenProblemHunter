# PC-1966 · Verification record

[Setup](trace/start.txt). The main obstacle in fixed-width local compression is relating independent maxima to one globally compatible set of boundary labels. The reflected-tile construction with an exterior margin supplies that comparison and avoids computing a global optimum.

[First checks](check_output.txt). A direct sum of conditional singlet multiplicities over cube links was checked by a second contraction. A small Fock calculation compares mode-order signs against block parity and a two-site endpoint matrix. In the first routing test a final bookkeeping assertion used the wrong total number of vertices in nested U paths. Recounting the two legs and the crossbar gives 4d minus 2 at depth d and a total of four times the side cubed for a paired square. The corrected script checks the count as well as disjointness, adjacency and containment.

[Frontier check](packing.txt). An explicit suffix-count table supports exhaustive rank/unrank round trips and verifies dual boundary multiplicities on the open four-site face. The script reuses the local fusion rule of the first calculation.

[Selected commands and outputs](trace/development.jsonl) include the earlier routing check, the corrected output, and proof writing. The machine alias and environment paths are generalized. Timestamps occur in the captured outputs. The trajectory is partial, without a full native conversation export.
