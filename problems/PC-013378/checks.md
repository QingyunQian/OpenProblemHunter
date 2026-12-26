# Verification notes

## Independent checks of the mechanisms

* At $h_z=0$ a fixed seam shift works on every history. At $h_z>0$ a fixed representative can fail if it meets even one active longitudinal constraint. The potentials in Section 4 are essential. The graph construction only requires a solution on patterns that pass the winding check. A temporal winding by itself has zero seam parity.
* A lone square syndrome clears in one update. A pair of sources selecting overlapping squares can cancel a new edge, but cannot restore an edge at the minimum height. Closure survives since each update is a boundary. A connected winding loop cannot satisfy the small-box premise. Such loops are included in the exceptional event of the chunk proof.
* In (2) the conditioning variables are activation flags. Given the actual endpoints an identity line might have probability zero and a diagonal measurement could be entirely forced. Neither odds bound conditions on those endpoints.
* For a purely longitudinal field, the cut transfer is the projector onto bit zero. At least half the joined solutions remain when that bit is fixed. For a purely transverse field, every endpoint pair receives weight $1/2$. The positivity comparison for arbitrary mixtures interpolates between these extremal cases without a field-ratio assumption.
* A free block can be split for the swap only if both transfer terms are rank one. Marking the identity of either copy as a connection ensures that the disconnected exchange is legitimate. The classification of free blocks uses the union of the two interaction patterns.
* The covariance identity uses the factor two from independent replicas. Discarding the individual means would fail in the polarized phase. All bounds hold first for finite-volume diagonal observables, then in the Trotter limit, finally in the size limit at each fixed temperature.
