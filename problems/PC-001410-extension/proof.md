# Exact outcome stabilization for fixed Schmidt rank in CGLMP

[PC-1410](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1410) · [Prior result #2988](https://github.com/OpenRSI-Foundation/physics-commons/issues/2988) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7f978806756354ee75dc75d1ebc2a20f25e2e249/problems/PC-001410-fixed-schmidt-cglmp)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For Schmidt rank r held fixed, the entire normalized excess $(d-1)(I_{max}-2)/d$ stabilizes by $D=4r^2-r$ outcomes. In particular every embedded two-qubit spectrum needs at most fourteen labels even at arbitrarily high ambient dimension. This eliminates the growing optimization dimension of #2988 in this regime. It does not evaluate the optimum at D.

## Argument

Project each measurement onto its local Schmidt support. It becomes a rank-at-most-one POVM with d labels. Conversely any such POVM is realized by an orthonormal basis in dimension d, by completing the isometry whose rows are the effect bras. At an optimum, fix three measurements and all directions of the fourth. Nonnegative weights subject to completeness form a bounded polytope, and the objective is linear in them. Passing to a vertex leaves at most $r^2$ nonzero effects because the Hermitian space has that real dimension. Repeat once per setting, preserving optimality. Moreover along the way, a consecutive run of effects of a single setting with no other active setting between them can be merged as a sum and re-split into at most r eigenprojectors: all comparisons have the same sign throughout the run.

To see the ordering precisely, expand the four residues. By no signalling the linear terms cancel and the normalized excess equals $2(1-\mathbb E k)$, where the expectation means the sum of four pair probabilities for the indicators
$$A_1<B_1,\quad B_1\le A_2,\quad A_2<B_2,\quad B_2<A_1.$$
Sort the effects by label and within a label in order $B_1,A_1,B_2,A_2$. Each indicator is now exactly the assertion that the first named effect is earlier than the second. Rotating this word cyclically leaves the sum of probabilities invariant: moving one effect from front to back loses its marginal on the outgoing comparison and gains that same marginal on the incoming comparison. This identity holds for the formal word regardless of how many labels it takes to realize it.

In the cyclic word merge and re-split all maximal constant runs after cutting at a change, leaving length $m\le4r^2$ and constant runs of length at most r. Assign the four letters ranks 1 through 4 in the tie order above. Each weakly decreasing stretch has length at most $4r$. Hence there are at least $\lceil m/(4r)\rceil$ strict rises around the circle. Cut just after a non-rise. Assign a new label precisely at each internal non-rise. This uses at most $m-\lceil m/(4r)\rceil\le D$ labels, with no repeated setting in a label. Pad with zeros and dilate. Conversely a D-label optimum embeds at every larger d, so both directions are exact. The cut and re-split never change the state.

For a tail of mass $\epsilon$ beyond r, the values in the original dimension and for the normalized truncation differ by at most $8\sqrt\epsilon$, since the Bell operator lies between $-4I$ and $4I$ and the two pure-state projectors have trace distance $\sqrt\epsilon$.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
