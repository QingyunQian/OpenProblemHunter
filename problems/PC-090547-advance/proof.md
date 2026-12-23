# A reflected splice without the last anchor refresh lowers the overhead to 19 over 2

[PC-90547](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90547) · [Prior result #4919](https://github.com/OpenRSI-Foundation/physics-commons/issues/4919) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/0b11ed190f3b4200b8c6d35d608d03411b10bc9d/problems/PC-090547-central-splice)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the LABS parity network, limsup (C_N−card(S_N))/N is at most 9.5, improving the 10.5 in #4919. The construction restores the identity with fixed wire labels. The sharp overhead remains open.

## Argument

We retain the half sweep of [#4919](https://github.com/OpenRSI-Foundation/physics-commons/issues/4919) up to a changed final anchor. Its [predecessor #4764](https://github.com/OpenRSI-Foundation/physics-commons/issues/4764) proves the sum-clique decomposition. We describe the new center in detail since a naive descending path leaves the two frames one row apart.

Put $U=N-1,r=\lfloor N/2\rfloor,s=r,p=U-1-s$. Assume $N\ge12$. Write $P_i=e_i+e_{i+1}$, $F_i=e_i+e_{U-i}$, allowing $F_r=0$ for even U. The central targets are all edges (binary sums) on $F_0,\ldots,F_{r-1}$ and, for even U, the zero vertex.

### Stop changing anchors at s

Start the backward list at s, iterating $b\mapsto\lfloor b/2\rfloor+1$ down to 3. Run the previous forward sweep through its central incoming star, omitting the last change at $U-1$. The half invariant of #4919 still applies because $U-1\le2s-1$. In particular through the last noncentral step $c\le U-1$ the outgoing pivot $c-s$ stays in the left range after the last change. At the central step the incoming pivot p is valid, and the same odd-U correction adds $P_s$ to the pivot row. The resulting rows are
* $F_i+F_p$ in left row $0\le i<r$ except p, which holds $F_p$,
* $P_j+P_s$ in $r\le j<U$ except s, which holds $P_s$,
* $e_U$ at U.

### Order the leaves before exchanging frames

List first the vertex $F_{p+1}$ (the zero vertex in slot p for even U, otherwise slot $p+1$), then the leaves in rows $0,\ldots,p-1$. These are all leaves, counting zero only for even U. Add each current leaf row to all later ones before passing to the next. At every stage the later rows have a common endpoint, so each missing edge occurs exactly once. Put $E_i=F_i+F_{i+1}=P_i+P_{U-1-i}$. The first leaf now holds $E_p$, row zero holds $F_0+F_{p+1}$, and rows $1\le i<p$ hold $E_{i-1}$. Add the first leaf to row zero, obtaining $F_0+F_p$.

For each $1\le i<p$ use $j=U-i$. Add j into i and then i into j. The new rows are $P_{i-1}+P_s$ and $E_{i-1}$. Add the first leaf to i to obtain $P_{i-1}+P_p$, the desired reflected right-frame row. Prefix the j rows in increasing i starting with row zero to produce $F_i+F_p$ in row j.

Row $U-p=s+1$ holds $P_{s+1}+P_s$. Add the last prefix $F_{p-1}+F_p=E_{p-1}$ and the first leaf $E_p$ to it, giving $P_{p-1}+P_p$. The latter must end at row p. This exchange is included in the bounded cleanup below.

### Why constant cleanup suffices

Only rows $0,U,p,\ldots,U-p$ remain to change. They span exactly the same space as the desired incoming rows reflected in both row labels and bit labels. To see this, separate the corrected vector $P_{p-1}+P_p$ shared with the desired list. The remaining vectors span $e_0,e_U$ and the even subspace on the central interval $[p,U-p]$. Indeed we have $F_p$ and $P_s$, and also $F_{p+1}$ when U is odd, by using $E_p$. Their two-site edges connect the three or four central sites. Row zero supplies $F_0$ after adding $F_p$. The reflected incoming list has the same description by reflection of these central generators. Thus a bounded number of row additions changes the ordered basis, including any required swaps counted as three additions. Apply the earlier half in reverse with both indices reflected. This finishes the other sums and restores identity.

### Count

From the half count of #4919, each half has excess $3U+\sum_b\lfloor b/2\rfloor+O(\log U)$ over its strictly earlier sums and incoming central star. The sum is now $U/2+O(\log U)$ by the geometric recursion starting at r. The central transfer after the missing edges costs $4(p-1)+O(1)=2N+O(1)$. The incoming star has been credited twice, adding $N/2+O(1)$ to excess. This gives $7+2+1/2=19/2$. The replay below adapts the prior half generator, constructs cleanup by basis elimination and independently checks the defining target set.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
