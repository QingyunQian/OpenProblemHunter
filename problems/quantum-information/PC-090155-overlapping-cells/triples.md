# Removing the triple sums of weight five or six

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Continue [the proof](proof.md). A class is a set of input Z rows of one nonzero activation pattern. The three classes of interest have patterns $10,01,11$ on two directions $t,u$. There is one freely chosen sum of three representatives per such group. We first contract only $t,u$ to choose the representatives. We subsequently account for all other identifications. Call the resulting row bad if its final weight still exceeds four.

## 4. Two directions

The points $B_v$ are distinct, including 0. In each coset of $\langle t,u\rangle$ the edges of $t,u$ present on these points induce a subgraph of a square, since we included **all** decompositions of both directions. Besides isolated vertices the possibilities are a full square, a path on three points, and a single edge. Write $a,b,l,m$ for the numbers of squares, paths, single $t$-edges and single $u$-edges. Then
$$
             r_t=2a+b+l,\qquad r_u=2a+b+m.
$$
Include the formal point in this count but forbid any row from occupying it. On each local component the three row types have the following minimum costs.

| Component | $10$ | $01$ | $11$ |
| --- | --- | --- | --- |
| Square | 2 | 2 | 2 |
| Three-point path | 1 | 1 | 1 |
| Single $t$-edge | 1 | 0 | 1 |
| Single $u$-edge | 0 | 1 | 1 |

On a square the two choices for each type are complementary. On a path name the center $c$ and the two leaves $x=c+t$, $y=c+u$ in point notation. The minimum choices are respectively $x,y,c$, and their only alternatives are the complementary pairs. A nonactivated single edge cannot use both endpoints since the row already needs at least three sites.

The leftover capacities for exterior sites or path alternatives are
$$
      4-r_t,\quad 4-r_u,\quad 4-r_t-r_u+2a+b.
$$
All are nonnegative and at most one. The last row has to use at least $\max(r_t,r_u)$ sites. After the local contraction the sum has at most one position per component plus the leftover capacities. This gives
$$
            a+b+l+m+12-2r_t-2r_u+2a+b=12-r_t-r_u-a\le6.            \tag{1}
$$

Choose representatives minimizing this local contracted weight. If that minimum is at most four there is nothing to do. Suppose it exceeds four.

* Every path uses its three minimum choices in **all** rows of the three classes. Otherwise take a triple including a path alternative. With two or more alternatives the capacity loss is already at least two. With just one the sum on that path is empty, costing a further unit in (1). Either way the weight is at most four.
* If $a>0$, (1) forces $a=1$, $r_t=r_u=3$ and weight five with equality in every count. In particular the square survives and its choices in each class are fixed. Varying the choice would complement the sum on the square and lose its contribution. No further merger involving an occupied component is possible if the final weight is five.
* If $a=0$, the $11$ capacity requires $b\ge r_t+r_u-4\ge2$. Every path contributes its three points to the sum. In particular it cannot contain 0. At most one unit of the local cost can be lost if the final row is bad. Thus at least two distinct final coordinates containing paths survive at weight six, and at least one at weight five. Indeed any identification of occupied components decreases the count by the number of identifications, and grounding loses the entire grounded contribution. A component in the support cannot acquire unoccupied sites, since the sum is constant on the final components.

Use the square in the second case and the surviving path coordinates in the third. Call these chosen coordinates witnesses of the bad row. Each contains at least three physical sites. We have at least $w-4$ of them for a row of final weight $w>4$.

## 5. Other incidences at a witness

Differences within any of the three classes vanish on the designated square or path by the fixed choices just proved. Rows neutral on all the contracted directions that use a witness have final length at most two, since the witness consumes at least three physical positions.

Consider an original Z row activating an outside direction $v$. It is neutral on $t,u$. If it uses any point of a witness square it must contain the entire square, and $v$ meets that square in at most one point. This cannot activate $v$.

For a witness path the row would contain all three points and would have just one other slot. To activate $v$ it must select at least two $v$ endpoints on the path. Since $v$ meets each of the two supports in at most one site, these must be exactly the two leaves. Their two partners under $v$ are distinct, cannot be on the path, and cannot be 0 since the witness survives. Also neither can be on any other component of $t,u$, since the two allowed intersections have already been used. These partners must both belong to the same final component as the path. Both must therefore be occupied exterior sites of the triple, which are separate singleton coordinates in the local contraction. This would cost at least two identifications, impossible for a bad row by (1).

Consequently each witness is on its one bad row and otherwise only on neutral rows of length at most two. Different bad rows have disjoint witness sets. A witness is outside all reserved directions. Any second coordinate of such a neutral row is also outside the reserved directions, since there is only one remaining physical slot and a new reserved block requires at least two.

## 6. Simultaneous shortening and the reserved blocks

After the contraction of §2 and the fixed-factor removal, take the X labels promised by condition 2, lifting them through the reserved blocks by the chosen original preimages. Their weights are at most four. Complete these labels to a generating list by X checks supported on the reserved blocks. To justify this, the remaining projection kernel is spanned by their cell indicators. In any X element in that kernel there must be an even number per reserved block, by pairing against a transversal activating it. Such a transversal exists, avoids every other chosen direction's support because of its weight, and survives the contraction. Thus the kernel in the X space is generated by pair unions in each reserved block. These have weight at most four.

On sites outside the reserved supports the X columns in this list are exactly those of the final projected labels. After deleting fixed X factors, retain the restrictions of the labels, dropping empty ones and keeping at most one of any duplicate projected labels. Distinct original labels can have become equal only on a singleton. Incidences of the lifted list are bounded by §2, since a remaining coordinate outside the reserved supports represents at most 12 sites and each original site belongs to at most 40 short X stabilizers. Reserved blocks have at most four cells.

A witness on a neutral row of length one or two has at most one X label. In fact its column is zero or equal to the other column, and two different sites cannot share two labels by linearity. Now perform the following steps.

1. For each bad row with a witness of Z incidence one, delete one such site, discard that Z row and project X. Every pivot Z row uses only its own selected site among the pivots. This deletes all such rows in one step.
2. All witnesses of the remaining bad rows have X incidence at most one. For each X label occurring at these witnesses choose one witness carrying it. Delete the chosen sites, discard their unique X rows and project Z. This is the same pivot operation with the types exchanged. Any remaining witnesses of these bad rows have zero X incidence. They are fixed by singleton Z stabilizers by distance and can be stripped off, projecting Z. Thus every remaining bad row has lost at least $w-4$ sites and now has weight at most four.

For the pivot operation the pivot submatrix is the identity, so the discarded type loses one rank per site, the projected type loses none by commutation, and $k$ is unchanged. A logical of the discarded type lifts by zero extension, with nontriviality following from the pivot identity. A logical of the projected type extends uniquely to satisfy all pivot checks and remains nontrivial by projection. The number of added sites is at most a constant times its weight by bounded incidence. All comparisons are by absolute constants since there are just two pivot steps. Whenever distance one arises we already have the desired bound.

Both steps avoid the reserved supports and leave their X pair stabilizers intact. The projected X family remains linear since it only loses rows and coordinates. The chosen lifts still have weight at most four. Both actual lists now have weight at most four, with the only outstanding projection being on disjoint reserved blocks. Apply the [disjoint-block theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/12726) and undo the constant losses. This proves the theorem.

## 7. Scope

For a Pauli list that can be written after local Clifford choices as $(P\mid Q)$ with each **binary** row of weight at most four, apply the test to the CSS double with X rows $(P\mid Q)$ and Z rows $(Q\mid P)$. Commutation is the symplectic equation. The doubled length and dimension are $2n,2k$. Pure logicals read back as original Pauli logicals, exchanging the two halves for Z, of no larger weight. This gives the same square-root bound when the double satisfies the test. Arbitrary Pauli weight four need not have binary weight four. For CSS codes the existence of directions passing the test, including the projected linearity requirement, is still open here.
