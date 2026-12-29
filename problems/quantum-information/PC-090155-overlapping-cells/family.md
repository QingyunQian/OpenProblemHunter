# Two paths of intersecting supports

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For $L\ge5$ and $m=L^2$ the following connected example has
$$
                  n=11L^2+(L-1)^2,\qquad k=1,\qquad d=L.
$$
It passes the [overlapping test](proof.md) in both orientations after preprocessing. In the **original** coordinates neither orientation admits disjoint blocks as in [#12726](https://github.com/OpenRSI-Foundation/physics-commons/issues/12726), even allowing arbitrary short pure preimages. This distinguishes the two sufficient conditions. The example is not meant to evade every other method.

## Construction

Take the rectangular patch from [the earlier examples](https://github.com/QingyunQian/OpenProblemHunter/blob/4a75affeb414facee979815df15aa22058b5bb1b/problems/quantum-information/PC-090155-pair-blocks/family.md). There are $L$ columns of $L$ vertical edges and horizontal edges between consecutive columns at the $L-1$ internal levels. Use X stars at the internal levels and Z cell boundaries omitting nonexistent edges. Scanning the stars from bottom to top and the cells from left to right gives both ranks $L(L-1)$. Each nonzero pure stabilizer costs at least three. A nonempty selection of stars contributes at least two vertical edges in every occupied column and also a horizontal edge if there is only one such column. For cells count the two outer vertical edges per occupied layer and an additional horizontal edge for a single layer.

Attach a path of $m$ X blocks to the bottom right vertical edge $q$ in its unique Z row of weight three. Each block has three two-site cells, left, middle and right. The first left cell is $\{q,a\}$. Identify one endpoint of the right cell of each nonfinal block with one endpoint of the next left cell. All other sites are distinct. An identified vertex and the two unshared ends constitute a three-site component. Other components are pairs. The path uses $5m$ new sites.

* Add the two X unions of the middle cell with its left and right neighbors in each block.
* Extend the unique old Z row at $q$ by $a$. Add the Z indicator of each component except $\{q,a\}$. There are $2m$ such indicators.
* Add one Z transversal per block. Choose $a$ on the first left cell, an unshared end of each cell at a joint, and one fixed end on every other pair.

All new checks commute and have weight at most four. The X checks are independent over the patch by restricting to one private end per cell, using $a$ at the root. The new Z checks are independent by testing the cell parities first, then the disjoint component indicators. The old Z checks stay independent by projection to the patch. At the bottom left vertical edge attach a second such path with X and Z interchanged, using the unique weight-three star. These extensions do not interfere. This proves the length and dimension claims and the check incidence graph is connected.

Use the $L$ vertical columns as Z representatives, adding $a$ to the rightmost one. Use the $L$ horizontal layers of vertical edges as X representatives, adding the analogous site of the other attachment to the bottom layer. They commute with all checks and meet every opposite representative once. Within either type they are disjoint. Since $k=1$, a nontrivial pure logical must meet every opposite representative, and there is a representative of weight $L$.

## Which short stabilizers exist

Inspect X with the dual attachment performed first. On this dual path the new X rows are component indicators and transversals. A choice of $s>0$ transversals costs at least $3s-(s-1)=2s+1$ on the new sites even after adding component indicators. The transversals are disjoint. Only a joint with both adjacent blocks selected can save one site by toggling the component. If no transversal is selected, the only contributions of weight at most two are the free pair indicators. A nonzero old X projection costs at least three on patch sites alone. It follows that the only preprocessing needed on this side contracts the free X pairs of the dual path. The remaining dual transversals and three-site joint indicators are a linear family. In particular consecutive transversals use different unshared ends on a joint. The extended patch row meets the first transversal only at the added site.

On the X-block path a nonzero combination in a single block uses exactly two complete cells. With $s>0$ selected blocks the support costs at least $4s-2(s-1)=2s+2$ because only adjacent selected blocks can cancel a joint. Combining with an old X vector strictly increases this cost. They can meet only at $q$, and any old vector there costs at least three. This argument also holds after the dual free pairs are contracted. Thus **every short X stabilizer using new X-path sites is a union of two cells in just one block**.

In particular each desired direction has exactly the three indicated cells. Any extra decomposition would give a further short stabilizer by taking its union with the middle pair. The directions are distinct since adjacent blocks meet at just one vertex and have disjoint private ends. Their supports meet only at consecutive joints. After the simultaneous projection all block checks vanish and only the coordinate of $\{q,a\}$ connects the surviving patch X list to this path. Projected X is linear. The opposite orientation follows by interchanging the attachments.

## Why disjoint blocks fail on the original list

Any admissible block for the earlier disjoint test that touches a new site of the X-block path must be one of its listed blocks. Indeed the cell containing the new site forms short stabilizers with two other cells. Both unions have weight four by the classification, forcing all three cells to be pairs. Two distinct such unions sharing the first pair must come from the same path block since different blocks meet in at most one position. Their intersection and differences determine precisely that block's cells. There is no fourth cell.

No disjoint selection can take consecutive blocks. Choose an unselected interior block. Its three private ends survive in distinct coordinates, one per cell. Every projected generating family of short images must realize rank two on these three ends, so at least two different unions from this same block must be used. Their shared cell retains two distinct coordinates. Even if a joint endpoint was contracted by a neighbor it is still distinct from the private end. Thus the two images meet twice, violating linearity. The argument for Z is identical.
