# Two trees of repeated overlaps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For every integer $L\ge5$ the following connected CSS family has
$$
        n=L^2+(L-1)^2+16L^2-2,\qquad k=1,\qquad d=L .
$$
It satisfies the [compression theorem](proof.md) in both orientations. In the original coordinates every pure X generating list of weight at most four has repeated intersections, and so does every such Z list. In fact linearly many disjoint leaves force these violations. This separates hypotheses on the original lists. It does not assert that every previous method fails on these examples.

## Patch and trees

Start with [the patch of #12410](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/family.md). Use $L$ columns of $L$ vertical edges, horizontal edges between neighboring columns at levels $1,\ldots,L-1$, X stars at those internal levels and Z cell boundaries omitting missing edges. Stars are independent by scanning upwards, and cells by scanning from the left. Both ranks are $L(L-1)$. Both nonzero stabilizer minima for pure types are at least three. Each occupied column of stars gives at least two vertical boundary edges, and with only one occupied column at least one horizontal edge remains. For cells use layers instead of columns.

The left attachment at an old site $q$ in a unique X row of weight at most three adds seven sites $c,a_i,b_i$ for $i=0,1,2$. Put $Q=\{q,c\}$ and $P_i=\{a_i,b_i\}$. Enlarge the unique X row by $c$, add the four X rows $\{c,a_0,a_1,a_2\},P_0,P_1,P_2$ and the three Z rows $Q\cup P_i$. Commutation is immediate by even intersection. The new rows are independent over the old, by the three fresh pairs for Z and projection onto old sites for X followed by independence on new sites. The left root uses the bottom left vertical edge.

Use the first $m=L^2$ vertices of a binary tree in breadth-first order. To attach a child at an unused $b_j$ of its parent ($j=1,2$), insert one fresh relay site $q$, extend the parent's X pair $P_j$ by $q$, and add the Z pair $\{b_j,q\}$. This commuting extension preserves $k$. Now perform the attachment at $q$, so that the parent's row becomes $P_j\cup Q_{\rm child}$. The four pairs in each block are disjoint from those of all other blocks. The right tree at the bottom right vertical edge is identical with X and Z exchanged. That edge is in a unique cell of weight three. The two trees never meet, each adds $7m+(m-1)$ sites and the overall incidence graph is connected.

To compress X use all right blocks. The pair unions vanish, a relay becomes an edge between two blocks, and only the root's $Q$ coordinate touches the old patch. Relays joining different neighbors use different parent pairs. The left tree's X family is linear already, since a parent extension meets the child's four-site row only at its center and that row meets its own three pairs in distinct single sites. Thus projected X is linear. For Z use all left blocks.

## Distance and forced violations

Take the $L$ vertical columns as Z representatives, adjoining the right root center to the rightmost column. Use the $L$ layers of vertical edges for X, adjoining the left root center to the bottom layer. The added centers compensate for intersections with root checks, and the representatives commute with all checks. They are disjoint within each type and every opposite pair meets once. With $k=1$ a nonzero pure logical must intersect all $L$ opposite representatives. One unextended column attains this bound.

Consider short X stabilizers. Before the right tree the X minimum is at least two. Projection to the patch has minimum three when nonzero. In the kernel on the left tree, a selected four-site center row either contributes at least one of each of its three pairs, or there are no such rows and the other selected rows contain entire disjoint pairs. Thus an old X stabilizer through the right root site has weight at least three.

The right tree adds an independent rank-three summand per vertex, given by even selections from $Q,P_0,P_1,P_2$, and a separate rank-one summand for each relay pair. If there are $s>0$ nonempty vertex selections, before relays they cost at least $4s$. A relay can decrease weight by at most two, and only on an edge between selected vertices. The relay pairs are disjoint. The tree gives at most $s-1$ such edges. Hence the cost is at least $2s+2$. Adding a nonzero old vector strictly increases cost, since the only possible shared site is the right root site.

Consequently a short vector using a leaf summand uses only two of that leaf's pairs, with at most the swap of its $q$ to the parent $b_j$ via the relay. To generate the rank-three projection requires at least three such vectors. Under linearity each $P_i$ can occur at most once. The pair $Q$ can occur at most twice, once with each possible choice of its second site beside $c$. This permits only five pair incidences, whereas three vectors require six. The same argument for Z reverses the order of attaching the trees. There are $\lceil m/2\rceil$ leaves on each side.

## Preimages of long special cycles

A separate diagnostic shows that the exceptional rows of the theorem do arise before any shortening, including arbitrarily long cycles. These particular examples have $k=0$. For $i$ modulo $L$ take sites $p_i$ and $a_{ij},b_{ij},u_{ij}$ for $j=0,1,2$. Write $P_{ij}=\{a_{ij},b_{ij}\}$. Use X rows $P_{i0}+P_{ij}$ for $j=1,2$ and
$$
           \{p_i,u_{ij},b_{i-1,j},a_{ij}\}
$$
for each $i,j$. Use Z rows consisting of $p_i$ with all three $a_{ij}$, $p_{i+1}$ with all three $b_{ij}$, $p_i$ with all three $u_{ij}$, and $P_{ij}+\{u_{ij},u_{i+1,j}\}$ for each $j$. All weights are four. The first two rows per block give exactly the complementary strings. Compressing gives the cycles in [the path proof, §9](connector-paths.md), including the extra ordinary row at every vertex. The transversal rows cannot be split into shorter dependencies, since the pair unions force either zero or three selected pair sites and the exterior site is not a zero column.

[The script](family.py) checks commutation, ranks, connectivity, projected linearity, and the logical representatives used to prove distance. For $L=5,6$ it also enumerates all commuting supports of size at most four on both sides by joining equal syndromes of sets of size at most two and compares the leaf projections with the nine predicted possibilities. It separately tests both sides of the cycle compression. See [output](family.txt).
