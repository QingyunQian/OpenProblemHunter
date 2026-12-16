# Exact distance 31 for the 1120-qubit lifted quantum Tanner code

**Result.** For case 8 of the [fixed construction](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L275-L310) in [PC-90107](https://github.com/OpenRSI-Foundation/physics-commons/issues/1188), the binary CSS code has
$$
\boxed{\quad d=d_Z=31,\qquad d_X\ge 40.\quad}
$$
The [source construction](https://arxiv.org/abs/2608.12509) gave an upper bound of 35 on the distance. We give a smaller logical operator and a finite exclusion in both sectors. Determining the exact value of $d_X$ is unnecessary for the requested minimum.

## 1. Fixed input and a Z logical operator

Use the [pinned constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158) with local matrices $H_A,G_A,G_B$, generators $A_i,B_j$ and column permutation $P=(0,1,2,5,3,6,4)$ in zero-based notation. Let $H_B$ be any basis of the binary dual of $G_B$. Changing this basis preserves the row spaces. Multiplication $xy$ acts by $x$ first. Sort the 20 group elements by their nine-image tuples and index qubits by
$$
 q=140i+20j+\operatorname{index}(g),\qquad 0\le i<8,\quad 0\le j<7.
$$
Each check matrix describes a bipartite graph with 20 vertices on each side and 56 incident qubits at each vertex, allowing parallel edges. Write $l=A_i^{-1}g$ and $r=gB_j$. Using a final subscript to denote a column, the endpoints and local column vectors of each qubit are
$$
\begin{aligned}
 H_X &: (g,lB_j), & (H_{A,i}\otimes G_{B,j},\ H_{A,i}\otimes G_{B,P(j)}),\\
 H_Z &: (r,l), & (G_{A,i}\otimes H_{B,P(j)},\ G_{A,i}\otimes H_{B,j}).
\end{aligned}
$$
Two generation orders agree, $H_XH_Z^T=0$, and the ranks are 480 and 636. Thus $k=4$. A further reconstruction uses all 15 nonzero dual words of $G_B$ and checks equality of the two resulting row spaces with the search inputs, separately for X and Z.

**New witness.** The following zero-based support specifies a Z operator $z$.

    10  13  18  30  38  54  93 113 115 134 138 294 335 350 355 378
    434 475 490 495 518 730 771 790 791 794 798 810 814 815 831

Direct binary elimination gives $|z|=31$, $H_Xz^T=0$ and $\operatorname{rank}[H_Z;z]=637$. Thus $z$ is a logical operator. Its six occupied left vertices have degrees $7,6,6,6,3,3$ in descending order. The four largest blocks and two triples give a positive control for the lower-bound algorithm.

**Reconstruction.** The four free left indices are $10,14,15,18$. In each block the bit position is $7i+j$. The masks, in decimal, are

    1718003826691    1649269555268    1099536990240    549789630531

Matching the residual syndrome against two local triples supplies the other six edges on left vertices 11 and 13. The script **recover.py** performs this last step.

\newpage

## 2. Logical membership and free blocks

For X set $(H,S)=(H_Z,H_X)$, and for Z set $(H,S)=(H_X,H_Z)$. Extend a basis of $\operatorname{row}H$ by four rows $T$ to a basis of $\ker S$. The scripts check the orthogonality and ranks. For a word $v$ with $Hv^T=0$,
$$
 Tv^T=0 \iff v\in(\ker S)^\perp=\operatorname{row}S.
$$
Call $Tv^T$ the tag. Its nonvanishing tests the entire quotient, including sums of logical representatives.

Select one side of the graph as the source side. The source blocks partition the qubits. The restriction of a feasible word to each source must have zero local syndrome. Choose a set of free source blocks. All other occupied blocks are exterior.

Within a free block, eliminate the local columns in order. Each dependent column gives a kernel vector with that column as its last nonzero position. These vectors are independent and their number equals the nullity, so they form a basis. Now eliminate their target syndromes jointly across the free blocks. Carry the physical masks and tag with every operation. This gives a linear reduction modulo the image on the targets and a basis for the free zero-syndrome space $K$.

An exterior collection has a completion exactly when its reduced target syndrome is zero. In that case the elimination gives a particular free mask $v_0$ and the full set of free masks is $v_0+K$. The tag includes the exterior contribution. If the particular completion and every direction have zero tag, the family is trivial. The programs use linear 64-bit fingerprints for matching. Equal residuals have equal fingerprints, all entries in a bucket are retained and the full residual is tested. Hash collisions cannot discard completions.

## 3. Exclusion for X through weight 39

Use left sources in the graph of $H_Z$. Direct enumeration at each source gives no local words of weights one through three and exactly 154 words of weight four. At weight at most 39 there are at most nine occupied sources. The eighth largest degree is at most four because $8\cdot5>39$.

Free the seven largest sources, padding with zero blocks if needed. For each of the $\binom{20}{7}=77{,}520$ sets, test the empty exterior, every local word of weight four on an exterior source and every pair of such words on distinct exterior sources with matching residuals. This covers every possible exterior. For each remaining affine family, traverse the binary reflected Gray code on its kernel basis. Check the complete tag and sum the free popcounts and exterior weight.

The run recorded in **X-left.txt** checked 2,403,912 affine families and 672,846,920 assignments. No logical of weight at most 39 occurred. Hence $d_X\ge40$.

**Audit detail.** Some kernels have high nullity, with a maximum of 60 for the X search. Only eight free sets have a nonzero tag on their kernel. The program tests the tag of the particular completion as well. A zero-tag kernel alone would not justify skipping the family. Every family that requires traversal is checked to have nullity below 44 before the Gray-code count is formed.

\newpage

## 4. Z exclusion with at most eight sources on either side

Run this part in both orientations of $H_X$. Every occupied block has degree at least three. The numbers of zero-syndrome local subsets at degrees three to six are $56,154,1176,9408$ at every vertex. Enumeration continues even after partial syndrome zero.

**Symmetry.** The permutation $(i,j,g)\mapsto(i\mathbin{\mathrm{xor}}3,j,G[7]g)$ acts on right vertices by multiplication on the left by $G[6]$, where $G$ is the sorted group list. Its order is four. Input checks verify incidence for all 1120 qubits and preservation of both row spaces by rank. Thus the permutation preserves weight and nontriviality.

Choose four largest source blocks, padding with zeros. Maximize their integer bit mask jointly over all ties and all four rotations. There are $(4845+5+45+5)/4=1225$ free-set representatives on each side by the fixed-set counts. If $t$ free blocks tie the largest exterior degree, an exterior block of that degree must have a smaller index than all those tied free blocks. Otherwise exchanging it with a tied block increases the mask.

**Exterior schedule.** For descending positive degrees $d_1,\ldots,d_s$ with $5\le s\le8$, we have $4d_5+\sum_{j=5}^s d_j\le30$. The possible exterior patterns, each digit giving one degree, are

    s <= 4    empty
    s  = 5    3   4   5   6
    s  = 6    33  43  44  53  54  55
    s  = 7    333  433  443  444
    s  = 8    3333  4333  4433

The audit checks every integer partition with parts at least three and total at most 30. Match one word against one for pairs, two against one for triples, and two against two for quadruples, requiring distinct vertices. For four exterior blocks, store pairs of threes. For 3333, query the last two vertices against the table of earlier pairs. For 4333, query the four and the first three. For 4433, query the two fours. **small.md** gives all tie cutoffs and index orderings.

**Completion.** Let $L$ be the free budget and $a$ the largest exterior degree, or zero if empty. No free block may weigh less than $a$. Any bit outside the union of remaining basis supports is fixed. Summing the larger of $a$ and the fixed-one count in each block lower-bounds the free weight. Branch on both values of each coefficient unless this bound exceeds $L$.

For a nonempty exterior, $L\le27$ so at least one free block weighs at most six. Project $K$ to each block and match local words of degrees $a$ through six in the required coset. The first matching degree, or seven if absent, gives a lower bound for that block. If the other bounds force one block to weigh at most six, enumerate it. Otherwise try every block through $\lfloor L/4\rfloor$. Fixing its word leaves a kernel on three blocks, checked independently to have only zero tags. Exhaust each nontrivial coset by the fixed-bit bound. This also covers the optimized large-nullity branch.

\newpage

## 5. Z exclusion with at least nine vertices on each side

A minimum nontrivial word has connected support in the $H_X$ graph. Each component separately has zero syndrome. If the sum is nontrivial then at least one component is nontrivial, contradicting minimality if another component is present. When each side occupies at least nine vertices, the maximal degree $D$ satisfies
$$
 3\le D\le30-3\cdot8=6.
$$

Order the five vertex orbits on each side as in **large.md**. Rotate a maximum-degree vertex in the earliest possible orbit to its representative and seed every zero-syndrome local mask of size $D$ there. All earlier orbits must have degree strictly below $D$.

Each completed vertex forces its selected edges and forbids its other edges at their opposite ends. At a touched but incomplete vertex with $b$ forced edges and partial syndrome $y$, let $c(y)$ be the minimum number of unrestricted incident labels summing to $y$. Four passes of binary syndrome relaxation suffice. The identity columns of $H_A$ together with the seven nonzero $G_B$ columns represent every 12-bit syndrome with at most four labels. Therefore the final degree is at least $\max(3,b+c(y))$.

On one side with $n$ touched vertices let $E$ be the sum of degree lower bounds minus $3n$, using actual degrees at completed vertices. Then $3\max(n,9)+E$ lower-bounds the weight. Prune on these necessary bounds, the maximum degree and the orbit restriction. At each step choose an incomplete touched vertex and enumerate every compatible final local mask within budget. Once all touched vertices are complete, connectedness permits no more edges.

For this traversal an equivalent tag is the XOR of $H_{A,i}$ over selected qubits with $j=0$. Appending the four associated rows to $H_X$ gives rank 484, and all rows are orthogonal to $H_Z$. Among 107,940 seeds and 58,619,645 recursive calls, 40 terminal supports met both occupancy conditions, counting repeats. All had zero tag.

    Maximum degree     Seeds       Calls     Terminal supports
            3            560       9,376               0
            4          1,540   2,982,447              40
            5         11,760  15,730,466               0
            6         94,080  39,897,356               0


## 6. Conclusion and reproduction

The four small-side runs covered $4\cdot1225=4900$ orbit records and 31,570,145,483 matching affine families with possible nonzero tag, counting repeats. None gave a logical of weight at most 30. Section 5 excludes every remaining possible minimum at that cutoff. Together with the witness and X exclusion this proves $d=d_Z=31$.

Run **sh run.sh 4** in the companion archive on Linux with Python 3.10 or newer and GNU C++20. The command regenerates the inputs, reruns both sectors and compares transcripts. The positive control raises only the small-side cutoff to 31 on orbit 298 and recovers the witness. This is a computational proof for expert review. The pinned Julia formulas were reconstructed in Python. No native Julia execution or official acceptance is claimed.
