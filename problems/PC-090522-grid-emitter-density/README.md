# PC-90522 · The square-grid emitter entangler density is one half

**Scope.** This settles the separate asymptotic question of [PC-90522, proposal #3710](https://github.com/OpenRSI-Foundation/physics-commons/issues/3710). For the deterministic model there, with *no* emitter cap,

$$
g_L\ \ge\ \frac{(L-2)^2}{2}-(4L-4),\qquad L\ge 3.
$$

Combined with the even-size construction in the proposal this proves $`c_{\rm grid}=1/2`$. In particular no fixed positive saving in density is possible, even on a subsequence. We do **not** determine $`g_6`$ or $`g_8`$.

The proposal, by Qingyun Qian, and its [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3710#issuecomment-7885847607) give the upper sequence, the lifetime cut method and a $2/5$ lower bound. The new point is a local redistribution proof. Every five-photon gate must surrender one unit of charge along a particular port. We show that the receiving gates have enough spare capacity, using exact small lattice calculations and a Pauli constraint that goes beyond counting bonds. We give the checks as short standard-library Python programs.

## 1. Lattice facts

All ranks and dimensions of Pauli groups modulo phases below are binary. For an interior set $S$ write

$$
h(S)=|S|-\operatorname{rank} A[S,V\setminus S].
$$

This counts independent graph stabilizers supported in $S$, since a product indexed by $D\subseteq S$ has X indicator $`1_D`$ and Z indicator $`A1_D`$. The log base two Schmidt rank across the cut is $`|S|-h(S)`$, for example by tracing the stabilizer projector. Both facts are unchanged by local Cliffords. We use grid coordinates for physical supports, allowing Pauli axes to change. Only neighbors of $S$ enter the calculation, so for interior photons it is exactly the infinite square lattice calculation, even next to the boundary.

Every nonempty family of supported stabilizers with nonempty union $D$ of generator indices requires at least $`|D|+4`$ sites. A site immediately beyond each extreme row and column, adjacent to an extreme index, is hit uniquely in any product using that index. The four sites are distinct. Hence sets of size at most four have full cut rank. A deficient set of size five is exactly a cross $`C(u)`$ consisting of a site and its four neighbors, with $h=1$. A six-set has $h\le1$, since two independent products would require exactly two indices and therefore both individual crosses, whose union has at least eight sites.

We need two more **finite lemmas**, proved by exhaustive integer calculation in [check.py](check.py).

1. For a cross and $t=0,1,2,3,4$ additional sites the respective upper bounds on $h$ are $1,1,1,2,2$. At $t=3$ equality supplies another cross meeting the first one in exactly two sites.
2. For the union of two distinct crosses and $0\le t\le3$ additional sites, $h\le2+t$. When $`t>0`$, equality requires disjoint crosses, and the absolute center displacement in decreasing coordinate order, together with $t$, must be one of

   ```math
   (2,1,1),\quad(2,1,2),\quad(2,2,1).
   ```

   In each such equality case there is another cross meeting **each** original cross in exactly two sites. No three centers can have all three pairwise displacements of the indicated types. This last statement follows by differencing the twelve signed and permuted displacements.

**Completeness of the computations.** Link sites at Manhattan distance at most two. Distinct components of $S$ in this relation have disjoint neighbor sets outside $S$, so their $h$ values add. An extra component of at most four sites contributes zero and can be omitted. Starting with the required cross or crosses, grow by one site at distance one or two from the current union, deduplicating sets. This reaches every extension with all extra components attached to a seed. Omitting detached extras cannot create a missing positive-$`t`$ equality case in either statement. If the two centers are farther apart than ten, even three extra sites cannot connect the two crosses, by the triangle inequality $`1+2(3+1)+1=10`$. The first lemma applied separately gives the second, strictly for $`t>0`$. Otherwise translation and dihedral symmetry leave 35 nonzero displacements. For each set we eliminate the exterior-neighbor rows as binary bit vectors. The code checks the exceptional cross witnesses explicitly. See [checks.txt](checks.txt) for counts.

## 2. Network and charges

Fix a nonzero measurement branch. Conditioned corrections are now fixed. Cut lifetimes at destructive measurements and resets, projecting any leftover emitters on a nonzero product-basis component. The resulting network is a contraction of stabilizer tensors. Each ordinary wire has dimension two. It supplies a cut bound of one bit, also when we cut out several nodes together. No routing or temporal assumption beyond the original model is imposed.

Use a four-port node for each entangler, grouping its ports by the two lifetimes, and a two-port node for each boundary photon emission. A segment between nodes carries at most two interior photons, since three consecutive ones would have a two-wire cut. A free end holds at most one by the one-wire cut. A segment never joins a node to itself, since gates use different emitters and the lifetime order on each path is linear. Parallel segments are allowed. An isolated lifetime without marked nodes cannot carry any photons of the connected grid, which has boundary photons on marked nodes.

For a gate let $s$ count all its incident interior photons, including those on its $f$ free ends. Its charge $w$ is $s$ plus one more for each occupied free end. The boundary nodes use the same convention. Thus the initial total charge is $`2(L-2)^2`$.

If $`f>0`$ then $s\le4-f$. Indeed, include all free ends first. If they already exceed $4-f$, the full rank of those at most four photons contradicts the cut. Otherwise extend along other ports to $5-f$ if possible, again contradicting full rank. In particular $w\le4$. With no free ends, six incident photons would give a six-set behind four wires, impossible. Each same-lifetime pair carries at most three photons. Four on that pair would lie behind three wires by splitting the controlled gate into its two sides linked by one bit (controlled-Pauli expansion).

Call a gate of charge five **heavy**. It has no free ends and its photons are a cross, since the cut has four wires. Its two same-lifetime sums must be three and two. Select a shortest port on the side summing to two, breaking ties arbitrarily. Its length is zero or one. In the latter case the two ports on that lifetime both have length one. Each heavy gate sends one unit to the node at the other end of its selected segment. For a boundary node each port now accounts for at most two units inclusive of any incoming charge, so its total is at most four.

We record a useful general cut rule. For a collection of $m$ gate nodes include **all** incident photons along each segment, including free ends and the whole segment for each internal connection. The number of outgoing wires is at most

$$
4m-\sum f-2e,
$$

where $e$ counts internal segments with multiplicity, even those of length zero. The size of the photon union is the sum of the $s$ values minus the lengths of these internal segments. The rule holds whether or not the unselected part of the network has cycles.

Two heavy gates have distinct crosses and at most one joining segment. Indeed with at least two such segments the cut has size at most four. With exactly two the union has at least six sites. If it has six to eight, the single-cross bound implies cut rank at least five (at six it is five). If it has nine the same bound applies. At ten the crosses are disjoint and the two-cross bound applies. With three or four segments the cut is at most two and the union, containing a cross and at most ten sites, has rank at least four by the same bounds. Equal crosses would require at least three segments to share five sites. With just one joining segment of length at most one the union has nine or ten sites with rank at least seven, contradicting the six-wire cut. In particular a selected segment cannot lead to another heavy gate.

## 3. A restriction when a selected segment carries one photon

We will use this in **saturated** regions of the preceding cut rule, when the actual log Schmidt rank equals the stated outgoing wire count. The open tensor of the region is then a map whose image equals the reduced-state support on its photons. Indeed the image contains that support and the input dimension equals its dimension. Hence every supported grid stabilizer fixes the open tensor with the identity on all its outgoing wires.

Consider a heavy gate $A$ joined to the rest of such a region solely through its selected one-photon segment, with photon $j$. The other three ports end on outgoing wires after their photons. In the region's tensor diagram the copy at $j$ separates $A$ and its four remaining photons from the rest. **There cannot be a second grid cross in the region meeting the five photons of $A$ in exactly two sites.**

Here are details. Use the copy basis at each photon, undoing any local basis change on the physical Pauli. The copy tensor has entries $`|000\rangle+|111\rangle`$ up to normalization. Its Pauli symmetries either use only I and Z, with an even number of Z, or flip all three bits. Thus at a terminal photon beside an identity outgoing wire, an active physical Pauli is Z. This holds at $j$ for the original cross stabilizer $`K_A`$ by applying saturation to the **single** heavy gate, whose cut is exactly four.

For clarity, a Pauli symmetry of a contracted nonzero stabilizer tensor lifts, up to phases, to symmetries of the constituent tensors with equal labels on paired Bell legs. To see this, project the product stabilizer state onto Bell states on those legs. The postselected stabilizer group is generated by the Bell checks and input stabilizers commuting with all those checks, by successive Pauli measurement. A symmetry on the retained legs tensored with identity on the Bell states therefore has an input representative with the same retained action and Bell-stabilizer labels on the paired legs. Clifford wire changes permute nonidentity labels. In particular an identity at a cut propagates inward through any copies with trivial physical labels.

Suppose the second cross has stabilizer $K'$. If its label at $j$ is I or Z, multiply by $`K_A`$ if necessary to obtain a symmetry trivial at $j$. It now has two or three active sites on the $A$ side excluding $j$. Slice the open tensor at the copy bit $j=b$. Each nonzero slice is a product of the two sides, including their open legs. Hence the left physical Pauli fixes the left slice up to a sign depending on $b$, taking Hermitian Pauli representatives. These signs can be compensated by a sign and possibly $`Z_j`$. This gives a nontrivial stabilizer of the full output supported on at most four interior photons, impossible. A vanishing slice would need no constraint.

Otherwise $K'$ flips $j$. It must anticommute with $`K_A`$ at the other intersection site too, by commutation of the two global stabilizers. This other site cannot be the sole photon on the opposite port of the same lifetime, because there both stabilizers have only Z available. It must be on the other lifetime. But lifting $K'$ now gives an active leg at the gate on the $j$ port, identity on its same-lifetime partner and at most one active port on the other lifetime. Neither CX nor CZ has such a four-leg tensor symmetry. For CZ, input X on one rail produces output X there and Z on the other, while Z stays on its own rail. Consequently a nonidentity symmetry of weight at most two must use both legs of a single rail. CX is equivalent by local Hadamards. This proves the restriction. [paulis.py](paulis.py) independently checks the tensor facts.

## 4. Capacity of a receiving gate

Let $B$ receive from $A$ along length $l\le1$. If $`w_B=4`$, then $`s_B=4-f_B`$. Let there be $1+r$ segments between them and $t$ sites of $B$ outside the cross of $A$. The cut gives

$$
h\ge 5+t-(6-f_B-2r)=t-1+f_B+2r.
$$

For $`r>0`$ the first lattice lemma forbids this unless $`r=1,t=f_B=0`$. That exception cannot cover all four sites of $B$ with lengths at most one and two. For $r=0$ we have $`t=4-f_B-l`$ and $h\ge3-l$. The lemma leaves only $`l=1,f_B=0,t=3,h=2`$. The cut is saturated and there is another cross meeting the first in two sites. Section 3 rules this out. Thus every receiving gate has $`w_B\le3`$.

Suppose now two distinct heavy gates $A,C$ send to $B$ along lengths $`l_1,l_2`$. Their union with $B$ has two seed crosses and $`t\le s_B\le3`$ additional sites. Let $a$ be the number of photons common to the two seed crosses, $d$ their number of direct segments, and $r$ the number of extra internal segments between $B$ and those two gates beyond the selected ones. Then $a\le2d$ and the cut gives

$$
h\ge10-a+t-(8-f_B-2d-2r)=2+t+f_B+2r+(2d-a).
$$

The second lattice lemma forces saturation, $`f_B=r=0`$, $2d=a$, and $`t=s_B-l_1-l_2`$. If $`t>0`$, the seed crosses are disjoint, hence $d=0$. There is another cross meeting each in two sites. Section 3 at either selected singleton forbids this. Therefore for $`t>0`$ **both selected lengths must be zero**, $`t=s_B\le2`$, and the seed centers must have one of the two specified displacements.

We can now count. For at least two receipts $`w_B=s_B`$ since there are no free ends.
* At $`s_B=3`$ two receipts are impossible. They would have $`t>0`$, forcing $`s_B\le2`$.
* At $`s_B=2`$ three receipts are impossible. A singleton among them could be paired with a zero, giving $`t>0`$ with a singleton. Three zeros violate the triangle test.
* At $`s_B=1`$ four receipts would include at least three zeros, again impossible by the triangle test.
* At $`s_B=0`$ there are only four ports.

Thus each gate ends at charge at most four. The function **charges** in the verifier also checks these last local inequalities.

## 5. Conclusion and reproduction

Summing gives $`2(L-2)^2\le4g_L+4(4L-4)`$. Dividing by $L^2$ gives the lower limit $1/2$. For even $L\ge4$, the [proposal's construction](https://github.com/QingyunQian/OpenProblemHunter/tree/0049ba7fd1e3fe641f7a0ba2002ee5d72a3f0ea6/proposals/minimum-emitter-entangling-gates-2d-photonic-grid-states) pairs adjacent columns on alternating matching edges. It replaces two vertical CZs separated by $H\otimes H$ with a single entangler and free local gates and relabeling, using $L^2/2-1$ entanglers. This gives the matching subsequence.

Run **python3 check.py** and **python3 paulis.py** with assertions enabled. They require only standard Python. The lattice enumeration is part of the proof, not an extrapolation from small grid optima. The proposal's circuit verifier is separate. For context see [QArena's emitter benchmark](https://qarena.ai/b/emitter) and [Li, Economou and Barnes](https://arxiv.org/abs/2108.12466). Their finite protocols do not enter the lower bound.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
