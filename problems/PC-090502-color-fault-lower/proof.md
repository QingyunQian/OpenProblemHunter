# A lower bound from detectable phase faults

**Theorem.** In the unrestricted 17-site model of [PC-90502](https://github.com/OpenRSI-Foundation/physics-commons/issues/3717), every valid preparation requires at least **32 CX gates** and at least **three MX readouts** (counting lifetimes). This holds for all four allowed target rays. The proof only uses a subset of the required faults.

## 1. Code facts

Use binary arithmetic, with sites numbered 0 through 16. Let $S$ be the span of the eight plaquette masks in the problem, $C=S^\perp$ and $T$ the span of all weight-four words of $S$. Here $T$ denotes a subspace, unrelated to the phase gate. We have $\dim S=8$, $C=S\oplus\langle\mathbf{1}\rangle$ and $d(C)=4$. The target has nonzero amplitudes precisely on $C$.

Partition the sites into the following two sets, specifying five pairs within $A$.

$$A=(0,2)\cup(1,3)\cup(4,5)\cup(8,9)\cup(12,13),\qquad B=\{6,7,10,11,14,15,16\}.$$

Here a pair denotes a two-element set. Then $T=T_A\oplus T_B$. The first summand consists of unions of an even number of whole pairs, of dimension four. The second has dimension three, is supported on $B$, covers all of $B$ and every nonzero word has weight four. Every word in $S\setminus T$ has odd intersection with **each** pair and weight at least three on $B$, hence weight at least eight. These facts follow by taking the first seven plaquettes, four on $A$ and three on $B$, and adding the eighth to form the other coset. The [finite checks](invariants.py) also enumerate the 256 words of $S$ and the 512 of $C$.

## 2. Labels and the two-fault constraint

Give each ancillary lifetime a fresh wire. Nonadaptivity allows all preparations to move to the beginning and all measurements to the end, keeping each lifetime's operations in order. This preserves the fault locations. Write $m,z$ for the MX and MZ counts. Before readout, ideal determinism forces the pure state to be the product of the target with the specified individual measurement eigenstates. CX permutes computational strings linearly and all interior one-site gates are diagonal. Consequently the all-zero string stays in support, so all MZ results are zero. The final support is $C\times\mathbb F_2^m\times\{0\}^z$ in data, MX, MZ order. There are exactly $9+m$ plus inputs.

Each wire bit at each step is a linear function on this final support. Write its **label** as

$$ (v,h)\in (\mathbb F_2^{17}/S)\oplus\mathbb F_2^m.$$

Call $h$ the color. The final labels are $E_i=(e_i+S,0)$ on data, $(0,e_j)$ on MX wires and zero on MZ wires. The initial nonzero labels are independent, one for each plus input. At a CX with control label $x$ and target label $y$, the new target label is $x+y$.

Inserting Z on a segment multiplies the final amplitude by its label's binary character. Every nonzero label is attainable by one allowed fault. Use Z immediately after the preparation RX or after the gate producing that segment, with identity on the other site of a CX if necessary. A segment directly after RZ has zero label. Equivalently, a pre-CX target Z can be implemented as post-CX ZZ. Two chosen labels can also be added as faults. If the locations coincide the product is either identity or an allowed single fault. All these faults propagate through the circuit as Z strings.

A zero total color always gives nonzero accepted output. If it is due to at most $s=1,2$ faults, then its data class has a representative of weight at most $s$. Indeed, project the required expansion in $V_s(r)$ onto computational support $C$. Each term with nonzero X mask vanishes there because $d(C)=4$. Divide pointwise by the target amplitudes on $C$. Distinct characters of $C$ are independent and indexed exactly by the cosets modulo $S$. This proves the assertion even for a coherent expansion.

It follows that the only nonzero labels of color zero are the $E_i$, and **any two observed labels of the same color differ by a data mask of weight at most two modulo $S$**.

For each nonzero color fix one observed label as origin. Assign every label of that color a potential in $\mathbb F_2^{17}/T$, the class of a weight-at-most-two mask for its difference from the origin. This is well-defined since two choices differ by a word of $S$ of weight at most four. For any two labels of that color their potential sum is exactly the class of any light mask for their difference. The discrepancy is in $S$ of weight at most six, hence in $T$. This use of the gap at eight is essential.

## 3. The space of circuit relations

At least eight CXs must change a zero target label to a nonzero one, since the nonzero count increases from $9+m$ to $17+m$. Now take a **formal** binary basis symbol for each distinct nonzero label and write $[0]=0$. For each CX take the formal relation

$$[x]+[y]+[x+y].$$

The eight or more gates just counted have zero formal relation. Each remaining nontrivial relation has three distinct nonzero terms. Three data terms are impossible by the distance of $S$. There are just two kinds.

* A mixed gate has one $E_i$ and two labels of the same nonzero color. Their potentials sum to $e_i+T$.
* A three-color gate has three distinct nonzero colors with sum zero. Call this unordered color triple a line. Two colors determine the third.

Count such gates by $M,L$, retaining a separate position for every gate including repeated lines. Thus the CX count $g$ satisfies $g\ge 8+M+L$.

Let $K\subseteq\mathbb F_2^{M+L}$ consist of selections of these relations in which the coefficient of every individual nonzero-color symbol cancels. The remaining data symbols define a mask $d\in\mathbb F_2^{17}$. The image of $K$ under this map is exactly $S$. Indeed, evaluating the formal symbols as labels gives one inclusion. Conversely start with any word of $S$ on the final data and substitute target outputs by their two inputs, going backwards through the circuit while tracking occurrences on wires. Each substitution adds a gate relation, possibly trivial. At the inputs the resulting linear combination evaluates to zero, and independence of the nonzero input labels forces the remaining formal sum to vanish. This proves surjectivity. Each site occurs in some word of $S$, so each has a mixed gate. Write $M=17+e$.

Let $P$ be the projection of $K$ onto the $L$ three-color positions. Its elements have even incidence at every color, since a mixed gate contributes two symbols there. For a selection in $K$, write $d_h$ for the sum of the data units carried by its mixed gates of color $h$. By summing potentials, $d_h+T$ equals the sum of the potentials at the selected three-color positions incident to $h$. Indeed each individual colored label occurs evenly overall. At degree zero this gives $d_h\in T$. At degrees two and four it gives representatives modulo $T$ of weights at most two and four respectively, by pairing endpoints.

If every line occurs evenly among the selected positions, then $d\in T$. Pair equal lines. The six endpoint potentials of one such pair sum modulo $T$ to three light differences, one per color. Their sum belongs to $S$ since each gate relation evaluates to zero, and has weight at most six, hence belongs to $T$. Summing over pairs proves the claim.

Take a selection giving $d\in S\setminus T$. The lines of odd multiplicity form a nonempty even-incidence set. Its size is even by counting incidences and two distinct lines cannot suffice. Thus at least four distinct lines occur, requiring $m\ge3$. The binary incidence matrix of the $L$ positions has rank at least three since any three distinct columns are independent (each has odd weight). In particular

$$\dim P\le L-3.$$

## 4. Dimension bound and contradiction

For each data site mark **any** one of its mixed gates. Partition the sites into blocks $I_h$ by their marked color. Write $D$ for the sum over blocks of the dimensions of the subspaces of $T$ supported entirely in the respective blocks. In $K$, imposing zero on the three-color positions costs $\dim P$ dimensions. Imposing zero on the $e$ unmarked mixed positions costs at most $e$ more. The data image of what remains is contained in the sum of those block subspaces by the degree-zero case above. Surjectivity now gives

$$8\le D+e+\dim P.$$

A block containing $j$ complete pairs contributes $\max(0,j-1)$ from $T_A$. The total contribution from $T_B$ is at most three, and at most two if $B$ is split. In fact two disjoint blocks cannot both contain four sites of $B$, and any proper subset of $B$ loses a dimension because $T_B$ covers $B$.

Suppose $g\le31$, so $e+L\le6$. Choose a selection giving a word outside $T$ with as few selected three-color gates as possible. Their number is four or six.

**Distinct selected lines.** Every participating color has degree two. Otherwise four distinct lines through it would have eight distinct other colors, each needing another incidence. At most two further lines cannot supply those eight incidences. Thus every $d_h$ has a representative of weight at most two modulo $T$. Parities on the five pairs are unchanged modulo $T$. For each pair choose a color whose $d_h$ has odd intersection with that pair, which exists since $d$ is outside $T$. Mark a mixed gate witnessing this odd intersection at one site of the pair. No color can be chosen for more than two pairs. However the other sites are marked, no block can then have more than two complete pairs, so the total contribution from $T_A$ is at most two.

At least two colors occur on mixed gates for $B$. Otherwise the full restriction of $d$ to $B$ would have weight at most two modulo $T_B$, impossible since adding any element of $T_B$ leaves it in the outside coset on $B$. Mark sites of $B$ to split them between at least two blocks. This is possible even with repeated gates, since every site occurs and the union of available colors has size at least two. We obtain $D\le4$, so $8\le4+e+L-3\le7$, a contradiction.

**Repeated selected lines.** At least four lines occur oddly, so a repetition requires six selected positions. Now $L=6$, $e=0$ and the chosen projection is the all-ones vector. We must have $\dim P=1$. Otherwise lift a nonempty proper projection to $K$. Either this lift gives a word outside $T$, or adding the lift to our chosen selection does. Both choices violate minimality. No color can have degree six, because if every line goes through it, even incidence at every other color forces each line to occur evenly. Thus each $d_h$ has a representative of weight at most four modulo $T$. Since $e=0$, putting all of $A$ in one block would give a single $d_h$ odd on all five pairs, impossible. The contribution of $T_A$ is therefore at most three. We have $D\le6$ and again $8\le6+0+1$, a contradiction.

This proves the theorem. The seven-site model allows interior Hadamards and is outside this argument.
