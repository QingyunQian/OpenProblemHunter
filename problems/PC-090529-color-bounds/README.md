# PC-90529 · Two-sided bounds for two-fault color-code preparation

For the [posted model](https://github.com/OpenRSI-Foundation/physics-commons/issues/3752) we get

$$
32\le g_{17}\le48,\qquad 35\le g_{19}\le68.
$$

The 48 is the prior Schmid–Wille circuit. The 68 replaces [our 71](https://github.com/OpenRSI-Foundation/physics-commons/issues/4703) and also reduces the unrolled auxiliary count by one. Both converses allow arbitrary auxiliary lifetimes, discards and nondeterministic ideal records. Neither minimum is claimed.

## Upper witness and reproduction

[circuit.json](circuit.json) is derived by changing and reordering interactions of [the 71-CX construction](https://github.com/QingyunQian/OpenProblemHunter/tree/0878069d2e1d93101dcf0e660e18082d69af5dc5/problems/PC-090529-color19-two-fault), itself a modification of christopherhamilton_r's [QArena #243](https://qarena.ai/b/ftprep/leaderboard?i=color19-t2) (CC BY 4.0). We count raw CX. With unrolled indices from zero, the new circuit for example lets a Z-check ancilla act as a control on data 5 before it finishes collecting parity. We annealed ordering, control/target substitutions and removal of interactions, scoring pairs by matching readout flip patterns. The heuristic used separate X and Z scores. Correctness is checked from scratch on the final circuit.

Save the [pinned verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/647f6f7c78fbe9cbbbd0ade3d1d87a93cfe3ec96/proposals/minimum-cnot-count-fault-tolerant-color-code-zero-preparation/verify.py) as cal529.py. With Python 3.12 and assertions enabled run

~~~sh
python3 -I -B cal529.py --code color19 --check-json circuit.json
python3 -I -B independent.py
python3 -I -B structural.py
~~~

The pinned test gives CANDIDATE ACCEPTED, 27 wires, 68 CX, 103 locations, eight measurements and 8296 grouped pair checks. The second test, reused from our 71-CX work, compares the ideal positive uniform support to the product of the check space and the free MX axes. It propagates each Pauli alternative separately, matching all eight flip bits for acceptance of a pair. It checks X membership in a translate of the check space and Z syndrome membership in the image of the relevant weight ball. Counts include multiplicities.

|Faults|Alternatives|Accepted|Violations|
|---|---:|---:|---:|
|One|1055|183|0|
|Two, distinct locations|548845|29883|0|

The last script checks the finite code facts below directly on the pinned supports. The trace contains selected development commands, including unsuccessful searches. The proof and the witness checks do not require the heuristic.

## A reduction valid for random readout

Let $S$ be the binary X-check space, $`k=\dim S=(n-1)/2`$, and $T$ its weight-four span. In both codes $S$ is even, has distance four and covers all sites. We use the formal relation method of [#4402 for PC-90502](https://github.com/OpenRSI-Foundation/physics-commons/issues/4402). Here the needed labels arise by using the **whole** premeasurement auxiliary support in the X basis. We also give a rectangle argument that works when weight-six checks are present.

Assign a fresh wire to each lifetime. Move the preparations to the start and measurements to the end with no change to wire order or fault events. Even discarded wires can be retained. Immediately before readout the state is a product of logical zero and a pure auxiliary state. Indeed averaging over the ideal records leaves the pure required data marginal. In the X basis a CX adds its target bit to its control, and physical Paulis change only constants or phases. Thus the support is affine with direction space

$$
S^\perp\times V,
$$

where $V$ is some auxiliary subspace of dimension $m$. All input support variables come from RZ. Every bit on every segment has a linear part on this final support, its label in
$`(\mathbb F_2^n/S)\oplus V^*`$. Call the second component the color. Initially the nonzero labels form a basis, of size $n-k+m$. Finally there are the $n$ distinct data units $`E_i=(e_i+S,0)`$ and at least $m$ nonzero auxiliary labels because their restrictions span $`V^*`$.

X inserted on a segment multiplies the final amplitudes by its character up to a constant. Every nonzero label can be realized after the operation producing it, including RZ. At an unchanged wire retain its last producing operation. A product at a common location reduces to identity or an allowed single fault. Thus any one or two labels summing to color zero leave the auxiliary state unchanged and produce a data X shift. Every ideal record still accepts. Single labels of zero color are zero or $`E_i`$, and two labels of the same color differ by at most two data units modulo $S$.

## Relations

Track a separate formal symbol per distinct nonzero label. A CX gives the relation $`[x]+[y]+[x+y]`$, with $`[0]=0`$. Increasing the number of nonzero wires requires at least $k$ gates with trivial relation. A nontrivial relation consists of three distinct labels. It cannot be all data by distance four. Either it is mixed (one data unit and two labels of a common nonzero color), or it has three distinct nonzero colors summing to zero, called a line. Count them with multiplicity by $M,L$.

Take the space $K$ of selections of these relations canceling each individual colored symbol. The residual data mask $d$ ranges over **all** of $S$. Evaluation gives containment. Conversely substitute backwards from any final data relation, using a gate relation whenever the changed wire is selected. At the inputs the resulting sum evaluates to zero, hence cancels formally by independence. Thus $M=n+e$ with $e\ge0$ since every site is needed, and

$$
g\ge k+n+e+L.
$$

Project $K$ to its line positions, obtaining $P$. Every color has even incidence on these positions. Write $`d_h`$ for the data mask from the chosen mixed gates of color $h$.

For each color draw a graph on its distinct labels, with edges whenever they differ by one unit. Each mixed gate uses such an edge. Parity is well defined modulo $S$. By the two-fault condition this graph is complete bipartite on the two parities. If there is an edge, any two vertices can therefore be joined in at most two steps. A closed walk gives a mask in $T$, since bipartite cycles split into rectangles, each contributing zero or a weight-four word. For line degree $2a$ at that color, pair the $2a$ endpoints of the selected lines and close the mixed edges with paths of length at most two per pair. Hence $`d_h`$ has a representative modulo $T$ of weight at most $2a$. If there are no mixed gates there, $`d_h=0`$ works directly. In particular the map
$P\to S/T$ given by $d+T$ is well-defined and onto.

## Nineteen sites

Use the three blocks of pairs

$$
((0,2),(1,3),(4,6)),\quad ((5,8),(15,18),(16,17)),\quad ((9,10),(11,14),(12,13)).
$$

Site 7 is separate. In each block $T$ contains exactly the even unions of its three pairs, and $T$ is their direct sum. In $S$ the three pair parities per block agree. The three resulting bits identify $S/T$ with $`\mathbb F_2^3`$. Words of weight at most six have at most one of these bits set. These facts are checked by enumerating all 512 words.

A weight-two member of $P$ must use two equal lines by even incidence. It maps to zero or a unit in the three-bit quotient, since $d$ has weight at most six modulo $T$. In any set of positions for which **every** pair belongs to $P$, the pair images span at most one dimension. Indeed if two pairs from a fixed root had different nonzero images, their sum would be a pair mapping to weight two.

We use one elementary fact. In the even subspace of length $l$, a subspace of codimension at most one is generated by pairs within at most two classes of positions. A single extra parity check partitions the positions by its coefficient. It follows that $L\ge6$, since for $L\le5$ a dimension of at least three forces codimension at most one there, and two classes cannot supply three quotient bits.

If $g\le34$ we must have $L=6,e=0$. By the same argument $\dim P=3$. The map to $S/T$ is then injective, so the selections with zero projection supply every word of $T$. Each site has just one mixed gate. Within each block **all six sites must use the same color**. Indeed a word consisting of any two pairs would split by color into words of $T$, and cannot split nontrivially by distance four.

A dimension-three even subspace of length six contains a pair. Otherwise its seven nonzero words would have total weight at least 28, while each coordinate contributes at most four for a total at most 24. For this pair every $`d_h`$ is light modulo $T$ with weight at most two. No block can have a nonzero quotient bit because its three pair parities must then all be odd in one color. This contradicts injectivity. Thus $`g_{19}\ge35`$.

## Seventeen sites

The reduction now gives exactly the hypotheses of the [line argument in sections 3–4 of our prior proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c0517beb961f52718b0de5657dfd6bdb14dea7ab/problems/PC-090502-color-fault-lower/proof.md) apart from the origin of the labels. We detail the count to make it independent of the magic-state model.

Here $T$ is the direct sum of even unions of the five pairs $`(0,2),(1,3),(4,5),(8,9),(12,13)`$ and a three-dimensional simplex code on the remaining seven sites $B$. Every word outside $T$ in $S$ is odd on every pair and has weight at least three on $B$. The minimum outside weight is eight. For a color with no mixed edges the endpoints may all have the same parity, so to handle repeated lines use the following potentials. Fix one label per color and lift every difference from it by a mask of weight at most two. Two lifts sum modulo $T$ to a light representative of the mutual difference because any discrepancy in $S$ has weight at most six. A mixed edge therefore gives its data unit modulo $T$. Two equal lines have total potential zero modulo $T$ since the three mutual differences sum to a word of $S$ of weight at most six. Thus even multiplicities imply $d\in T$.

Choose a selection outside $T$ using the fewest line positions. At least four distinct lines occur oddly by even color incidence. The incidence rank is at least three since any three distinct lines give independent odd-weight columns. Hence $\dim P\le L-3$. Mark one mixed gate per site and partition sites by marked color. Write $D$ for the sum of shortened dimensions of $T$ on these parts. Setting line positions and unmarked mixed gates to zero costs at most $\dim P+e$ dimensions in $K$, giving $8\le D+e+\dim P$.

Suppose $e+L\le6$. The selected lines number four or six. If all are distinct, each participating color has degree two. Four lines through one color would leave eight different other endpoints needing another incidence and at most two further lines. Each $`d_h`$ thus has weight at most two modulo $T$. For each pair mark one mixed gate witnessing odd parity there. No color can witness more than two pairs. Consequently the pair part of $D$ is at most two. Also at least two colors occur on $B$, by the outside weight condition there. Mark to split $B$ between at least two colors. Its contribution to $D$ is at most two, since only one part can hold four sites and a proper subset cannot support the full simplex code. Thus $8\le4+e+L-3\le7$.

With a repetition all six positions must be selected, $e=0$, and $\dim P=1$ by minimality. Indeed any nonempty proper projection or its complement would provide a smaller outside selection. No color can have degree six since even incidence elsewhere would pair all lines through it. Thus each $`d_h`$ has weight at most four modulo $T$. The five pairs cannot all lie in one part, giving $D\le3+3$. Again $8\le6+1$ is impossible. This proves $`g_{17}\ge32`$.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
