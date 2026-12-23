# At least 36 entangling gates for the Golay logical zero

For [Physics Commons PC-90319](https://github.com/OpenRSI-Foundation/physics-commons/issues/3029), $`g_G(D)\ge36`$ at every depth including unrestricted depth. The bound applies even with arbitrary one-qubit gates interleaved with CNOTs. The unrestricted interval becomes $`[36,43]`$ using the upper witness recorded in the proposal. The exact frontier is open.

We build on [Zhang and Cui, #3190](https://github.com/OpenRSI-Foundation/physics-commons/issues/3190), specifically [§§2–4 of their proof](https://github.com/DelicateNorman/pc-90319/blob/a8ac65ea401c86682828ef213f33332bb2fb7eda/submission/proof.md). They proved 35 by testing trees of up to three core vertices. We use overlap restrictions for distinct four-vertex trees and a new 24-entry integer certificate. No assumption of CSS-preserving gates or a simple graph enters the proof.

## Reduction and cut ranks

Let $C$ be the binary Golay code and $B=C^\perp$ its even subcode, of minimum weights seven and eight respectively. Let $`E(A)`$ be log base two of the Schmidt rank of the uniform state on $B$ across a set of outputs $A$. For subcodes supported inside $A$ write $`C_A,B_A`$. Then

$$
E(A)=|A|-\dim C_A-\dim B_A.
$$

Indeed, cosets modulo $`B_A+B_{\bar A}`$ give orthogonal product terms on the two sides, and projection onto $A$ has annihilator $`C_A`$. In particular the state is maximally mixed on up to six sites and cannot factor (take up to six sites in a putative smaller factor of size at most eleven). For seven or eight sites, at most one nonzero codeword of $C$ can fit, since two would have a sum of weight at most two. Thus $E\ge6$ there. Equality requires a weight-seven support, called a heptad, or a weight-eight support, respectively. No eight-set giving equality contains a heptad. Two different heptads meet in at most three positions by minimum distance.

For $m$ CNOTs split each into two trivalent tensors joined by a binary bond via the two controlled terms. Absorb one-site gates on wires. Plugging the 23 product inputs suppresses the first vertex of each wire, leaving at most $2m-23$ trivalent vertices. Use a smallest such connected binary network, allowing arbitrary tensors. A region separated by $b$ bonds has $E\le b$ on its output set by expansion in the crossing indices. Hence no vertex has two outputs, and the 23 output vertices have degree two after ignoring output legs. There must also be cubic vertices since three consecutive outputs behind two bonds are impossible.

Suppress the degree-two chains for bookkeeping to get a cubic multigraph with $p\le2m-46$ vertices. An edge has weight $t\in\{0,1,2\}$ counting its outputs. Loops are excluded by minimality as in #3190. The loop and base behind one bond can have at most one output and hence can be contracted away. Parallel edges are retained. For a connected set $S$ of core vertices include all outputs on incident edges, counting each once. Write $`T(S)`$ for their number. With $i$ internal edges the cut has $`b=3|S|-2i`$ bonds. On any edge to the exterior we can omit its outermost output without increasing the cut.

## Four-vertex restrictions

Write $`s_v`$ for the sum at a vertex. A singleton has $`s_v\le3`$, an adjacent pair has $T\le b\le4$, and a connected triple has $T\le b\le5$. Indeed the successive preliminary bounds on output counts are six, six and seven, so the small-cut ranks suffice.

Unfold a tree of at most four vertices from the graph, allowing repeated vertices but using distinct incident ports at each occurrence. Its score is the sum of star sums minus the weights of its tree edges. For two and three vertices it is at most four and five, respectively. With distinct vertices, each extra internal edge contributes at most two to the overcount and saves two cut bonds. For the repeated triple $x,y,x$, the parallel pair region has at most two outputs and the extra occurrence adds at most three to its score.

**Any four-vertex score is at most seven, and equality requires an induced tree with a heptad as its output set.** The preliminary bound is eight by adding one vertex to a triple.

* If the four vertices are distinct, the actual region has at most eight outputs. With any additional internal edge, $b\le4$, so $T\le b$ and the overcount gives score at most six. Otherwise $b=6$. An eight-set with equality would have to be an octad, but at least one output is on an outward edge (three internal edges hold at most six). Dropping that output forces a heptad in the octad, impossible.
* With three distinct vertices the used edges form a triangle or a parallel pair and a tail. They are three distinct edges. The actual triple region has $T\le3$ minus two per extra internal edge. The repeat adds at most three and the extras at most two each, giving at most six.
* With only two distinct vertices, the graph has two parallel edges between them (three would isolate the whole core, impossible with 23 outputs). The tree must be an alternating path using weights $t,u,t$. The pair has $T\le2$, so the score is $2T+u\le6$.

**Two different score-seven trees cannot share an edge and at least four outputs.** They would have the same heptad. The trees are induced. With three common vertices the union has five vertices. If the intersection is disconnected there is a cycle, leaving at most five cut bonds. If connected, the common triple sees at most five outputs, so an output outside it belongs to both extensions, requiring an edge between the two extra vertices. Again there is a cycle. With two common vertices, their pair sees at most four outputs. At least three other common outputs must lie on edges joining the two sets of extra vertices, requiring at least two additional edges. The six-vertex union then has at least seven internal edges and at most four cut bonds. All cases contradict $E=6$.

## Finite certificate

At the root write $s$ for its star sum, $`t_i`$ for the three edge weights, $`u_i`$ for the opposite star sums and $`a_i=u_i-t_i`$. At neighbor $i$ write $`b_i`$ for the pair of further increments (next star sum minus connecting weight) on the other two ports.

1. Enumerate all unordered triples $`(t_i,u_i)`$ with $`0\le t_i\le2`$, $`t_i\le u_i\le3`$, $`s=\sum t_i\le3`$, $`s+a_i\le4`$, $`s+a_i+a_j\le5`$ for distinct ports. Each neighbor must itself be one of these profiles with the matching reverse port. Take its two further increments from that profile.
2. On central edge $i$ put $`v=s+a_i`$ and let $W$ be the four remaining increments at its ends. Each $v+w\le5$. For the six port pairs in $W$ require $v+w+w'\le7$, with at most one equality. Indeed if two pairs attain seven they can be chosen sharing one port (the two largest entries attain the maximum). Their common triple then sees at least four outputs since the last increment is at most three.
3. If $v=4$, at most one continuation through a root port $k\ne i$ and then a port with increment $`w\in b_k`$ can have $`a_k+w\ge3`$. Such a path scores seven and two would share the saturated pair. In both tests distinct continuations giving equality define distinct induced trees since the central edge and the paths from it are fixed by the induced tree.

At one end of an edge use the label $`(s,\sum_{j\ne i}(a_j-1)_+)`$, with $`(z)_+=\max(0,z)`$. The far label uses $`u_i`$ and $`b_i`$. For labels $L,R$ and edge weight $t$ pay $`C(t,L,R)-C(t,R,L)`$ at the near end. Use [charges.txt](charges.txt), zero on missing entries. The [integer checker](check.py) verifies on all 16,151 retained stars that

$$
11s\le21+\sum_{\text{ports}}\mathrm{pay}.
$$

Summing cancels every payment, while $\sum s=46$. Thus $`506\le21p\le21(2m-46)`$, which fails for $m=35$.

Run **python3 -IB check.py** here using Python 3.10 or later. It also enumerates the two codes directly from the given generator. The [search](trace) used floating-point linear programs for discovery only. The first relaxation allowed average star sum two. The four-vertex tests lowered it to at most $21/11$. The final certificate uses the smaller label alphabet from simple.py and requires no optimizer. File timestamps in creation.txt are modification times of the exploratory scripts.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
