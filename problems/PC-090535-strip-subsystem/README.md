# PC-90535 · A two-dimensional subsystem family with a syndrome-only threshold

**Answer to [PC-90535](https://github.com/OpenRSI-Foundation/physics-commons/issues/3839). Yes.** Starting with an asymptotically good bounded-check stabilizer family on $N$ qubits, we obtain

$$
n=O(N^2\log^2 N),\qquad k=k_0=\Omega(N),\qquad d_{\rm dressed}=d_0=\Omega(N).
$$

Thus $`kd^2/n=\Omega(N/\log^2 N)`$. For sufficiently small fixed independent depolarizing probability, block failure using only the perfect **center syndrome** is exponentially small in $N$. The initial gauge state is arbitrary. We make no claim about noisy syndrome extraction.

[Baspin and Williamson, Wire Codes](https://quantum-journal.org/papers/q-2026-04-24-2083/) give the local gauge wire approach and discuss the obstacle for growing wire length in [their threshold discussion](https://arxiv.org/pdf/2410.10194v2). We replace a path by a narrow rectangular grid. Its face parities are center checks. They allow inference of one parity along the wire with a small error uniform in its length. Corner ambiguity remains, but the original code corrects errors on a small fraction of incidences. The proof below includes the gauge reduction because preserving ordinary parameters alone would not establish the requested threshold.

**Extension.** [A joint-witness proof](correlated.md) gives the same block threshold for local stochastic Pauli noise, including correlations between distant strips. At $N\ge128$ and $p\le1/576$, the effective data noise is local stochastic with parameter at most $`(1+96D)p`$. See [the verification log](trace/revision.jsonl) for the original and correlated controls.

## 1. Graphs, generators and layout

Use [Panteleev and Kalachev, Theorem 2](https://arxiv.org/pdf/2111.03654) over the binary field for a family with $`k_0\ge R N`$, $`d_0\ge\delta N`$ for fixed $`R,\delta>0`$, and constant upper bounds on check weight and degree. Choose an independent subset spanning its stabilizer $`S_0`$. Write its generators $`P_a=\prod_{i\in I_a}P_{ai}`$ as products of one-site Paulis, with at most $D$ incidences at any data site. There are at most $N$ checks.

Give each check its own connected graph with a common root for its incidences. For each incidence $`(a,i)`$ take two rectangular square grids in series, meeting just at one corner called the elbow. A rectangle has vertices $`[0,L]\times[0,W]`$ at integer positions, with grid edges. Its terminals are $`(0,0),(L,0)`$. The first rectangle connects root to elbow, the second connects elbow to a leaf by data site $i$. Different incidence graphs of the same check meet only at the root. Coincident geometric points do not imply graph identification. In particular no other junctions are introduced at crossings.

Keep the $N$ data qubits. Put one separate qubit on **each edge**. Vertices require no qubits. The gauge generators are

* a single $`Z_e`$ at every edge,
* the product of $`X_e`$ on incident edges at each graph vertex $v$, multiplied by $`P_{ai}`$ if $v$ is the leaf for incidence $`(a,i)`$.

For an explicit planar placement set $`W=\lceil\log_2(N+2)\rceil`$ and $B=2W+2$. With indices $a,i$ from one to at most $N$, put roots at $`(0,aB)`$, data at $`(iB,0)`$ and elbows at $`(iB,aB)`$. Use the horizontal strip of length $iB$ above its long terminal side and the vertical strip of length $aB$ to the right of its terminal side. Put edge qubits at midpoints. Distinct horizontal bands are separated and only a bounded number of rectangles occupy any one band by check weight. Vertical bands have the same property by data degree. The two orientations add their occupancies. Hence unit-disk occupancy is uniformly bounded, even counting coincident sites with multiplicity. Bounded small displacements can make locations distinct. Stars have uniformly bounded diameter and incidence is bounded (each edge participates in two stars and its own Z). All $`O(N)`$ rectangles together cost $`O(N^2\log^2 N)`$ edge qubits. This uses precisely the metric locality in the question.

## 2. Center and dressed quotient

All Pauli statements use binary labels, ignoring phases. Let $G$ be the resulting gauge span. An element of $G$ with no edge X component uses vertex generators on a set whose cut is empty, thus a constant selection per connected check graph. Its data action belongs to $`S_0`$, and conversely every data-only element of $`S_0`$ is obtained by taking all stars of selected checks.

Since all single-edge Zs belong to $G$, a central element has no edge X. It has the form $P Z^z$ with $`P\in S_0`$. To commute with the star at $v$ its binary boundary must satisfy

$$
(\partial z)_v=[P,P_{ai}] \text{ at an incidence leaf},\qquad
(\partial z)_v=0 \text{ elsewhere},
$$

where brackets denote symplectic commutation bits. This is solvable for each $P$, because the total demand on check $a$ equals $`[P,P_a]=0`$. For example route each nonzero demand to its root via the two terminal sides. Therefore $`S=G\cap C(G)`$ is generated by these lifts of the original checks together with edge Zs on cycles. The individual square faces form a cycle basis because the grids meet only at articulation vertices, with no further cycles between rectangles.

Let $`E\in C(S)`$. Its edge X vector is orthogonal to every cycle, hence is a cut on each connected graph. Write it as a vertex coboundary with root potential zero. Multiplying the selected stars and deleting any residual edge Z by gauge operations leaves only a data Pauli $`E_0`$. Its syndrome against the original checks vanishes by the center lifts. This induces a bijection

$$
C(S)/G\ \simeq\ C(S_0)/S_0.
$$

Indeed every original zero-syndrome data Pauli already commutes with $S$, and two data-only representatives differ by gauge precisely when they differ by $`S_0`$. This linear quotient identification preserves the number of logical qubits by dimension. It does not require the commutator of two dressed representatives to be well defined modulo gauge.

A leaf potential one requires at least one X-component error along its incidence's chosen root-to-leaf path. These paths are edge disjoint. Thus the reduction has $`\mathrm{wt}(E_0)\le\mathrm{wt}(E)`$, counting an edge Y only once. Conversely an original minimum logical is a data-only dressed logical. This proves exact distance preservation.

## 3. One rectangle

On the edge qubits let $u$ indicate X or Y error. Its entries are independent Bernoulli with $q=2p/3$. From the face syndrome choose a minimum-weight vector $\hat u$ consistent with it, with a deterministic tie rule. For the residual $b=u+\hat u$ every square has even parity. The bottom-side parity of $b$ is the terminal potential difference. With $`\lambda=6\sqrt q<1`$, we claim

$$
\Pr(\text{terminal difference }1)\le
2\lambda^2/(1-\lambda)^2+L\lambda^{W+1}/(1-\lambda). \tag{1}
$$

Use the rectangular dual with one vertex per square and a **different degree-one stub** for each boundary edge. Select dual edges according to $b$. All non-stub vertices have even degree. If the number of selected bottom stubs is odd, some component joins bottom to a different side, by the handshake lemma. Choose a simple such path. Its crossed edges $T$ have zero face syndrome. Flipping them in $\hat u$ cannot reduce the weight. Thus at most half of $T$ is in $\hat u$ and at least half is in $u$. For a specified length-$`l`$ path this costs at most $2^l q^{l/2}$ by independence. There are at most $3^{l-1}$ continuations per fixed start stub.

For a path to the top one needs at least $W+1$ edges and there are $L$ bottom starts. To reach a vertical side in length $l$ at most $`2(l-1)`$ bottom starts are possible (include the two boundary edges in the length). Summing the resulting geometric series, allowing $3^l$ for the path count, gives (1). This proof intentionally retains a corner contribution. The strip does not have to correct every single edge error on its own.

## 4. A recovery using the center alone

Apply the estimates as X corrections on all edge qubits. Their face syndromes vanish in the residual. Update the supplied lift syndromes by the commutation of these **known** corrections. The residual can now be reduced modulo gauge as in Section 2, since that reduction only uses zero cycle syndrome. In particular the unknown data representative has exactly the updated original syndrome. Its error relative to the original data noise consists of the $`P_{ai}`$ for the incidences with residual leaf potential one. Each such potential is the XOR of the two terminal differences. Neither the potentials nor any individual gauge measurement is used by the decoder.

Use minimum-weight decoding in the original code on that updated syndrome and apply the resulting data correction. If the effective data error has weight less than $`d_0/2`$, its product with this correction is in $`S_0`$, so the entire corrected error is in $G$.

For each data site mark it bad if it had a physical error or if any rectangle of an incidence at that site has a terminal error. The marks are independent across sites, since the corresponding edge sets are disjoint, face decisions use only that rectangle and stars at a common root require no additional qubits. Their probabilities are at most

$$
p+2D\left(2\lambda^2/(1-\lambda)^2+NB\lambda^{W+1}/(1-\lambda)\right).
$$

Take $`p_0>0`$ so small that $`\lambda_0=6\sqrt{2p_0/3}<1/4`$ and $`p_0+4D\lambda_0^2/(1-\lambda_0)^2<\delta/8`$. Then the last length term tends to zero because $`W\ge\log_2(N+2)`$ and $`B=O(\log N)`$. For every fixed $`0<p<p_0`$ and all sufficiently large $N$ the bad-site mean is below $\delta N/4$. A Chernoff or Hoeffding bound gives $`\Pr(\text{at least }\delta N/2\text{ bad sites})\le\exp(-\delta^2N/8)`$. This controls **block** failure. Only the perfect syndrome of $S$ and the known code description were used. Unknown initial gauge states are harmless because all equivalences were modulo $G$.

## Checks and limitations

Run **python3 verify.py** with assertions enabled. [Output](checks.txt) records the exact enumeration of $2^{17}$ error patterns on the three-by-two rectangle and a 229-qubit lift of the five-qubit code with two small rectangles per incidence. The script computes the center dimension independently from the symplectic Gram rank, checks the generating list, establishes dressed distance three by syndromes, verifies recovery of all 687 single Paulis and samples 512 quotient reductions with a fixed seed. The small lift tests the algebra, not the scaling layout. For example there are two failing single edges on the three-by-two strip, consistent with (1). No estimate of an experimental threshold or extraction-noise threshold is intended.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
