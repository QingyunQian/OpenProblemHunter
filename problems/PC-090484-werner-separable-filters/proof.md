# Separable decompositions for positive Werner word compressions

Qingyun Qian and Huai-Ming Yu

## Attribution and scope

[Singh](https://research.shunyaekam.com/papers/coordinate-supports.pdf) already established the PPT test (conditions 1, 3 and 4 below, up to exchanging the parties), the rank-three obstruction and the sharp support counts discussed below. We include those steps for orientation. Our contribution is the implication **PPT implies separability** on the entire class, with a product decomposition. We also prove a version for unequal parameters without any sign hypothesis.

[Tomar, Lemma 6.1](https://zenodo.org/records/23718037) removes a thin copy under a residual inequality. The [compression notes, Propositions 11–12](https://github.com/anshM123/werner-npt-research/blob/main/compression-notes/NOTES.md) remove a correlated qutrit pair or a code triple and allow iteration. We use that removal principle. Our additional input is a separability certificate for arbitrary admissible coordinate supports, including non-Cartesian sets. For example the duplicated alphabet on two sites has full one-site supports. We make no claim that coordinate projectors cover general code subspaces.

## The filter theorem

Use the computational word basis on $m$ copies in local dimension $d\ge3$. Ignore positive normalization. Write $\Omega=\sum_j |jj\rangle$ and let
$$
W=(I-|\Omega\rangle\langle\Omega|/2)^{\otimes m}.
$$
This is the partial transpose of the Werner product in the question, with factors regrouped by party. Let $S$ be any nonempty set of length-$m$ words, and compress on Bob alone to their span. The following are equivalent.

1. The filtered Werner product is PPT.
2. The filtered Werner product is separable between parties.
3. Every triple of words in $S$ has an even number of coordinates on which all three symbols are different.
4. There are signs $s_b$ for $b\in S$ with $s_b s_e=(-1)^{h(b,e)}$, where $h$ is Hamming distance.

Indeed, summing the three pairwise distances modulo two counts just the sites in (3). Fixing an anchor word and using its distance signs proves (3) implies (4), and multiplying signs around a triangle proves the converse.

On $|b,b\rangle$ for $b\in S$ the matrix of the compressed $W$ is $2^{-m}$ times the pairwise sign matrix. If (3) fails, a principal triple after diagonal sign conjugation has all off-diagonals $-1$ and diagonal $1$. Its all-ones vector has eigenvalue $-1$ in that submatrix. This disproves PPT with a Schmidt-rank-three vector. Condition (2) implies (1) by transposing one factor of a product decomposition.

## Explicit separability

Assume (4). Independently for each site $i$ and symbol $j$ take $T_{ij}=\sqrt2\pm1$ with equal probabilities and $Z_{ij}$ uniform on the three cube roots of unity, all independent. Take
$$
u_a=\prod_i \sqrt{T_{i,a_i}}Z_{i,a_i},\qquad
v_b=s_b/u_b\quad (b\in S).
$$
Extend $v$ by zero elsewhere. The compressed $W$ is exactly
$$
2^{-m}\mathbb E\,|u\otimes v\rangle\langle u\otimes v|. \tag{1}
$$
To see this, consider row $(a,b)$ and column $(c,e)$ with $b,e\in S$. Phase averaging at each site requires the multisets $\{a_i,e_i\}$ and $\{b_i,c_i\}$ to agree. Exponents are between $-2$ and $2$, so third roots suffice. Thus each site is either an unchanged unmatched pair ($a_i=c_i\ne b_i=e_i$), or matched at both ends ($a_i=b_i,\ c_i=e_i$). In the former case the expected amplitude ratio is $\mathbb E T\cdot\mathbb E T^{-1}=2$, and in the latter it is 1. The global sign is $s_b s_e$, negative once for each changed matched site, multiplicatively. Including $2^{-m}$ gives exactly the single-site entries $1,+1/2,-1/2$ on unchanged unmatched, unchanged matched and changed matched sites. All forbidden entries vanish on both sides. This proves (1). Transposing Bob back preserves separability, establishing (2).

## A Gram decomposition away from the endpoint

At site $i$ replace $1/2$ by any $t_i\in[0,1)$ in the partially transposed factor. All factors before transposition are positive since the swap has eigenvalues $\pm1$. Define
$$
 D=\prod_i(1-t_i),\qquad
 G_{be}=\prod_{i:b_i\ne e_i}\frac{-t_i}{1-t_i},\quad b,e\in S.
$$
Then PPT, separability of the original one-sided compression, and $G\succeq0$ are equivalent. Necessity follows from the diagonal-pair principal matrix $DG$. For sufficiency write $G=LL^*$ and set
$$
 c_i=(1-t_i)^{-1/2},\quad T_{ij}=c_i\pm\sqrt{c_i^2-1},\qquad
 v^{(k)}_b=L_{bk}/u_b.
$$
Use the same independent fair choices and phases as above, and the same definition of $u$. The two values of $T$ are reciprocals, so both means are $c_i$. The desired partially transposed compression equals
$$
 D\sum_k\mathbb E\,|u\otimes v^{(k)}\rangle\langle u\otimes v^{(k)}|.
$$
Indeed phase averaging gives exactly the previous allowed patterns. The column sum inserts $G_{be}$. An unchanged unmatched pair cancels its factor $1-t_i$ via $c_i^2$. A fixed matched pair retains $1-t_i$. A changed matched pair contributes $-t_i$. Bob transposition finishes the proof. In particular each admissible Gram matrix needs only its rank many columns, with a finite phase and amplitude ensemble per column.

For instance take $d=3$, $S=\{00,11,12\}$ and equal $t$. With $x=t/(1-t)$ the entries above the diagonal are $x^2,x^2,-x$. The antisymmetric eigenvalue is $1+x$ and the other block has determinant $1-x-2x^4$, with leading diagonal 1. Thus this odd triple is **separable** up to and including the unique nonnegative root of that determinant, and NPT above it. The positivity transition itself is covered by Singh's Theorem 4. At $t=3/8$ the test passes even though the uncompressed qutrit factor is NPT. The example uses a higher-rank Gram matrix for which a single sign vector cannot work.

## Implication for witnesses with a free register

Suppose the $l$-copy endpoint is nonnegative on Schmidt rank at most two. For $m+l$ copies take **any** Schmidt-rank-at-most-two vector supported on Bob's side in $\operatorname{span}(S)\otimes(\mathbb C^d)^{\otimes l}$. Alice is unrestricted. In the expectation of $W\otimes W_l$, use (1) on the filtered register. Each summand is an expectation of $W_l$ in the residual vector after contracting locally against $\langle u|$ and $\langle v|$. This cannot increase Schmidt rank, even for arbitrary entanglement among copies on each side. Thus the expectation is nonnegative. One can take $l=0$ directly, $l=1$ by Cauchy-Schwarz on singular values, and $l=2,3$ using the cited finite-copy results. The filter theorem itself is independent of those results.

Consequently, for $k>3$ a negative rank-two witness would have to exhibit a failing triple in Bob's coordinate support on **every** choice of $k-3$ sites, and likewise for Alice. This holds in any sitewise local basis, since $U\otimes\overline U$ preserves $\Omega$ and the opposite side is unrestricted.

## Known bounds and examples (Singh, Theorems 1–2 and Corollary 3)

For $d=3,4$ the matrix $2I_d-J_d$ with $J_d$ all ones has operator norm 2. The sign matrix on $S$ is a principal compression of its $m$th tensor power. Under (4) it has norm $|S|$, proving $|S|\le2^m$. The binary cube meets the bound. For general $d$, duplicating each free symbol in pairs gives a valid set of size $d^{\lfloor m/2\rfloor}2^{m\bmod 2}$ with a final binary symbol if needed. Already the pair $\{jj:0\le j<d\}$ uses every symbol in both positions, outside independent binary restrictions.

For $m=2$ the sharp size in every dimension is $\max(d,4)$. If two words agree in one position and differ in the other, that other position can use only their two symbols by (3). Then the first position also admits at most two symbols, by testing any three words. Otherwise the first position is injective. The binary and duplicated constructions attain the alternatives.

These results do not treat unrestricted rank-two vectors with failing triples.

## Sources\n\n- [Aryan Singh, Positive coordinate compressions of tensor powers of a partially transposed Werner state, 26 November 2026](https://research.shunyaekam.com/papers/coordinate-supports.pdf), Theorems 1–2 and Corollary 3.
- [T. S. Tomar, Equality cases and every-copy results for the Werner endpoint inequality](https://zenodo.org/records/23718037), Lemma 6.1.
- [Compression notes](https://github.com/anshM123/werner-npt-research/blob/main/compression-notes/NOTES.md), Propositions 11–12.

- [PC-90484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484)
- [Proposal #3614](https://github.com/OpenRSI-Foundation/physics-commons/issues/3614)
- [Tomar, Undistillability of Werner states from three, four and five copies](https://www.mefyi.com/papers/werner-states-copies/)
- [Song and Chen, two-copy inequality](https://arxiv.org/abs/2607.23416)
- [Related restricted witness results](https://github.com/anshM123/werner-npt-research)
