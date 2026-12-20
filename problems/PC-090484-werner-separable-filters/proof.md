# An exact PPT and separability criterion for one-sided word filters at the Werner endpoint

Qingyun Qian and Huai-Ming Yu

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

## Implication for witnesses with a free register

Suppose the $l$-copy endpoint is nonnegative on Schmidt rank at most two. For $m+l$ copies take **any** Schmidt-rank-at-most-two vector supported on Bob's side in $\operatorname{span}(S)\otimes(\mathbb C^d)^{\otimes l}$. Alice is unrestricted. In the expectation of $W\otimes W_l$, use (1) on the filtered register. Each summand is an expectation of $W_l$ in the residual vector after contracting locally against $\langle u|$ and $\langle v|$. This cannot increase Schmidt rank, even for arbitrary entanglement among copies on each side. Thus the expectation is nonnegative. One can take $l=0$ directly, $l=1$ by Cauchy-Schwarz on singular values, and $l=2,3$ using the cited finite-copy results. The filter theorem itself is independent of those results.

Consequently, for $k>3$ a negative rank-two witness would have to exhibit a failing triple in Bob's coordinate support on **every** choice of $k-3$ sites, and likewise for Alice. This holds in any sitewise local basis, since $U\otimes\overline U$ preserves $\Omega$ and the opposite side is unrestricted.

## Size and examples

For $d=3,4$ the matrix $2I_d-J_d$ with $J_d$ all ones has operator norm 2. The sign matrix on $S$ is a principal compression of its $m$th tensor power. Under (4) it has norm $|S|$, proving $|S|\le2^m$. The binary cube meets the bound. For general $d$, duplicating each free symbol in pairs gives a valid set of size $d^{\lfloor m/2\rfloor}2^{m\bmod 2}$ with a final binary symbol if needed. Already the pair $\{jj:0\le j<d\}$ uses every symbol in both positions, outside independent binary restrictions.

For $m=2$ the sharp size in every dimension is $\max(d,4)$. If two words agree in one position and differ in the other, that other position can use only their two symbols by (3). Then the first position also admits at most two symbols, by testing any three words. Otherwise the first position is injective. The binary and duplicated constructions attain the alternatives.

These results do not treat unrestricted rank-two vectors with failing triples.

## Sources

- [PC-90484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484)
- [Proposal #3614](https://github.com/OpenRSI-Foundation/physics-commons/issues/3614)
- [Tomar, Undistillability of Werner states from three, four and five copies](https://www.mefyi.com/papers/werner-states-copies/)
- [Song and Chen, two-copy inequality](https://arxiv.org/abs/2607.23416)
- [Related restricted witness results](https://github.com/anshM123/werner-npt-research)
