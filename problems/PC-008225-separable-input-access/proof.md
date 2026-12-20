# Simulation hardness at depth-one entanglement with entrywise explicit, locally mixed inputs

Qingyun Qian and Huai-Ming Yu

## Input model and theorem

PC-8225 allows mixed inputs with a polynomial-size classical description. Use the restrictive entry representation in which a polynomial-size classical Boolean circuit gives the exact binary rational at any pair of basis indices. No oracle is needed. We prove hardness under $\mathrm{NP}\ne\mathrm{RP}$ even with diagonal inputs. This is a separation about the input convention. It does not address the extra requirement of an efficient sampler for the product decomposition. All gates after input delivery will be linear reversible gates.

## A locally hidden bit with a short entry description

Let a Boolean circuit $F$ have a unique satisfying assignment $w$ of $m$ bits. Fix an index $j$. A direct way to hide a global bit in a parity distribution would require computing $w_j$ at entry evaluation. Instead we encode **all** witness bits, using a uniform expansion to hide them locally.

Take a binary linear surjection $H$ onto $m$ bits. For $N$ physical bits $z$ use
$$
 p(z)=2^{-N-1}\big(1+2^m F(Hz)\big).
$$
The dummy $b$ is unnecessary and we drop it. The second component is normalized by uniqueness. The state has full rank and trace distance $(1-2^{-m})/2$ from white noise (half trace norm). Every subset of size less than the minimum weight of a nonzero row combination is exactly uniform by character orthogonality. CNOTs computing just the parity in row $j$ into one of its existing bits yield probability $1/4+w_j/2$. This gives the required promise gap for additive error $1/8$.


## Explicit constant-fraction hiding

Set $s=\lceil\log_2(2m+2)\rceil$, $q=2^s$, $k=\lceil m/s\rceil$. Encode $m$ bits injectively as coefficients of a polynomial of degree $<k$ over $\mathbb F_q$ with zero padding. Evaluate at all $q$ points. For each value write its $s$ binary coordinates and take their dot product with each **nonzero** binary vector of length $s$. Use this encoder as $H^T$. There are $N=q(q-1)$ physical qubits. Each nonzero word has weight at least $(q-k+1)q/2$ since nonzero symbols have exactly half of $q$ inner products equal to one. Thus every marginal on fewer than this many sites is maximally mixed. The hidden fraction tends to $1/2$ from below, as $k/q=O(1/\log m)$. For any fixed $\eta>0$ it exceeds $1/2-\eta$ eventually. This code is uniform since a field polynomial of degree $s=O(\log m)$ can be found by exhaustive trial of monic polynomials and possible factors up to half degree. A requested witness bit can always be permuted to the first position in $F$, so the readout circuit is fixed by $m$ alone. A balanced tree of disjoint CNOTs per layer suffices, of depth $O(\log N)$. Every intermediate state remains diagonal and fully separable, with no auxiliary qubits.

## Isolation and invalid descriptions

For a satisfiable instance with $a$ witnesses choose $h$ uniformly from $1,\ldots,m+1$ and append the condition $Ax+b=0$ with independent uniform binary matrix and offset of output length $h$. Some $h$ gives $2a\le2^h<4a$. Conditional on this choice the expected surviving count $\mu$ lies in $(1/4,1/2]$. Pairwise independence bounds the second factorial moment by $\mu^2$. The probability of precisely one survivor is at least $\mu-\mu^2\ge3/16$. This proves the required isolation bound.

For each trial run the purported simulator for all $m$ bits with median amplification to simultaneous success probability at least $3/4$ on valid instances. Use a polynomial clock for each call and check the reconstructed assignment against the original formula. For zero or multiple survivors the entry description can be invalid, and arbitrary behavior, including reaching the clock bound, is harmless. No unsatisfiable formula is accepted. Independent $O(m)$ trials with a sufficiently large constant give one-sided bounded error. This proves the implication. Conversely, supplied efficient sample access to the initial diagonal distribution would already make this readout easy. The construction specifically isolates the missing input-access hypothesis.

## Sources

- [PC-8225](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8225)
- [Jozsa and Linden, On the role of entanglement in quantum computational speed-up](https://arxiv.org/abs/quant-ph/0201143)
- [Reopening the one clean qubit case of a semi-grand challenge](https://arxiv.org/abs/2611.05046)
- [Trevisan, complexity notes, Section 7.1, Valiant–Vazirani reduction](https://theory.stanford.edu/~trevisan/notes/complexitynotes02.pdf)
