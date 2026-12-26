# Hamming readout detects the whole energy function

Let $B,C$ and $\xi=|+\rangle^{\otimes n}$ be the two generators and initial state of [PC-4247](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4247). We compare connected graphs of the same order. Functions below range over **all common words** of the two pulses, since idle angles, inverses and concatenations are allowed. No relation between depths in the two directions of the first theorem is required.

**Theorem.** Equality of just the probability of Hamming weight zero at all depths is equivalent to equality of the full QAOA energy function at all depths. Furthermore the full Hamming distributions agree exactly when the pointed cyclic intertwiner for the energy exists and identifies the compressions of all weight projectors.

This gives a finite operator test and a reduction from the general energy separation problem. We also give a direct logarithmic-depth result for almost all graphs. We do not prove the worst-case isomorphism implication.

## 1. From a single Hamming bin to mixer return probabilities

All evolutions stay in the plus eigenspace of global bit flip. There $c=(|0^n\rangle+|1^n\rangle)/\sqrt2$ is the unique top vector of $C$ by connectivity. The observed bin is
\[
 P(0;U)=\tfrac12|\langle c,U\xi\rangle|^2 .
\]
There are common words $V_j$ such that $V_j\xi$ approaches the ray of $c$ on **both** graphs. Indeed follow the top eigenline of $(1-s)B+sC$ for $0\le s\le1$. For $s<1$ the nonnegative irreducible matrix on all strings has simple top eigenvalue with positive vector, invariant under bit flip. At the endpoint work only in the plus sector. The gap there has a positive minimum by compactness (the one-dimensional case is trivial). Apply the [finite-dimensional adiabatic theorem](https://arxiv.org/abs/quant-ph/0603175) in this sector, approximating each fixed-duration evolution by a common fine time mesh and first-order product splitting. Bounded finite matrices give convergence for both graphs. No uniform gap as $n$ varies is needed.

Apply the assumed equality to $V_j U$ for each word $U$ and take the limit. It follows that
\[
 |\langle \xi,U\xi\rangle|^2
\]
agrees for all $U$. The limiting argument only transfers an identity. If the identity fails, some finite word already distinguishes the graphs.

## 2. From return probabilities to phases of commutator expectations

For each graph simultaneously consider Hermitian Lie polynomials $D$ generated from $B,C$ by real linear combinations and $i[D,E]$. Their exponentials can be approximated by the same words on both graphs, by product formulas and the group commutator expansion to second order (equivalently apply these formulas on the direct sum). Expanding the return probability at time zero gives equality of $\mathrm{Var}_\xi D$. Polarization gives the real part of each centered covariance. This step alone need not recover its imaginary part.

For $D(s)=e^{isB}D e^{-isB}$ the corresponding real covariance with any $E$ is also known, by conjugating pulses. Write $D^\circ=D-\langle D\rangle I$ and similarly for $E$. The complex function
\[
 \langle\xi,D^\circ(s)E^\circ\xi\rangle
 =\sum_{\lambda<n} e^{is(n-\lambda)}
  \langle\xi,D\,\Pi_\lambda(B) E\xi\rangle
\]
has only strictly positive frequencies since $\xi$ spans the top eigenspace. Its real part determines every coefficient by doubling the positive Fourier coefficients. This recovers in particular the expectation of $i[D,E]$. The initial expectation of $C$ is $m/2$, where $m$ is the edge count, already determined by $\mathrm{Var}_\xi C=m/4$ by orthogonality of distinct edge monomials. All derivatives of $\langle\xi,U^*CU\xi\rangle$ in the pulse angles at zero now agree by nested commutators. These functions are real analytic, giving equality of the energy at every depth.

Conversely, by Section 4 of [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md), energy equality induces a unitary $T$ between the cyclic spaces carrying $\xi$ to $\xi$ and intertwining $C,B$. Briefly, expectation values of nested commutators are known by differentiation. Decompose into mixer frequencies and commute positive frequencies to the right and negative to the left, using the simple largest mixer eigenvalue. This gives all word moments and hence all word-vector Gram matrices. The cyclic space contains $c$ by projecting $\xi$ onto the largest $C$ eigenspace there. Thus $T$ preserves its ray and the zero bin agrees.

## 3. An exact criterion for all bins

Under this identification let $D$ be the difference between the two compressed projectors for one Hamming weight. We claim $\langle\xi,U^*DU\xi\rangle=0$ for all words implies $D=0$ on the cyclic space. Indeed all iterated commutators $D'$ of $D$ with generator Lie elements have zero expectation by differentiation and Jacobi, including $D$ itself.

More generally $\langle\xi,L_1\cdots L_r D' R_1\cdots R_s\xi\rangle=0$ for Lie elements of definite mixer frequencies. Induct on $r+s$. For a leftmost factor, a negative frequency kills the bra, zero acts there by a scalar, and a positive one can be commuted all the way to the right where it kills the ket. Every commutator term shortens the product outside $D'$ and is covered by induction. If $r=0$ start at the right end with the signs reversed. Frequency decomposition is by polynomial interpolation in $\mathrm{ad}_B$, so the conclusion holds on arbitrary word vectors and proves the claim. Sufficiency follows directly.

To implement this finite criterion one can grow a basis from word vectors by left multiplication by $B,C$, requiring the matching Gram matrices and the same linear action on closure, and compare the weight-restricted Gram matrices on that basis. These tests use integer entries after scaling $\xi$ by $2^{n/2}$.

## 4. Short generic separation directly from Hamming weights

The following avoids any adiabatic depth cost. Use the shared pulse words and $t$-bit binary labels $l_i$ of Sections 1–3 of [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md). In brief the mod-two Laplacian $L$ and parity vector $d$ give columns $d,P_j(L)d$ with $P_1(z)=z$, $P_0=0$ and $P_{j+1}=zP_j+P_{j-1}$. The columns are implemented by conjugating a cost pulse at $\pi$ by positive and negative powers of the global Clifford layer. For masks $u,v$ let $\chi_u(i)=(-1)^{u\cdot l_i}$. The word implements cost at variable $\theta$ signed on each edge by $\chi_u(i)\chi_u(j)$ followed by mixer angles $\beta_i=\pi\chi_v(i)/8$, using at most $60t+8$ layers.

From the allowed histogram form $H(\theta)=\sum_k (n-2k)^2P(k)$. This equals $n+2\sum_{i<j}\langle Z_iZ_j\rangle$. At zero only edges contribute to the first derivative, with value $\chi_u(i)\chi_u(j)\sin(2\beta_i+2\beta_j)$ per edge correlation. Consequently
\[
 H'(0)=\sum_{i,j} A_{ij}\chi_{u+v}(i)\chi_u(j).
\]
This is the full Walsh transform of the ordered edge counts between labels. No knowledge of which physical pairs are edges is needed for this readout. It reconstructs the graph up to relabeling if the labels are distinct and there are no isolated vertices. This happens with probability $1-O(n^{-2})$ for a uniform random connected graph at $t=\lceil4\log_2 n\rceil$, by the binary exposure argument in the cited Section 3. Any nonisomorphic competitor then gives a derivative difference at least one for some masks.

For $M=\binom n2>0$ the function $H$ has frequencies bounded by $M$. At $2M+1$ equally spaced samples Fourier inversion therefore forces a difference of at least $1/(M(M+1))$ at some sample, and an individual bin difference of at least $1/((n+1)n^2M(M+1))$. This is a uniform finite probe family, not a claim about finding a worst-case separating graph invariant.
