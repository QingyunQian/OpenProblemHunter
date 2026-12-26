# Sampling by resolving local axes without resolving joint degeneracies

Consider bounded-arity concordant circuits as in the question, with efficiently approximable gates and input basis, and independent classical samples of the input labels. I give a polynomial sampler under an **axis visibility** promise. No pointwise probability queries, sector oracle or fresh samples of intermediate quantum states are needed. The promise can hold when identifying the exact local degeneracy partition takes exponentially many samples.

## The promise

At each gate with support $K$, $D=2^{|K|}=O(1)$, use the still-valid outside basis labels $y$. Let $P(x,y)$ be the current distribution with $x$ on $K$, $B$ its current product frame on $K$, and $G$ the gate. For each of a polynomial list of efficiently computable real features $|f(y)|\le1$ including the constant, set
\[
 d_x(f)=\sum_y f(y)P(x,y),\qquad R_f=GB\,\mathrm{diag}(d(f)) B^\dagger G^\dagger.
\]
The list may depend on the step. Expand at output site $i\in K$ as $R_f=I\otimes A_0+\sum_{u=1}^3\sigma_u\otimes A_u$ and define $m_i(R_f)=(\sum_{u=1}^3\|A_u\|_F^2)^{1/2}$. Call a site active when the **whole** state after the gate is not $I_i/2$ tensored with a rest state.

Assume a known inverse-polynomial $\gamma\le1$ such that for each active site some listed feature has $m_i(R_f)\ge\gamma$. Use lists invariant up to signs under outside bit relabelings, for instance specified parity masks including the empty mask. There is no bound on the weight of a mask. An inactive outside site contributes independent uniform labels in any frame.

All $R_f$ are diagonal in the same output product frame. Indeed the outside-conditioned slices are diagonal there by taking matrix elements of the promised concordant state. Retaining old outside frames is legal: a changed axis on an outside site can be necessary in neither description, since simultaneous diagonality along distinct axes forces the site to be decoupled and maximally mixed. More directly, the unchanged outside projectors still commute with the output and can be used together with the new inside projectors.

## Two discrete decisions remove the error feedback

Maintain current labels by a reversible local permutation history. Suppose for the moment that the current frame is known. From fresh input samples propagated through that history, estimate all the $d_x(f)$ simultaneously to error
$\eta=\gamma/(1000 D^2)$
by bounded averages and a union bound. For each $f$ sort these $D$ estimates and cut wherever the adjacent gap exceeds $4\eta$. Each cluster $S$ is a union of **true** equal-value classes. Therefore
\[
 Q_S=GB\,\mathrm{diag}(1_S) B^\dagger G^\dagger
\]
is a spectral sum of $R_f$ and diagonal in the true output frame. Within a cluster the true values differ by at most $(4D+2)\eta$. Replacing each by a representative changes $R_f$ in Frobenius norm by at most $\sqrt D(4D+2)\eta<\gamma/2$. Since $m_i$ is a seminorm bounded by Frobenius norm, for every active site some cluster projector has a nonzero Pauli part there.

This last test is well conditioned independently of $\gamma$. For a diagonal product-frame projection the three coefficient matrices are all multiples of the same matrix, with multipliers a unit Bloch axis. In its diagonal frame that matrix is half the difference between two zero-one slices, hence has Frobenius norm at least $1/2$ when nonzero. The Gram matrix $\mathrm{Tr}(A_u A_v)$ then has rank one and nonzero eigenvalue at least $1/4$. For an inactive site every $R_f$ is identity on the site up to a rest operator, and the same is true of its spectral sums. The gap test at $1/8$ therefore identifies all active axes. Choose an arbitrary frame on the others. Statistical estimates have served only to choose subsets. **The axis is computed from the gate and the old frame using a zero-one projector**, never from noisy real eigenvalues.

Next take the squared-modulus matrix of $B_{\rm out}^\dagger GB$. It is doubly stochastic. There is a perfect matching on entries at least $1/(2D^2)$: otherwise a set of rows has too few neighboring columns, so at least one unit of mass goes through fewer than or equal to $D^2$ small entries, impossible. Choose a robust matching, for example by maximizing the smallest estimated entry to precision $1/(10D^2)$. All selected true entries are positive. For every outside label, the diagonal input and output slice intertwine through this unitary, hence every positive entry equates the corresponding two probabilities. The matching is thus a **single exact label permutation** for every slice, including those invisible to the feature list. This establishes the inductive hypothesis on the sampler for the next step.

## Precision and output

At each step condition on all previous successful decisions and draw new samples. For $T$ gates and at most $F$ features per gate, $O(\eta^{-2}\log(2TDF/\delta))$ samples per step suffice with total failure probability at most $\delta$, adjusting the absolute constant. Truncate any failed matching or malformed numerical step to a fixed fallback output.

For a concrete error propagation justification use projector distance, with the bit labels aligned. Output phase choices have no effect on the projectors or matching weights. For fixed subsets, product projectors change by at most the sum of local errors, and each cluster projector sums at most $D$ terms. Conjugation by a gate of error $u$ adds $O(u)$, the Gram construction is Lipschitz on this bounded set, and rank-one spectral projection across the constant gap is Lipschitz with an arity-dependent constant. Hence the maximum new error is at most $C_K$ times the old maximum plus $O_K(u)$, even when the valid subset or matching chosen is not unique. One may choose the exact orientation closest to the computed orientation. Using $O_K(T+\log(n/\delta))$ bits with guard constants keeps every matching and Gram test inside its slack and final projector error below $\delta/n$. No separation at a cluster cutoff is needed, since every partition obtained within the estimation tolerance works.

Finally propagate a fresh independent sample and draw the specified product measurement using the final local overlaps. A product coupling bounds the distance by the sum of local errors, plus the earlier failure probability and rounding of final sampling. Taking $\delta$ a sufficiently small constant multiple of the requested total variation tolerance proves the claim.

## Visibility versus degeneracy

Even a one-site example distinguishes the two information tasks for a sampler. Let $y$ be a uniform $m$-bit outside register, and let the bit on the gate have conditional probability $3/4$ of one except at the all-zero string, where it is either $1/2$ or $3/4$. The **conditional** degeneracy at that exceptional label takes exponentially many draws to decide. For the **joint** local equivalence relation (equality for every outside string), take two gate bits instead. Use probabilities $(1,1,2,4)/8$ at every label, optionally transferring $1/32$ from the first entry to the second at the exceptional label. The joint equivalence of the first two labels changes, yet both sites have constant visibility for the identity gate with the constant feature. The two input laws differ in total variation by $2^{-m}/32$. The lower bound here concerns sample access, not analysis of arbitrary sampler source code.

The unresolved case is when a necessary local axis is encoded only in correlations missed by all supplied efficient features or below the visibility scale. The promise does not follow from concordance alone.
