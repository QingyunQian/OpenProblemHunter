# A product vector in either local plane excludes an endpoint Werner witness at every copy number

[PC-90484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484) · [Prior result #4327](https://github.com/OpenRSI-Foundation/physics-commons/issues/4327) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/235d0f6d6bf152550e006bb047982f0fcce772cb/problems/PC-090484-werner-separable-filters)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

A negative rank-two test requires both local Schmidt planes to be completely entangled across the individual copies in the sense of containing no fully factored vector. We prove a quantitative Schur complement bound and characterize exactly when a plane containing a product vector gives a singular compression. This leaves unrestricted planes open.

## Argument

Use the unnormalized endpoint operator $W=I-|\Omega\rangle\langle\Omega|/2$, $\Omega=\sum_i|ii\rangle$. The partially transposed operator is $M=W^\Gamma=I-F/2$ with swap F. We compress Bob of $W^{\otimes k}$ to a two-plane containing a product vector. The other vector can be arbitrarily entangled across the k copies. The test concerns positivity only, whereas [#4327](https://github.com/OpenRSI-Foundation/physics-commons/issues/4327) obtained separability on admissible coordinate supports building on earlier work of Singh. Here there is no requirement of a common pair of coordinate words.

### Eliminate the product direction

Use independent local $U\otimes\bar U$ symmetries to write the product direction as $o=|0\rangle^{\otimes k}$. Choose any unit vector b orthogonal to it in the plane. Define the one-copy Bob blocks on Alice,
$$
 K_{ij}=\delta_{ij}I-|i\rangle\langle j|/2,\qquad A=K_{00},\qquad G_{ij}=K_{i0}A^{-1}K_{0j}.
$$
Assemble G from its Bob blocks. On the orthonormal pair o,b the leading block of the k-copy compression is $A^{\otimes k}\succ0$. Its Schur complement is exactly
$$
 S_b=(I\otimes\langle b|)(W^{\otimes k}-G^{\otimes k})(I\otimes|b\rangle).
$$
This follows by multiplying the two off-diagonal blocks through $(A^{-1})^{\otimes k}$. Tensor factors here and below are regrouped by party.

### A signed contraction

Write $P=I-|0\rangle\langle0|$. The blocks of $W-G$ vanish if either label is zero and otherwise equal $\delta_{ij}I-|i\rangle\langle j|$. Hence
$$
 L=(W-G)^\Gamma= I\otimes P-(P\otimes P)F,\qquad G^\Gamma=M-L.
$$
The spectrum of $M^{-1/2}L M^{-1/2}$ is contained in $\{0,4/3\}$. On two nonzero letters use the symmetric and antisymmetric subspaces. On $00$ it is zero. In each mixed pair $0j,j0$ the matrices M,L are respectively
$$
 \begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix},\qquad
 \begin{pmatrix}1&0\\0&0\end{pmatrix},
$$
so the only nonzero eigenvalue is $(M^{-1})_{11}=4/3$ in this two-entry notation.

The normalized $G^\Gamma$ therefore has eigenvalues one and $-1/3$. In a tensor eigenbasis with h negative factors, $1-(-1/3)^h$ vanishes for h zero and is at least $8/9$ otherwise. Undoing the normalization gives
$$
 M^{\otimes k}-(G^\Gamma)^{\otimes k}
 \succeq \frac{2}{3k}\sum_i M^{\otimes(i-1)}\otimes L\otimes M^{\otimes(k-i)}
 \succeq \frac{2^{2-k}}{3k}\sum_i L_i ,
$$
where $L_i$ has identities elsewhere. Taking a product expectation on $c\otimes\bar b$ turns the left side into $\langle c,S_b c\rangle$ by partial transposition. This proves positivity for **every** such plane, on either party by swap symmetry. Positivity of a partial transpose is used here only on products across Alice and Bob.

### Exact singular locus

Let $\rho_i$ be the i-th one-site reduction of $\bar b$, and $R_i=P\rho_iP$. For unit c with reductions $\tau_i$ the expectation of $L_i$ is
$$
 \operatorname{Tr}R_i-\operatorname{Tr}(\tau_i R_i)
 \ge \operatorname{Tr}R_i-\|R_i\|_{\rm op}.
$$
Thus the Schur complement is strictly positive if even one of the $R_i$ has rank at least two, with the sum of these deficits times $2^{2-k}/(3k)$ as a uniform lower bound. Conversely, if every rank is at most one, choose c to be the tensor product of the respective top eigenvectors, arbitrary where $R_i=0$. Each L term then annihilates $c\otimes\bar b$ by positivity. After conjugation by $(M^{1/2})^{\otimes k}$ that vector belongs to the simultaneous zero eigenspaces of all normalized L factors. Consequently the normalized tensor difference has zero expectation and $S_b$ is singular. This is precisely the case where the original plane lies in a tensor product of local spaces of dimension at most two, each containing the corresponding product letter.

For example take k equal to two, d equal to three and $b=(|01\rangle+|12\rangle+|20\rangle)/\sqrt3$. Both deficits are $1/3$. No independent local basis changes put this plane inside an admissible two-site coordinate support of #4327. Indeed the support would need all three letters on each site by the full reductions of b. Any triple with distinct first letters must then have distinct second letters by the parity rule, and conversely. Thus the support is a matching. A product vector therein occupies one edge, and orthogonality to it would leave b without any weight on its local letters, a contradiction. The theorem alone makes no separability claim for general compressions.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
