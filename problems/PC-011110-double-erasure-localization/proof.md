# A double erasure test on refinements of a bipartite POVM

Let the input dimensions be $a,b$, write $d=ab$, and let there be $k$ outcomes. This **partial result** gives three new contributions toward finite-entanglement localization of bipartite POVMs: (1) an exact double-erasure matrix reformulation of pure-resource localization with rank-one local measurements, showing the least passing rank equals the minimum pure-resource Schmidt rank without free shared randomness; (2) explicit finite local-record upper bounds $u=(ar)^2+(k-1)d^2$ and $v=(br)^2+(k-1)d^2$ at each fixed Schmidt rank $r$ (including stochastic joint decoding); and (3) a finite passing bound $r \le b d^N$ for full-rank effects via deterministic port teleportation and inverse depolarization. Scope limitation: the double-erasure condition is an equivalent restatement of the existence of a pure-resource protocol with rank-one local measurements, quantifies over an unbounded Schmidt rank $r \in \mathbb{N}$, leaves the real quantifier-elimination (QE) tests in the entries of $M_c$ uncomputed for all $r$, and cannot certify that a given measurement is not localizable (for instance, it does not decide which rank-one PVMs are localizable). Thus it is not an explicit necessary-and-sufficient condition directly on the operators $M_c$.

## The criterion

For $r=1,2,\ldots$ set
$$
u=(ar)^2+(k-1)d^2,\qquad v=(br)^2+(k-1)d^2.
$$
Use a rectangle of vectors $w_{xy}\in\mathbb C^{ab}$, $1\le x\le u$, $1\le y\le v$, allowing zero entries. Require each effect to be a nonnegative splitting of this same refinement:
$$
M_c=\sum_{xy}p_{cxy}w_{xy}w_{xy}^*,\qquad
p_{cxy}\ge0,\quad\sum_c p_{cxy}=1.
$$
Reshape the vector array into the **single** matrix $W_{xi,yj}=(w_{xy})_{ij}$. Check $\operatorname{rank}W\le r$ and the two equations
$$
W^*(I_u\otimes E)W=(\operatorname{tr}E/a)W^*W,\qquad
W(I_v\otimes F)W^*=(\operatorname{tr}F/b)WW^*
$$
on the respective matrix units $E,F$. In other words both singular spaces must correct erasure of their input index, with maximally mixed erased marginal.

**Theorem (Double-erasure reformulation and scope).** Some test passes at a finite rank $r \in \mathbb{N}$ if and only if the measurement is exactly localizable with a pure resource and rank-one local measurements, and the first passing rank is the minimum pure-state Schmidt rank without free shared randomness. Equivalently, at each fixed $r$, eliminating the real and imaginary coordinates of $W$ and the real splitting variables by real quantifier elimination (using minors for the rank) produces a polynomial semi-algebraic condition in the entries of $M_c$; taking the countable union over $r \ge 1$ includes boundary points without taking a closure. However, because $r$ is unbounded, the QE projections are not evaluated here for any $r$, and no halting rejection procedure is provided, this reformulation does not yield a directly checkable necessary-and-sufficient criterion on $M_c$ and cannot certify non-localizability (in particular, it does not decide which rank-one PVMs are localizable).

## Proof and finite record bound

A mixed resource can be purified at one lab. Compress the pure state to its Schmidt support with coefficients $s_\alpha>0$. Refine the finite local POVMs to vectors $l_x(i,\alpha)$ and $h_y(j,\alpha)$ whose outer products sum to the respective identities. The local outcomes now give
$$
(w_{xy})_{ij}=\sum_\alpha s_\alpha l_x(i,\alpha) h_y(j,\alpha).
$$
This follows by taking the amplitude against the two local vectors with real positive resource coefficients. In matrix form $W=L\,\mathrm{diag}(s)\,H^T$. Completeness gives $L^*(I\otimes E_{ij})L=\delta_{ij}I$ and similarly for $H$, so both erasure tests hold. The classical rule gives the splitting.

To bound the number of rows, temporarily fix the second analyzer and all splitting probabilities. Attach to each row its local outer product together with its contributions to the first $k-1$ effects. These are vectors in real dimension at most $u$. Their sum has a conic decomposition using at most $u$ of the same vectors, by removing linear dependencies with nonnegative reweighting. Multiply the retained local kets by the square roots of those weights. Completeness and all effects are preserved, the last by subtraction. Repeat for the columns with rows fixed. This proves the bound even for stochastic splitting. Pad with zeros. The same reasoning works below any given rank cap.

Conversely let $W=U\Sigma V^*$ be a thin singular decomposition. Cancel the nonzero singular values in both identities. The columns of $L=\sqrt a\,U$ and $H=\sqrt b\,\bar V$ then satisfy exactly the local completeness equations just used, including off-diagonal matrix units. Reading their entries as local kets gives actual POVMs. Since $\operatorname{Tr}(W^*W)=\sum_c\operatorname{Tr}M_c=d$, the diagonal of $\Sigma/\sqrt d$ gives normalized Schmidt coefficients. The resulting protocol realizes the entire requested array. This also proves the minimum-rank assertion. Because the construction and converse work at arbitrary finite rank $r$, the criterion is an exact reformulation of pure-resource localization with rank-one local measurements (though not a rank-free condition on $M_c$).

## A finite passing bound in the interior

For nonzero effects define $\eta=\min_c d\lambda_{\min}(M_c)/\operatorname{Tr}M_c$. When $\eta>0$ and $d>1$, choose any integer $N\ge2$ with $d^2/(N+d^2-1)\le\eta$. The test passes by rank $b d^N$.

Here are details of the noise removal. Use standard deterministic port teleportation with $N$ maximally entangled $d$-pairs. On sender input and sender halves write $P_i$ for a normalized Bell projector on the input and half $i$, tensored with identity elsewhere, $D=d^{N-1}$, $S=\sum_iP_i$. Use $E_i=S^{-1/2}P_i S^{-1/2}$ on the support, sharing the kernel equally. Testing with a maximally entangled input gives entanglement fidelity
$$
f=\frac{1}{d^2D}\sum_i\operatorname{Tr}(E_iP_i).
$$
Indeed contraction with the Bell projector on reference and receiver half $i$ gives $P_i/d^2$ on the sender pair and the spectator halves are maximally mixed. In an orthonormal basis of the range of $P_i$ the squared Hilbert-Schmidt norm of $P_i S^{-1/2}P_i$ is at least the sum of squared diagonal entries. Scalar Jensen in the spectral measure followed by averaging gives a lower bound $D/(\operatorname{Tr}P_i S/D)$ for that sum. Since $\operatorname{Tr}P_iP_j=D/d^2$ for distinct ports by partial trace, $f\ge N/(N+d^2-1)$.

The channel to the selected port is covariant under all unitaries by simultaneous transformations $U,\bar U,U$ on input, sender halves and receiver halves, respectively. It is therefore depolarizing with visibility $q=(d^2f-1)/(d^2-1)\ge(N-1)/(N+d^2-1)$. Bob first ordinarily teleports his $b$-input to Alice, retaining the correction locally. Alice port-teleports the combined input back. Bob can undo his known correction on **every** port and measure each with
$$
M'_c=(M_c-(1-q)(\operatorname{Tr}M_c)I/d)/q .
$$
These form a POVM by the choice of $N$. Comparing records selects the indicated port, yielding exactly $M_c$ by covariance and the adjoint depolarizing map. The two labs exchange no messages during the measurements. The ordering is just for analysis as the local procedures commute. All resources and records are finite. Zero effects are freely restored. If $d=1$ shared sampling in the common future suffices.

## Scope and limitations

As a **partial result**, the new contributions established here are:
1. the double-erasure matrix reformulation of exact finite-entanglement localization (showing the minimal passing rank matches the minimum pure-resource Schmidt rank without free shared randomness),
2. the explicit local-record bounds $u=(ar)^2+(k-1)d^2$ and $v=(br)^2+(k-1)d^2$ at fixed rank $r$ including stochastic joint decoding, and
3. the explicit finite passing bound $r \le b d^N$ for full-rank effects via deterministic port teleportation and inverse depolarization.

Important limitations apply: the double-erasure test is an equivalent restatement of the existence of a pure-resource protocol with rank-one local measurements; it quantifies over an unbounded Schmidt rank $r \in \mathbb{N}$; the real quantifier-elimination tests in the entries of $M_c$ are not computed for any $r$; and it cannot certify that a given POVM is non-localizable (e.g., it does not decide which rank-one PVMs are localizable), so it does not provide an explicit necessary-and-sufficient criterion directly in terms of $M_c$.

The port argument uses the established instantaneous-measurement protocol and its deterministic teleportation primitive. The numerical checks verify the erasure identities and exact decoding for the Bell basis and the fidelity-to-visibility algebra. They do not approximate a boundary measurement by an interior one.
