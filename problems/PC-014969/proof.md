# Degree one in the auxiliary letters suffices

Qingyun Qian · [PC-14969](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14969)

**Theorem.** For the commuting model, the block moment matrices and the objective in the question, the answer is yes. More strongly, $\gamma_{m,\ell}$ converges to the commuting conditional-entropy infimum along **every** sequence on which both indices go to infinity. At fixed $m$ the limit as $\ell\to\infty$ is exactly the commuting quadrature infimum with bounded auxiliary operators. No bound on the norms of a minimizing sequence of these operators is needed.

This treats the extra degree restriction conjectured after Proposition 1 of [arXiv:2601.14373, Appendix B](https://arxiv.org/pdf/2601.14373#page=17). Use the full word identities specified in the question, including shared Alice–Bob moments across blocks. Truncating the Alice–Bob words permanently or dropping their consistency is outside the theorem.

## 1. A single node

Inner products are linear in their second argument. Fix a commuting realization of Alice and Bob with unit vector $v$ and let $M$ be their generated von Neumann algebra. We may take Eve's algebra to be $M'$. Enlarging her algebra decreases the variational infimum at each node and can only decrease the conditional entropy. The latter also follows by taking the quadrature limit for a fixed representation. We may work on $\overline{Mv}$, where $v$ is cyclic for $M$. Indeed the projection onto this space commutes with $M$. Compressing Eve's operators to it preserves the linear terms and can only reduce the two positive squared norms below. Conversely, compressed commutant operators extend by zero. This explains why the cyclic restriction preserves the optimum even if the starting representation has multiplicity.

For a key projector $P$, put $u=Pv$, $p=\|u\|^2$, and for $0<t<1$ set
\[
 h_t=p+\inf_{Z\in M'}\{2\operatorname{Re}\langle v,Zu\rangle
             +(1-t)\|Zu\|^2+t\|Z^*v\|^2\}.
\]
The contribution per unit quadrature weight is $h_t/(t\ln 2)$, including the share $p$ of the constant. We prove the exact dual identity
\[
 h_t=\sup_{A\in\mathcal A}\left\{p-
    \frac{\|u-A^*v\|^2}{1-t}-\frac{\|Au\|^2}{t}\right\},                \tag{1}
\]
where $\mathcal A$ is the unital complex polynomial algebra of Alice and Bob. Coefficients in $\mathbb Q+i\mathbb Q$ already suffice by continuity.

### Two-vector lemma

In the real Hilbert space underlying $\mathcal H\oplus\mathcal H$ introduce the closed real subspace
\[
 D=\{(\xi,\eta):\langle v,A\xi\rangle=\langle\eta,Au\rangle
                               \text{ for every }A\in\mathcal A\}.
\]
The equalities extend to $M$ by weak operator density. Every pair $(Zu,Z^*v)$ belongs to $D$. Conversely, let $(\xi,\eta)\in D$, and let $e$ project onto $\overline{Mu}$. Then $(\xi,e\eta)$ is a norm limit of such pairs.

To prove this, start the operator $T$ on $Mu+(1-e)\mathcal H$ by $T(Au+w)=A\xi$ for $w\perp Mu$. If $Au=0$, then $\langle B^*v,A\xi\rangle=\langle\eta,BAu\rangle=0$ for every $B\in M$, so $A\xi=0$ by cyclicity of $v$. Also $T^*B^*v=eB^*\eta$ by the same calculation and $e\in M'$. Thus $T$ is densely defined and closable. Its domain is invariant under every unitary of $M$ and it intertwines each of them. Its closure $S$ therefore commutes with these unitaries on the invariant domain. The bounded operators $Z_n=S\mathbf1_{[0,n]}(|S|)$ belong to $M'$ by the polar decomposition and spectral calculus. Now $Z_n u\to Su=\xi$ and $Z_n^*v=\mathbf1_{[0,n]}(|S|)S^*v\to e\eta$. This proves the lemma. It also handles $u=0$.

On $D$, $\langle v,\xi\rangle=\langle\eta,u\rangle$ need not equal $\langle u,\xi\rangle$ for arbitrary pairs until the $P$ relation is used. Taking $A=I-P$ gives $\langle v-u,\xi\rangle=0$. Thus the linear term can be written using $u$. Replacing $\eta$ by $e\eta$ cannot increase the objective, so the lemma proves that minimizing over $D$ gives exactly $h_t$.

### Orthogonal projection

Add the real constraint multiplier
$-2\operatorname{Re}(\langle v,A\xi\rangle-\langle\eta,Au\rangle)$
to $p+2\operatorname{Re}\langle u,\xi\rangle+(1-t)\|\xi\|^2+t\|\eta\|^2$.
Unconstrained minimization by two squares gives the right side of (1) for that $A$. For equality, the real orthogonal complement of $D$ is the closed real span of $(A^*v,-Au)$. Indeed the real relations also give the imaginary ones by replacing $A$ with $iA$. These pairs already form a real linear space. In the weighted norm with weights $(1-t,t)$ the gradient at the constrained minimizer, written in the original inner product and divided by two, is
$(u+(1-t)\xi,t\eta)\in D^\perp$. Approximating it by the displayed pairs brings the two square errors to zero. This proves (1) without an infinite-dimensional SDP duality assumption.

The test $A=tP$ gives zero. The primal trial $Z=-I$ gives $h_t\le t(1-p)$. Hence $0\le h_t/t\le1-p$. In particular both ends of the quadrature interval are harmless.

## 2. Why the finite block already bounds each test

Realize a finite positive moment block as Gram vectors and denote a word's vector by brackets. Write $v=[1],\ u=[P],\ \xi=[PZ],\ \eta=[Z^*]$. These symbols refer only to vectors at this stage. The node objective including $p$ is exactly the quadratic expression in the preceding paragraph, since $P^2=P$ and $P$ commutes with $Z$. For any Alice–Bob polynomial of degree at most $\ell-1$, word consistency gives
\[
 \langle [A^*],\xi\rangle=\langle\eta,[AP]\rangle .
\]
Both represent the moment of $APZ$. The multiplier argument therefore works **at finite level**, giving the lower bound
\[
 d_t(A)=p-\frac{\|[P]-[A^*]\|^2}{1-t}-\frac{\|[AP]\|^2}{t}.
\]
Only the common Alice–Bob submatrix occurs on the right. For $\ell\ge2$ the zero lower bound also holds by $A=tP$. Each outcome and node may choose its own test. In particular no compactness of the moments containing $Z$ or $Z^*$ is being asserted.

## 3. Taking the limits

For any sequence of near-optimal feasible points with $\ell\to\infty$, extract a subsequence of the common Alice–Bob submatrices converging entrywise on every finite set of words. Their entries have modulus at most one since prefixing a word by a projector cannot increase its Gram norm, by the orthogonal resolution of the identity. In the limiting Gram space, prefixing defines bounded projections by this contraction estimate. The word identities give Alice–Bob commutation, completeness and the prescribed correlation $P(a,b|x,y)$, and the empty word is cyclic. The construction still works if the prescribed probabilities have zeros.

At fixed $m$, use this extraction along a liminf sequence. For each retained node and outcome, take any fixed polynomial test and pass the lower bound to the limit. Taking suprema separately and using (1) bounds the liminf below by the quadrature value of this limiting realization. In the other direction any commuting realization with its bounded auxiliaries gives feasible blocks by restriction. This proves the fixed-$m$ assertion, even when the auxiliary infimum is approached only in a limit.

For clarity about the entropy convention, for one realization let $\rho_a(Z)=\langle P_a v,ZP_a v\rangle$ and $\sigma(Z)=\langle v,Zv\rangle$ on $M'$. Then $\rho_a\le\sigma$, and the classical-quantum conditional entropy in bits is $-\sum_a D(\rho_a\Vert\sigma)$. The variational integral of [Brown, Fawzi and Fawzi, Proposition 3.5 and Eq. (39)](https://arxiv.org/pdf/2106.13692#page=15) gives
\[
 H(A_1|E)=\int_0^1\sum_a \frac{h_{t,a}}{t\ln 2}\,dt.                  \tag{2}
\]
In this formula each outcome uses its own $P_a$. The integral identity also follows by their homogeneous functional calculus integrating $y(x-y)/(y+t(x-y))$ from zero to one to obtain $y\log(x/y)$. Domination removes the singular support case, and the scalar integrand has constant sign in $t$ for a given pair $(x,y)$, with positive part bounded after integration by $x$. Zero functionals contribute zero.

The positive Gauss–Radau measures with the endpoint term omitted converge weakly to Lebesgue measure. This follows from increasing polynomial exactness, uniform approximation on $[0,1]$ and the omitted mass $1/m^2$ [Brown et al., Theorem 3.8](https://arxiv.org/pdf/2106.13692). For any fixed realization $h_t$ is concave as an infimum of affine functions, hence continuous in the interior. Its quotient by $t$ is bounded as above. The quadratures thus converge to (2) for that realization, by cutting off small endpoint neighborhoods. Restricting the realization to each SDP and then taking the infimum over realizations proves the joint limsup bound.

For the reverse bound, extract Alice–Bob moments along a joint liminf sequence as before. On a compact interior interval choose finitely many rational-coefficient polynomial tests per outcome. The maximum of zero and their $d_t(A)/(t\ln2)$ converges uniformly there as the common moments converge. Multiply by a continuous cutoff between zero and one supported on that interval. Section 2 makes this a lower bound on the corresponding integrand at **all** retained nodes, including those outside the interval where the test is set to zero. Weak convergence now gives the integral of this finite maximum with the cutoff as a lower bound on the liminf. Increase the test sets to exhaust the countable family and the cutoffs to one in the interior. Monotone convergence and (1) give (2) for the extracted realization, at least the true infimum. This proves joint convergence, as well as the requested iterated limit by choosing arbitrarily accurate inner levels for each $m$.

Only degree one in each auxiliary letter on the Gram-vector side was used. The proof does not imply a finite stopping level or a dimension bound for a realizing strategy.
