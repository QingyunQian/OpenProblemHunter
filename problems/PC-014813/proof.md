# A stable three-copy margin and an all-copy compression criterion

Let $Z$ have Hilbert–Schmidt norm one and rank at most two, with row-first vectorization $\psi$. Denote the form in PC-14813 by $q_{1/d}$ and its proposed minimum at $n$ copies by $g_n=(1-2/d)(1-1/d)^{n-1}$.

**Results.** At three copies in all $d\ge3$, write $\epsilon=q_{1/d}(Z)-g_3$. Then $\epsilon\ge0$ and, in Hilbert–Schmidt norm,
\[
 \operatorname{dist}(Z,\mathcal M_d)\le 200\sqrt{48d\epsilon/5},
\]
where $\mathcal M_d$ consists of phases and site permutations of
$2^{-1/2}P_2\otimes |v\rangle\langle v|\otimes |w\rangle\langle w|$
with $P_2$ any rank-two orthogonal projector and the vectors unit. The proof of the value for $d\ge5$ uses an analytic remainder from MacCormack and Bao, without a sharp large-dimension endpoint certificate. A separate compression argument gives the exact lower bound at every copy count for a family specified in Section 3.

**Priority.** The value at three copies also follows by combining the continuation identity of MacCormack and Bao with the all-dimension three-copy endpoint reported by Tomar. I use that observation as context. The quantitative distance estimate, direct absorption argument and compression criterion are the results submitted here. I make no priority claim for the three-copy sign or the implication of the existing exact endpoint.

## 1. Absorbing the endpoint remainder

On three sites put $t_j=\sum_{|S|=j}\|\mathrm{Tr}_S Z\|_2^2$, $q_a=\sum(-a)^j t_j$, $R=1-t_3/2$ and
\[
 Q_i=1-\tfrac12(\|\mathrm{Tr}_i Z\|_2^2+
 \|\mathrm{Tr}_{\bar i} Z\|_2^2)+t_3/4.
\]
When applied to an unnormalized matrix all constants 1 in these forms are squared Hilbert–Schmidt norms. $R\ge0$ by rank and $Q_i\ge0$ by the two-copy endpoint theorem on the cut $i|\bar i$ (pad the smaller space by an isometry). We use two precise inputs from [MacCormack and Bao, source](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/oqp02-three-copy-werner/paper/source/main.tex). The continuation identity, labelled `eq:cont` there, is
\[
 q_a-(1-2a)(1-a)^2=
 \tfrac{4a(1+a)}3 q_{1/2}
 +a(1-2a)(2/3-a)R
 +\tfrac{2a(1-2a)}3\sum_iQ_i .
\]
It follows by collecting $t_0,\ldots,t_3$. Their analytic appendix bound labelled `eq:bound` gives $q_{1/2}\ge -R/16+(s_1-s_2)^2/8$, with $s_i$ the singular values of $Z$ including a possible zero. Substitution leaves the coefficient
\[
 a[(1-2a)(2/3-a)-(1+a)/12]=a(1-3a)(7-8a)/12
\]
on $R$. Thus the sharp bound follows through $a=1/3$ in **every** dimension. It is attained by the displayed product family by direct factorization. At $a=1/d\le1/4$ both the trace and individual cut coefficients are at least $5a/48$. At $d=3$ use instead the already established qutrit endpoint $q_{1/2}\ge0$ from the same paper. The trace coefficient divided by $a$ is then $1/9$ and the cut coefficient is $2/9$. In summary,
\[
 s:=R+\sum_i Q_i\le(48/5)d\epsilon .
\]

## 2. Dimension-independent stability in this deficit

Choose a two-plane $E$ containing the range of $Z$, write $P$ for its projector and $Y=P/\sqrt2$. Remove a global phase so that $\mathrm{Tr}Z\ge0$. Then
\[
 \|Z-Y\|_2^2=2-2\sqrt{1-R}\le2R .
\]
Crucially $Q_i$ is positive semidefinite on the **whole linear space** of matrices mapping into $E$, since each has rank at most two. There $Q_i(X)\le(3/2)\|X\|_2^2$ by the trace bound. Its seminorm triangle inequality gives $Q_i(Y)\le2Q_i(Z)+6R\le6s$. This avoids a dimension loss from partial trace norms and avoids losing a square root.

On two replicas write $F_i,F_{\bar i}$ for swaps, $J_i=(I-F_i)(I-F_{\bar i})/4$. The swap identity gives, for any orthonormal basis $u_1,u_2$ of $E$,
\[
 Q_i(Y)=\sum_{r,l=1}^2\|J_i(u_r\otimes u_l)\|^2 .
\]
Indeed expand $J_i$ and use $\mathrm{Tr}(P)=2$, $\mathrm{Tr}(P^2)=2$. For a square $u_r\otimes u_r$ this term is half the impurity $1-\mathrm{Tr}\rho_i^2$ of the reduced state. Hence each $u_r$ is within $\sqrt{72s}$ of a product vector with suitable phase. To see this, the largest eigenvalue at each site is at least its purity, thus at least $1-12s$. The product of the three top eigenprojectors has probability at least $1-36s$ by the commuting union bound.

Write $a,b$ for these two product approximants. For $s\le1/5000$ their overlap has modulus at most $2\sqrt{72s}<1/4$. Some site $i$ therefore has $|\langle a_i,b_i\rangle|^2\le1/2$. At that cut,
\[
 \tfrac14(1-|\langle a_i,b_i\rangle|^2)
 (1-|\langle a_{\bar i},b_{\bar i}\rangle|^2)
 =\|J_i(a\otimes b)\|^2\le(\sqrt6+2\sqrt{72})^2s.
\]
The last bound uses the mixed term of the same swap identity and the ordinary vector triangle inequality. Set $E'=\operatorname{span}(a_i,b_i)\otimes a_{\bar i}$. The distances of $u_1,u_2$ to $E'$ are each at most $(\sqrt{72}+\sqrt8(\sqrt6+2\sqrt{72}))\sqrt{s}<65\sqrt s$. The squared distance of the two normalized projectors equals the sum of those squared distances. Including the initial phase alignment gives a bound below $200\sqrt s$. For larger $s$ the trivial distance bound two suffices. This proves the estimate.

## 3. Keeping the sharp factor on arbitrarily many spectators

Let $W_k=(I-\Phi_d)^{\otimes k}$ with the tensor order regrouped across Alice and Bob. On a product vector across Alice and Bob, possibly with arbitrary internal entanglement on each side, $W_k$ has expectation at least $(1-1/d)^k$ for a unit vector. Indeed conjugate Bob's vector and use $W_k^\Gamma=\bigotimes (I-F_i/d)\ge(1-1/d)^k I$. This lower bound extends to separable mixtures.

Here is a sufficient condition on **one** side. Choose a set $S$ of between one and three sites. Suppose $\psi$ is supported on a subspace $E$ of dimension at most two on $A_S$ and that discarding $A_S$ makes the state separable across $A_{S^c}:B_{S^c}$ after tracing out $B_S$ as well. Then
\[
 \langle\psi,W_n\psi\rangle\ge g_n .
\]
In fact on $E\otimes B_S$ the compression of $W_{|S|}$ is bounded below by $g_{|S|}I$, since every vector in that space has Schmidt rank at most two. Use the known one- and two-copy results or Section 1. Tensor this operator inequality with the **positive** spectator operator and use the separable bound on the remaining marginal. Positivity at the PPT boundary is essential to this step.

For example Alice may have an orthogonal label on those sites, with
$\psi=\sum_{j=1}^2 |a_j\rangle_{A_S}|x_j\rangle_{A_{S^c}}|b_j\rangle_{B^n}$
and $a_1\perp a_2$. The $x_j$ may be internally entangled and mutually nonorthogonal, and the $b_j$ may be entangled across all copies. Discarding the label gives a separable mixture on the spectators. This also covers a product left singular frame with orthogonality at one site and arbitrary right singular vectors. Exchanging the parties gives the same test. More generally a spectator marginal within trace distance $\delta$ of a separable state gives the lower bound $g_n-g_{|S|}\delta$ by the effect norm bound.

The criterion need not hold for a general rank-two vector spread over four or more copies. The unrestricted assertion in that range is open here.
