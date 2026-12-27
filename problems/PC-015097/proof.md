# Finite reductions for the two-Pauli transition test and entanglement requirements for transmission

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope and results for PC-015097

Write $T(A)=(1-2p)A+pXAX+pZAZ$ and $T_n=T^{\otimes n}$. Throughout let $0<p\le 1/6$, so the parameter is the probability **per error type**. Put $a=1-2p$, $b=1-4p$ and $p_0=(1-1/\sqrt2)/2$. The known positive side extends to $p<p_0$ [Ahmed et al., Table I](https://arxiv.org/pdf/2612.35474). Antidegradability applies from $1/6$ onwards. The results below address the search for a witness in the intervening interval. They leave the unrestricted threshold bracket unchanged.

For unit vectors $u,v$ with $v\perp u$, put $\rho=T_n(|u\rangle\langle u|)$ and $C(v)=T_n(|v\rangle\langle u|)$. In an eigenbasis of $\rho$ with eigenvalues $\lambda_i$ define the symmetric logarithmic derivative (SLD) transition ratio

$$
R_n(u,v)=\sum_{ij}\frac{|C(v)_{ij}|^2}{\lambda_i+\lambda_j}.
\tag{1}
$$

This test was proposed for the capacity problem by [Goel, Sections 1–3](https://hexagonmath.org/pdf/2612.01781v1). Call $u$ the base vector. A pure state has entanglement depth at most $d$ if it factors over some partition into blocks of at most $d$ qubits. The partition need not respect any geometry.

**Theorem 1.** For every $n\ge1$,

$$
\max_{u\ \mathrm{product},\,v\perp u}R_n(u,v)=a^2.
\tag{2}
$$

The second vector may be arbitrarily entangled. Equality is attained by a single-site transition at a $Y$ eigenstate. In particular no product base can give $R_n>1/2$ at $p\ge p_0$.

Moreover, at $p_0\le p\le1/6$ a shortest witness with $R_n>1/2$ cannot have even one separate single-qubit factor in its base. The rest of the base can be arbitrarily entangled. This sharper deletion statement is proved in Section 4.1.

**Theorem 2.** Fix a positive integer $d$. If $R_n>1/2$ occurs at any length with a base of depth at most $d$, then such a witness exists on strictly fewer than

$$
3d\left(\frac{8}{9p}\right)^d
\tag{3}
$$

qubits with the same depth restriction. In particular $3d\,(61/10)^d$ is a uniform bound in the unresolved interval, since $p_0>80/549$. This reduces the unbounded-length question at fixed depth to finitely many semialgebraic feasibility tests. The large cutoff is an existence result.

**Theorem 3.** Consider a subspace code with an isometric encoder of dimension $K\ge2$ and an arbitrary decoder. Suppose the decoded channel has entanglement infidelity at most $\epsilon$ on every maximally mixed two-dimensional logical subspace, using overlap with the target purification as fidelity. Put

$$
\gamma_d=\frac1{4}(9p/8)^d .
$$

If even one unit codeword has depth at most $d$, then $\epsilon\ge(1-\sqrt{1-\gamma_d})/2\ge\gamma_d/4$. For a product codeword the sharper bound is $\epsilon\ge (1-\sqrt{1-2p})/2\ge p/2$. More generally, for every unit codeword $x$, every unit vector $u$ of depth at most $d$ and every positive integer $t$,

$$
|\langle x,u\rangle|^2\le
 2\sqrt\epsilon+
 \left(\frac{[1+(2^d-1)(1-\gamma_d)^t]^n}{K}\right)^{1/t}.
\tag{4}
$$

Thus for any fixed $d$ and fixed positive code rate the last term can be made exponentially small in $n$, uniformly over the partition. For transmission of even one qubit with $\epsilon\to0$, all codewords must have depth at least $\ln(1/(16\epsilon))/\ln(8/(9p))$. The accuracy hypothesis matters for conclusions about **every** codeword.

## 1. Why the test matters

Write $\Phi=T_n^*$ for the unital adjoint. The output inequality is

$$
2\Phi(Z)\Phi(Z)^\dagger \ \le\
\Phi(ZZ^\dagger+Z^\dagger Z)
\quad\text{for every output matrix }Z.
\tag{5}
$$

Here $Z$ is a variable matrix, distinct from the Pauli in the channel definition. We show below that $\rho$ has full rank. For a fixed $u$, subtract $\operatorname{Tr}(\rho Z)I$ from $Z$. This leaves the difference of the two sides of (5) unchanged. For the centered matrix, the left side evaluated on $u$ is $2\max_{v\perp u}|\operatorname{Tr}(ZC(v))|^2$. The right side is $\sum_{ij}(\lambda_i+\lambda_j)|Z_{ji}|^2$. Weighted Cauchy–Schwarz gives (1) as the maximum of the squared scalar functional divided by this right side. An optimizer $Z_{ji}=\overline{C(v)_{ij}}/(\lambda_i+\lambda_j)$ is centered because $\operatorname{Tr}C(v)=0$. Thus the test on $u$ is exactly the bound $R_n(u,v)\le1/2$ for every unit $v\perp u$.

The necessity of finding some violation for positive capacity has a short independent proof. Property (5) survives arbitrary channel preprocessing and postprocessing by applying unital Schwarz to the corresponding adjoints. The identity qubit channel strictly violates (5) at a matrix unit $|0\rangle\langle1|$. Hence a sequence of channels approaching perfect qubit transmission must eventually violate (5). Positive unassisted capacity allows such a sequence. For example, one may twirl the decoded logical channel by a Haar unitary and its inverse to get a depolarizing channel with the original entanglement fidelity. If the latter tends to one, the twirled channel tends to the identity in diamond norm, since the identity weight is $(K^2 F_e-1)/(K^2-1)$. Restrict to a logical qubit and decode the orthogonal complement by replacement. Averaging the resulting qubit fidelities shows that a deterministic choice of the unitary works. These are ordinary local encoding and decoding maps.

The arguments here do not need the converse implication proved in the cited preprint. A violation with unrestricted base is still possible even if (5) holds on every base covered by a restricted test.

## 2. A support bound on an arbitrary entangled block

For $m$ qubits write the Kraus matrices as $K_P=\sqrt{\pi_P}P$, $P\in\{I,X,Z\}^{\otimes m}$. All $\pi_P\ge p^m$. For a unit vector $u$ let $U$ be the matrix with columns $K_Pu$ and let $V$ have columns $K_Pv$. Then $\rho=UU^\dagger$ and $C(v)=VU^\dagger$. To see that $U$ has full row rank, introduce complex indeterminates $z_1,\ldots,z_m$ and

$$
q(z)=\bigotimes_{j=1}^m (1,z_j)^T,\qquad f(z)=q(z)^Tu .
$$

The transpose is bilinear. The polynomial matrix $q q^T$ takes values in the span of the allowed Pauli tensors since each local factor is $|0\rangle\langle0|+z_j X+z_j^2|1\rangle\langle1|$. Any row annihilating every $Pu$ therefore annihilates $q f$ identically. Since $f\ne0$ and the monomials of $q$ are distinct, the row is zero.

Define a quadratic form

$$
F_u(v)=\operatorname{Tr} C(v)\rho^{-1}C(v)^\dagger
       =\|V U^\dagger (UU^\dagger)^{-1}U\|_F^2 .
\tag{6}
$$

The right multiplier is the orthogonal projection onto the row space of $U$. For unit $v$ this gives

$$
1-F_u(v)=\min_B\sum_P \pi_P\|Pv-BPu\|^2.
\tag{7}
$$

Indeed, least squares projects each row of $V$ onto that space. Equivalently $F_u(v)$ is the probability that the environment from $v$ passes the support projection for the environment from $u$. In the Kraus basis the environmental states are $(V^\dagger V)^T,(U^\dagger U)^T$, and the same trace identity applies. Write $F_u(v)=\langle v,A_uv\rangle$. Then $0\le A_u\le I$, $A_u u=u$, and $A_u$ tensorizes over the factors of $u$.

**Support lemma.** For every unit $v\perp u$ on $m$ qubits, $F_u(v)\le1-\gamma_m$.

Here is a proof by averaging products of single-qubit spinors. For a matrix $B$ set
$$
 \delta^2=\sum_P\|Pv-BPu\|^2.
$$
Draw $m$ independent Haar unit vectors $x_j\in\mathbb C^2$ and put $x=\bigotimes_j x_j$, $f=x^Tu$, $g=x^Tv$, using the bilinear transpose. Let $r=xg-(Bx)f$. Then
$$
 \mathbb E\|r\|^2=6^{-m}\delta^2 .
$$
Indeed each $x_j x_j^T$ is symmetric, with coefficients $c_P$ in $I,X,Z$. Its vectorization has second moment the symmetric projector divided by three. Since the three Pauli vectors have squared norm two, $\mathbb E c_P\overline{c_Q}=\delta_{PQ}/6$. Tensoring and expanding $xx^T$ gives the identity.

We record a weighted norm comparison. For any vector-valued holomorphic polynomial $h$ homogeneous of degree $k$ in each of the spinors, where $k=1,2$,
$$
 (k+2)^{-m}\mathbb E\|h\|^2
 \ \le\ \mathbb E |f|^2\|h\|^2
 \ \le\ \left(\frac{k+1}{k+2}\right)^m\mathbb E\|h\|^2. \tag{8}
$$
For one spinor rotate a linear form of coefficient norm one to $x_0$. The monomials $x_0^a x_1^{k-a}$ are orthogonal under both measures by phase averaging. Their squared norms are $a!(k-a)!/(k+1)!$ before the extra weight, since $|x_0|^2$ is uniform on $[0,1]$. The ratio after weighting is $(a+1)/(k+2)$. For a general linear form multiply the two bounds by its squared coefficient norm. Conditional on the remaining spinors, that norm for $f$ is the sum of squared moduli of its two coefficient slices. Apply the next integration separately to each slice with the same $h$ and continue. The final sum of squared coefficients is $\|u\|^2=1$. This proves (8) including entangled $u$.

Write $B'=B-cI$, $c=2^{-m}\operatorname{Tr}B$. The exterior product has squared norm $\|x\wedge B'x\|^2=\|B'x\|^2-|x^\dagger B'x|^2$. Its entries are holomorphic of degree two in each spinor. The component of $r$ perpendicular to $x$ and the lower bound in (8) give
$$
 6^{-m}\delta^2
 \ge \mathbb E |f|^2\|x\wedge B'x\|^2
 \ge 4^{-m}\cdot\frac23\,2^{-m}\|B'\|_F^2 .
$$
For the last step, $\mathbb E\|B'x\|^2=2^{-m}\|B'\|_F^2$ and the mean squared symbol $\mathbb E |x^\dagger B'x|^2$ is at most a third of that. Expand $B'$ in all Pauli strings, including $Y$. The identity coefficient vanishes. Orthogonality of Bloch coordinates and their second moment $1/3$ multiply the squared modulus of each coefficient by $3^{-\mathrm{weight}}$.

Finally $x(g-cf)=r+(B'x)f$. Since $v\perp u$, the left side has root mean square at least $2^{-m/2}$. Apply (8) with $k=1$ to the right side to find
$$
 2^{-m/2}\le 6^{-m/2}\delta+3^{-m/2}\|B'\|_F,\qquad
 3^{m/2}\le\delta\left[1+\sqrt{3/2}\,(8/3)^{m/2}\right].
$$
Because $\sqrt{3/8}+\sqrt{3/2}<2$, this implies $\delta^2\ge (9/8)^m/4$. Using $\pi_P\ge p^m$ in (7) proves the support lemma.

## 3. Decomposing a global transition

Suppose $u=\bigotimes_j u_j$ for blocks of sizes $m_j$. Decompose each input factor as $\mathbb C u_j\oplus u_j^\perp$. An arbitrary $v\perp u$ is an orthogonal sum of components $v_S$ indexed by nonempty subsets of blocks, with precisely the factors in $S$ in the perpendicular spaces.

The corresponding transitions are orthogonal for the weighted norm (1). To verify it, take simple tensor components with different subsets and choose a block belonging to just one subset. In that block one transition is a traceless matrix while the other is $\rho_j$. In the eigenbasis of $\rho_j$ the latter forces the two local indices equal. Its eigenvalue cancels the common eigenvalue factor in the denominator, leaving the trace of the former. This is zero. The result extends by linearity. For a component by itself, every unchanged block contributes a factor $\sum_i\lambda_i=1$ after the same cancellation. Thus the total ratio is a weighted mean with weights $\|v_S\|^2$ of ratios on the changed blocks alone, evaluating only nonzero components and normalizing them.

Since $\lambda_i+\lambda_j\ge\lambda_j$, we have $R\le F$. By (6) and the support lemma, on the tensor product of perpendicular spaces in $S$,

$$
R\le F\le\prod_{j\in S}(1-\gamma_{m_j})
  \le (1-\gamma_d)^{|S|}
$$

whenever $m_j\le d$. This operator-norm estimate includes vectors entangled across the changed blocks. If the full ratio exceeds $1/2$, one component must exceed $1/2$. That requires $|S|< (\ln 2)/\gamma_d <3/(4\gamma_d)$, using $1-\gamma_d\le e^{-\gamma_d}$ and $\ln 2<3/4$. Removing the other blocks proves (3). For fixed length the variables are the normalized complex inputs and a matrix in (5), or the bilinear test preceding it. Splitting into real and imaginary parts makes all constraints polynomial. There are only finitely many partitions at the bounded lengths.

## 4. The sharp single-site calculation

In right-handed Bloch coordinates put the missing Pauli on the third axis. The channel has Bloch matrix $D=\operatorname{diag}(a,a,b)$. If the pure base has unit Bloch vector $e$ write $r^2=|De|^2$, so $b^2\le r^2\le a^2$. Complete to a right-handed orthonormal frame $(s,t,e)$. Up to phase the one-site transition is $C=(Ds-iDt)\cdot\boldsymbol\sigma/2$. Directly,

$$
\begin{aligned}
F_u(v)&=\frac{2a^2+b^2-r^2-2a^2 b}{1-r^2}\le a,\\
R_1(u,v)&=a^2-\frac{(r^2-b^2)(1-a^2)}{2(1-r^2)}\le a^2 .
\end{aligned}
\tag{9}
$$

For details, $\rho^{-1}=2(I-De\cdot\boldsymbol\sigma)/(1-r^2)$ and $C^\dagger C$ has scalar coefficient $(2a^2+b^2-r^2)/4$ and vector coefficient $(Ds\times Dt)/2$. For example, $|1\rangle\langle 0|=(X-iY)/2$ in the standard frame. The scalar triple product with $De$ is governed by $\det D=a^2 b$. This gives the first formula. The expression decreases in $r^2$ since $1-2a^2-b^2+2a^2 b=(1-b)(1+b-2a^2)>0$. At $r^2=b^2$ it equals $2a^2/(1+b)=a$.

For the second formula the diagonal entries of $C$ in the output eigenbasis are $\pm z$ where
$4r^2|z|^2=|D^2e|^2-r^4=(a^2-r^2)(r^2-b^2)$. The off-diagonal denominator is one and the two diagonal denominators are $1\pm r$. Hence $R_1=\|C\|_F^2+2r^2|z|^2/(1-r^2)$, giving (9).

For a product of single sites apply Section 3. Components changing one site have ratio at most $a^2$ by (9). Those changing $k\ge2$ sites have ratio bounded by $F\le a^k\le a^2$. A single changed site with $e$ along the missing Pauli axis attains the bound. This proves Theorem 1. In fact, equality requires that all nonzero components change just one such site, since $R<F$ for nonzero transitions at full rank.

### 4.1. Deleting any single-qubit factor of the base

Here $p_0\le p\le1/6$, hence $a^2\le1/2$ and $1/3\le b<1/2$. We adapt the scalar interpolation method of [Goel, Section 6.3](https://hexagonmath.org/pdf/2612.01781v1), where the channel was depolarizing. The two-Pauli channel is anisotropic. We will use the same affine bound for every base orientation.

Let $\nu_i$ be the two local eigenvalues and $C$ the one-site perpendicular transition from Section 4. For $0\le x\le1$ define

$$
f(x)=\sum_{ij}\frac{x|C_{ij}|^2}{(1-x)\nu_i+x\nu_j}.
$$

We claim

$$
f(x)\le b/2+(1-b)x.
\tag{10}
$$

Write $t=2x-1$ and $w=r^2$. The local formulas in Section 4 give

$$
2 f(x)=\frac{1+t}{1-wt^2}
\left[2a^2+b^2-w-2ta^2 b+
\frac{(a^2-w)(w-b^2)}{1-w}(1-t^2)\right].
$$

Indeed the off-diagonal squared moduli differ by $a^2 b/r$, the larger having row eigenvalue $(1-r)/2$. The diagonal contribution uses $|z|^2$ as in (9). Bound $(a^2-w)/(1-w)\le 1/2$. After clearing the positive denominator the required inequality is now affine in $w$, so check the endpoints.

At $w=b^2$ we need $2a^2(1+t)/(1+bt)\le1+(1-b)t$, which follows from $2a^2\le1$ and $b(1-b)t^2\ge0$. At $w=a^2$ the difference of the upper target and the affine estimate after clearing the denominator is $\sum_{j=0}^3 c_j t^j$, with

$$
\begin{aligned}
c_0&=1-(3a^2+b^2)/2, &c_1&=c_0-b(1-2a^2),\\
c_2&=((4b-1)a^2-b^2)/2, &c_3&=-((1-2b)a^2+b^2)/2 .
\end{aligned}
$$

Here $c_0\ge c_1\ge 1/4-b^2/2>0$, $c_2\ge b(3b-1)/2\ge0$ since $a^2\ge b$, and $c_3<0$. These signs suffice for $-1\le t\le0$. For $0\le t\le1$ use $c_0+c_3=1-2a^2+b(a^2-b)\ge0$. This proves (10).

For the remaining block with base $u'$ write $M$ for the maximum of (1) allowing all unit directions, including $u'$ itself. Thus $M\ge1/2$. Its parallel direction contributes exactly $1/2$ and is orthogonal in (1) to perpendicular directions by tracelessness. A general direction on the whole system decomposes as $u_1\otimes v_0+u_1^\perp\otimes v_1$ for a fixed unit vector $u_1^\perp$ perpendicular to the separate first factor. The two transitions have zero weighted cross term by the cancellation in Section 3. The parallel part contributes at most $M\|v_0\|^2$. For the perpendicular part write $\lambda_i$ and $C'(v_1)$ for the remaining block eigenvalues and transition. Its contribution equals

$$
\sum_{ij}\frac{|C'(v_1)_{ij}|^2}{\lambda_j}
 f\!\left(\frac{\lambda_j}{\lambda_i+\lambda_j}\right)
\le \frac b2 F_{u'}(v_1)+(1-b)R(u',v_1)
\le M\|v_1\|^2 .
$$

The first equality in this calculation comes from factoring the denominators $\nu_k\lambda_i+\nu_l\lambda_j$. Consequently the maximum including parallel directions remains exactly $M$, attained by keeping the first factor fixed. Any strict violation survives deleting that factor and taking a perpendicular direction on the remainder.

## 5. Consequences for physical subspace codes

Let $\omega_x$ denote the complementary output from a pure codeword $x$. For any orthogonal codewords $x,y$,

$$
\tfrac12\|\omega_x-\omega_y\|_1\le2\sqrt\epsilon .
\tag{11}
$$

To see this, purify the maximally mixed input on their span by a reference qubit. Dilate the channel and decoder. Projecting the resulting pure vector onto the ideal transmitted target and normalizing gives a product of the target and some discarded-system vector, within trace distance $\sqrt\epsilon$ of the actual pure state. Measure the reference in the $x,y$ basis and retain the original channel environment. The average trace distance of the two conditional states from the same comparison state is at most $\sqrt\epsilon$. The triangle inequality proves (11). For $\epsilon=1$ the bound is automatic.

If $x=u$ factors over blocks of sizes at most $d$, the support test from Section 2 succeeds with certainty for $x$ and probability at most $1-\gamma_d$ for $y$. Indeed each block operator $A_{u_j}$ has eigenvalue one on $u_j$ and norm at most $1-\gamma_d$ on its perpendicular space, and the full test operator is their tensor product.

For a sharper error floor use the support projection $\Pi_x$ of $\omega_x$ directly in the overlap. Let $V$ dilate the channel and decoder with the original environment retained. Write $X_0=(\langle0|\otimes I)Vx$ and $Y_1=(\langle1|\otimes I)Vy$, where $0,1$ denote the ideal logical outputs for $x,y$. Since $\Pi_x X_0=X_0$ and $\|\Pi_x Y_1\|^2\le F_x(y)$, Cauchy–Schwarz gives

$$
1-\epsilon\le\frac{\|X_0+Y_1\|^2}{4}
\le\frac{1+\sqrt{F_x(y)}}2\le\frac{1+\sqrt{1-\gamma_d}}2 .
$$

For single sites (9) replaces $1-\gamma_d$ by $a$, proving the product-codeword claim.

For a general depth-$d$ comparison vector $u$, take an orthonormal code basis containing $x$ and let $P$ be the code projection. By (11) and the environmental support test,

$$
|\langle x,u\rangle|^2\le\langle x,A_ux\rangle
\le 2\sqrt\epsilon+\operatorname{Tr}(P A_u)/K .
$$

The normalized trace term is at most $(\operatorname{Tr} A_u^t/K)^{1/t}$ by the scalar power-mean inequality in an eigenbasis of $A_u$. Each factor contributes at most $1+(2^d-1)(1-\gamma_d)^t$ to $\operatorname{Tr}A_u^t$, and there are at most $n$ factors. This proves (4). If $K\ge2^{nR}$ with $R>0$, choose a fixed $t$ large enough that the bracket is less than $2^R$. This gives the stated exponential remainder.

No entanglement-depth restriction is imposed by PC-015097. The bounds therefore constrain witness searches and the structure of reliable codes. They do not exclude positive capacity for unrestricted bases at or above $p_0$.
