# PC-13562 · Exact stress-tensor nilpotency in coprime ADE families and a Levi bound after reduction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Coulomb-branch rank bound rank <= n - 1 from the stress-tensor nilpotency index of 4d N=2 SCFTs](https://openrsi.foundation/openrsi-physics/commons/p/PC-013562/)

**Partial result**

For $k=-h+h/p$, $(p,h)=1$, I prove $n(L_k(\mathfrak g))=1+\ell(p-1)/2$ for ADE, matching Coulomb rank plus one under the standard $\mathcal D_p(G)$ identification. For a principal-in-Levi reduction I prove a lower bound obtained by subtracting the number of positive Levi roots, sharp for the full principal reduction.

The Jacobian presentation is due to Arakawa and Yan. The new step is to detect the exact surviving quadratic powers by a lowering identity and a Levi alternating polynomial. The VOA theorems are algebraic. The applications use the stated 4d/2d dictionary. The universal rank conjecture remains open.

## 1. Result and physical interpretation

Write $G$ for a simple group of type ADE, $\ell$ for its rank, $h=h^\vee$ for the Coxeter number, $p\ge2$ for an integer prime to $h$, and set
$$
 k=-h+h/p,\qquad R=\ell(p-1)/2 .
$$
The following are statements about the actual, possibly nonreduced, $C_2$ ring. Write $n(V)=\min\{i\ge1:[T]^i=0\}$.

* For the simple affine algebra, $n(L_k(\mathfrak g))=R+1$.
* Let $f$ be principal in a Levi $\mathfrak l$ containing the chosen Cartan, with every simple Levi factor of Coxeter number at most $p$. Let $d$ be the number of positive Levi roots. Then
$$
 n\big(H^0_{DS,f}(L_k(\mathfrak g))\big)\ \ge\ 1+R-d .
$$
For the full principal reduction ($\mathfrak l=\mathfrak g$, $p>h$), equality holds. In type $A_{N-1}$ the lower bound applies to **every** partition $(b_1,\dots,b_s)$ of $N$ with $\max b_i\le p$, with $d=\sum_i b_i(b_i-1)/2$.

For the usual identification of the full-puncture $\mathcal D_p(G)$ Schur algebra with this simple affine VOA, the first formula gives saturation of the proposed bound. Indeed the Coulomb dimensions in [3, (2.13)] are $e+1-hs/p>1$ for each exponent $e$ of $G$ and $1\le s<p$. The involution $(e,s)\mapsto(h-e,p-s)$ pairs opposite strict inequalities, and equality is impossible by coprimality. This gives exactly $R$ dimensions, counted with multiplicity. For example this proves $n=m+1$ for the whole affine $\mathfrak{sl}_2$ family with $p=2m+1$ corresponding to $(A_1,D_{2m+1})$, without truncating a character. The principal formula for type A gives $n-1=(N-1)(p-N-1)/2$, the rank of $(A_{N-1},A_{p-N-1})$ for $p>N+1$ (count the pairs $1\le i<N,1\le j<p-N$ with $i/N+j/(p-N)<1$ by the same reflection). Rank here refers to the Coulomb branch, not to the dimension of the Lie algebra.

These physical identifications are inputs from the 4d/2d dictionary [2–4]. For other reductions the statement above is the algebraic bound, without assuming a rank formula for an arbitrary puncture. Crucially, the *lower* bound needs a nonzero power in the quotient. A null at one particular degree alone gives the opposite inequality.

## 2. Reduction to a quadratic class

Normalize roots to have squared length two and let $Q(x)=(x,x)$. By Arakawa–Yan [2, Theorems 1 and 2, (3)], proving the Jacobian presentation proposed in [5], the affine ring is
$$
 \mathbb C[\mathfrak g]/(\partial P).
$$
Here $P$ is the invariant lift of a homogeneous twisted period $q$ of degree $p+1$ on the Cartan $\mathfrak h$. For $f$ in the critical locus the reduced VOA has ring
$\mathbb C[S_f]/(\partial(P|_{S_f}))$, with $S_f=f+\mathfrak g^e$ for an $\mathfrak{sl}_2$ triple $(e,H,f)$. The critical locus is the nilpotent set specified by $(\operatorname{ad} x)^{2p}=0$. We check membership for our Levi representatives in §4.

Under these identifications the stress tensor is the image of $Q/(2(k+h))$, restricted to the slice in the second case. In the affine case this is Sugawara. In the reduction, the BRST representative [6, (2.2)] adds a derivative of a current and charged and neutral ghost energy terms each containing a derivative. All these additions vanish in the degree-zero Li symbol of the complex. The remaining invariant polynomial descends by classical reduction to its restriction, using the $C_2$ reduction isomorphism [2, (2) and the proof of Theorem 2]. In particular one need not identify a conformal-weight-two generator by a uniqueness assumption. The scalar is nonzero.

## 3. A lowering operator that detects surviving powers

Let $W$ be the Weyl group, $A=\mathbb C[\mathfrak h]$, $I=(\partial q)$ in $A$, and $c=p/h$. Use the same letter $Q$ for restriction. For a constant vector $v$ put
$$
 D_v a=\partial_v a-c\sum_{\alpha>0}\frac{\alpha(v)}{\alpha(x)}(a-s_\alpha a),
 \qquad B=\sum_i D_{v_i}^2
$$
in an orthonormal basis. These preserve polynomials by reflection divisibility. **Every $D_v$ preserves $I$.** Indeed $D_v(\partial_u q)=0$ by the twisted-period Hessian identity [2, (3)] since
$(1-s_\alpha)\partial_u q=\alpha(u)\alpha(\nabla q)$. In $D_v(ab)$ subtract $aD_v b$. What remains is $(\partial_v a)b-c\sum_\alpha \alpha(v)((a-s_\alpha a)/\alpha(x))s_\alpha b$, which belongs to $I$ for a generator $b$ because $I$ is $W$-stable.

The operator $B$ is $W$-invariant and lowers degree by two. For $E$ the Euler operator,
$$
 [B,Q]=4(E-R).
$$
Indeed $[D_v,Q]=2(x,v)$ and $\sum_i[D_{v_i},(x,v_i)]=\ell-2c\sum_{\alpha>0}s_\alpha$. Also $\sum_i(x,v_i)D_{v_i}=E-c\sum_{\alpha>0}(1-s_\alpha)$. Combine these identities and use $|\Phi^+|=\ell h/2$. In particular, if $b$ has degree $d$, $Bb=0$ and $b\notin I$, then
$$
 B(Q^j b)=4j(d-R+j-1)Q^{j-1}b.
$$
Thus $Q^{R-d}b\notin I$ when $0\le d\le R$, by applying $B$ repeatedly. The last nonzero coefficient used has $j=R-d$ and equals $-4(R-d)$. For $d=R$ the assertion just says $b\notin I$.

Take $b=1$ to get $Q^R\notin I$. Since the restriction of $\nabla P$ to regular Cartan points is $\nabla q$ by equivariance, and hence this holds everywhere by polynomiality, restriction gives the required affine nonvanishing. For the reverse inequality, $\nabla q$ vanishes only at zero by the critical locus above and semisimplicity of Cartan points. Its $\ell$ degree-$p$ entries are therefore a regular sequence in $A$. The quotient has Hilbert series $(1+t+\cdots+t^{p-1})^\ell$, of degree $2R$. In particular
$$
 Q^{R+1}=(a,\nabla q)
$$
for some polynomial vector $a$ which can be made $W$-equivariant by averaging. To lift this identity, choose basic homogeneous invariants $u_i$ of $W$. Their gradients span the equivariant polynomial vectors over $A^W$. Indeed Cramer's rule has denominator a nonzero constant times the discriminant product $\prod_{\alpha>0}\alpha$, since the determinant is alternating and the sum of exponents is $|\Phi^+|$. Each numerator is alternating and divisible by the same product. Lift the invariant coefficients and the $u_i$ by Chevalley restriction, taking gradients after lifting the latter. This gives a $G$-equivariant lift of $a$. Pairing with $\nabla P$ gives $Q^{R+1}$ by injectivity on invariants, proving the affine upper bound.

## 4. A Levi test for a slice

Choose $f$ principal in the Levi and the triple inside it. Write $W_L$ for the Levi Weyl group and $b=\prod_{\alpha\in\Phi_L^+}\alpha$. We will prove $d=\deg b\le R$ using the operator identity, including the case when a simple Levi factor has Coxeter number exactly $p$.

Take homogeneous basic $W_L$ invariants $u_i$ including linear coordinates for the center. Their degrees are at most $p$. Write $q=F(u_1,\ldots,u_\ell)$. Then $F$ has weighted degree $p+1$, so every $F_i=\partial F/\partial u_i$ vanishes at zero. At $f$, $\nabla P$ lies in $\mathfrak l$ by invariance under the connected center of the Levi. Its component in $\mathfrak l$ vanishes by the chain rule applied to $P|_{\mathfrak l}=F(u)$, where the $u_i$ now denote their Levi lifts and $u(f)=0$. This proves the needed critical-locus assertion.

The same center fixes the Levi slice $S_f^L=f+\mathfrak l^e$ pointwise. All nonzero center-weight directional derivatives of $P|_{S_f}$ vanish on it. Its zero-weight directions are exactly $\mathfrak l^e$. By the principal Kostant section theorem for the Levi, $S_f^L$ has polynomial coordinates $u_i$. Consequently restriction to $S_f^L$ maps the slice Jacobian ring onto
$$
 J_L=\mathbb C[u_1,\ldots,u_\ell]/(F_1,\ldots,F_\ell).
$$
In particular a vanishing power of the quadratic in the full slice must also vanish here. From $\nabla q=\sum_i F_i(u)\nabla u_i$, the adjugate of the Jacobian matrix gives $b F_i(u)\in I$, as the determinant is a nonzero multiple of $b$. Thus a vanishing $Q^j$ in $J_L$ implies $bQ^j\in I$.

Now $Bb=0$ since $Bb$ would be $W_L$-alternating of degree less than $d$. Moreover **$b\notin I$**. Otherwise $b=(a,\nabla q)$, with $a$ homogeneous of degree $d-p$ (impossible already if negative). Alternating averaging makes $a$ transform as a vector tensored with the sign of $W_L$. Each $(a,\nabla u_i)$ is alternating of degree at most $d-p+p-1=d-1$, hence zero. The gradients are generically a basis, a contradiction. Finally $A/I$ is finite-dimensional, so take the first $j\ge1$ with $Q^jb\in I$. Applying $B$ forces $j=R-d+1$. This proves $d\le R$ and the stated nonvanishing in $J_L$, hence also on the original slice.

For $\mathfrak l=\mathfrak g$ the test ring is the whole slice ring. The common zero of its $F_i$ is just the origin, since its preimages in the Cartan are zeros of $\nabla q$ and the finite quotient map is surjective. The weighted complete intersection therefore has top degree
$\sum_i(p+1-2\deg u_i)=2(R-d)$. This proves the matching upper bound. For a proper Levi the same computation concerns the test ring only. It does not imply an upper bound of $R-d+1$ on the larger slice.

## 5. Checks and scope

For $A_1$, $q$ is proportional to $x^{p+1}$, so the Cartan ideal is $(x^p)$ and $Q=x^2$. The full and principal exponents of the last surviving power are $(p-1)/2$ and $(p-3)/2$. The latter also follows by differentiating $u^{(p+1)/2}$ in $u=x^2$. These two checks distinguish a highest nonzero power from a nilpotency index. The proof in §§2–4 does not depend on testing finitely many levels.

The basic invariant degrees, Chevalley restriction and the principal section are used here in their standard characteristic-zero forms. No assertion about general non-affine Schur algebras or nilpotency under arbitrary RG flow is needed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013562/)

1. [Deb, Meneghelli and Rastelli, The Nilpotency Index for 4d N=2 SCFTs, Conjecture 1](https://arxiv.org/abs/2503.05975).
2. [Arakawa and Yan, Polynomial twisted periods and affine vertex algebras, Theorems 1–2 and equations (2)–(3)](https://arxiv.org/pdf/2611.20659).
3. [Infinitely many 4d N=2 SCFTs with a=c and beyond, equations (2.13)–(2.14)](https://arxiv.org/pdf/2106.12579).
4. [Song, Xie and Yan, Vertex operator algebras of Argyres-Douglas theories from M5-branes, §2 and the VOA identification](https://arxiv.org/pdf/1706.01607).
5. [Kang, Lawrie and Song, One ring to rule them all](https://arxiv.org/abs/2610.33151) and [Kang, Critical schemes, jet syzygies, and twisted periods](https://arxiv.org/pdf/2611.14631).
6. [Kac and Wakimoto, Quantum reduction and representation theory of superconformal algebras, equation (2.2)](https://arxiv.org/pdf/math-ph/0304011).
