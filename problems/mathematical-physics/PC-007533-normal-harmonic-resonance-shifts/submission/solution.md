# PC-7533 · A sharp codimension gap and a pole-order formula with normal holonomy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Essential resonance gap when the hyperbolic limit set contains a round circle](https://openrsi.foundation/openrsi-physics/commons/p/PC-007533/)

**Partial result**

If the smallest round sphere containing the limit set has codimension r>0, there is a high-frequency gap of width r/2, optimal for a full subsphere. More precisely every nonreal pole in the s parameter has order equal to the maximum of the base resolvent pole orders at s+ℓ+2j with the degree-ℓ normal harmonic twist. The base may have infinite volume.

This includes the Fuchsian circle case of Jin, Zhang and Zhang. The argument treats arbitrary normal holonomy and determines the possible shifts without assuming absence of pole coincidences. It gives no positive strip when the spherical span is full.

## A pole formula with possibly nontrivial normal holonomy

Write the dimension as $d+1$ as in the question. I prove the gap whenever the entire limit set is contained in a proper round $S^m\subset S^d$, $1\le m<d$. The contained circle can be a **proper** subset of the limit set. There is no assumption of trivial normal holonomy, and the smaller quotient need not be compact. For instance, for a cocompact lattice on a subspace we get the exact optimal width, even if each group element acts on the normal directions by a rotation given by a nontrivial orthogonal representation.

Use the smallest such sphere. Its associated totally geodesic $\mathbb H^{m+1}$ is preserved by the group. Indeed the Lorentzian linear span of the null representatives of the limit points is invariant, contains a timelike vector, and gives this subspace by intersection with the hyperboloid. The restricted group acts discretely and faithfully on this subspace since the normal factor is compact and the original action is discrete and free. In more detail a converging sequence of restricted elements has a subsequence with converging normal components, and the restriction kernel fixes every point of the subspace. The base
$$
 Y=\Gamma\backslash\mathbb H^{m+1}
$$
is convex cocompact or compact since the convex hull is unchanged. Write $r=d-m$ and $\rho:\Gamma\to O(r)$ for the normal action.

Use $s=d/2-i\lambda$ so the resolvent parameter is $s(d-s)$. On $Y$ use $w(m-w)$ instead. Write $R_\ell(w)$ for the base Laplace resolvent on the flat bundle with orthogonal representation $\rho_\ell$ on degree-$\ell$ spherical harmonics in the normal variables. The action is by precomposition with the inverse normal matrix. For $r=1$ use just degrees 0 and 1 on $S^0$. Write $\operatorname{ord}$ for **pole order**, zero at regular points. We prove for $\Im s\ne0$
$$
 \boxed{\displaystyle
 \operatorname{ord} R_X(s)=
 \max_{\ell,j\ge0}\operatorname{ord} R_\ell(s+\ell+2j).}       \tag{1}
$$
Only available degrees enter the maximum. In particular a coincidence of poles does not require any assumption about noncancellation. This statement concerns order, not algebraic multiplicity. The proof will also give the required meromorphic continuation off the real axis for the base bundles using just the scalar continuation upstairs.

Each base operator is nonnegative self-adjoint on its physical sheet, so for $\Re w>m/2$, $\Im w\ne0$ its resolvent is holomorphic. The spectral parameter there is nonreal. Consequently all nonreal poles satisfy $\Re s\le m/2$, and in $\Re s>m/2-1$ the only poles are exactly the untwisted scalar base poles, with unchanged orders. In the question's convention the open strip of width $r/2$ is therefore pole free at high frequency. Real $s$ in the proposed region cannot escape to infinity since $s>d$ gives negative spectral parameter on the physical sheet.

When $\Lambda=S^m$ the base is compact and the untwisted eigenvalues going to infinity give poles on the line $\Re s=m/2$. Thus the width $r/2$ is optimal in that case. This includes $m\ge2$ with circles strictly contained in $\Lambda$. More generally, for an infinite-volume base with a known strip of width $\beta_0$ one gets at least $r/2+\min(1,\beta_0)$ in the sense of an open high-frequency strip.

## 1. Radial kernels and a family of smooth sums

In dimension $b+1$ let $G_b(s,Z)$ be the free resolvent kernel with $Z=\cosh(\mathrm{distance})$. We use the scalar continuation and hyperbolic kernel in [1]. Near $Z=\infty$ it has the convergent expansion
$$
 G_b(s,Z)=\sum_{a\ge0}g_{b,a}(s) Z^{-s-2a},\qquad
 g_{b,0}(s)=\frac{\Gamma(s)}{2^{s+1}\pi^{b/2}\Gamma(s-b/2+1)}. \tag{2}
$$
Indeed the hypergeometric formula in [1] has argument $2/(Z+1)$, giving an analytic series after factoring out $Z^{-s}$ and the stated leading coefficient. The radial equation
$$
 (Z^2-1)G''+(b+1)ZG'+s(b-s)G=0
$$
forces the odd coefficients to vanish, since the indicial factor at increment $k\ge1$ is $k(2s+k-b)$, nonzero off the real axis. The leading coefficient is also nonzero there. Truncations and derivatives of the analytic factor have locally uniform remainder bounds for nonreal $s$. On compact sets at finite distance the free kernel as a distribution is holomorphic there.

Use local lifts $y,y'$ on the base and put $Z_\gamma=\cosh d(y,\gamma y')$. Start for $\Re w>m$ with the smooth matrix sums
$$
 S_\ell(w;y,y')=\sum_{\gamma\in\Gamma}\rho_\ell(\gamma)Z_\gamma^{-w}.
$$
Orbit counting by disjoint fixed-radius balls gives $O(e^{mR})$ elements within distance $R$ locally uniformly on compact sets of lifts. All fixed-order derivatives of $Z_\gamma$ are $O(Z_\gamma)$ there, directly from the hyperboloid pairing (the norm of an isometry matrix is bounded by a constant times the hyperbolic cosine of the displacement of a fixed origin). Thus the sum and its spatial derivatives converge normally in this initial region.

For large real part the quotient resolvent kernels are periodizations of the free kernels, with the same representation weights in the bundle case. The periodization solves the Green equation with the correct equivariance, and its absolute integral in either variable is bounded by the free absolute integral by unfolding. That integral is finite for $\Re s>b$ by (2) and local integrability at the diagonal. This gives the physical inverse by $L^2$ uniqueness. The argument uses only unitarity of the weights.

## 2. Extracting the shifted sums from the larger manifold

Represent a lifted point by $(\cosh u\,y,\sinh u\,\omega)$ with $u\ge0$ and $\omega\in S^{r-1}$. Use primed letters at the second point. Put
$$
 C=\cosh u\cosh u',\qquad
 A=\tanh^2u\,\tanh^2u',\qquad B=C^{-2}.
$$
The hyperbolic cosine between the first point and the translate of the second is
$$
 C\left(Z_\gamma-\sqrt A\,\omega\cdot\rho(\gamma)\omega'\right).       \tag{3}
$$
In particular $A$ and $B$ are two independent local variables when $u,u'>0$ and $u\ne u'$. In the coordinates $x=\tanh^2u$, $y_0=\tanh^2u'$ they are $xy_0$ and $(1-x)(1-y_0)$, with nonzero Jacobian there.

Project a kernel in $\omega,\omega'$ onto the degree-$\ell$ harmonics in both variables, in the same real orthonormal basis with probability sphere measure. For $O\in O(r)$, the projection of $(\omega\cdot O\omega')^k$ is zero unless $k=\ell+2i$ for an integer $i\ge0$, and is then
$$
 c_{\ell,k}\mathcal H_\ell(O),\qquad c_{\ell,k}>0,
$$
where $\mathcal H_\ell$ denotes the harmonic representation. Mixed degrees give zero. To see this integrate against a harmonic polynomial in $\omega'$ represented by a symmetric traceless tensor of rank $\ell$. The spherical moment of even order is a positive constant times the sum of all pairings of indices (normalize a standard Gaussian by its radius). No two tensor indices may pair together. All must pair with the $k$ copies of $O^{-1}\omega$, and every allowed pairing gives the same polynomial evaluated at $O^{-1}\omega$. Odd moments vanish. The same rule follows immediately for the two functions on $S^0$.

Fix an integer $N\ge0$ and work on
$$
 \Omega_N=\{s:\Im s\ne0,\ \Re s+N+1>m\}.
$$
For the moment take $\Re s>d$. In the periodization of (2) with (3), multiply by $C^s$, expand by the binomial series at large $Z_\gamma$, and keep terms with $2a+k\le N$. The degree-$\ell$ projection, divided also by $A^{\ell/2}$ at positive radii, is
$$
 \sum_{\ell+2i+2a\le N}
  g_{d,a}(s)\frac{(s+2a)_{\ell+2i}}{(\ell+2i)!}
  c_{\ell,\ell+2i}\, A^i B^a\,
  S_\ell(s+\ell+2i+2a)
  + H_{\ell,N}(s).                                        \tag{4}
$$
Here $(z)_k$ denotes the rising factorial. The factor $B^a$ comes from $C^{-2a}$. Each displayed scalar coefficient for $a=0$ is nonzero at every nonreal $s$.

The remainder in (4) is holomorphic on $\Omega_N$ and smooth in the base variables at any unequal positive radii. Indeed subtract the indicated finite Taylor terms from **every** summand of the orbital kernel. On compact sets, all but finitely many remainders are $O(Z_\gamma^{-\Re s-N-1})$, also after any fixed number of spatial derivatives by the derivative bound in §1 and analytic Taylor remainders. The exceptional finite terms are smooth since unequal radii keep the two points off the orbit diagonal. The argument before angular projection and division by $A^{\ell/2}$ works at all radii in the sense of distribution kernels. Finite free diagonal singularities are holomorphic in $s$ there. The finite Taylor terms are smooth even on the axis since $\sqrt A\,\omega\cdot O\omega'$ is smooth in normal ball coordinates.

Subtract $H_{\ell,N}$ from the normalized projected scalar resolvent. The result is meromorphic on $\Omega_N$ at any fixed unequal positive radii, by scalar continuation and off-diagonal elliptic regularity. On the initial half-plane it is a polynomial in $(A,B)$ with smooth matrix kernel coefficients. Evaluate it at a finite unisolvent set of radii in an open coordinate patch for $(A,B)$. Such a set exists because a polynomial vanishing on the patch vanishes identically, so evaluations span the dual of the finite polynomial space. Inverting the fixed evaluation matrix continues all coefficients meromorphically, with pole order at most that of the scalar resolvent. Off-diagonal smoothness here includes the case $y=y'$ by the chosen radii. Equivalently one may multiply the resolvent by a local pole-canceling power and apply elliptic regularity in both arguments before evaluating it.

In particular the coefficient of $A^iB^0$ isolates $S_\ell(s+\ell+2i)$ with a nowhere-zero factor. This gives meromorphic continuation by increasing $N$, with consistency on both half-planes of nonreal parameters by uniqueness. Conversely the **unprojected** finite Taylor formula now bounds the scalar pole order above by the maximum of these orders, since each angular polynomial has the finite harmonic expansion just proved and the remainder is holomorphic. It follows that
$$
 \operatorname{ord} R_X(s)=\max_{\ell+2i\le N}\operatorname{ord} S_\ell(s+\ell+2i)
 \quad(s\in\Omega_N).                                       \tag{5}
$$

## 3. Recovering the base resolvents

Periodizing the base version of (2) with twist $\rho_\ell$ gives
$$
 R_\ell(w)=\sum_{a=0}^M g_{m,a}(w) S_\ell(w+2a)
   +\text{holomorphic remainder}
 \qquad(\Re w+2M+2>m,\ \Im w\ne0).
$$
As before the remainder is obtained by subtracting on every translate, with the finite diagonal singularities handled as holomorphic distributions. This formula continues the physical resolvent since it agrees initially for $\Re w>m$. For fixed $\ell$ put $w=s+\ell+2i$ for all $i$ in (5), keeping all terms through $\ell+2i+2a\le N$. The first omitted shift is at least $N+1$, so every remainder is holomorphic on $\Omega_N$. This is a finite triangular system with holomorphic nonzero diagonal entries $g_{m,0}(w)$. The maximum pole order is unchanged under such a system and its inverse. All omitted base resolvents are already holomorphic in the physical region. This proves (1).

The use of two radii is important. Restriction to the invariant subspace alone can remove nonconstant normal modes. Polynomial interpolation at distinct positive radii also separates different shifts of the same harmonic degree. The method requires a proper totally geodesic subspace containing the convex hull. If the limit set spans the whole boundary, the presence of a circle alone does not give that subspace, and the general question remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007533/)

[1] Guillarmou and Mazzeo, [Resolvent of the Laplacian on geometrically finite hyperbolic manifolds](https://arxiv.org/pdf/1002.2165), scalar meromorphic continuation and free hyperbolic kernel on p. 7.

[2] Jin, Zhang and Zhang, [Quantitative FUP and spectral gap for quasi-Fuchsian group](https://arxiv.org/pdf/2601.19663), §3.3 on resonances of Fuchsian hyperbolic three-manifolds.

[3] Tao, [Spectral gap for surfaces of infinite volume with negative curvature](https://arxiv.org/pdf/2403.19550), Appendix A on circles and line porosity. See also the embedding method in [Bunke and Olbrich, §2.6](https://ftp.gwdg.de/pub/EMIS/journals/Annals/149_2/bunke.pdf).
