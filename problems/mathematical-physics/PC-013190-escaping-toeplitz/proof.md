# PC-13190 · Escaping radial Toeplitz levels without uniform ellipticity

**Partial result.** The counterexample requires the weaker discreteness-only formulation. Semitoric recovery with uniform ellipticity at infinity remains open here.

The review identified the quantum properness convention after Definition 3.6 of Le Floch and Vũ Ngọc. I withdraw the unrestricted answer and add a quantitative no-escape estimate and lower bound for the opposite-sign comparison.

## 1. Inequivalent classical systems

Take $M=\mathbb{CP}^1\times\mathbb C$ with product Kähler form. Use the Fubini–Study form of area $2\pi$ and the plane form $i\,dz\wedge d\bar z$. Write $w$ for an affine coordinate of the sphere. Put
$$
 J=\frac{|w|^2}{1+|w|^2},\qquad u=|z|^2,\qquad H_\pm=\pm u .
$$
The function $J$ extends to value one at infinity and generates the effective rotation of the sphere, with the convention $\iota_{X_J}\omega=-dJ$. Its nonempty levels are connected, and its critical set consists of the two polar planes over the values zero and one. It is nonproper, even over a closed interval strictly inside $(0,1)$. Both joint maps are proper, because bounding the second value bounds $|z|$. They are products of ordinary rotation moment maps with possible sign changes and translations at the poles, so their only singularities are nondegenerate elliptic, including elliptic-elliptic corners. Rank two holds on the dense full-measure complement of the poles and the plane origin. The focus condition holds vacuously.

On every nonempty $J$ level the second ranges are $[0,\infty)$ and $(-\infty,0]$. A strictly increasing reparametrization of the first range has a minimum and cannot equal the second. In particular no equivalence in the question exists.

## 2. An exact Toeplitz pair for each sign

Use $\hbar=h=1/k$, $k=1,2,\ldots$, with the holomorphic product quantization
$$
 H^0(\mathbb{CP}^1,\mathcal O(k))\otimes\mathcal B_k(\mathbb C),\qquad
 \|v\|^2_{\mathcal B_k}=\frac{k}{\pi}\int_{\mathbb C}|v(z)|^2 e^{-k|z|^2}\,d^2z .
$$
This is the noncompact Berezin–Toeplitz product of case M3 of the cited inverse spectral paper. Write $T_k$ for orthogonal compression of multiplication. Use the same sphere operator $\widehat J_k=T_k(J)$ in both pairs, with identity on the plane. On the plane let $A_k=T_k(u)$ and take
$$
 \widehat H_{\pm,k}=\pm p_h(A_k),\qquad p_h(t)=t(1-h^3t)^3 ,
 \tag{1}
$$
with identity on the sphere. All these operators are self-adjoint with the natural diagonal domains, and the two in each pair strongly commute. In fact in the plane monomial basis angular integration makes radial operators diagonal and the Gaussian integral gives
$$
 T_k(u^d)z^n=h^d\frac{(n+d)!}{n!}z^n
 =\left(\prod_{j=0}^{d-1}(t+jh)\right)z^n,\qquad t=(n+1)h .
 \tag{2}
$$
The finite monomial span is a core for the self-adjoint diagonal closures. Formula (2) also verifies membership in the Toeplitz class **globally**. The polynomials on the right for $0\le d\le4$ are monic triangular in $t$ with coefficients polynomial in $h$. Expand $p_h(t)$ in this basis and use the coefficients on $u^d$ instead. The resulting real symbol $a_h(u)$ satisfies $T_k(a_h)=p_h(A_k)$ exactly, and $a_0(u)=u$. In particular it has a finite asymptotic expansion in the fixed order class with weight $\langle z\rangle^8$ on the plane. All derivatives satisfy the same polynomial growth bound. This uses no modification of a quantization on a subspace invisible to its symbols.

For fixed $k$, $|p_h((n+1)h)|\to\infty$ with $n$. Thus the joint spectrum is discrete with finite multiplicities, and every compact joint spectral projection has finite rank. The principal symbols are precisely the asserted classical integrals.

## 3. Agreement in every compact window

Let $S_k$ be the common spectrum of the sphere operator. The two spectra as sets are
$$
 S_k\times\{\pm p_{1/k}((n+1)/k):n\ge0\}.
$$
Fix $R>0$. The key is an additional family of quantum numbers tending to infinity faster than $k$. For any integer $r$ put
$$
 n=k^4-1+r,\qquad x=r/k^3 .
$$
Then exactly
$$
 p_{1/k}((n+1)/k)=-x^3(1+x/k). \tag{3}
$$
Choose a positive integer $L$ with $L^3/2>R$ and take $k\ge 2L+1$. Every mesh point $x\in[-L,L]\cap k^{-3}\mathbb Z$ has $n\ge0$. The two endpoint values of (3) straddle $[-R,R]$, and the absolute derivative on the interval is bounded by $5L^2$. Therefore every number in $[-R,R]$ is within $5L^2 k^{-3}$ of a value of (3), by the intermediate value theorem and rounding. The same is true after sign reversal.

For **any** point of either spectrum in a compact window with $|H|\le R$, use its identical sphere eigenvalue in the other pair and approximate its second coordinate by that pair's mesh. This proves both directions of the window comparison in the question with $O(h^3)$ error, stronger than required. The matching uses sets, with no requirement to match multiplicities or label individual branches.

## 4. Scope of the counterexample

The fixed-symbol order bound in Section 2 permits higher powers of $u$ multiplied by positive powers of $h$. The states in (3) have $u$ on the scale $k^3$, far from every fixed classical window. Classically proper $F$ and discreteness separately at each $k$ do not rule them out. The squared pair is not uniformly elliptic at infinity in its global order class. For instance its leading classical growth is quadratic in $u$ whereas its exact higher coefficients include a nonzero multiple of $u^8$. No order bound for those coefficients is dominated by the principal growth there. This is why the uniform functional calculus hypothesis in Proposition 7.8 of the cited paper matters.

**Why the qualification is essential.** After Definition 3.6 [Le Floch and Vũ Ngọc](https://arxiv.org/pdf/2104.06704) adopt proper quantum systems throughout, discussing ellipticity at infinity explicitly in the pseudodifferential setting. The product above uses the underlying M3 spaces only. I withdraw the inference that the Toeplitz option dispenses with proper quantum localization. As the reviewer points out, putting the plane observable first would even allow the same escaping branch for a proper classical circle momentum. Its sign reverses the classical momentum image, while the setwise window estimate is unchanged. Treating discreteness as sufficient for their Theorem 3.9 would therefore give a spurious contradiction.

## 5. A quantitative separator for the radial diagonal subclass

There is a direct obstruction to repairing the counterexample by tuning lower-order terms. Let the plane eigenvalues be $b_h(t)$ and $-c_h(t)$, with both functions within $C h(1+t)$ of $t$ on the entire lattice. For $Ch<1/2$ each is bounded below before the sign change by $t/2-Ch$. Thus bounded measured energy forces $t\le 2(R+Ch)$, eliminating the escaping mesh. More strongly, choose $n=k-1$ so $t=1$. Its positive energy is at least $1-2Ch$, while every negative-branch energy is at most $Ch$. Taking any sphere eigenvalue in $[0,1]$ now exhibits a point in the fixed window $[0,1]\times[-2,2]$ at distance at least $1-3Ch$ from the other joint set. This separation is uniform for all sufficiently large $k$.

This sufficient hypothesis holds for radial contravariant symbols $u+r_h(u)$ with $|r_h(u)|\le Ch(1+u)$ by taking diagonal expectations and using (2). It fails for (1). More generally, without a rate, uniform escape of the absolute eigenvalues at infinity plus bounded-window convergence to $t$ again gives separation by first restricting to a fixed larger window. Neither argument proves inverse recovery for arbitrary elliptic Toeplitz systems.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013190/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13344#issuecomment-8202594401) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/16c57ff513f5cb03c320527cc5ca85d0ddc4a911/problems/mathematical-physics/PC-013190-escaping-toeplitz) · [Sources and checks](README.md)
