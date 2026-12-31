# PC-91543 · Coulomb Landau entropy dissipation with constant 1/750

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[An explicit entropy-dissipation constant for the Coulomb Landau equation: from 10^(-42) at best to 10^(-10)](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/)

**Full solution**

For every admissible density, $D(f)M_5(f)\ge I(f)/750$. This proves the requested bound and milestones 1–3. The key estimate is a weighted Korn-type inequality for the score modulo translations and scalar dilations. Its coercivity factor is the least weighted second moment about any line. An entropy estimate uniform over displaced lines and a moment bound on the projection back to the physical constraints give the explicit constant.

The proof includes densities with zeros under the stated local Sobolev assumption. The optional factor-ten localization of the optimum remains open.

Use $E$ for expectation against $f(v)\,dv$, $r=|v|$, $h=(1+r^2)^{-3/2}$, $M_j=E\langle v\rangle^j$, and $g=\nabla\log f+v$ on the positive set. Write $\nu=h f\,dv$, **without normalizing**, and use $\|\cdot\|$ for the vector norm in $L^2(\nu)$. Thus $I=\|g\|^2$. Define
$$
 T=\inf_{\ell\ \mathrm{affine\ line}}\int \mathrm{dist}(v,\ell)^2\,d\nu(v).
$$
Let $G$ be the orthogonal residual of $g$ in this space after fitting $a+bv$ with $a\in\mathbb R^3$ and **scalar** $b$. I will show
$$
 D\ge T\|G\|^2,\qquad
 T\ge\frac{5\sqrt{15}}{72\pi^2 e^4}>0.00048,\qquad
 I\le 0.36\,M_5\|G\|^2.                                            \tag{1}
$$
Together they give $D M_5\ge I/750$. Assume $D<\infty$ throughout, since otherwise the claim is immediate.

For the first inequality in (1), [X. Feng and Z. Wang, Proposition 5.8](https://arxiv.org/pdf/2612.05077#page=32) gives the finite-particle counterpart. With empirical probability weights, their $\eta$ is our $h$, their $Q$ is the unnormalized weighted centered second-moment matrix and their $\kappa$ is $T$. Their projection removes a constant vector and a scalar multiple of velocity. Dividing their particle inequality by the particle count gives the normalization in §1. I did not use that proposition to derive the submitted proof. The referee pointed out this overlap, and I checked it for this revision. Section 1 gives the continuum argument directly, without a particle limit. The quantitative steps for this problem are the entropy bound uniform over displaced lines in §2 and the transfer to the constrained score with an explicit moment cost in §3.

## 1. A mixed projection of the angular form

The cross product removes the added $v$ in the score difference, and likewise any $a+bv$. The kernel in the question gives
$$
 D=\tfrac12\iint\frac{|(v-w)\times(G(v)-G(w))|^2}{|v-w|^3}
                 f(v)f(w)\,dv\,dw .
$$
By $|v-w|^2\le(1+|v|^2)(1+|w|^2)$ (use $(|v||w|-1)^2\ge0$), this bounds from below one half the squared $L^2(\nu\otimes\nu)$ norm of the numerator vector before squaring.

Center $v$ at its $\nu$-mean, writing $u=v-\int v\,d\nu/\int d\nu$. Use axes making the three scalar functions $u_i$ orthogonal, write $s_i=\int u_i^2\,d\nu$ and $S=\sum_i s_i$. The optimal line for each direction passes through the mean, so $T=S-\max_i s_i$. Orthogonality of the residual gives
$$
 \int G\,d\nu=0,\qquad \sum_i\langle u_i,G_i\rangle=0.
$$

Project away functions constant in the first variable and then those constant in the second, i.e. center in each variable by its normalized $\nu$-mean. These projections commute and contract the product $L^2$ norm. For the component indexed by $i<j$ of the exterior product, the surviving expression, up to sign, is
$$
 u_i\otimes G_j+G_j\otimes u_i-u_j\otimes G_i-G_i\otimes u_j .
$$
Indeed terms depending on only one variable vanish. This expansion also works when those separate terms are only known to be in $L^1$: centering is defined there, agrees on $L^2$, and the entire expression before centering is in $L^2$ by finite dissipation. All separate products are integrable by Cauchy–Schwarz.

Put $B_{ij}=\langle u_i,G_j\rangle$ in $L^2(\nu)$. Summing half the squared norms just displayed gives
$$
 \sum_i (S-s_i)\|G_i\|^2+\sum_{ij} B_{ij}^2-(\operatorname{tr}B)^2 .
$$
Indeed each pair contributes $s_i\|G_j\|^2+s_j\|G_i\|^2+B_{ij}^2+B_{ji}^2-2B_{ii}B_{jj}$, using $\langle u_i,u_j\rangle=0$. The trace vanishes. This proves the first inequality in (1).

## 2. An entropy bound that allows an arbitrary line offset

Fix a line $\ell$, choose coordinates $v=(z,y)$ along and transverse to its direction with origin unchanged, and write $\rho=|y-y_0|$ for distance to the line. For $k>0$ use the trial partition function
$$
 Z(k)=\int_{\mathbb R^3}\exp[-(a+b)r^2-k h\rho^2]\,dv,
 \qquad a=1/6,\quad b=3/8.
$$
Here $a,b$ are new scalar constants. For $s\ge0$ minimize $b x+s x^{-3/2}$ over $x>0$. The infimum is $c s^{2/5}$, where $c=(5b/3)(3/(2b))^{2/5}$. Use $x=1+r^2$ and $s=k\rho^2$, and retain $a z^2$ from $ar^2$. It follows that
$$
 Z(k)\le e^b\sqrt{\pi/a}\,\frac{\pi}{k}
           \int_0^\infty e^{-c s^{2/5}}ds
       =\frac{A}{k},\qquad
 A=\frac{24\sqrt{15}}{25}\pi^2 e^{3/8}.
$$
The transverse integral is centered at $y_0$ **after** the pointwise bound. The one-dimensional integral is $(5/2)c^{-5/2}\Gamma(5/2)$.

Nonnegativity of relative entropy against the normalized trial density yields
$$
 k E[h\rho^2]\ge -H(f)-3(a+b)-\log Z(k)
             \ge \log(k/A)-1-3(a+b).
$$
The finite second moment controls the negative part of the entropy by Gaussian comparison, and all terms in this comparison are finite. Choose $k=A\exp(2+3(a+b))$. The last right hand side equals one for every line. Hence $T\ge1/k$, the middle bound in (1).

## 3. Returning to the mass, momentum and energy constraints

With the score convention of the question we have
$$
 Eg=0,\qquad E[v\cdot g]=0.
$$
In detail, $\nabla f=2\sqrt f\,\nabla\sqrt f$ weakly locally by the Sobolev product rule and equals $f\nabla\log f$ almost everywhere including on the zero set. Both $E|g|$ and $E[r|g|]$ are finite by Cauchy–Schwarz with $I$ and $M_5$. Integrate $\nabla f$ against a smooth cutoff equal to one up to radius $R$ and zero beyond $2R$, with gradient $O(1/R)$, and also against $v$ times this cutoff. The error terms tend to zero by integrability of $f$. Thus $\int\nabla f=0$ and $\int v\cdot\nabla f=-3$, giving the identities by normalization.

Use the unweighted fitting operator
$$
 (P F)(v)=E F + \tfrac13 E[w\cdot F(w)]\,v
$$
where the expectation in the second term uses $w$ as dummy variable. It fixes every $a+bv$ by the prescribed moments and kills $g$. Thus $g=G-PG$. Since $G$ is **weighted** orthogonal to every field in the range of $P$,
$$
 I=\|G\|^2+\|PG\|^2 .
$$
By Cauchy–Schwarz and the triangle inequality, putting $m=Eh$ and $t=E[r^2h]$,
$$
 \|PG\|\le\left(\sqrt{m M_3}+\tfrac13\sqrt{t(M_5-M_3)}\right)\|G\|.
$$
Here $t\le 2/(3\sqrt3)$ by maximizing the scalar integrand. To bound the first term, put $Y=M_5^{2/5}\ge4$ by Jensen. Since $h\le(1+r^2)^{-1}$,
$$
 1-m\ge E\frac{r^2}{1+r^2}
    \ge \frac{(Er^2)^2}{E[r^2(1+r^2)]}\ge\frac{9}{Y^2}.
$$
Also $M_3/M_5\le 1/Y$. Maximizing $Y^{-1}-9Y^{-3}$ on $[4,\infty)$ gives $m M_3/M_5\le 2/(9\sqrt3)$. Consequently
$$
 I\le M_5\|G\|^2
 \left[\frac1{32}+
 \left(\sqrt{\frac{2}{9\sqrt3}}+\sqrt{\frac{2}{27\sqrt3}}\right)^2\right]
 \le 0.36 M_5\|G\|^2 .
$$
For rational checks, the two roots are below $0.36$ and $0.208$ using $\sqrt3>1.73$. In the dispersion bound use $\sqrt{15}>3.87$, $\pi<22/7$ and $e<2.72$. This proves all three estimates in (1).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038)

[Problem and previous bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038). [Carrapatoso, Desvillettes and He](https://arxiv.org/pdf/1510.08704), Theorem 1 and (18), for the qualitative inequality. [X. Feng and Z. Wang, Proposition 5.8](https://arxiv.org/pdf/2612.05077#page=32) gives the finite-particle coercivity estimate corresponding to the first step. The referee identified this overlap after the original submission.
