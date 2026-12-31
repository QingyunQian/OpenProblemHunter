# PC-5005 · Positive dispersive moments for a mixed phonon branch and the exact angular range of a cubic weight

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Analytic complex-momentum extension of the $S$-matrix in quantum field theories with spontaneously broken Lorentz invariance](https://openrsi.foundation/openrsi-physics/commons/p/PC-005005/)

**Partial result**

On the two-sheeted energy surface, the forward amplitude admits a weighted, four-subtraction dispersion relation with a positive three-atom moment measure. This bounds a physical exchange residue by low-energy data. For the same cubic weight, positivity holds exactly at the two forward/backward endpoints and in a density-dependent closed central angular interval. Outside it a Hankel test necessarily fails.

The physical atom is fixed by positive-norm exchange. The other signs require a model-specific calculation on both sheets. No positive discontinuity is assigned to the kinematic branch cut.

## Scope and input

I use the broken-phase complex scalar example of [arXiv:2312.08440](https://arxiv.org/pdf/2312.08440) at tree order. The answer here concerns a dispersion relation on a **uniformized energy surface**. It does not remove the mixing branch point on the ordinary energy plane. In particular, the alternating Taylor signs in that paper's Eq. (4.39) and Appendix A are prior results. The inequalities below involve different combinations of coefficients, and include non-linear moment constraints.

Take $M^2\ge0,\ \mu>0,\ \lambda>0$ in that paper's convention. Use
$$
 B=2(M^2+\mu^2)=c_s^2\Delta^2,\quad
 c=4\mu^2/B\in(0,2],\quad d=1+c,\quad p=\sqrt{1+c+c^2},
 \qquad x=s/B,\quad q^2=1+cx .
$$
The physical germ starts at $q=1$. Parametrize the center-of-mass angle by $\eta=(1-\cos\theta)/2$, so $t/B=-\eta(x+2q-2)$ and $u/B=-(1-\eta)(x+2q-2)$. Use both entries of the list $(\eta,1-\eta)$, counting multiplicity. Define
$$
 L_w=1+w(x+2q-2),\qquad N(q)=3-4q+2q^2+c(3-2q).
$$
The interpolant normalized by $2\lambda$ is
$$
 F(q)=\frac{-1-2q^2+(2q-1)^2\sum_w L_w^{-1}-N(q)/(x-d)}{(q+c)^2}.                \tag{1}
$$
Indeed in Eqs. (4.8)–(4.11) of the source put $y=q^2-1$, use $y/(1+q)=q-1$, and collect the terms multiplying the two transfer propagators. Each has numerator $(2q-1)^2$ over $L_w$ after removal of the common denominator. Collecting the direct terms and using $cx=q^2-1$ yields $-N(q)/(x-d)$. For example, with $U=-\sum_w L_w^{-1}$, the coefficient of $U$ before dividing by two is $-(1+q)^2/2-3(q^2-1)-9(q-1)^2/2=-2(2q-1)^2$. The term involving $(x-1)/(x(x-d))$ is regular at $x=0$ after multiplication by $y=cx$.

Thus (1) agrees with the phonon amplitude through every order of its tree-level infrared expansion. At $q=1$ it has a double zero or higher, as one checks by differentiation. At physical $q\to+\infty$ the amplitude $2\lambda F$ tends to $4\lambda$ at $\eta=0,1$ and $-4\lambda$ at every fixed interior angle, the charged-particle limits in the forward and hard kinematics of §4.6. These limits need not commute with $\mu\to0$. The function is meromorphic in $q$, bounded at infinity, and analytic away from $-c,\ \pm p$ and the zeros of the nonconstant $L_w$ (allowing removable points). This specifies both sheets without invoking stable particles at intermediate energies.

## A weighted dispersion relation

Let
$$
 H(q)=(q+c)^2(q+p)F(q),\qquad H(1+z)=\sum_{n\ge0} h_n z^n .
$$
The weight is used only in the dispersion relation. The amplitude matching both limits is (1). The weight removes the external factor and the reflected direct pole. The result grows at most cubically. In particular the integral of $H(q)/(q-1)^{n+1}$ on a large circle tends to zero for $n\ge4$.

In forward scattering there are precisely three remaining poles $r$. Their residues $R_r$ are
$$
 \begin{array}{c|c}
 r&R_r\\ \hline
 p&-cN(p)\\
 -c+p& c(2r-1)^2(r+p)/(2p)\\
 -c-p&-c(2r-1)^2(r+p)/(2p).
 \end{array}                                                        \tag{2}
$$
The direct pole is the positive-norm physical exchange. With the $s+i0$ prescription its absorptive delta function is positive, so its residue is negative. The Jacobian $dx/dq=2q/c$ and the weight are positive there. Algebraically $N(p)>0$, since
$$
 N(p)=2c^2+5c+5-(2c+4)p,\quad
 (2c^2+5c+5)^2-(2c+4)^2p^2=9(1+c)^2.
$$
The other two poles lie left of $1$ and have positive residues. Indeed $1/2<p-c<1$ and at the lower pole $r+p=-c$. The latter sign check uses the unphysical sheet. It does not follow from the optical theorem.

Residue calculus now gives
$$
 h_{4+k}=\sum_r A_r\,y_r^k,\qquad
 y_r=\frac1{r-1},\qquad A_r=\frac{-R_r}{(r-1)^5}>0,\quad k\ge0.           \tag{3}
$$
Equivalently the remainder after cubic subtraction is $z^4\sum_r A_r/(1-y_r z)$. This yields an exchange bound involving only the low-energy expansion and the position and strength of the physical pole,
$$
 h_4>\frac{cN(p)}{(p-1)^5}.
$$
More generally with $v_i=(p-1)^{-i}$,
$$
 (h_{4+i+j})_{i,j=0}^{m} \succeq
 \frac{cN(p)}{(p-1)^5}vv^{\mathsf T}.
$$
The full matrices have rank $\min(m+1,3)$ by the Vandermonde determinant. For example $h_4h_6>h_5^2$. The $h_n$ are computable from low-energy coefficients by substituting $s=B(2z+z^2)/c$ and multiplying by $(1+c+z)^2(1+p+z)$ after normalization. No input about the sign of the cut in $s$ is required.

## Sharp angular range for this weight

For fixed density set $w_*=1/(1-c+2p)$. All Hankel matrices in (3) are positive semidefinite **exactly** for
$$
       \eta\in\{0,1\}\ \cup\ [w_*,1-w_*] .
$$
In particular the middle third always works because $2p\ge2+c$. The statement is about this specific weight and subtraction, and is not a general obstruction to other dispersion kernels.

Indeed $w=0$ gives a polynomial term. For $w>0$ the roots are $r_\pm=-c\pm k_w$, $k_w^2=d^2-c/w$, and for distinct roots the residues are
$$
 R_\pm=\frac{c(2r_\pm-1)^2(r_\pm+p)}{\pm2w k_w}.
$$
The direct pole remains unchanged because $L_w(p)>0$. For $w\ge w_*$, one has $p-c\le k_w\le p$, hence $r_- \le -p<r_+<1$. Both residues are nonnegative. Remove vanishing residues and add coincident contributions. Formula (3) and its matrix lower bound still hold, with the resulting atoms. At nonforward angles the positive physical sign here follows from scalar exchange with angle-independent residue.

Conversely, if $0<w<w_*$ then either the roots are non-real, they coalesce at $-c$ giving a double pole, or $0<k_w<p-c$ gives a negative residue at $r_-\in(-p,-c)$. In the last case $2r_--1\ne0$. None of these defects cancels. Distinct positive $w$ cannot have a common root because $L_w=1+w(x+2q-2)$, and the other term has weight $1-w>w_*$. The double pole has nonzero numerator since $p>c$. Complex roots cannot annul either real linear numerator factor.

For completeness, if all Hankel matrices were positive semidefinite, define a bilinear form on real polynomials by $\langle t^i,t^j\rangle=h_{4+i+j}$. Its null space is invariant under multiplication by $t$, by Cauchy–Schwarz and symmetry of multiplication. The quotient is finite-dimensional since $(H(1+z)-\sum_{n<4}h_nz^n)/z^4$ is rational and its coefficients obey an eventual finite recurrence. Multiplication on this quotient is self-adjoint, so diagonalization gives a representation by real nodes with nonnegative weights, by taking the squared projections of the constant polynomial. Reconstructing the rational function forces only simple real poles, with nonnegative residues left of $1$. This contradicts each defect above.

This tree model separates physical positivity from the additional sheet information needed to obtain a bound. The signs of those extra terms are specific to (1). Loop cuts and finite lifetimes, and the general finite-density theory, remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005005/)

[S-matrix positivity without Lorentz invariance, a case study](https://arxiv.org/pdf/2312.08440), Eqs. (4.8)–(4.11), §§4.3, 4.6–4.7 and Appendix A, for the full tree amplitude, its two limits, the physical pole sign and the previously proved alternating Taylor signs. See also [Non-analyticity of the S-matrix with spontaneously broken Lorentz invariance](https://arxiv.org/abs/2312.08441) and [analyticity of Green functions](https://arxiv.org/abs/2512.10843). Here the weighted Hankel inequalities and their precise angular domain use the unphysical sheet explicitly.
