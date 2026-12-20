# Canonical DLR equations for periodic Riesz limits throughout the long-range regime

Qingyun Qian and Huai-Ming Yu

## 1. Result and finite systems

Use density one. Rescaling lengths handles any fixed positive density, with a change of inverse temperature for power kernels and only an additive pair constant for the logarithm. Let
$$\alpha=d-s,\qquad 1\le\alpha<d+2,\qquad \widehat v(k)=c|k|^{-\alpha}\quad (k\ne0).$$
The positive c normalizes the free-space kernel to the one in the question. Use the Fourier transform with phase $-ik\cdot x$. Work on the side-L torus with integer L tending to infinity, $N=L^d$ particles $\mu=\sum\delta_{x_i}$, discrepancy $\eta=\mu-dx$, reciprocal lattice $2\pi\mathbb Z^d/L$, and zero mode omitted. The Gibbs law at fixed $\beta>0$ uses the sum of the periodized pair kernel over unordered distinct pairs. Constant energy terms have no effect. This is neutral periodization. Equivalently use the positive heat representation of the multiplier, integrating
$$C_\alpha t^{\alpha/2-1}e^{-t|k|^2}\,dt,\qquad C_\alpha=c/\Gamma(\alpha/2),$$
over $t>0$, subtracting the uniform mode. In space the heat kernel is $(4\pi t)^{-d/2}\exp(-|x|^2/(4t))$. Integrating gives the asserted power or log kernel up to a constant, using subtraction at a nonzero reference distance when $\alpha\ge d$. The upper endpoint for the subtracted integral requires $\alpha<d+2$.

**Claim.** The periodic extensions have stationary subsequential local limits of intensity one. Each obeys the following canonical DLR equations. Let $\Lambda$ be a bounded box, $o$ an interior reference point and $\omega$ the exterior points. Take a real even smooth compactly supported $\chi$ equal to one near zero, and define the free-space high-pass kernel
$$\widehat K_R(k)=c|k|^{-\alpha}(1-\chi(Rk)),\qquad R=2^j.$$
The exterior function is the almost sure uniform limit on $\overline\Lambda$ of
$$W_R(x)=\int [K_R(x-y)-K_R(o-y)](d\omega(y)-dy).$$
Here $d\omega$ vanishes inside and the background is on all space. The background integral is zero. Given exterior and count n, the density on $\Lambda^n$ relative to Lebesgue measure, with labels forgotten, is proportional to
$$\exp\left\{-\beta\left[\sum_{i<j}v(x_i-x_j)+\sum_i W(x_i)\right]\right\}.$$
There is no grand-canonical assertion. The summation convention is part of the result.

## 2. Uniform input bounds

All constants below may depend on the fixed parameters and test profiles. We take $L$ much larger than each fixed observation scale before passing to the limit. Use the short heat part $0<t<1$, called U, with its positive spatial periodization, and the long part with multiplier b from $t\ge1$. Up to a configuration-independent shift the energy is nonnegative and equals
$$\mathcal H=\sum_{i<j}U_L(x_i-x_j)+\frac1{2L^d}\sum_{k\ne0}b(k)|\widehat\eta(k)|^2.$$
Indeed only the short zero mode and the finite long self term have been changed. The short kernel is integrable with Gaussian tail. The multiplier b is comparable to $|k|^{-\alpha}$ on any fixed punctured bounded frequency ball and rapidly decreasing at infinity.

Relative to uniform iid particles the total relative entropy and $\mathbb E\mathcal H$ are $O(L^d)$. For the variational upper bound put one independent uniform point in each unit cell and randomly label. Entropy is $\log(N^N/N!)=O(N)$. The two-point intensity is bounded by one. The mean Fourier discrepancy is zero and its variance is bounded by $CN\min(|k|^2,1)$ by independence across cells. The reciprocal sum per volume is bounded because $\alpha<d+2$. The Gibbs variational principle and positivity give both bounds.

The short energy, positive on bounded separation ranges, bounds the second moment of counts of each fixed unit box by stationarity (integrate the box center and bound pair overlap). The same argument bounds local short weighted pair sums. We obtain tightness and preservation of intensity. Every limit is locally absolutely continuous with respect to Poisson. Indeed the entropy relative to Poisson in the whole torus only adds $-\log\Pr(\mathrm{Poisson}(N)=N)=O(\log N)$, and superadditivity over disjoint fixed boxes and stationarity bound each local entropy. Apply lower semicontinuity, or first take boxes with null boundaries by the preserved intensity. This proves simplicity and excludes fixed boundary atoms.

For any Schwartz profile h with Fourier support in a fixed ball let $h_r(x)=r^{-d}h(x/r)$. Periodize tests on the torus. Translation invariance makes Fourier modes orthogonal, so
$$\mathbb E |h_r*\eta(x)|^2\le C_h r^{-\alpha}\quad (r\ge1). \tag{1}$$
More precisely the variance is bounded by a constant times the sum of $L^{-2d}\mathbb E|\widehat\eta(k)|^2$ over $0<|k|\le C_h'/r$. This proves (1) by the long energy. For a fixed profile one even has
$$\sum_{r=1,2,4,\ldots}r^\alpha\mathbb E |h_r*\eta(0)|^2\le C_h \tag{2}$$
by summing first at each nonzero k. These estimates include derivatives in scaled coordinates. They pass to limits by truncation, using the uniform local count moments to control Schwartz tails in first moment.

## 3. A coarse force identity

Let $F=\nabla v_L*\eta$ in distributions. We test against a finite list of vector fields $u_i(x)=R^{-d}p_i(x/R)$, with real Schwartz profiles of compact Fourier support. Write
$$A_i=\int u_i\cdot F\,dx,\qquad D_i=\sum_a u_i(x_a)\cdot\nabla_{x_a}.$$
All tests are periodized. We enlarge the list as follows. Choose a real even Fourier cutoff $\chi$ as in Section 1 and let G be F restricted by the multiplier $\chi(Rk)$. For $m=d+1$, include for every component and $|\gamma|\le m$ a profile dual to the monomial $y^\gamma$ through degree m. Specifically take the translated-kernel derivative functional on that component
$$G\mapsto R^{|\gamma|}\partial^\gamma G(0)/\gamma!$$
with a smooth frequency cutoff equal to one on the support of $\chi$ in scaled frequencies. Thus it is the integral against a scaled Schwartz profile, with moments on those polynomials equal to the Kronecker deltas. Any other desired profiles can be appended. The finite vector includes all corresponding A. We prove
$$D_i\mathcal H=A_i+\sum_j M_{ij}A_j+B_i,\qquad
\mathbb E\|M\|^2\le C R^{-\alpha},\quad
\mathbb E|B|\le C(1+\log R)/R. \tag{3}$$

Here and below formulas involving nonperiodic polynomials use a test centered at zero on the universal cover against the periodic field, equivalently periodize the entire weighted profile. To see (3), first separate the background. For any smooth even kernel piece with gradient f, oddness gives a linear part $\int u_i\cdot(f*\eta)$ and a discrepancy part
$$\tfrac12\iint (u_i(x)-u_i(y))\cdot f(x-y)\,d\eta(x)d\eta(y). \tag{4}$$
For singular short pieces omit particle self pairs in (4). The formula follows by expansion, since $\int f=0$ in the symmetric sense. The difference makes the short expression locally integrable against the background. It also follows by first cutting the heat representation away from zero and taking the limit.

**Unit and shorter scales.** Peel off a fixed smooth low pass $\chi(k)$ of the full multiplier. Its complement is the short heat kernel plus a smooth rapidly decaying remainder (subtract the low pass of the short part and add the high pass of b). The expectation of the absolute value of (4) for this complement is $O(R^{-1})$. In detail, stationarity lets one integrate the center variable first, giving $\int|u_i(x)-u_i(x-z)|dx\le C|z|/R$. For small z the product $|z||\nabla U(z)|$ is bounded by $C(1+U(z))$ by the heat integral. Against distinct particles the reduced pair measure integrates this bound on the unit ball by Section 2. Its mass on any translated unit cube is uniformly bounded by Cauchy–Schwarz on local counts. Background cross terms satisfy the same estimates. The rapidly decreasing tails can therefore be summed, also across periodization images.

**Intermediate scales.** Telescope $\chi(k)-\chi(Rk)$ in dyadic annuli $\chi(rk)-\chi(2rk)$ for $1\le r<R$. The annular gradient kernel has the form $f_r(z)=r^{\alpha-d-1}f(z/r)$ with f odd Schwartz. In (4) replace both discrepancies by $\eta_r=h_r*\eta$, choosing $\widehat h$ equal to one on a sufficiently large fixed ball. This is exact by Fourier support: one frequency is in the annulus and the other differs up to sign by a frequency of $u_i$, bounded by $C/R$. Stationarity, Cauchy–Schwarz and the translation estimate above bound the absolute expectation per annulus by
$$C R^{-1}r^\alpha\,\mathbb E|\eta_r(0)|^2.$$
The sum is $O(1/R)$ by (2).

**Lowest frequencies.** The remaining discrepancy term is $\int u_i\cdot G\,\eta_R\,dx$, with the same exact low-pass replacement after increasing the ball for h. Expand $G(Ry)$ through degree m at zero. Write its coefficients as $J_{\gamma,l}$ for component l. Then
$$
\mathbb E|G(Ry)-\sum_\gamma J_\gamma y^\gamma|^2
\le C |y|^{2m+2}R^{\alpha-2}.\tag{5}
$$
Indeed in the energy sum one takes the supremum of $C|k|^{2-\alpha}(R|k||y|)^{2m+2}$ on the low support. The exponent $2m+4-\alpha$ is positive. The difference between each J and its dual A has second moment at most $CR^{\alpha-2}$ by frequency localization on a fixed annulus at scale $1/R$. This only compares the two variables. Their separate second moments need not be uniformly bounded. Replacing the polynomial coefficients by their A and putting the residual into B costs $O(1/R)$ in first moment by (1), (5) and Cauchy–Schwarz, integrated against the Schwartz profiles. The coefficient of the retained $A_{\gamma,l}$ is
$$M_{i,(\gamma,l)}=\int p_{i,l}(y)y^\gamma\eta_R(Ry)\,dy.$$
Other columns vanish. These entries are themselves discrepancy tests with scaled Schwartz profiles and satisfy (3) by (1). This proves (3), in fact with $C/R$ for B. The potentially unbounded common field and its polynomial variations have not been estimated separately.

## 4. The Gibbs derivative prevents a residual polynomial

For a smooth bounded configuration function Q, integration by parts gives
$$\beta\,\mathbb E[Q D_i\mathcal H]=\mathbb E[D_i Q+Q\sum_a\operatorname{div}u_i(x_a)].\tag{6}$$
For finite L this holds for our smooth Fourier tests. One can remove collision tubes first. The common smooth transport has normal relative velocity $O(|x_a-x_b|)$ at a collision, the Gibbs weight is bounded at fixed L after the energy shift, and the symmetrized derivative is integrable by the short estimate. Thus no collision boundary term remains, including in dimension one.

The absolute divergence sum has expectation bounded by $C/R$. Each coefficient $M_{ij}$ is a linear statistic with test gradient $O(R^{-d-1})$. The gradient of the linear statistic defining $A_j$ is uniformly bounded by $C R^{\alpha-d-2}$, since the absolute Fourier sum of the Hessian multiplier against the test is bounded by
$$CL^{-d}\sum_{0<|k|\le C/R}|k|^{2-\alpha}\le C R^{\alpha-d-2}.$$
This is where the strict upper bound on $\alpha$ matters. Multiplication by $\sum_a|u_i(x_a)|$ costs a bounded first moment. Consequently
$$\mathbb E|D_i M|\le C R^{-d-1},\qquad \mathbb E|D_i A|\le C R^{-s-2}.$$

Take a smooth cutoff $\theta(M)$ between zero and one, one for Frobenius norm at most $1/4$, zero above $1/2$. In (6) use $Q_i=\theta(M) A_i/\sqrt{t^2+|A|^2}$, $t>0$, and sum over i. On the support of the cutoff $A\cdot(I+M)A\ge |A|^2/2$. Using (3) and the derivative bounds gives
$$
\mathbb E\left[\theta(M)\frac{|A|^2}{\sqrt{t^2+|A|^2}}\right]
\le C\left(R^{-1}+t^{-1}R^{-s-2}\right).\tag{7}
$$
In particular
$$\Pr(|A|\ge t)\le C\big[R^{-\alpha}+1/(Rt)+R^{-s-2}/t^2\big].\tag{8}$$
No second moment bound on the uncut coarse force is used.

Apply (8) to the scaled derivatives of the field with cutoff $\chi(Rk)$ through order m at zero, adding the corresponding profiles to the list. For $t=R^{-\epsilon}$ with $0<\epsilon<\min(1,(s+2)/2)$ the probabilities are dyadically summable. To upgrade to the supremum of G over a fixed compact box, use Taylor's formula on the box. Each derivative of order $m+1$ has variance at most $C R^{\alpha-2m-4}$ by the same spectral argument as (5), and higher derivatives gain successive factors $R^{-2}$. Sobolev embedding on an enlarged fixed box and Markov's inequality make the remainder summably small, reducing $\epsilon$ if necessary. Hence for every fixed compact box K there are positive $\epsilon,\delta$ such that
$$\Pr(\|G_R\|_{\infty,K}>C_K R^{-\epsilon})\le C_K R^{-\delta}.\tag{9}$$
The notation $G_R$ here denotes the full discrepancy force with the specified low cutoff. All bounds hold uniformly for sufficiently large L at each R.

## 5. Passage to an exterior law

The force difference $G_R-G_{2R}$ is convolution against a Schwartz function, with frequency away from zero. For fixed R it passes in law on compact sets to the limit process by local convergence, with Schwartz tails controlled in expectation by intensity, also for derivatives. Equation (9) and the open-event bound for weak convergence transfer the dyadically summable probability bound for these differences. Removing the inside particles changes the difference by at most $C_K n R^{\alpha-d-2}$ on the box: the smooth annular force is odd and its derivative is $O(R^{\alpha-d-2})$. Borel–Cantelli and integration along straight segments now give uniform almost sure convergence of the exterior differences in Section 1. Each fixed $K_R$ decays faster than every power at infinity by Fourier integration by parts to sufficiently high order. Its local singularity is that of v, up to a smooth function. For example $K_1$ has the short-plus-smooth decomposition above and the dyadic changes are Schwartz. On the closed box the fixed exterior sum is continuous almost surely because there are no boundary points and the point set is locally finite. The same comparison of two cutoffs proves independence of the limit for any two fixed admissible profiles.

For clarity, consider the actual finite conditional Hamiltonian at fixed count n. Use periodized $K_R$ for the exterior term, with all inside particles removed. The omitted exterior low force is bounded by (9) plus $C_K n R^{-s-2}$, by oddness and the Hessian estimate. This error is an **exterior** function, so the bound in probability under the full law suffices for comparison of the conditional kernels. Inside-inside potential differences agree with those of v up to an error tending to zero in the successive limits $L\to\infty$, $R\to\infty$, modulo constants. Indeed the low kernel differs from a constant on bounded separations by $O_K(R^{-s-2})$ via the Hessian sum. For fixed R, periodized $K_R$ converges there to $K_R$ with uniformly small image errors. Finally $K_R-v$ differs from a constant there by $O_K(R^{-s-2})$ by the integral version of that estimate (subtract the value of the low kernel at zero with symmetric integration). This also handles the diagonal singularity by cancellation.

On bounded counts, a uniform log-weight error b after constant subtraction changes normalized probabilities by at most $e^{2b}-1$ in total variation. Counts are tight, and the probability of the exceptional exterior error tends to zero. For fixed R the truncated specification passes to the limit against bounded continuous local tests of exterior and interior and indicators of the count. One may first omit a thin boundary collar of exterior points on an event of probability cost at most its volume, then truncate the spatial tail by the uniform intensity estimate. On the remaining configurations all exterior terms converge uniformly on the box. The internal density with kernel v is integrable and has positive integral, since v is bounded below on bounded separations and finite off collisions. Normalization is thus continuous. Let R tend to infinity and use the almost sure uniform convergence just proved. This gives the claimed conditional identity, extended by the monotone class theorem. Smaller bounded Borel observation sets follow by disintegrating the box density again with the additional points fixed. The reference point and all additive constants drop out at fixed count.

The construction provides periodic bulk solutions and a smooth summation of potential differences. Neither ensemble equivalence nor uniqueness is used.

## Sources

- [PC-4060](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4060)
- [Lewin, Coulomb and Riesz gases](https://arxiv.org/abs/2202.09240)
- [Leblé, planar plasma DLR](https://arxiv.org/abs/2410.04958)
- [Pei, one-dimensional periodic limits](https://arxiv.org/abs/2609.28503)
- [Thoma, non-rigid Coulomb limits and the distinction between conditioning conventions](https://arxiv.org/abs/2303.11486)
- [Rigidity via optimal transport in dimension one](https://arxiv.org/abs/2510.17257)
