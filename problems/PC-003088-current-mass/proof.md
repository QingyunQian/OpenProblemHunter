# Conditional current-string criteria for diffusive width and Gaussian scaling

Conditional transport implication. The large-order hypothesis at fixed perturbation, and its joint small-momentum version for Gaussian scaling, remain unproved for the target physical regime.

## Revision and scope

### Attribution and separation of limits

The linear-mass spectral equivalence in (1)–(3) is the index-one string case of [Kasahara, Theorem 2](https://doi.org/10.4099/math1924.1.67). The variational argument below spells out its normalization here. We do not claim a new string Tauberian theorem. [Lunt et al.](https://arxiv.org/pdf/2504.18311v3), Theorem 3 and (88)–(90), and [Linz et al.](https://arxiv.org/pdf/2502.18095v1), (64), (72)–(75), are precedents for extracting transport from recursion data. The limited point here is to use cumulative string mass, carry it to an ordinary-time width, and formulate the distinct moving-scale hypothesis (5) on the momentum-dependent tail.

For example take an abstract string on integer points with masses $1+(-1)^n/2$ for $n>0$ and $m_0=1$. Its cumulative slope tends to one despite persistent alternation. Positive hoppings realizing it follow by setting $b_{2n+1}^2=1/m_n$, $b_{2n+2}^2=1/m_{n+1}$. For a family indexed by $k\ne0$, double just the masses between $\lceil1/k^2\rceil$ and $\lfloor2/k^2\rfloor$. Each fixed member still has asymptotic slope one and every fixed moment eventually agrees with the original string. Yet the left side of (5) tends to $y+\max(0,\min(y,2)-1)$ by summing the alternating sequence on that interval. This illustrates the missing uniformity at the recursion level. It is not a construction of a local spin Hamiltonian.

We take the **conditions forcing diffusion** alternative of [PC-3088](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3088). There is no hypothesis of a finite Green–Kubo integral, temporal decorrelation, spectral smoothness at zero frequency or stochastic quasiparticle decay. The condition is an asymptotic inequality/test on numbers obtained by finite-support commutators. It is sufficient, and could be hard to establish for a particular interaction. We also give a stronger version for the Gaussian hydrodynamic limit.

## 1. The test

Work in a translation-invariant one-dimensional finite-range spin Hamiltonian with finite local dimension and fixed bounded interactions, at infinite temperature and zero bias. Take an on-site traceless Hermitian component $q$ of the non-Abelian charge with $\chi=\langle q_0^2\rangle>0$ and conserved sum. A unit cell can be a ladder rung. Use the ordinary cut current, with $\dot q_x=j_{x-1}-j_x$, and remove its mean. For invariant interactions this local current is obtained by summing commutators of terms crossing a cut with the charge on one side. Termwise invariance can be obtained by averaging the interaction over a compact on-site symmetry.

Use the tracial per-cell inner product for translation sums of local operators, i.e. the sum over relative translations of connected equal-time overlaps. Quotient its null space. Let $J$ denote the translation sum of $j$, $K=(J,J)>0$ and $L=[H,\cdot]$. Start the normalized Lanczos recursion with $O_0=J/\sqrt K$. The diagonal vanishes by tracial spectral symmetry. Thus

$$
 b_{n+1}O_{n+1}=L O_n-b_nO_{n-1},\qquad b_0=0,
$$

with positive norms (assume no termination). Equivalently one may alternate Hermitian commutators with $i$ factors as in the exact arithmetic code. **All coefficients are computed after taking the thermodynamic limit at each fixed order.** Only finitely many elementary commutators and normalized traces are needed at each order.

Construct positive numbers

$$
 m_0=1,\quad m_n=\prod_{r=1}^n\frac{b_{2r-1}^2}{b_{2r}^2},\quad
 \ell_n=(m_n b_{2n+1}^2)^{-1},\quad x_n=\sum_{r<n}\ell_r,\quad
 M(x)=\sum_{x_n\le x}m_n .
$$

**Criterion.** Require $x_n\to\infty$ and

$$ M(x)/x\longrightarrow \rho,\qquad 0<\rho<\infty. \tag{1} $$

Then, with $C(x,t)=\langle q_x(t)q_0\rangle_c$,

$$
 \frac{1}{\chi}\sum_x x^2 C(x,t)=2Dt+o(t),\qquad
 D=\frac{K}{\chi\sqrt{\rho}} .
\tag{2}
$$

In particular the second-moment width grows as $t^{1/2}$. Any earlier $t^{2/3}$ regime at this fixed perturbation must cross over. The proof applies when integrability is broken in the charge sector and needs neither integrability nor an auxiliary sector carrying the charge. It does not assert that nonintegrability implies (1).

For an alternative sufficient test entirely in terms of successive local norms, it suffices that $b_n$ be bounded away from zero eventually,

$$
 \sum_n 1/b_{2n+1}=\infty,\qquad
 \sum_{n\ge1}\left|\log\frac{b_{2n-1}b_{2n+1}}{b_{2n}^2}\right|<\infty .
$$

Indeed $r_n=m_n b_{2n+1}$ then converges to a positive finite $r$ by taking ratios. Now $\ell_n=1/(r_n b_{2n+1})$ is bounded with divergent sum and $m_n/\ell_n=r_n^2$. Weighted averaging gives (1) with $\rho=r^2$. The more general criterion permits oscillations with no pointwise ratio limit, for example alternating masses 1 and 3 on a unit mesh. This last illustration is a Jacobi test case.

## 2. Current resolvent by an energy minimum

Let $\mu$ be the symmetric probability spectral measure of the normalized current. At any fixed order the moment limit follows by locality. The moment problem is determinate: iterating commutators with a fixed local density, the support interval grows at most linearly in the order, so the sum of term norms in the expansion is bounded by $C^{n+1}n!$ times a polynomial. The per-cell norm costs at most a further square root of the support length by clustering of the product trace. Thus the Carleman sum diverges. Equivalently, in the cyclic representation polynomials form a graph core for multiplication by frequency: the measure has an exponential moment in a neighborhood of zero, also after weighting by $1+\omega^2$, and a vector orthogonal to all polynomials in that weighted space has an analytic Fourier transform vanishing to all orders. The same measure describes the infinite-chain time correlation by locality of finite-time dynamics or convergence of the finite-volume measures by moments.

Set
$$ F(s)=\int\frac{s}{s^2+\omega^2}\,d\mu(\omega),\quad s>0.$$
For a vector $v$ with $v_0=1$, the infimum of $\|Lv\|^2+s^2\|v\|^2$ is $s/F(s)$ by the positive inverse matrix element formula. The odd part can be set to zero since $L$ changes parity. Put $v_{2n}=(-1)^n\sqrt{m_n}\,u_n$. The two terms of $Lv$ at index $2n+1$ then have the same prefactor with opposite signs. Consequently

$$
 \frac{s}{F(s)}=\inf_{u_0=1}\left\{\sum_{n\ge0}
 \frac{|u_{n+1}-u_n|^2}{\ell_n}+s^2\sum_{n\ge0}m_n|u_n|^2\right\}.
\tag{3}
$$

It suffices to use finitely supported trials by the core property. This is the discrete string formulation of a symmetric moment problem. We include the scaling argument since it is precisely a **cumulative** test.

Interpolate linearly at $y_n=sx_n$ and divide (3) by $s$. The derivative energy becomes $\int_0^\infty |u'|^2dy$, and the potential measure is $\nu_s=s\sum_n m_n\delta_{sx_n}$. By (1) these measures converge on compact intervals to $\rho\,dy$. For the upper bound sample a compactly supported smooth trial with $u(0)=1$. Interpolation cannot increase derivative energy by Cauchy–Schwarz. For the lower bound use near minimizers. Bounded derivative energy and the boundary value give local uniform boundedness and a uniform square-root modulus of continuity. On a diagonal subsequence take a local uniform limit, use lower semicontinuity of derivative energy and convergence of the potential on each compact interval, then exhaust the half-line. Thus

$$
 \lim_{s\downarrow0}\frac{1}{F(s)}
 =\inf_{u(0)=1}\int_0^\infty (|u'|^2+\rho|u|^2)dy=\sqrt{\rho}.
$$

The minimizer is $\exp(-\sqrt{\rho}y)$, approximable by cutoff trials. No interchange of a finite-chain zero-frequency limit with the thermodynamic limit was made.

## 3. Ordinary late times, not just Laplace averages

The conservation law and stationarity give $\partial_t^2 C(q_{\rm w},t)=-4\sin^2(q_{\rm w}/2) C_{jj}(q_{\rm w},t)$ in spatial Fourier variables. At each fixed time locality controls spatial derivatives at zero. The first time derivative of the density correlation vanishes initially by tracial cyclicity and commutation of on-site densities. Hence the normalized second moment equals

$$
 B(t)=\frac{2K}{\chi}\int\frac{1-\cos(t\omega)}{\omega^2}\,d\mu(\omega).
\tag{4}
$$

The integrand has its continuous value at zero. The mean displacement vanishes by the same initial and second-derivative identities. Real-space correlations need not be probabilities or monotone.

Push $t\,d\mu(\omega)$ to $x=t|\omega|$, weighting by $1/(1+x^2)$, and denote this finite measure by $\eta_t$. Its mass $F(1/t)$ tends to $c=1/\sqrt{\rho}$. For every $a>0$,

$$
 \int \frac{a(1+x^2)}{a^2+x^2}\,d\eta_t(x)=F(a/t)\longrightarrow c.
$$

On the compactified half-line these transforms including the constant determine a finite measure: their span has in its uniform closure constants and all resolvents $(a^2+x^2)^{-1}$ by subtraction and continuity. Products follow by partial fractions and limits, and the algebra separates points. The unique limit is $(2c/\pi)dx/(1+x^2)$ with no atom at infinity. This also gives tail tightness, so the bounded kernel $(1+x^2)(1-\cos x)/x^2$ is an admissible test despite oscillation at infinity. Applying it to (4) and using $\int_0^\infty(1-\cos x)x^{-2}dx=\pi/2$ proves (2).

## 4. A stronger microscopic test for Gaussian spreading

For models with spatial reflection taking the charge to itself, repeat the recursion at nonzero wave number $k$, starting with the **density** normalized by $\sqrt\chi$. Use Fourier-weighted translation sums. The spectral measure is even by reflection and the tracial interchange of the two eigenstates. The first squared coefficient is $4\sin^2(k/2)K(k)/\chi$, with $K(k)$ the equal-time current structure factor and $K(k)\to K$. Delete the first Jacobi site and construct $m_n(k),x_n(k)$ by the previous rules using the remaining hopping list starting at the original second hopping. Assume infinite strings with divergent total length. This is a projected-current recursion.

An additional sufficient condition is, for each $y>0$,

$$
 k^2 \sum_{k^2 x_n(k)\le y}m_n(k)\ \longrightarrow\ \rho y .
\tag{5}
$$

It follows, for instance, from uniform cumulative convergence in a punctured neighborhood of zero. All entries again use local nested commutators. At $s=a k^2$ the compact-interval proof of (3) gives $F_{\rm tail}(k,s)\to1/\sqrt\rho$. The exact first Schur complement for the normalized density Laplace transform is

$$
 \widehat C_{\rm norm}(k,s)=\left[s+4\sin^2(k/2)K(k)F_{\rm tail}(k,s)/\chi\right]^{-1}.
$$

Thus $k^2\widehat C_{\rm norm}(k,a k^2)\to 1/(a+D)$. The density spectral probability measures rescaled to frequency divided by $k^2$ have limiting transforms $\int a/(a^2+x^2)\,dP=1/(a+D)$. These specify the symmetric Cauchy law of width $D$, including its full unit mass by taking $a\to\infty$ after multiplying by $a$. The same compactness and uniqueness argument applies. Taking characteristic functions gives

$$
 \lim_{\delta\to0}C_{\rm norm}(\delta p,t/\delta^2)=e^{-Dp^2|t|}
$$

for fixed $p,t$, with the zero mode fixed by conservation. This is the diffusive Gaussian scaling limit in Fourier variables. Only (1) is needed for the width. A width alone would not establish this stronger limit.

## 5. Use and limitations

For the $SU(2)$ chain with Pauli exchange strengths $(1)$ and $(3,1)$ at ranges one and two, the scripts compute the first six squared hoppings exactly. With $q=Z$ the latter current has $K=104$, $b_1^2=536/13$ and $b_2^2=528028/871$. A dense ring checks the first two current moments independently. The finite coefficients do **not** certify the infinite tail for either chain. No unconditional claim for the perturbed Heisenberg chain, or universal coupling exponent for its crossover time, is made. The criterion is to be applied at each fixed nonzero coupling. It need not hold uniformly as integrability is approached.

[Hubbard spin transport](https://arxiv.org/abs/2306.11540) and [perturbed chain and ladder results](https://arxiv.org/abs/2501.08866) motivate the problem. [Recursion estimates for diffusion](https://arxiv.org/abs/2312.02656) and [Green-function approximation and product formulas](https://arxiv.org/abs/2505.00089) precede this work. The connection to strings is classical, see [Keich](https://www.cs.cornell.edu/~keich/papers/strings_CPAM.pdf) and [spectral asymptotics of canonical systems](https://arxiv.org/abs/1412.0277). We use that framework to obtain a cumulative commutator condition, an ordinary-time second-moment implication without a monotonicity hypothesis, and the projected finite-wave-number test (5).

### Additional sources for the revision

[Kasahara](https://doi.org/10.4099/math1924.1.67) · [Lunt et al.](https://arxiv.org/pdf/2504.18311v3) · [Linz et al.](https://arxiv.org/pdf/2502.18095v1)
