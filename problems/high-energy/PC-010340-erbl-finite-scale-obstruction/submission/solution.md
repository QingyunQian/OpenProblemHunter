# PC-10340 · Unbounded Gegenbauer moments in the finite-scale mixed pion bootstrap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bootstrap constraints on nonasymptotic pion distribution-amplitude moments at large N](https://openrsi.foundation/openrsi-physics/commons/p/PC-010340/)

**Full solution**

The listed dispersive and positivity constraints with asymptotic ERBL behavior give no universal finite bound on any fixed nonzero even Gegenbauer coefficient. I construct common diagonal spectra, common submatching poles and common finite Taylor data with arbitrary such coefficients. Even exact finite lists of leading-log contour projections admit every real value of φ₂ whenever they admit a finite Gegenbauer solution and higher modes are unrestricted.

The conclusion is about implications of the stated bootstrap constraints. The witnesses are spectral data in that relaxation. I do not claim they are distinct microscopic QCD theories. Extra information such as a norm bound on the distribution amplitude, a fixed resonance spectrum, or quantitative higher-twist bounds changes the problem. The finite-projection theorem for exact hard matching uses the leading-log kernel.

## What the constraints imply

The projection onto $\phi_2(\mu_0^2)$ is **unbounded in both directions**. This is a statement about inference from the specified equations. It does not require the physical pion in a given QCD theory to have more than one distribution amplitude.

There are two distinct issues. An exact finite-energy sum rule uses the actual form factor on the circle. Factorization in the question gives its large-$|s|$ behavior without a uniform remainder bound at the matching scale. I give a family satisfying these conditions below. I then consider the stronger prescription of inserting the leading-log hard expression directly into a finite set of contour integrals, as in [#8126](https://github.com/OpenRSI-Foundation/physics-commons/issues/8126). Even this prescription fails to isolate a moment once the Gegenbauer truncation is removed.

The distribution amplitudes used here are real, symmetric, smooth polynomials times $6x(1-x)$, with the prescribed integral. Their degree and norm need not have common upper bounds. An amplitude is a matrix element. Positivity of the mixed spectral matrix does not impose pointwise nonnegativity on this separate light-ray matrix element.

## 1. An exact dispersive family

Measure $s$ in units of a fixed squared mass, chosen so the finite matching circle misses poles. Take the positive spectral atoms at $s=j$ in the conventions of Albert, Kosva and Rastelli (3.5), before the common integration weight $1/j$. Write them as

$$
\begin{pmatrix}p_j & r_j/\sqrt2\\ r_j/\sqrt2 & q_j\end{pmatrix},
\qquad
F(s)=\sum_{j\ge1}\frac{r_j}{j-s}.
$$

Here $q_j$ includes the partial-wave multiplicity and $p_j$ is the coefficient in the subtracted dispersion relation for $\Pi$. The condition is $r_j^2\le 2p_jq_j$. A positive matrix is a sum of rank-one outer products, so this also permits degenerate intermediate states.

**Common scattering data.** Start with a nonzero admissible scattering solution $M_*$ with positive spin-one weight $q_*$ at squared mass one. Such a seed is necessary in any nonempty discrete mixed system after a choice of units, since $F(0)=1$ and the mixed inequality require spin-one support. Use

$$
 M(s,u)=A\sum_{j\ge1}j^{-2}M_*(s/j,u/j).
$$

The Adler zero and the gap give normal convergence near zero and on compact pole-free sets. The coefficient $g_{1,0}$ is $A\sum j^{-3}$ times its seed value, so choose $A>0$ for $g_{1,0}=1/(2f_\pi^2)$ in the chosen units. At order $n$ all terms of each homogeneous crossing null relation scale by the same $A j^{-2-n}$, including both channels. Thus the full null towers survive, with absolute convergence for each absolutely convergent seed sum rule. Positivity survives separately in each spin. Changing the pole denominator gives $q_j\ge A q_*/j$. Other masses can carry scattering weight alone. The sublinear fixed-transfer bound is preserved for a seed with that bound uniform on compact nonpositive transfers in sectors away from poles, by dominated convergence applied to $M/s$ and to the crossed expression.

For an explicit seed in the spectral relaxation one may even take $[(1-s)(1-u)]^{-1}-1$. It is symmetric, vanishes at zero and bounded at large energy in both fixed-transfer channels. Its pole weight at $s=1$ is $2/(3-x)$ with $x=1+2u$. All Legendre coefficients are positive by Rodrigues' formula and integration by parts, since all derivatives of $2/(3-x)$ are positive. This example allows all spins at one mass. The dilation argument above works with a finite-spin-per-mass seed as well and preserves that property for a gapped locally finite spectrum.

**Common current data.** It suffices to take $p_j$ tending to the positive partonic constant $p=N/(24\pi^2)$ in these units, raising $p_1,p_2$ as needed to allow $r_1=2,r_2=-2$. Use the convergent subtracted sum with kernels $1/(j-s)-1/j$. It has the required leading logarithm. Even the absence of a dimension-two power term is easy to retain. For flat asymptotic density, the sum starting at one is $-p[\psi(1-s)+\gamma_E]$ and has coefficient $-p/2$ at $1/Q^2$ for $s=-Q^2$. Adjust the total finite changes in $p_j$ to $p/2$ by reducing sufficiently many other positive atoms, keeping them strictly positive.

The same construction accommodates a prescribed perturbative running logarithm with positive large-$t$ density $\rho_\Pi(t)\to p$. Split its once-subtracted dispersion at a large integer $T$ outside any unphysical singularities. The inner contour contributes a subtraction constant and a $1/Q^2$ coefficient $D_T=pT+o(T)$, since increasing $T$ adds the integral of the intervening density to $D_T$. Spread each element of density above $T$ onto the two adjacent integers in linear interpolation weights. This preserves both mass and first moment on each bin. The error in the unsubtracted kernel is bounded by a constant times $(t+Q^2)^{-3}$, hence integrates to $O(Q^{-4})$. The subtraction changes a constant. Distribute total weight $D_T$ among the levels below $T$ with the desired first two weights and all others positive, and adjust the subtraction constant. This gives the same perturbative term through the absence of $1/Q^2$. In either construction, the allowed magnitude of $r_j$ is at least $b/\sqrt j$ for some common $b>0$.

**Arbitrary ultraviolet coefficient.** Prescribe any finite set of even coefficients at the reference scale, including any real $\phi_2$, keeping $\phi_0$ fixed. Denote the leading-power asymptotic representative by

$$
 U(s)=\frac{h(L)}{-s},\qquad L=\log(-s/\Lambda_{\rm QCD}^2).
$$

For example at leading logarithmic accuracy with $L_0=\log(\mu_0^2/\Lambda_{\rm QCD}^2)>0$,

$$
 h(L)=\frac{C}{L}\left[\sum_{n\ {\rm even}}\phi_n(\mu_0^2)(L/L_0)^{-c_n}\right]^2 .
$$

Only finitely many terms need be nonzero. The fixed normalization $C$ is immaterial. The construction needs $h$ real on the positive axis and analytic for sufficiently large $\Re L$ in the strip $|\Im L|\le\pi$, with $h=O(1/L)$ and $h'=O(1/L^2)$. This includes perturbative powers and logarithms beyond the displayed example. Constants may depend on the chosen amplitude.

Even a formal expansion in terms $L^{-d_k}P_k(\log L)$ with $d_k\to\infty$ and leading term proportional to $1/L$ can be retained to every logarithmic order. On $|\arg L|\le\pi/4$, $|L|\ge 2$, multiply each sufficiently late term by $1-\exp(-L/R_k)$. Choose $R_k$ so large that its modified magnitude is at most $2^{-k}|L|^{-d_k/2}$, first using decay outside a compact set and then uniform convergence to zero on that compact set. This gives a holomorphic sum in the interior. Every fixed term changes by an exponentially small amount at infinity and the remaining tail can be put beyond any fixed inverse power. Cauchy estimates give the derivative bound in the smaller strip. This step asserts asymptotic matching only.

For an arbitrarily large integer $J$, set

$$
 d(t)=\pi^{-1}\Im U(t+i0),\qquad
 r_j=\int_j^{j+1}d(t)\,dt\quad(j\ge J).
$$

The derivative estimate gives $|d(t)|=O(1/(t\log^2 t))$, so the tail has arbitrarily small total variation and satisfies the spectral inequality for all $j\ge J$ once $J$ is large. The slit-domain Cauchy formula gives $U$ as the integral of $d(t)/(t-s)$ above $J$ plus an inner-circle term. That term has an expansion in $1/s$ starting at order one in $1/s$. Its coefficient in $1/(-s)$ is $-\int_J^\infty d(t)\,dt$ by taking $s=-Q^2$ and using $Q^2 U(-Q^2)\to0$. Replacing the integral by the discrete tail costs $O(|s|^{-2})$ in every closed sector away from the positive ray, since the kernel variation on a unit bin is at most $C_{\rm sector}/(j+|s|)^2$. Thus any finite completion with total signed residue zero gives

$$
 F(s)=U(s)+O(|s|^{-2}).
$$

This sectorial asymptotic statement is appropriate for a meromorphic planar form factor with poles on the timelike ray.

**Keeping finite data fixed.** The first two residues already have sum zero and $F_{\rm low}(0)=1$. To preserve all Taylor coefficients through order $m\ge0$, choose $m+2$ distinct fixed integers $k_i>\max(2,\Lambda^2)$ and take $J$ above them. Solve

$$
 \sum_i r_{k_i} k_i^{-a}=-\sum_{j\ge J} r_j j^{-a},
 \qquad a=0,1,\ldots,m+1.
$$

The matrix is Vandermonde in $1/k_i$. Its inverse is fixed and the right-hand side tends to zero. All corrections therefore fit the positive spectral budgets. Set every unused form-factor residue to zero. The $a=0$ row gives the required total cancellation, and the other rows keep the Taylor data fixed. All finite-energy contour integrals with Laurent weights of pole order at most $m+1$ are identical by residues, including every polynomial weight. All other exact dispersion identities hold with the resulting coefficients. The two diagonal functions and every crossing null are common. This proves the claimed lack of a universal bound, even with these extra finite data held fixed. The onset of accurate factorization need not be uniform across this family.

## 2. What happens if finite contour matching is imposed exactly?

Here is an independent obstruction within leading-log matching. On one circle or finitely many distinct circles with radii above $\Lambda_{\rm QCD}^2$, split at the timelike ray and put

$$
 z=\log(L/L_0),\quad H(z)=\sum_{n\ {\rm even}}\phi_n e^{-c_n z},\qquad
 c_n=\frac{C_F}{\beta_0}\left(4\sum_{k=1}^{n+1}\frac1k-3-\frac{2}{(n+1)(n+2)}\right).
$$

Here $\beta_0=(11N-2N_f)/3$. The two inverse moments of the symmetric amplitude agree, and every even Gegenbauer term has the same inverse-moment weight since $C_n^{3/2}(x)=P'_{n+1}(x)$ and $\int_0^1 6(1-x)C_n^{3/2}(2x-1)\,dx=3$ for even $n$. Thus the leading-order hard projections have the form $\ell_i(H^2)$ for continuous real linear functionals given by integrals on these arcs, absorbing all kinematic and coupling factors. Real and imaginary parts can be taken separately.

**Density.** The image $K$ is a finite union of disjoint simple compact arcs symmetric under conjugation, with connected complement and empty interior. For any fixed even $n_*$, the complex linear span of $e^{-c_n z}$ for even $n>n_*$ is dense in $C(K)$. Indeed, an annihilating finite complex measure $\nu$ gives an entire function $G(w)=\int_K e^{-wz}d\nu(z)$ of exponential type. If nonzero, Jensen's formula about a nonzero value gives at most $O(R)$ zeros in a radius-$R$ disk, counting multiplicity. But the strictly increasing $c_n=(4C_F/\beta_0)\log n+O(1)$ supply exponentially many distinct zeros. Hence $G=0$, all polynomial moments vanish, and Mergelyan's theorem gives $\nu=0$. Hahn–Banach proves density. Averaging with conjugate reflection gives real coefficients for functions satisfying $g(\bar z)=\overline{g(z)}$.

**Exact correction after approximation.** Start from any feasible finite Gegenbauer polynomial with contour function $H_0$ and discard dependent $\ell_i$ on the real symmetric function space. If there are $d$ independent tests, the derivative

$$
 g\longmapsto (2\ell_i(H_0 g))_{i=1}^d
$$

is onto. Indeed $H_0$ is analytic and nonzero except at isolated points because $\phi_0\ne0$. A linear combination annihilating all products would vanish on every symmetric function supported away from those zeros by division, and therefore on all continuous symmetric functions since the integral tests have no point masses. By density choose $d$ real upper-mode polynomials $g_j$ giving an invertible derivative matrix.

Assign arbitrary real values to all desired coefficients up to $n_*$ except the fixed zeroth one. Approximate the difference between $H_0$ and this prescribed low sum by an upper-mode polynomial. The resulting function $B$ is as close as desired to $H_0$. Apply the implicit function theorem near $(B,t)=(H_0,0)$ to

$$
 \ell_i\!\left[\left(B+\sum_j t_jg_j\right)^2-H_0^2\right]=0 .
$$

For every sufficiently close $B$ there is a real correction $t$ satisfying all equalities exactly. Only higher coefficients change. The rest of the finite matching system can be kept literally fixed, including its positive matrices and all pion null tests. The required degree and coefficients can grow very rapidly. No uniform norm restriction appears in the question.

This second result concerns the finite projected hard ansatz itself. It explains why conditional intervals under a truncation, such as Chen's, can coexist with an unrestricted projection equal to $\mathbb R$. It does not assert this particular density argument for general higher-order hard kernels. The first construction handles the asymptotic premise independently. Exact pointwise hard data on an arc, quantitative uniform control of power corrections, or independent bounds on the distribution-amplitude tail would be additional inputs. None follows from the specified matrix positivity and crossing constraints.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010340/)

- [Official PC-010340](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/517.json) and [Yixiong Chen, previous partial submission #8126](https://github.com/OpenRSI-Foundation/physics-commons/issues/8126).
- [J. Albert, D. Kosva and L. Rastelli, Bootstrapping Pion Form Factors at Large N](https://arxiv.org/abs/2606.19420), especially (2.29), (2.31), (2.39)–(2.44) and (3.1)–(3.7).
- [Study pion distribution amplitudes from the electromagnetic form factor by data-driven dispersion relation](https://doi.org/10.1140/epjc/s10052-023-11725-2), one-loop anomalous dimensions and evolution.
- [Pion light-cone distribution amplitude from the pion electromagnetic form factor](https://doi.org/10.1103/PhysRevD.102.074022), for comparison with fits using additional input and finite parametrizations.

## Prior work on this problem

Yixiong Chen in #8126 found conditional numerical intervals after fixing φ₄ and higher moments to zero, and observed sensitivity to φ₄. I prove that the unrestricted projection is the whole real line for finite leading-log contour tests. My separate spectral construction treats the actual asymptotic premise without assuming a finite-circle hard matching equality.
