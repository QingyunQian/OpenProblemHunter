# Two fixed-field regimes for the full overlap

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

Use the [PC-90202 model](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992). Let $D=2d$, $N=L^d$, $a(x)=I_1(x)/I_0(x)$ with $I_j$ the modified Bessel functions, and $c_D=(D-1)^3-(D-2)$. For the **strictly uniform** external field the following two assertions hold.

1. At every finite $\beta>0$, if $h\ge2D$ then $\mathbb E|Q_L|^2\le C(\beta,h,D)/N$. Section 1 gives a test that can also reach below $2D$ at finite temperature.
2. For every $h>0$, if $c_D a(\beta)^3<1$ then
$$
 \mathbb E|Q_L|^2 \le \frac{1}{N}
 \left[1+\frac{D a(\beta)(1+(D-1)a(\beta)+(D-1)^2 a(\beta)^2)}
 {1-c_Da(\beta)^3}\right].
$$

The second estimate even permits an arbitrary normalized law of the field replica given the bonds, provided the two replicas remain conditionally independent. Neither argument introduces any amplitude noise.

## 1. Strong field via single-spin transport

For this part use [Zhang and Cui's gauge reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy/reduction.md). For clarity draw bonds $A$ and the normalized zero-field sample $\psi$ first. The joint law is invariant under arbitrary site shifts of $\psi$ and the corresponding differences added to $A$. This follows by a change of variables also in the zero-field partition function. Consequently $B_{ij}=A_{ij}-\psi_i+\psi_j$ is independent of the product Haar angles $\phi_i=-\psi_i$. Conditional on these variables the spins $s_i=e^{i(\theta_i-\psi_i)}$ have the normalized Gibbs law with bonds $B$ and local field vectors $h e^{i\phi_i}$. Their mean $M=N^{-1}\sum_i s_i$ is $Q_L$. All estimates here are uniform at fixed $B$.

### A circle estimate

Write $\mu_u(ds)\propto e^{u\cdot s}ds$ on the unit circle with normalized Haar reference. Use chord distance. For any real 1-Lipschitz $f$ and $x=|u|>0$ we claim
$$
 |\nabla_u\mu_u(f)|\le R(x)
 =\max\left\{\sqrt{a'(x)},\frac{\sqrt{1-I_0(x)^{-2}}}{x}\right\}<\frac1x .\tag{1}
$$
Rotate so $u=(x,0)$ and use the corresponding even and odd parts $f_e,f_o$ in the angle $\theta$. In the radial direction the derivative is $\operatorname{Cov}_{\mu_u}(f_e,\cos\theta)$, with $\operatorname{Var}_{\mu_u}\cos\theta=a'(x)$. In the transverse direction it is $\mu_u(f_o\sin\theta)=\mu_u(f_o')/x$ by integration by parts.

Here are details of the weighted Poincaré bound $\operatorname{Var}_{\mu_u}(f_e)\le\mu_u((f_e')^2)$. The even subspace gives the Neumann problem on $[0,\pi]$ for $-\partial_\theta^2+x\sin\theta\,\partial_\theta$. For any nonconstant Neumann eigenfunction, differentiation gives a nonzero Dirichlet eigenfunction for the same operator plus $x\cos\theta$ with the same eigenvalue. Multiplying this derivative by $e^{x\cos\theta/2}$ gives the ordinary Dirichlet operator
$$
 H=-\partial_\theta^2+x^2\sin^2\theta/4+x\cos\theta/2.
$$
With $v=\sin\theta\,e^{-x\cos\theta/6}$ one has $Hv/v=1+(2/9)x^2\sin^2\theta\ge1$. Indeed the form on a compactly supported $g$ equals $\int v^2|(g/v)'|^2+\int (Hv/v)|g|^2$. By density this bounds the Dirichlet spectrum below by one. The Neumann variational principle on the compact interval proves the desired inequality.

For the transverse term, $f_o'$ integrates to zero in Haar measure. Under $\mu_u$ it is therefore orthogonal to $p^{-1}$ for $p=e^{x\cos\theta}/I_0(x)$. The squared norm of the projection of the constant one onto that orthogonal complement is $1-I_0(x)^{-2}$ since $\mu_u(p^{-1})=1$, $\mu_u(p^{-2})=I_0(x)^2$. Cauchy–Schwarz in both directions proves the first bound in (1), using
$$
 \mu_u((f_e')^2)+\mu_u((f_o')^2)=\mu_u((f')^2)\le1 .
$$
The derivative is taken almost everywhere. Equivalently approximate the test by circular mollification.

To see strictness, $a'=1-a/x-a^2$ by integrating the derivative of $\sin\theta\,e^{x\cos\theta}$. Also $a'<a/x$ because $a/x$ is strictly decreasing. In the power series in $z=x^2/4$ it is the mean of $1/[2(j+1)]$ under weights proportional to $z^j/(j!)^2$. Its derivative in $\log z$ is the strictly negative covariance with $j$. Let $F=x^2a'$. Then $F'=F/x+a(1-2F)$ and $F<xa$. At a first contact with one from below we would have $xa>1$ and $F'=1/x-a<0$, a contradiction. The other term in (1) is strictly below $1/x$ at every finite positive $x$.

### A comparison of Gibbs laws

Suppose $h>D$ and put
$$
 \lambda=D\beta\max_{\beta(h-D)\le x\le\beta(h+D)}R(x).
$$
We need only $\lambda<1$. This holds for $h\ge2D$ including equality by continuity, compactness and (1). It also holds on a neighborhood of $2D$ at each fixed finite $\beta$. Given its neighbors, a spin is distributed as $\mu_u$ with $u$ equal to $\beta$ times its field plus the rotated neighboring spins, all inside the same factor $\beta$. The entire segment between two such conditional parameters lies in the ball of radius $\beta D$ about the local external parameter. Integrate (1) along the segment and use the dual formula for the 1-Wasserstein distance on a compact metric space. The expected chord distance under an optimal coupling of the conditionals is at most
$$
 (\lambda/D)\sum_{j\sim i}|s_j-s'_j| .
$$

Here is a direct comparison argument. First freeze one spin at site $i$ to two arbitrary values. Start a coupling of the two conditional Gibbs laws and repeatedly update an equally likely site other than $i$ using coupled single-site conditionals. Both marginals remain stationary. Let $R_*$ be the infimum expected sum of chord distances over couplings, including the frozen site. For a coupling with cost $R_*+\epsilon$ or less, one update decreases this cost in expectation by at least
$$
 \frac{(1-\lambda)R_*-2}{N-1}
$$
up to arbitrarily small coupling error, by summing the conditional bounds. The frozen-site distance is at most two and each neighbor is counted at most $D$ times. Taking $\epsilon\downarrow0$ gives $R_*\le2/(1-\lambda)$. The same proof compares Gibbs laws differing only in one external angle, now updating all $N$ sites and paying at most two at the changed site. In this version the denominator is $N$. Measurable approximate update couplings suffice, for instance by rounding both circles to a finite grid, solving the finite transport problem with a fixed tie break and sampling within each chosen cell. Rounding costs tend uniformly to zero.

At fixed angles let $\langle\cdot\rangle$ denote thermal expectation. The first comparison bounds the diameter of $\langle M\mid s_i\rangle$ by $2/[N(1-\lambda)]$. Hence
$$
 \left\langle |M-\langle M\rangle|^2\right\rangle
 =\frac1N\sum_i\left\langle(M-\langle M\rangle)\overline{s_i}\right\rangle
 \le\frac{2}{N(1-\lambda)}.
$$
The second comparison gives the same bound on the change of $\langle M\rangle$ under any single-angle resampling. Its angular expectation vanishes by common rotation. The independent resampling variance inequality applied to both real components now gives
$$
 \mathbb E_\phi\langle |M|^2\rangle
 \le\frac{2}{N(1-\lambda)}+\frac{2}{N(1-\lambda)^2}.
$$
Averaging $B$ proves the first assertion.

## 2. A high-temperature bound via the zero-field replica

Here we work directly at each original bond configuration $A$. Write $C_A(i,j)=\langle e^{i(\psi_i-\psi_j)}\rangle_{A,0}$, and $C_{\rm f}$ for its counterpart with every bond angle zero. A doubled-spin comparison gives $|C_A(i,j)|\le C_{\rm f}(i,j)$. Indeed take an independent ferromagnetic spin field $\xi$ and choose $\delta=\arg C_A(i,j)$, arbitrary at zero. In the numerator of the difference $|C_A|-C_{\rm f}$, substitute $\xi=u+v$, $\psi=u-v$. This surjective torus homomorphism preserves normalized Haar integration. Denote differences across an edge by subscripts. The product Boltzmann factor becomes
$$
 \prod_e\exp\{2\beta\cos(u_e-A_e/2)\cos(v_e+A_e/2)\},
$$
and the inserted observable is $2\sin(u_{ij}-\delta/2)\sin(v_{ij}+\delta/2)$. Expand all exponentials. Each pair of separate integrals is a negative square by $v\mapsto-u$. Absolute convergence and positivity of both partition functions give the comparison.

In the ferromagnet expand $\exp(\beta\cos\theta)=\sum_{j\in\mathbb Z}I_{|j|}(\beta)e^{ij\theta}$. Haar integration gives integer edge currents weighted by the product of their Bessel coefficients. The denominator sums divergence-free currents. In the numerator for distinct sites one unit flows from one endpoint to the other. There must be a simple directed path carrying positive flow in its direction, since otherwise the reachable set from the source violates flow balance. Select one deterministically and subtract one along it. The original current is recovered from this path and the resulting divergence-free current. Each used edge costs at most the factor $a(\beta)$, since
$$
 I_j(\beta)/I_{j-1}(\beta)\le I_1(\beta)/I_0(\beta),\qquad j\ge1 .
$$

For an elementary justification, the two-sided Bessel sequence is the convolution of $b_j=(\beta/2)^j/j!$ on $j\ge0$ (zero elsewhere) with its reversal. The Toeplitz matrix $(b_{i-j})$ has nonnegative ordered two-by-two minors by decreasing successive ratios and interval support. Transposition preserves this property and so does the product by the two-row Cauchy–Binet formula, first truncating the intermediate index and then taking limits. Adjacent minors give the needed log-concavity.

Thus the sum over target sites of $C_{\rm f}$ is bounded by the sum of $a(\beta)^{\text{length}}$ over all simple paths from the starting site, including the empty path. The first step has $D$ choices. Each subsequent three-step group has at most $c_D$ choices. Among the $(D-1)^3$ nonbacktracking choices, if the preceding step had direction $e$, the $D-2$ triples $(f,-e,-f)$ with $f$ perpendicular to $e$ return to an already visited vertex. This holds also on the periodic graph for $L=3$. Any remaining one or two steps have at most $D-1$ choices each. Summing the geometric series proves the displayed bound at the start because conditional independence and the unit modulus of the spins give
$$
 \mathbb E(|Q_L|^2\mid A)\le \frac1{N^2}\sum_{i,j}|C_A(i,j)|.
$$

## 3. A stronger finite certificate for the path sum

One may replace the elementary three-step count by the following exact bounds.

| dimension | sufficient interval for every positive field | states |
|---|---|---|
| 3 | $0<\beta\le 0.428104$ | 1832 |
| 4 | $0<\beta\le 0.296008$ | 3287 |

A simple path on the torus lifts to a simple path in $\mathbb Z^d$. Keep just the last seven directions of a walk, forbidding a new vertex equal to any of the eight vertices in this memory. This enlarges the set of walks, so a convergent bound suffices. Identify lists equivalent under signed permutations of the axes. The canonical form renames axes in order of first occurrence and makes their first signs positive. The transition matrix $T$ counts all allowed one-step extensions to each canonical successor, including multiplicities. The counts are independent of the representative by the lattice symmetry.

In [check.py](check.py), extensions tests all suffix displacements of the current path. A step is forbidden precisely when it is the negative of a suffix displacement of norm one. States are generated starting with the empty path and applying this test seven times before building the transition rows. With $w=T^{31}\mathbf1$ and $R=\max_i(Tw)_i/w_i$, we have $\min_i w_i>0$ and
$$
 T^k\mathbf1\le (\max_i w_i/\min_i w_i)R^k\mathbf1 .
$$
Thus the tail of the path series from length seven on is bounded by $D(D-1)^6 a^7(\max w/\min w)/(1-Ra)$ when $Ra<1$, with $a=a(\beta)$. Add the elementary nonbacktracking bounds for lengths below seven.

The [output](output.txt) reports the exact ratios and positive margins. For $0<x<1$ put $b_j=(x^2/4)^j/(j!)^2$. To upper bound $a(x)$, truncate the denominator $\sum b_j$ at 16, and in the numerator $\sum b_j x/(2(j+1))$ add to the same truncation its last term divided by $4\cdot17\cdot18-1$. This is an upper bound on the omitted tail by geometric summation. The check uses rational arithmetic at the stated endpoints. Monotonicity $a'=\operatorname{Var}_{\mu_u}\cos\theta>0$ covers all smaller inverse temperatures. These endpoints are sufficient conditions only.
