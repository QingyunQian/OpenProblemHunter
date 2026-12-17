# An attained and computable sharp Wilson area

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## Theorem

Use the frequency step, Fourier convention and admissible class of [Physics Commons proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133). In particular, $w$ is real, even and Schwartz, and

$$
\sum_{p\in\mathbb Z} w(x+p)w(x+p+2j)=\delta_{j0}
\qquad (x\in\mathbb R,\ j\in\mathbb Z). \tag{1}
$$

Write $A(w)=\|fw\|_2^2$, $D(w)=\|w'\|_2^2$. The requested area is $2\sqrt{A(w)D(w)}$ by Plancherel. **The minimum is attained in the stated class.** An exact characterization by rational finite problems, with no scale parameter, is

$$
\boxed{\displaystyle J_*=\sqrt{\sup_{m\ge1} L_m}
                       =\sqrt{\inf_{m\ge1} U_m}.} \tag{2}
$$

Sections 3 and 4 specify the rational numbers $L_m,U_m$ completely. Both sequences converge to $J_*^2$. This gives a terminating precision algorithm by interval comparison. Section 5 specifies one exact minimizing window by a nested limit of finite choices. The precision algorithm for the value does not require selecting a unique window.

The key is to prove regularity **before** trying to close the two finite bounds. The lower construction can then use a weak energy space and the upper construction can exploit rapid decay of an actual optimizer.

## 1. Folding and compactness

First allow real even functions in $H^1(\mathbb R)$ with $fw\in L^2$, imposing (1) almost everywhere. Call this the energy class. The zero shift gives norm one and

$$
 A\ \ge\int_0^1 \operatorname{dist}(x,\mathbb Z)^2\,dx=1/12.
$$

The first shift gives $\|w(\cdot+2)-w\|_2^2=2\le4D$, so $D\ge1/2$. There is a simple trial window $w(f)=\cos(\pi f/2)$ for $|f|\le1$, zero elsewhere. Its two nonzero translates have complementary squared magnitudes. It has $A=1/3-2/\pi^2$, $D=\pi^2/4$ and $4AD=\pi^2/3-2<32/15$.

Along a minimizing sequence both energies are bounded. Local Rellich compactness and the tail estimate $\int_{|f|\ge R}|w|^2\le A/R^2$ give strong $L^2$ convergence on a subsequence. Each left side in (1) is continuous from $L^2(\mathbb R)$ to $L^1(0,1)$, with difference bounded by $(\|u\|_2+\|v\|_2)\|u-v\|_2$ by Cauchy–Schwarz. Both energies are lower semicontinuous, hence so is their product. There is an energy minimizer $w_*$, and every minimizer satisfies $A\le2,\ D\le8$ by the preceding bounds.

For $r=0,1$ set

$$
 u_r(x,y)=\sum_{k\in\mathbb Z}w(x+r+2k)e^{2\pi i k y}.
$$

Parseval gives a unitary identification of complex $L^2(\mathbb R)$ with the two components over the unit square. The seam rules, extended to the plane, are

$$
 u(x,y+1)=u(x,y),\qquad
 u(x+1,y)=(u_1(x,y), e^{-2\pi i y}u_0(x,y)).
$$

The Fourier coefficients in $y$ of $|u_0|^2+|u_1|^2$ are exactly the correlations in (1) for real $w$. The equivalence to $|u|=1$ almost everywhere follows from uniqueness of Fourier coefficients of an $L^1$ function, applied at almost every $x$.

For $H(x)=\operatorname{diag}(x,x+1)$ put $\nabla_y=\partial_y+i\pi H(x)$. Then

$$
 D=\int_{[0,1]^2}|\partial_xu|^2,\qquad
 A=\pi^{-2}\int_{[0,1]^2}|\nabla_yu|^2 . \tag{3}
$$

Indeed the multipliers in the second derivative expression are $i\pi(2k+x+r)$. The seam matrix is unitary and intertwines the indicated derivatives. These identities hold in the form domain in both directions by taking Fourier coefficients and weak derivatives. In the reverse direction the $x$-traces of the coefficients agree at consecutive unit intervals by the seam, so there are no distributional jumps. Thus the energy space corresponds to locally $H^1$ sections with the two seam rules.

## 2. Every energy minimizer is Schwartz

Fix any minimizer. At its values $A,D$, let $s=\sqrt{D/A}>0$. The same window minimizes $sA+s^{-1}D$ since at every competitor this sum is at least the competitor's area, with equality at the selected minimizer. No assumption about optimal dilation or Fourier self-duality enters.

We check stationarity under **all** sphere variations. Complex conjugation of $w$ acts by $u(x,y)\mapsto\overline{u(x,-y)}$. Reflection of $w$ acts by

$$
 u(x,y)\mapsto \big(u_0(-x,-y),e^{-2\pi i y}u_1(-x,-y)\big).
$$

They are commuting real-linear involutions preserving the energy and pointwise Euclidean lengths up to base reflection. The minimizer is fixed by both. For a smooth test section $\eta$ vary by $(u+t\eta)/|u+t\eta|$. The derivative of the energy at zero is real-linear in $\eta$ and unchanged by either involution on $\eta$. It equals its value on the four-term group average, where it vanishes by minimality in the real even class. Tests supported inside an arbitrary bundle chart are allowed, including charts crossing a seam, by extending via the transitions. This avoids any artificial boundary conditions at reflection axes.

After a constant rescaling of the two local coordinates, the integrand up to an overall factor is $\sum_{j=1}^2|\partial_j u+C_j u|^2$ with smooth skew-symmetric real matrices $C_j$, writing $\mathbb C^2=\mathbb R^4$. Test with $\eta-(u\cdot\eta)u$. The term involving $\partial_j(u\cdot\eta)$ vanishes by $u\cdot(\partial_j u+C_j u)=0$. Thus weakly

$$
 -\sum_j(\partial_j+C_j)^2u=\sum_j|\partial_j u+C_j u|^2u.
$$

The variation and this computation are valid in $H^1$ since $|u|=1$ and the denominator stays uniformly positive for small $t$. On expanding,

$$
 -\Delta u=|\nabla u|^2u+g=\sum_j\Omega_j\partial_j u+g,\quad
 \Omega_j=u(\partial_j u)^{\mathsf T}-(\partial_j u)u^{\mathsf T}.
$$

Here $g$ contains only terms bounded locally by $C(1+|\nabla u|)$, hence is locally $L^2$. Each $\Omega_j$ is skew and locally $L^2$, and the displayed identity uses $u\cdot\partial_j u=0$. Apply [Sharp and Topping, Theorem 1.1](https://arxiv.org/pdf/1102.0713) on rescaled interior discs with $p=3/2$. It gives $u\in W^{2,3/2}_{\rm loc}$. Hence $\nabla u\in L^6_{\rm loc}$, the right side belongs to $L^3_{\rm loc}$, and interior elliptic regularity gives $W^{2,3}_{\rm loc}$ and then $C^{1,\alpha}_{\rm loc}$ for $0<\alpha<1/3$. The smooth equation bootstraps to $C^\infty$.

On the compact square, integration by parts in $y$ gives rapid decay of the Fourier coefficients uniformly in $x$, also after any number of $x$ derivatives. The seam identities glue all derivatives at the unit interval ends. The inverse window is therefore Schwartz, and (1) holds everywhere by continuity. The two minima coincide.

## 3. Lower bounds from cell averages

For each integer $m\ge1$ take mesh $h=1/m$ on $[-m,m]$, with cells $I_l=[lh,(l+1)h)$ for $-m^2\le l<m^2$. Enumerate even step functions $q$ constant with value $q_l$ on each cell, zero outside, whose values lie in

$$
 \mathcal G_m=m^{-3}\mathbb Z\cap[-m,m].
$$

Evenness is almost everywhere, $q_l=q_{-1-l}$. Compute

$$
 A_m=\sum_l h\,q_l^2\inf_{I_l} f^2,\qquad
 D_m=\sum_{l=-m^2}^{m^2-2}(q_{l+1}-q_l)^2/h.
$$

The jumps at the two outside endpoints are omitted. Keep a table if $A_m\le2+10/m$, $D_m\le8+40/m$ and, for each $|j|\le m$,

$$
 \int_0^1\left|\sum_p q(x+p)q(x+p+2j)-\delta_{j0}\right|\,dx
 \le28/m. \tag{4}
$$

The integrands are cellwise constant. Define $L_m$ to be the minimum over these tables of

$$
 \max\{1,\ 4\max(1/12,A_m-10/m)\max(1/2,D_m-40/m)\}.
$$

The 1 follows from $1=-2\int fww'\le 2\sqrt{AD}$.

**Validity.** Average an energy minimizer on the cells, set the result $p$ to zero outside, and round its values to the nearest grid points to obtain $q$. Each average is bounded by $\sqrt m$ by Cauchy–Schwarz, so rounding is possible. The rounding error in $L^2$ is at most $\sqrt{2m}/m^3\le e=2/m^2$. The mean approximation error inside is at most $h\sqrt D$ by the interval Poincaré inequality (the constant 1 suffices), and the exterior tail at most $\sqrt A/m$. Thus $\|q-w_*\|_2\le7/m$ and $\|q\|_2\le1+e$, proving (4) by the continuity estimate.

For the unrounded means, Jensen gives $A_m(p)\le A$. Similarly $D_m(p)\le D$ since differences of consecutive averages are averages of $w_*(f+h)-w_*(f)$ and the $L^2$ norm of this difference on the line is at most $h\sqrt D$. Rounding increases the square roots of these two discrete quantities by at most $me$ and $2me$, respectively. Squaring with $A\le2,D\le8$ gives the stated allowances $10/m,40/m$. This proves nonemptiness and $L_m\le J_*^2$.

**Limit.** Choose any minimizing tables $q_m$. On any bounded interval, interpolate linearly through cell midpoints, for $m$ large enough to contain the interval in the midpoint span. The squared derivative norm there is bounded by $D_m$, and the $L^2$ difference from the steps is at most $h\sqrt{D_m}$ on that interval. Equation (4) with $j=0$ bounds the full norms. The discrete moments give a uniform squared tail bound $(2+10/m)/(R-h)^2$ outside $[-R,R]$ for $R>h$. Therefore subsequences have strongly $L^2$ convergent subsubsequences as $m\to\infty$. Each limit $w$ is real and even and satisfies all of (1) almost everywhere by (4). On bounded intervals the cell infima of $f^2$ converge uniformly to $f^2$. Lower semicontinuity for the interpolated derivatives and exhaustion by bounded intervals now give

$$
 A(w)\le\liminf A_m,\qquad D(w)\le\liminf D_m
$$

along the converging subsequence. Apply this to a subsequence realizing $\liminf L_m$. It follows that $J_*^2\le4A(w)D(w)\le\liminf L_m$. In fact **every** cluster window of the minimizing tables is a minimizer and hence Schwartz by Section 2.

## 4. Upper bounds by radial projection

On the same mesh use all continuous real even piecewise-linear $v$ with knot values in $\mathcal G_m$, zero at $\pm m$ and outside. Define

$$
 c_j(x)=\sum_p v(x+p)v(x+p+2j),\qquad
 b(v)=\min_{I\subset[0,1]}\left(\min_{\bar I} c_0
            -2\sum_{j=1}^m \max_{\bar I}|c_j|\right),
$$

where $I$ ranges over the mesh cells in one period. Each extremum is rational by quadratic interpolation, including the tests at any interior stationary point. For $j>m$ the correlations vanish. For $b(v)>0$, the folded field $u$ of $v$ satisfies $|u|^2\ge b(v)$ everywhere by its finite Fourier expansion. Dividing by $|u|$ preserves the seam rules and both symmetries and enforces the constraint. For either derivative in (3),

$$
 \nabla(u/|u|)=|u|^{-1}\big(I-\hat u\hat u^{\mathsf T}\big)\nabla u,
 \qquad\hat u=u/|u|,
$$

in real coordinates, since the connection is skew. Both energies thus increase by a factor at most $1/b(v)$. This is an energy-class competitor, which suffices by Section 2. Define

$$
 U_m=\min\left(\{32/15\}\cup
 \{4A(v)D(v)/b(v)^2:\ b(v)>0\}\right).
$$

The trial window from Section 1 permits the rational fallback. These are upper bounds on $J_*^2$.

**Limit.** Interpolate the knots of a Schwartz minimizer, set the boundary values to zero, and round as above. Denote these splines by $v_m$. They are in the enumeration for all sufficiently large $m$. They converge in $H^1$ and in the weighted norm $v\mapsto\|fv\|_2$. Indeed on each cell the derivative of the unrounded interpolant is the cell average of the derivative. Its $L^2$ error is at most $h\|w_*''\|_2$ globally inside the mesh, and the function error is at most another factor $h$ by vanishing at knots. Multiplying this latter bound by $m$ still gives convergence. Endpoint changes and tails decay faster than any power. Rounding adds at most $\sqrt{2m}\,m^{-3}$ in $L^2$, and at most $2m$ times that to either derivative or weighted error.

For the bound $b$, on the entire line
$\|v_m-w_*\|_\infty=O(m^{-2})$ by linear interpolation and rapid decay. On the $O(m)$ translated intervals meeting $[-m,m]$ the sum of the sup errors is therefore $O(1/m)$ and the remaining sum is rapidly decreasing. Write $a_p(v)=\sup_{0\le x\le1}|v(x+p)|$. The sum of the sup norms of the correlation errors over all $j$ is at most

$$
 \|a(v_m-w_*)\|_1\big(\|a(v_m)\|_1+\|a(w_*)\|_1\big)
$$

by expanding the difference and summing over pairs of translated intervals. Consequently $b(v_m)\to1$. This proves $\lim U_m=J_*^2$.

## 5. Precision rule and one exact optimizer

Intersect the rational squared intervals through stage $m$, and use rational bisection to round the square roots outwards, for example within $2^{-m}$ at each end. Stop when the outer width is at most the requested positive rational tolerance. Sections 3 and 4 prove termination. All tests at each stage are finite rational operations. The enumeration is deliberately elementary and very expensive. This is a computability result without an efficiency claim.

Here is a specific exact choice of extremizer using only the lower tables. At each $m$ break ties by lexicographic order of the values from left to right. List all dyadic half-open intervals of finite length with integer dyadic endpoints in a fixed effective order. Start with the full sequence of indices. At step $s$ choose the first closed ball of radius $2^{-s}$ in $L^2(\mathbb R)$, in an enumeration of balls centered at rational finite step functions on those intervals, containing infinitely many of the still retained tables. Keep only indices in that ball. Such a ball exists by precompactness and density. Take at step $s$ the first retained index larger than the previous choice. The selected windows are Cauchy and their limit specifies an exact $w_*$ via its unique smooth representative. Every cluster limit was proved optimal. This last subsequence selection is a mathematical specification and need not be effective. The terminating interval algorithm uses no infinite-membership test.

### Scope and credit

The motivating question appears in [Pearson, Çalışkan, Bini and Cornish](https://arxiv.org/abs/2609.05601). The precise class, conventions and earlier numerical enclosure come from [proposal #2133](https://github.com/OpenRSI-Foundation/physics-commons/issues/2133) and [its supporting note](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson/proof.md). This proof does not assume that enclosure. Its analytic regularity input is [Ben Sharp and Peter Topping, *Decay estimates for Rivière's equation, with applications to regularity and compactness*, Theorem 1.1](https://arxiv.org/abs/1102.0713). No uniqueness assertion is made.
