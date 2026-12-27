# PC-3824 · Exact long-time costs for reversed and forward Boltzmann histories

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The result

Work in the unit three-torus and $\mathbb R^3$ in velocity. Put $\mu=\epsilon^{-2}$, use the grand-canonical hard-sphere ensemble in the question and let $\pi_t=\mu^{-1}\sum_i\delta_{(x_i(t),v_i(t))}$. Use the Skorokhod $J_1$ path space of finite positive measures with weak convergence, taking right limits at collisions. Fix **any finite** $T$. Let $M$ denote the standard unit-mass global Maxwellian. The starting probability density $f_0$ is smooth with $\ell=\log(f_0/M)$ bounded and continuous. This includes the small spatial perturbations $M(v)(1+a(x))$ with mean-zero $a$ and $\|a\|_\infty<1$.

For a finite measure $\rho$ and positive density $u$ define
$H(\rho|u)=\int(\rho\log(\rho/u)-\rho+u)$
using the density of $\rho$, with value infinity for a singular part. Put

$$
B(\phi)=\sup_{0\le s\le T}H(\phi_s|M)-\langle\phi_0,\ell\rangle .
$$

1. For **every closed path set** $F$ one has
$$
\limsup_{\epsilon\to0}\mu^{-1}\log\mathbb P_{f_0}(\pi\in F)
\le -\inf_{\phi\in F\cap C} B(\phi),
\tag{1}
$$
where $C$ denotes continuous paths.

2. Call a positive density path regular here if it is continuous, piecewise classical in $(t,x)$ on finitely many time slabs, has constant mass and energy, and satisfies two-sided Gaussian bounds
$c e^{-C|v|^2}\le\phi\le C e^{-c|v|^2}$ with Gaussian upper bounds on $|\nabla_x\phi|+|D_t\phi|$ on the slabs. Write $D_t=\partial_t+v\cdot\nabla_x$. For the regular-path kinetic action $I$ specified below one has $I\ge B$. Equality holds **exactly** for the regular paths with some $\tau\in[0,T]$ satisfying

$$
D_t\phi=-Q(\phi,\phi)\quad (0<t<\tau),
\qquad D_t\phi=Q(\phi,\phi)\quad(\tau<t<T)
\tag{2}
$$

on the smooth pieces, with $Q$ the hard-sphere Boltzmann operator. For every such path the lower bound matches (1). More explicitly, for $U_\delta(\phi)$ a path ball of radius $\delta$,

$$
\lim_{\delta\downarrow0}\liminf_{\epsilon\to0}\mu^{-1}
\log\mathbb P_{f_0}(\pi\in U_\delta(\phi))
=\lim_{\delta\downarrow0}\limsup_{\epsilon\to0}\mu^{-1}
\log\mathbb P_{f_0}(\pi\in U_\delta(\phi))
=-I(\phi)=-H(\phi_\tau|M)+\langle\phi_0,\ell\rangle .
\tag{3}
$$

Thus every open set has the kinetic lower bound with the infimum restricted to (2). These include paths with positive dynamical cost over arbitrarily long intervals and an arbitrary choice of the turning time. The initial density in the microscopic law need not agree with the initial profile of the rare path. For paths with $I>B$, (1) can be strictly weaker than the desired upper bound. The full dynamical principle and the joint hydrodynamic limit remain open here.

## 1. Equilibrium estimates on the entire interval

Write $Z_u$ for the normalization with unnormalized density $\mu^N\prod_i u(z_i)/N!$ on the allowed configurations. For a fixed density $u$ of mass $m>0$ and bounded spatial marginal,

$$
\mu^{-1}\log Z_u\longrightarrow m.
\tag{4}
$$

The upper bound follows by dropping exclusion. For the lower bound take just $N=\lfloor m\mu\rfloor$. Under $N$ independent samples of $u/m$, insertion after $j$ samples succeeds with conditional probability at least $1-Cj\epsilon^3$. The total logarithmic loss is $O(N^2\epsilon^3)=o(\mu)$, and Stirling's formula proves (4).

The equilibrium law $\mathbb P_M$ is stationary by phase volume, energy and particle number conservation. We use two consequences.

* At any fixed $s$, for bounded continuous $h$, (4) yields
$$
\lim_{\epsilon\to0}\mu^{-1}\log\mathbb E_M e^{\mu\langle\pi_s,h\rangle}
=\int M(e^h-1).
\tag{5}
$$
Also $\sup_s\langle\pi_s,1+|v|^2\rangle$ has arbitrarily large exponential tail rate as the cutoff tends to infinity, by conservation and the same partition bound with a small positive multiple of $1+|v|^2$.

* For the bounded-Lipschitz distance $d$, let $w_\delta$ be the supremum of $d(\pi_t,\pi_s)$ over $|t-s|\le\delta$. For all $b>0$,
$$
\lim_{\delta\downarrow0}\limsup_{\epsilon\to0}
\mu^{-1}\log\mathbb P_M(w_\delta>b)=-\infty .
\tag{6}
$$
Indeed use Bodineau, Gallagher, Saint-Raymond and Simonella (BGSS), Proposition 7.3.2, equation (7.3.13) on a short interval at equilibrium. To pass from their Fourier–Hermite metric to $d$, first restrict to a fixed mass and energy sublevel. This set is weakly compact by tightness and lower semicontinuity. On its square, pairs at $d$-distance at least $b$ have Fourier–Hermite distance bounded below, by separation of measures and lower semicontinuity of the sum of continuous nonnegative terms. Separation also follows from the Fourier and Hermite expansion of smooth tests rapidly decreasing in velocity. Remove the sublevel restriction using the previous tail bound. Finally cover $[0,T]$ by finitely many overlapping short intervals so every sufficiently close pair falls in one of them. Stationarity and a union bound prove (6). Changing the collision convention uses right limits in a slightly larger interval and leaves this estimate unchanged.

Under $\mathbb P_{f_0}$ the likelihood relative to equilibrium is
$(Z_M/Z_{f_0})e^{\mu\langle\pi_0,\ell\rangle}$.
Its second moment is at most $e^{O(\mu)}$ by the partition estimate. Thus (6) and the arbitrarily large mass-energy tail rates transfer by Cauchy–Schwarz.

## 2. The closed-set bound

For each path set on which
$$
\langle\pi_s,h\rangle-\int M(e^h-1)-\langle\pi_0,\ell\rangle > A
\tag{7}
$$
for one fixed $s,h$, the probability under $\mathbb P_{f_0}$ is at most $\exp(-\mu A+o(\mu))$ by (4)–(5). The supremum over $s$ and bounded continuous $h$ of the left side evaluated at $\phi$ is $B(\phi)$. This is the entropy dual formula, obtained by pointwise maximization, truncation of the log density and approximation of bounded measurable tests in $L^1(\phi_s+M)$ by bounded continuous ones. A singular part permits arbitrarily large tests on its supporting null set.

Here are details to make the uniformity over closed sets precise. Take $0<A<\inf_{F\cap C}B$ (the bound for infimum zero is immediate). Fix a mass-energy sublevel with exceptional rate greater than $A+1$ and choose $\delta_j\downarrow0$ so each failure of $w_{\delta_j}\le1/j$ has rate greater than $A+1$. Intersect $F$ with this sublevel at all times and the first $k$ modulus conditions, obtaining $F_k$. Any sequence $\phi_k\in F_k$ has a uniformly convergent subsequence with continuous limit, by compactness of the sublevel and diagonal extraction on a dense set of times followed by the modulus bounds. The limit belongs to every $F_k$ by uniform convergence and $J_1$ closedness of $F$. The intersection is compact for uniform convergence by the same argument. It is covered by finitely many open conditions (7) in the uniform topology. Their union contains $F_k$ for some fixed $k$, by the same subsequence argument applied to any sequence outside the union. This also covers an empty intersection. A finite union bound followed by $A\uparrow\inf_{F\cap C}B$ proves (1). For balls shrinking to a continuous path, (7) alone gives the corresponding local upper bound by continuity of fixed-time evaluation at that path.

## 3. A change of law at the turning time

For a path as in (2), put $g=\phi_\tau$ with mass $m$. Sample the hard-sphere law with density $g$ **at time $\tau$**, and use the exact reversible flow to generate its past and future. Call this path law $\mathbb Q$. Equivalently, use the normalized datum $g/m$ with activity $m\mu$. We claim

$$
\sup_{0\le t\le T} d(\pi_t,\phi_t)\ \longrightarrow\ 0
\quad\text{in }\mathbb Q\text{-probability}.
\tag{8}
$$

For the future apply Deng, Hani and Ma, arXiv:2503.01800, Theorem 1 with $\alpha=m$, to $\phi_{\tau+s}/m$. For the past apply it to $\phi_{\tau-s}(x,-v)/m$. This is a forward solution by (2) and invariance of $Q$ under velocity reversal. The Gaussian assumptions give (1.17) of that theorem and (1.16) there holds eventually for fixed $m,T$. One-sided spatial derivatives at the anchor are understood as derivatives of its trace. The first and second rescaled correlation functions converge in $L^1$ at fixed times to the corresponding products with exclusion. The omitted pair region has vanishing product measure. Restoring the factor $m$ in the empirical normalization, the first and second moment formulas therefore give convergence in probability against every bounded continuous test, the single-index diagonal being $O(1/\mu)$. This gives weak convergence in probability at each fixed time, for instance by a countable convergence-determining family including the mass.

To obtain (8), (6) transfers also to $\mathbb Q$. Its likelihood relative to $\mathbb P_M$ is
$$
(Z_M/Z_g)\exp\{\mu\langle\pi_\tau,\log(g/M)\rangle\}.
$$
For some $p>1$ sufficiently close to 1, $g^p M^{1-p}$ has a Gaussian envelope, so the $p$th moment of the likelihood is $e^{O(\mu)}$ by stationarity and (4). Apply Hölder's inequality and then use a fixed fine time grid, (6), and continuity of $\phi$. This proves (8) without any microscopic independence across the turning time.

Moreover $\langle\pi_\tau,\log(g/M)\rangle\to\int g\log(g/M)$ in probability. Indeed the test grows at most quadratically and the mean empirical density at the anchor is bounded by $g$ by dropping the exclusion between one distinguished particle and all the rest. This uniformly controls the truncation error.

Consequently the log likelihood $\mu^{-1}\log(d\mathbb P_{f_0}/d\mathbb Q)$ converges in $\mathbb Q$-probability to

$$
m-1+\langle\phi_0,\ell\rangle-\int g\log(g/M)
=-H(g|M)+\langle\phi_0,\ell\rangle .
$$

Restrict the likelihood integral to an arbitrarily small fixed neighborhood of this value and to the path ball in (3). By (8) their intersection has $\mathbb Q$-probability tending to one. This proves the lower bound. The sign of entropy production along the two branches puts the maximum of $H(\phi_t|M)$ at $\tau$, giving the matching upper bound.

## 4. Identification with the dynamical action and the equality class

Use the BGSS convention in equations (1.4.1)–(1.4.4). Put $d\lambda=((v-v_*)\cdot\omega)_+\,dx\,dv\,dv_*\,d\omega$ and $\Delta p=p'+p_*'-p-p_*$ for elastic reflection of relative velocity in the plane normal to $\omega$. At a fixed time set
$$
\mathcal H(f,p)=\tfrac12\int f f_*(e^{\Delta p}-1)\,d\lambda,\qquad
\langle q,Q(f,f)\rangle=\tfrac12\int ff_*\,\Delta q\,d\lambda.
$$
Then
$$
I(\phi)=H(\phi_0|f_0)+\sup_p\int_0^T
(\langle p,D_t\phi\rangle-\mathcal H(\phi,p))\,dt
$$
over bounded measurable $p$. Pre-post exchange (also sending $\omega$ to $-\omega$) preserves $d\lambda$ and gives

$$
\mathcal H(f,0)=\mathcal H(f,\log f)=0,\qquad
\partial_p\mathcal H(f,0)=Q(f,f),\quad
\partial_p\mathcal H(f,\log f)=-Q(f,f).
\tag{9}
$$

In particular $\langle\log f,Q(f,f)\rangle\le0$ by convexity. The entropy chain rule gives
$\int_0^s\langle\log\phi,D_t\phi\rangle\,dt=H(\phi_s|M)-H(\phi_0|M)$
by periodicity and conservation. Use $\log\phi$ before an arbitrary $s$ and zero after $s$ as a limiting test. This proves $I\ge B$ since $H(\phi_0|f_0)=H(\phi_0|M)-\langle\phi_0,\ell\rangle$.

For clarity, replace the unbounded test on the first interval by $\log(\max(f,e^{-K}))$. The linear terms converge by the Gaussian assumptions. In the exponential term, with $E=|v|^2+|v_*|^2$, the weighted exponential is bounded on $E\le AK$ by
$(f'+e^{-K})(f_*'+e^{-K})$.
Here $f'f_*'$ is integrable against $d\lambda$ and the extra terms have integral at most a polynomial in $K$ times $e^{-K}$. On $E>AK$ use $C e^{2K-cE}$ and choose $A>4/c$. These estimates also hold up to constant factors after any fixed bounded perturbation of the test.

If (2) holds, the tangent inequalities at the two tests in (9) prove the reverse bound for every bounded competitor, with equality in the limiting test. Conversely, suppose $I=B$. Choose an entropy maximizer $\tau$, which exists by the Gaussian bounds and continuity. The preceding limiting test at $\tau$ attains the supremum in the extended sense just justified, even when compared to all its bounded perturbations. The first variation against each bounded perturbation must vanish. By (9) this gives precisely (2) in distribution on each open branch and therefore on the classical pieces. This proves (3) and the asserted characterization.

## 5. Nonstationary examples for each fixed horizon

For any fixed $T$ one may take
$g=M(1+\eta (v_1^2-v_2^2)/(1+|v|^2))$
with sufficiently small nonzero $\eta$, and evolve in both time directions from this anchor as above. This even, homogeneous datum has strictly negative forward entropy derivative at time zero. For example opposite velocities along axis one can scatter to opposite velocities along axis two, changing the product of the densities on an open set of collisions. The symmetrized entropy production has integrand proportional to $-(ff_*-f'f_*')\log(ff_*/(f'f_*'))$.

Here are elementary existence details to fix the time quantifier. For the forward homogeneous problem write $f=M+h$ and use the norm $\sup e^{\beta(t)|v|^2}|h|$, $\beta(t)=1/4-t/(8T)$ on $[0,T]$. The bilinear gain and loss applied to two functions bounded in this norm are pointwise bounded by the product of their norms times $C(1+|v|)e^{-\beta(t)|v|^2}$ by energy conservation. After time integration on a slab of length $d$, the norm factor is at most $C(d+\sqrt{Td})$ by maximizing $|v|e^{-(t-s)|v|^2/(8T)}$. The mild equation for $h$ contains only the two linear cross terms and the quadratic term. On slabs sufficiently short for this fixed $T$ its integral map has Lipschitz constant at most $1/2$ on the unit ball. Data of norm at most $1/2$ give a solution there of norm at most twice the starting norm. Finitely many slabs suffice by taking $|\eta|$ small enough.

For positivity, use the integrating factor for the loss frequency of $f$. On any initial interval with nonnegative $f$ this frequency is nonnegative. More directly, throughout the construction the norm of $h$ can be made so small that the frequency stays positive everywhere, since that of $M$ is bounded below by $c(1+|v|)$ and the perturbation by $C\|h\|(1+|v|)$. The negative part of the gain is bounded by the sum of the gain terms with one input $f_-$ and the other $|f|$. On the same or shorter slabs the norm estimate thus bounds $\|f_-\|$ by a factor strictly below one times itself, starting with nonnegative data. The integrating factor now gives $f(t,v)\ge g(v)e^{-CT(1+|v|)}$. The collision estimate supplies the derivative bound, and conservation follows by testing the equation against $1,|v|^2$. This yields regular examples of (2) with strictly positive dynamical cost for every $\tau>0$, including a purely reversed branch of length $T$.

The program checks finite collision and change-of-law identities. The long-time passage uses the analytical estimates above and the two cited microscopic theorems.
