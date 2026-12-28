# Prescribing the segment for stationary Neumann vortices

**Theorem.** Under the hypotheses in PC-10311 the answer is yes. One can choose solutions for every sufficiently small $`\epsilon`$ with the claimed measure convergence, also when the endpoint critical point has positive Morse index.

I use the heat-flow selection idea of Colinet–Jerrard–Sternberg for closed geodesics and the linking idea of Jerrard–Sternberg. The main change is a free-boundary isolation argument with a stress measure and a relative current. It requires neither regularity of a limiting varifold at the boundary nor absence of boundary energy a priori.

The [index supplement](index.md) shows that the solutions can be selected with exactly the endpoint Morse index. It includes several prescribed oriented segments and an eigenvalue bound.

## 1. Compactness and a stress observation

Write points as $`(y,z)\in\mathbb R^2\times\mathbb R`$ with $`p=(0,0)`$, $`q=(0,L)`$ and orient the segment upwards. Denote its current in $`\Omega`$ by $`S`$ too. Use

```math
e_\epsilon(u)=|\nabla u|^2/2+(1-|u|^2)^2/(4\epsilon^2),\quad
 b_\epsilon=\pi|\log\epsilon|,\quad
 E_\epsilon(u)=\int_\Omega e_\epsilon(u)/b_\epsilon,\quad
 T(u)(\alpha)=\pi^{-1}\int_\Omega\alpha\wedge du^1\wedge du^2 .
```

Tests for currents are compactly supported in the open set. Use [Jerrard–Soner, Theorem 5.2](https://soner.princeton.edu/sites/g/files/toruqf4216/files/soner/files/48-soner-calcvar-02.pdf). For $`\epsilon\to0`$ with bounded normalized energies we may extract

```math
T(u_\epsilon)\longrightarrow T,\qquad
 e_\epsilon(u_\epsilon)\,dx/b_\epsilon\rightharpoonup\mu
 \quad\text{on }\overline\Omega,\qquad \|T\|\le\mu .
```

The first convergence is distributional in $`\Omega`$, $`T`$ is integer rectifiable with $`\partial T=0`$ there, $`\|T\|`$ denotes its mass measure extended by zero to the boundary, and the measure convergence tests continuous functions on the closure. The same Jacobian compactness and mass lower bound for the normalized two-form hold on open subsets of $`\mathbb R^4`$. We use smooth compactly supported one-forms $`\alpha_j`$ of $`C^1`$ norm at most 1, dense among such tests in $`C^1`$ (extend by zero), and the metric

```math
d(T,T')=\sum_{j\ge1}2^{-j}\min(1,|(T-T')(\alpha_j)|).
```

It detects equality of finite-mass currents. Distributional convergence gives $`d`$ convergence. On mass-bounded sets convergence in $`d`$ gives convergence on all test forms. The map $`u\mapsto T(u)`$ is continuous in this metric for strong $`H^1`$ convergence. We never require a uniform bound on the unscaled total Jacobian variation of the approximating maps.

Suppose smooth Neumann maps in such a sequence satisfy

```math
\|-\Delta u+\epsilon^{-2}(|u|^2-1)u\|_2=o(\sqrt{b_\epsilon}).
```

Any weak measure limit $`A`$ on the closure of the symmetric stresses

```math
b_\epsilon^{-1}\left(e_\epsilon I-(\partial_i u\cdot\partial_j u)_{ij}\right)dx
```

satisfies

```math
|A|_{\rm op}\le\mu,\qquad \operatorname{tr} A\ge\mu,\qquad
 \int_{\overline\Omega} DX:dA=0 \quad(X\ \text{smooth and tangent to }\partial\Omega). \tag{1}
```

Indeed each eigenvalue of the unnormalized stress is between $`-e_\epsilon`$ and $`e_\epsilon`$, its trace is $`e_\epsilon`$ plus twice the potential term, and integration by parts bounds the first variation by $`\|X\|_\infty`$ times the residual norm times $`\|\nabla u\|_2/b_\epsilon`$. The boundary term vanishes by tangency and Neumann data.

**Observation.** If $`T,\mu,A`$ have the preceding measure properties and (1), then

```math
\left|A-\tau\otimes\tau\,\|T\|\right|_{\rm op}
 \le \mu-\|T\|, \tag{2}
```

where $`\tau`$ is the orientation of $`T`$. For at $`\|T\|`$-almost every point, rescaling by radius $`r`$ and dividing masses by $`r`$, the tangent measures of $`\|T\|,\mu,A`$ are respectively length on the tangent line times the multiplicity, and that same measure times $`d\mu/d\|T\|,dA/d\|T\|`$. This follows from rectifiability and differentiation of measures, including vanishing of the singular remainders at such points. In the interior the stress is divergence free. Therefore its constant tangent matrix kills every vector normal to the line, as seen by testing with a normal coordinate times a cutoff and a constant vector. By symmetry it is a scalar times $`\tau\otimes\tau`$. The trace and norm inequalities force that scalar to equal the density of $`\mu`$. Off this absolutely continuous part the original norm bound suffices. This proves (2), including any mass on the boundary.

## 2. Two isolation statements

Near the endpoints write the boundary graphs as $`z=f_0(y),z=L+f_1(y)`$ where $`f_j(0)=Df_j(0)=0`$, with Hessians $`H_j`$. Put

```math
Q(v,w)=L^{-1}\int_0^1 v'\cdot w'\,dt+
 (H_1v(1))\cdot w(1)-(H_0v(0))\cdot w(0)
 \quad(v,w\in H^1([0,1];\mathbb R^2)).
```

On affine functions this is exactly the Hessian of the endpoint distance, hence nonsingular. The decomposition into the affine interpolant and a zero-endpoint function is $`Q`$-orthogonal, and on the latter space $`Q`$ is coercive. Thus $`Q`$ has zero kernel. Let $`E^-`$ be its negative eigenspace on the affine part using the Euclidean endpoint inner product, with dimension $`m`$, and identify $`E^-`$ with $`\mathbb R^m`$ by an orthonormal basis.

There is a linear map $`P`$ from currents to $`\mathbb R^m`$ given by smooth compactly supported one-forms, with $`P(S)=0`$, whose linearization on transverse graphs is a map $`P_0`$ such that

```math
P_0|_{E^-}\ \text{is invertible},\qquad Q(v,v)\ge c\|v\|_{H^1}^2\quad(v\in\ker P_0). \tag{3}
```

Start with negative projection of the endpoints $`(v(0),v(1))`$. Replace their evaluations by weighted averages near 0 and 1 with smooth nonnegative unit-mass weights $`\rho_j`$ supported strictly inside $`(0,1)`$. This is close in operator norm by the $`H^1`$ modulus of continuity. Both properties persist since the original kernel is coercive and the negative part of a vector in the new kernel is bounded by the perturbation norm times its norm. Use for the averages the vector-valued forms $`y\,\rho_j(z/L)dz/L`$ cut off smoothly inside $`\Omega`$ and equal to the given forms near the corresponding compact subsegments. Project the two resulting vectors as before. For $`m=0`$ take the zero map.

We claim the following for some $`r_0>0`$ and every finite-mass integer rectifiable $`T`$ with $`\partial T=0`$ in $`\Omega`$, $`d(T,S)\le r_0`$ and $`\mathbf M(T)\le L`$.

1. If $`P(T)=0`$, then $`T=S`$.
2. If $`T`$ is dominated in mass by a positive measure $`\mu`$ of total mass at most $`L`$ with a symmetric stress satisfying (1), then $`T=S`$.

### 2.1. A main arc

Assume to the contrary there is a sequence $`T_i\ne S`$ as in one of the two claims with $`d_i=d(T_i,S)\to0`$. The mass measures converge to the length measure of $`S`$ on the closure, by interior lower semicontinuity and the upper bound. In particular $`T_i\to S`$ also weakly as vector measures on the closure. Restrict to the sets at distance greater than $`h_i`$ from the boundary, choosing $`0<h_i<d_i^4`$ by slicing so that the restricted currents have integral finite boundary supported on the inner parallel surface. Take $`h_i`$ small enough to discard mass less than $`d_i^4`$. This is possible separately for each $`i`$ by finite mass in the open set. The restricted currents are integral currents in the ambient space.

Use the mass- and boundary-mass-additive decomposition into simple Lipschitz arcs and loops ([Bonicatto–Del Nin–Pasqualetto, Theorem 5.3](https://arxiv.org/pdf/2104.07593)). Every nonclosed arc ends on the parallel surface. Some component has length bounded away from zero after passage to a subsequence. Indeed take a fixed test supported around the midpoint, with nonzero integral on $`S`$. Any arc meeting its support has length bounded below, while on a closed loop the integral is bounded by a constant times squared length by subtracting a constant form. The sum of lengths is bounded by $`L`$.

Choose such a component $`\gamma_i`$ of length $`\ell_i`$, parametrized at constant speed on $`[0,1]`$. Its mass measure is dominated by that of $`T_i`$, with agreeing orientation, by additivity. Extract a uniform limit and $`\ell_i\to\ell>0`$. The limiting curve lies in $`\overline S`$ since any excursion a fixed distance away costs mass there. Furthermore

```math
\int_0^1|\gamma_i'-\ell_i e_3|^2dt
 =2\ell_i\int_{\gamma_i}(1-\tau_i\cdot e_3)\,d\mathcal H^1\to0,
```

because the corresponding integral over $`T_i`$ tends to zero by weak convergence and convergence of masses. Thus the limit is affine increasing at speed $`\ell`$. The components must eventually be arcs, and their limiting endpoints are on $`\partial\Omega`$. It follows that $`\ell=L`$ and the limit is $`(0,Lt)`$.

### 2.2. Scaling at the endpoints

Write $`\gamma_i=(y_i,z_i)`$ and $`a_i^2=|y_i(0)|^2+|y_i(1)|^2+h_i`$. For $`j=0,1`$,

```math
z_i(j)=jL+\tfrac12 y_i(j)^TH_j y_i(j)+o(|y_i(j)|^2)+O(h_i).
```

This uses smoothness of the boundary collars. Since $`\ell_i\le L`$,

```math
0\le L-\ell_i=O(a_i^2),\qquad
 \int_0^1|\gamma_i'-L e_3|^2dt
 =\ell_i^2+L^2-2L(z_i(1)-z_i(0))=O(a_i^2).
```

Thus $`y_i=O(a_i)`$ in $`H^1`$ and $`z_i-Lt=O(a_i^2)`$ uniformly since $`z_i'\le L`$ and $`\int(L-z_i')=O(a_i^2)`$. Comparing the integrals of any $`C^1`$ test of norm at most 1 on the main arc and the segment costs $`O(a_i)`$, and the remaining current has mass at most $`L-\ell_i`$. Hence $`d_i\le C a_i`$, so $`h_i=o(a_i^2)`$. Passing to a subsequence,

```math
y_i/a_i\rightharpoonup v\text{ in }H^1,\qquad y_i/a_i\to v\text{ uniformly},\qquad
 |v(0)|^2+|v(1)|^2=1. \tag{4}
```

The inequality $`\int |y_i'|^2+(z_i(1)-z_i(0))^2\le\ell_i^2\le L^2`$ gives $`Q(v,v)\le0`$ by lower semicontinuity after expansion. The forms constructed above give $`P(T_i)/a_i\to P_0 v`$ since the residual mass is $`O(a_i^2)`$ and $`z_i'\to L`$ in $`L^1`$. This contradicts (3) in case 1.

In case 2, (2) applied to the main arc part and (1) imply, for every fixed smooth tangent field $`X`$,

```math
\left|\int_0^1 \gamma_i'\cdot DX(\gamma_i)\gamma_i'\,\frac{dt}{\ell_i}\right|
 \le C_X (L-\ell_i)=O(a_i^2). \tag{5}
```

This counts every part of the measure outside the arc, including boundary concentration. Given any smooth $`w:[0,1]\to\mathbb R^2`$, choose $`X(0,Lt)=(w(t),0)`$ tangent to the boundary. For example take horizontal part $`w(z/L)`$ extended smoothly, and near either end take vertical part $`Df_j(y)w(z/L)`$, using cutoffs away from the axis or outside the endpoint patches to make a global field. Then $`\nabla_y X_3(0,jL)=H_j w(j)`$.

In (5) the horizontal contribution is

```math
\ell_i^{-1}\int_0^1 y_i'\cdot \frac{d}{dt}X_{\rm hor}(\gamma_i)\,dt .
```

After division by $`a_i`$ it tends to $`L^{-1}\int v'\cdot w'`$ by strong $`H^1`$ convergence of $`\gamma_i`$ and (4). In the vertical term replace $`z_i'/\ell_i`$ by 1 at cost $`O(a_i^2)`$ since $`\ell_i-z_i'\ge0`$ has integral $`O(a_i^2)`$ and the derivative of $`X_3(\gamma_i)`$ is bounded. The term is now the endpoint difference of $`X_3`$, which, divided by $`a_i`$, gives exactly the two boundary terms of $`Q(v,w)`$. Thus $`Q(v,w)=0`$ for every $`w`$, contradicting (4) and nondegeneracy. This proves both claims.

## 3. Initial family

For $`w`$ in a small closed ball $`\overline B_R\subset E^-`$ use the oriented straight chord $`S_w`$ whose endpoints on the graphs have horizontal coordinates $`w(0),w(1)`$. It lies in $`\Omega`$ except for the endpoints by transversality and compactness away from them. Its length satisfies

```math
L_w\le L-c|w|^2.
```

Also $`w\mapsto P(S_w)`$ has derivative $`P_0|_{E^-}`$ at zero. For small fixed $`R`$ it has nonzero degree at zero and no boundary zero, and we take $`R`$ so small that $`d(S_w,S)<r_0/4`$. A zero-dimensional ball just means the single parameter 0, with no boundary.

Here are details of a continuous family $`u_{\epsilon,w}`$ in $`H^1`$, of modulus at most one, satisfying uniformly in $`w`$

```math
E_\epsilon(u_{\epsilon,w})=L_w+o(1),\qquad
 d(T(u_{\epsilon,w}),S_w)+|P(T(u_{\epsilon,w}))-P(S_w)|=o(1). \tag{6}
```

The entire extended line need not stay outside the domain after it passes an endpoint. Instead prolong the chord straight a short distance beyond both ends and close it by a smooth simple arc in the exterior, forming an oriented smooth loop $`C_w`$. This is possible since the endpoints are on the same boundary component. One can join in an exterior collar, keeping the short straight ends and smoothing the joins away from the closure of $`\Omega`$. Choose the joins first for $`w=0`$, keeping straight pieces of fixed extra length. Small affine changes along the straight piece extended with a smooth cutoff in a tubular neighborhood give an ambient small diffeomorphism taking that piece to its perturbation. The rest away from the two crossings remains exterior by compactness. Thus the loops vary smoothly for small $`w`$, and in a uniform small tube meeting $`\overline\Omega`$ near the chords they are straight.

On the complement take the unit complex phase obtained by integrating

```math
A_w(x)=\tfrac12\int_{C_w}\frac{dY\times(x-Y)}{|x-Y|^3}
```

and exponentiating $`i`$ times the integral from a common base point. Indeed the field is curl free off the loop by differentiation around the closed curve, and the period on any closed path is $`2\pi`$ times an integer by the Gauss linking integral (the degree integral of the normalized difference map on a product of two circles). Choose the orientation for positive meridian winding. Local path choices show smooth dependence away from the loops. In the indicated straight tube the field is the angular gradient plus a uniformly bounded smooth remainder, as follows by comparing the straight integral to the infinite line, with omitted tails a fixed distance away.

Multiply this phase by $`\min(1,\operatorname{dist}(x,C_w)/\epsilon)`$. For fixed $`\epsilon`$ the resulting maps vary continuously in $`H^1`$ by pointwise convergence off the limiting loop and uniform gradient bounds depending on $`\epsilon`$. In the tube at transverse radius $`r`$ the axial length in the domain in each angular direction is $`L_w+O(r)`$ by transversality. Integrating the angular energy from $`\epsilon`$ to fixed radius gives $`\pi L_w|\log\epsilon|+O(1)`$, including an $`O(1)`$ error from the smooth remainder. The core and the region outside the tube cost $`O(1)`$. The Jacobian vanishes outside the core and inside equals the oriented normal area form divided by $`\epsilon^2`$ plus $`O(r/\epsilon^2)`$, by differentiating the modulus and phase. This proves (6) by integration on tests, uniformly for the chosen norm-bounded forms. No initial boundary compatibility is required for the weak heat flow.

## 4. Linking by the Neumann heat flow

Evolve the family by

```math
\partial_t u=\Delta u+\epsilon^{-2}(1-|u|^2)u,\qquad \partial_\nu u=0 .
```

For fixed $`\epsilon`$ this is a global flow continuous in $`(w,t)`$ in $`H^1`$, smooth for positive times, with $`|u|\le1`$ and

```math
E_\epsilon(u(t_1))-E_\epsilon(u(t_2))
 =b_\epsilon^{-1}\int_{t_1}^{t_2}\|\partial_t u\|_2^2dt. \tag{7}
```

For example truncate the reaction smoothly outside a larger ball to use the Lipschitz semilinear Neumann equation, then use the maximum principle for the squared modulus. The heat semigroup estimate from $`L^2`$ to $`H^1`$ with integrable singularity $`O(t^{-1/2})`$ gives the asserted continuity, and the energy identity for positive times extends to zero by this continuity.

Fix $`0<r<r_0`$ and if needed shrink $`R`$ for $`d(S_w,S)<r/2`$. At any time restrict the parameter ball to the open set of interior parameters satisfying $`d(T(u(t)),S)<r`$. There is a zero of $`P(T(u(t)))`$ in this set for **every** time once $`\epsilon`$ is small enough. Indeed all energies are at most $`L+o(1)`$, so on the level $`d=r`$ a zero would contradict claim 1 by compactness if it occurred along any sequence $`\epsilon\to0`$. Likewise on $`|w|=R`$ with $`d\le r`$ a zero is impossible by claim 1 and the strict energy gap $`cR^2`$ in (6). The initial degree is nonzero by (6). Homotopy invariance in this moving open set now suffices. Explicitly, on a finite time interval the zeros in the closed constraints are compact and avoid both boundary conditions just excluded. Near each fixed time one may enclose that slice of the zero set in a common open parameter set with closure inside the constraints, containing all constrained zeros at nearby times, by compactness and continuity. Excision gives locally constant degree. In dimension zero the sole trajectory cannot cross $`d=r`$.

At any prescribed terminal time $`t_*`$ select such a parameter. Its terminal energy is at least $`L-o(1)`$, uniformly over these selections and times, by the same compactness and claim 1. Hence by (6) and (7), along every sequence $`\epsilon\to0`$ of these selections,

```math
w\to0,\qquad
 \sup_{0\le t\le t_*}|E_\epsilon(u(t))-L|\to0,\qquad
 b_\epsilon^{-1}\int_0^{t_*}\|\partial_t u\|_2^2dt\to0. \tag{8}
```


## 5. Control of intermediate slices

We include a time comparison to allow arbitrarily long selection intervals and avoid assuming a boundary regularity theorem for a limiting flow.

**Time comparison.** On intervals of length at most 1 on trajectories satisfying (8), the $`d`$ distance between the endpoint Jacobians goes to zero. To see this, translate the interval to start at zero and extend the maps constantly from each endpoint to fill $`(-1,2)`$. The resulting space-time maps are in $`H^1`$ for each $`\epsilon`$. Pass to a subsequence with both endpoint Jacobians converging and with the normalized space-time Jacobian two-forms converging in distributions by four-dimensional compactness.

Compress time by any fixed $`a\in(0,1)`$, taking $`\hat u(x,s)=u(x,s/a)`$ for $`-a<s<2a`$. The four-dimensional normalized energy is at most $`C a+o(1)/a`$, with $`C`$ independent of $`a`$. For a mixed time-space coefficient of the Jacobian the factor $`1/a`$ in the derivative cancels the change of volume. Its limiting measure is exactly the pushforward of the original limiting coefficient by the compression, preserving total variation. The mass bound in four dimensions therefore bounds each original limiting mixed coefficient by $`Ca`$ for every fixed $`a`$. They vanish. Closedness of the Jacobian two-form, valid also for $`H^1`$ maps by smooth approximation, now makes the spatial coefficients independent of time. The two constant outer time strips identify them with the two endpoint limits. Thus all subsequential limits agree in pairs, proving the comparison.

In fact the selected trajectories satisfy

```math
\sup_{0\le t\le t_*}d(T(u(t)),S)\to0 . \tag{9}
```

Otherwise they reach a fixed level $`0<r'<r_0`$ along a sequence, starting at distance tending to zero. By the time comparison the hitting time must exceed 1 eventually. On its preceding unit interval (8) gives a positive time with $`\|\partial_t u\|_2=o(\sqrt{b_\epsilon})`$. By time comparison its Jacobian has distance tending to $`r'`$ from $`S`$. Apply Section 1 on these slices. The energy limit has mass $`L`$, dominates the limiting current, and has a stress satisfying (1) since the residual is $`-\partial_t u`$. Claim 2 rules out this distance. This proves (9).

## 6. Stationary limit

For each fixed sufficiently small $`\epsilon`$ take terminal times going to infinity, with their possibly different selected initial data. By (7) choose positive times on the latter halves at which $`\|\partial_t u\|_2\to0`$ for this fixed $`\epsilon`$. The corresponding slices are bounded in $`H^2`$ by the Neumann elliptic estimate, using $`|u|\le1`$ and the equation. A subsequence converges strongly in $`H^1`$ to a stationary Neumann solution, smooth by elliptic regularity. The uniform bounds (8)–(9) pass to these limits by continuity for fixed $`\epsilon`$. Thus as $`\epsilon\to0`$ the energies tend to $`L`$ and the currents converge to $`S`$ in $`d`$.

Every subsequential limiting energy measure on the closure dominates the length measure of $`S`$ by compactness and has the very same total mass. It must be that length measure, leaving no boundary defect. This gives the asserted convergence for the chosen family and in particular along a sequence.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
