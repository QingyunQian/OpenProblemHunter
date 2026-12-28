# The terminal field is singular

The [local recovery theorem](recovery.md) strengthens field singularity to reconstruction of the signed activity from a single terminal sample. It uses the estimates of Sections 1–4 below.

## 1. Statements and normalization

The answer to the outstanding density question is **no**, for every nonzero real smooth compactly supported activity, including signed activity. I prove mutual singularity on the space of distributions on $`D`$. It matters here which space one uses. A divergence of partition functions, or even singularity on the space of scale paths, would not suffice.

I take the finite-volume law in the question to be the continuum law obtained by the Wick heat cutoff and normalization, as in [BRV](https://arxiv.org/pdf/2610.32927v1), Theorem 2.3 and Remark 2.2. I give the argument extending the relevant estimates to a signed profile and interior support in an arbitrary bounded domain. No universality assumption concerning unrelated ultraviolet prescriptions is needed.

For the first question there is a distinction. The usual Wick vertex does not exist as an integrable random distribution in this range. In fact no vertex obeying the smooth shift rule and the Wick one-point function exists. But if the only requirements are measurability in the field and **vertex/conjugate-vertex moments off the diagonals**, these requirements can be met. Section 6 gives both proofs. The density obstruction holds even for such a weak realization.

Put

```math
X=\sqrt{2\pi}\phi,\qquad b=\beta/\sqrt{2\pi},\qquad p=b^2\in[3,4),\qquad \delta=2-p/2>0.
```

Write $`P`$ for the reference probability and absorb the real coupling into $`g\in C_c^\infty(D;\mathbb R)`$, $`g\ne0`$. Use independent Gaussian increments in scale, $`X_0=0`$, with covariance $`K_{\min(s,t)}`$ between times $`s,t`$. For $`s\ge1`$ take

```math
K_s=2\pi\int_{e^{-2s}}^\infty e^{v\Delta_D}\,dv,\qquad Q_s=\partial_s K_s=4\pi e^{-2s}e^{e^{-2s}\Delta_D}.
```

Use $`K_s=sK_1`$ up to time 1, with arbitrary one-sided choice of the derivative there. Kernels are also denoted by their operator symbols. The terminal covariance is $`K=2\pi(-\Delta_D)^{-1}`$. Define

```math
M_s=\int g(x)e^{pK_s(x,x)/2}\cos(bX_s(x))\,dx,\qquad
 P_t=\frac{e^{M_t}P}{E e^{M_t}} .
```

The profile convention is exact Wick normalization with the point variance. A smooth strictly positive finite normal-ordering factor on the support can simply be absorbed in $`g`$. Field-independent counterterms cancel in $`P_t`$.

On any compact interior neighborhood of the support,

```math
K_s(x,y)=-\log(|x-y|\vee e^{-s})+O(1).
```

The kernels $`Q_s`$ obey BRV (2.1) with **any** power of spatial decay in place of 3. For clarity, the killed heat kernel is bounded by the planar one. On interior compacts their difference at small $`v`$ is $`O(v^{-1}e^{-c/v})`$ by stopping at first exit and evaluating the free kernel to the interior destination. Interior parabolic estimates on cylinders of radius comparable to $`\sqrt v`$ give the corresponding derivative bounds, with factors $`v^{-1/2}`$ per derivative, using symmetry for the other variable. At times bounded away from zero, smoothing and the Dirichlet spectral gap give bounded derivatives and exponential decay at infinity. Integrating the free kernel gives the displayed logarithm. No smoothness of the outer boundary is used.

To apply the convex-set estimates on a ball containing $`D`$, take a smooth angle $`\theta`$ compactly supported in $`D`$, equal to $`\pi/2`$ on a neighborhood of the support. Use $`\sin\theta\, X_s+\cos\theta\, Z_s`$ with $`Z`$ independent and scale covariance density $`\exp(-e^{2s}|x-y|^2/2)`$. The first summand extends by zero, the product rule gives (2.1), and the log coefficient $`\cos(\theta(x)-\theta(y))`$ differs from 1 by $`O(|x-y|^2)`$, proving (2.2). Thus we can use BRV on this ball. For conditioning, the filtration $`\mathcal F_s`$ may contain both full Gaussian processes up to $`s`$, since future increments remain independent. In particular all the stopped functionals below only use $`X`$ on the support, except for a possible Hölder cutoff on the ball.

## 2. The finite-scale comparison

Here are details of the input from BRV and the modifications. Denote the cumulants of $`M_t`$ by $`C_i(t)`$. Choose the least $`n`$ with $`p<4-2/n`$, set $`l=2n-1`$ and put

```math
Z_t=E e^{M_t}\exp\left(-\sum_{i=1}^l C_i(t)/i!\right).
```

Use BRV (3.1) with $`M^{(1,t)}=M-M_0`$ and, for $`i\ge2`$,

```math
A^{(i,t)}_v=\frac12\sum_{j=1}^{i-1}\langle M^{(j,t)},M^{(i-j,t)}\rangle_v,\qquad
 M^{(i,t)}_v=E[A^{(i,t)}_t\mid\mathcal F_v]-E A^{(i,t)}_t .
```

Let $`N=\sum_{i\le l}M^{(i,t)}`$ and let $`R_{v,t}`$ be the part of $`\langle N\rangle_v/2`$ with sum of orders $`>l`$. Then

```math
L_{s,t}=N_s-\langle N\rangle_s/2+R_{s,t}
 =M_s-M_0+\sum_{i=2}^l (B_{i,s,t}-E A^{(i,t)}_s),
```

where $`B_{i,s,t}`$ is the centered conditional expectation given $`\mathcal F_s`$ of $`A^{(i,t)}_t-A^{(i,t)}_s`$. This uses conditional expectation of the **increment**, as in BRV (6.2). At $`s=t`$, $`e^{L_{t,t}}=Z_t\,dP_t/dP`$. All bracket and cumulant identities at finite cutoff are algebraic and multilinear in the activity, so they hold with signed $`g`$.

Fix $`\gamma<1`$ sufficiently close to 1, $`\gamma>p/4`$, and choose

```math
1-\gamma<\eta<\min(4-2/n-p,\delta/4).
```

Use the coefficient $`H_s\ge1`$ for the spatial Hölder bound $`H_s(e^s|x-y|)^\gamma`$ in BRV Lemma 5.1, and $`E_s=\{H_s< e^{\eta s}\}`$. The estimates we need, uniformly for $`t\ge s`$ and large $`s`$, are

```math
\begin{aligned}
 |B_{i,s,t}|&\le C H_s^i e^{(2-i\delta)s},\\
 |E A^{(i,t)}_s|&\le C\int_0^s e^{(2-i\delta)u}\,du\qquad(2\le i\le l),\\
 0<c&\le Z_t\le C,\qquad
 \sup_{A\in\mathcal F_s}
 \left|P_t(A)-Z_t^{-1}E[1_A1_{E_s}e^{L_{s,t}}]\right|\longrightarrow0.
\end{aligned} \tag{1}
```

Also $`L_{s,t}`$ has a finite limit $`L_s`$ for fixed $`s`$ almost surely as $`t\to\infty`$.

The first two estimates and the fixed-$`s`$ convergence are precisely the integral estimates in the proof of BRV Lemma 6.1, using Proposition 3.2 and Lemmas 4.3 and 5.2. In the first estimate the integral in the future time $`u`$ has factors $`e^{-2(i-1)u}e^{(p/2)(i-1)(u-s)}`$ and prefactor $`CH_s^i e^{pis/2}`$. For signs take base measure $`|g|\,dx`$ and multiply the final test by the product of signs. This factor is invariant under every coordinate permutation, so every swap difference in BRV (3.20) commutes with it. The same observation applies to the drift and remainder estimates of Section 6 there. In particular $`|L_{s,t}|\le C_s`$ on $`E_s`$.

For a nonnegative profile the last line of (1) follows from BRV Theorem 2.3 and Lemma 6.2. We detail uniformity and the signed extension since the positivity step in Lemma 5.1 requires care.

### 2.1. A diameter estimate

For any fixed $`i`$ the cumulants computed with $`g`$ and $`|g|`$ satisfy

```math
|C_i(t;g)-C_i(t;|g|)|\le C_i^* . \tag{2}
```

For odd $`i`$ use the odd cumulant estimate of BRV Theorem 3.3, with the permutation-invariant sign product as above. For even $`i`$ we give the extra localization argument.

Use Lebesgue measure on the ball. In BRV Proposition 3.2 the bound (3.21) still holds, with unchanged right side up to a constant, if the majorant $`\sum_a f(x_a,u)`$ in (3.20) is multiplied by

```math
W_u(\mathbf x)=(1+e^u\operatorname{diam}(\mathbf x))^2.
```

Here is the induction verifying this modification. In the base case integrate $`|Q_u|W_u`$ in one variable, obtaining $`Ce^{-2u}`$. At the split into two groups $`I,J`$ at scale $`u`$, all swap estimates through BRV (4.26) hold with the extra common factor $`W_u`$, invariant under all swaps. The splitting of the majorant into the two sums of $`f`$ uses their original ratio, also unchanged. In the connecting estimate $`G_{I,J}`$ one may start with power 5 instead of 3 in Lemma 4.2 and (4.34)–(4.35), by the stronger kernel bounds, since the derivative estimates only require displacement at most a constant times $`e^{-u}`$. For every crossing pair $`a\in I,b\in J`$ and child scales $`v,h\ge u`$,

```math
W_u(\mathbf x)\le W_v(\mathbf x_I) W_h(\mathbf x_J)(1+e^u|x_a-x_b|)^2 .
```

This follows by going through $`x_a,x_b`$. Thus the connecting sum still has decay power 3. In the order integrating $`J`$ first with $`f`$ on $`I`$, $`W_h`$ is absorbed by the child induction on $`J`$, leaving $`W_v`$ for the induction on $`I`$, also for all the required differences on $`I`$. Lemma 4.3 applies with such a factor by dividing the test at the parent scale by its invariant weight and then using monotonicity of the weight. The first integration supplies $`Ce^{-2u}`$ as before. Interchange the groups for $`f`$ on $`J`$. A singleton has weight 1. Thus (4.27) and its time integrations are unchanged. This proves the weighted bound.

The difference $`\prod_a g(x_a)-\prod_a |g(x_a)|`$ at even order vanishes unless both signs occur, in which case two factors are bounded by $`\|\nabla g\|_\infty\operatorname{diam}(\mathbf x)`$ each. This symmetric multiplier is consequently bounded by $`Ce^{-2u}W_u`$. Apply the weighted estimate to BRV (3.7), with the remaining exponential test bounded in the swap class by $`Ce^{piu/2}`$ by Lemma 4.3. The time integrand is at most $`Ce^{-i\delta u}`$, proving (2).

### 2.2. Uniformity for events and signed profiles

The proof of BRV Lemma 6.2 item 1 gives for every $`A\in\mathcal F_s`$

```math
E[1_A1_{E_s}e^{L_{s,t}}]\le (1+o_s(1))Z_t P_t(A). \tag{3}
```

Indeed, use $`1_A`$ in (6.5). Under the change of law by the stochastic exponential of $`N`$, the good future noise event in (6.6) depends only on the new centered Gaussian increments after $`s`$, independent of $`\mathcal F_s`$ by the deterministic brackets. The drift estimate (6.9) and the bootstrap (6.7) on $`E_s`$ use only the swap bounds with the sign multiplier, and on that good event $`|R_{t,t}-R_{s,t}|=o_s(1)`$ by (6.4). The error is independent of $`A`$. The stochastic exponential is a martingale at each finite cutoff, also directly from the boundedness there of the bracket integrands in (3.5). Taking $`A`$ to be the whole space and fixing one sufficiently large $`s`$ gives $`Z_t\ge c>0`$, using $`P(E_s)>0`$ and the bound on $`L_{s,t}`$ there.

By (2) and the nonnegative-profile result, $`E e^{M_t(|g|)}/E e^{M_t(g)}`$ is uniformly bounded. More explicitly the ratio is $`Z_t(|g|)/Z_t(g)`$ times the exponential of a bounded sum of cumulant differences. Expansion in powers of the activity as in BRV (5.4)–(5.5) now gives, for every centered real Gaussian linear observable $`Y`$ of the underlying noise and every real $`a`$,

```math
E_{P_t} e^{aY}\le C e^{a^2 E Y^2/2}. \tag{4}
```

The Gaussian exponential tilt of each charge term only contributes a phase besides this Gaussian factor, so the absolute majorant uses $`|g|`$. At $`a=0`$ the same termwise comparison before normalization gives the upper bound on $`Z_t(g)`$ by (2).

In particular the proof of Lemma 5.1 gives $`E_{P_t} H_u^m\le C_m e^{m(1-\gamma)u}`$ for each fixed $`m>0`$. The proof of item 2 of Lemma 6.2, now just for the whole space, applies. In detail, conditioning the stochastic exponential at $`s`$ gives

```math
Z_t^{-1}E[1_{E_s} e^{L_{s,t}}]
 = E_{P_t}[1_{E_s} e^{R_{s,t}-R_{t,t}}]
 \ge 1-P_t(E_s^c)- E_{P_t}|R_{t,t}-R_{s,t}|.
```

The first error is $`O(e^{-s(\eta+\gamma-1)})`$. The remainder estimate (6.4) with Lemma 5.2 item 1 bounds the second by a constant times the sum over $`2n\le k\le 2l`$ of

```math
\int_s^\infty e^{[2-k\delta+k(1-\gamma)/2]u}\,du=o_s(1).
```

The exponent is negative by the choice of parameters. Applying (3) to both an event and its complement proves (1).

For fixed $`s`$, bounded convergence applies to $`1_{E_s}e^{L_{s,t}}`$ by the bound $`C_s`$. The comparison on the whole space, first fixing $`s`$ and then taking it large, gives the Cauchy criterion for $`Z_t`$, with limit $`Z>0`$. The same reasoning for events on any fixed $`\mathcal F_r`$, using $`s\ge r`$, gives convergence there in total variation to a law $`P^{[r]}`$. In particular,

```math
\sup_{A\in\mathcal F_s}
 |P^{[s]}(A)-Z^{-1}E[1_A1_{E_s}e^{L_s}]|=o_s(1). \tag{5}
```


## 3. The sign of the stopped log density under the free law

Write $`a_s=e^{(p-2)s}=e^{(2-2\delta)s}`$. The order-two deterministic term satisfies

```math
E A^{(2,t)}_s=\tfrac12\operatorname{Var}_P M_s,\qquad
 \operatorname{Var}_P M_s
 =\int g(x)g(y)(\cosh(pK_s(x,y))-1)\,dx\,dy\asymp a_s .
```

For the upper bound integrate $`(|x-y|\vee e^{-s})^{-p}`$. For the lower bound replace $`g(y)`$ by $`g(x)`$, gaining a positive term of order $`a_s`$ on $`|x-y|\le e^{-s}`$ over a ball on which $`|g|`$ is bounded below. Carry out the replacement on the fixed interior neighborhood containing the support with room to spare. Its error, by the Lipschitz estimate, is $`O(1+s+e^{(p-3)s})=o(a_s)`$. Hence $`M_s-M_0=o_P(a_s)`$. All terms with $`i\ge3`$ in (1) are also $`o_P(a_s)`$, uniformly in $`t\ge s`$, since $`P(E_s)\to1`$ and $`i\eta<(i-2)\delta`$.

It remains to control $`B_{2,s,t}`$. A size bound alone would leave a term of exactly the leading order. By the bracket of $`M`$, this term is

```math
\frac p2\int_s^t\!\!\int g(x)g(y)Q_u(x,y)e^{p(K_u(x,x)+K_u(y,y))/2}
 \,(\mathbb E[\cdot\mid\mathcal F_s]-\mathbb E)
 [\sin(bX_u(x))\sin(bX_u(y))]\,dx\,dy\,du. \tag{6}
```

Write the product as half the difference of cosines, first of the difference, then of the sum. For either sign, the centered conditional term for the cosine is

```math
e^{-p\,\operatorname{Var}((X_u-X_s)(x)\pm(X_u-X_s)(y))/2}
 \big(\cos(b(X_s(x)\pm X_s(y)))-E\cos(b(X_s(x)\pm X_s(y)))\big).
```

For the sum the prefactor is $`\le C e^{-p(u-s)}`$ by nonnegativity of the Dirichlet heat kernel on the support. For the difference the centered cosine has $`L^1(P)`$ norm at most $`C e^{2s}|x-y|^2`$ by $`1-\cos v\le v^2/2`$ and BRV (5.6). Therefore the part with $`u\ge s+T`$ divided by $`a_s`$ has $`L^1`$ norm bounded by

```math
C\int_T^\infty e^{(p-2)w}(e^{-pw}+e^{-2w})\,dw\longrightarrow0 .
```

Here the second spatial moment of the kernel is $`O(e^{-4u})`$.

For $`u=s+w`$, $`0\le w\le T`$, put $`y=x+e^{-u}z`$. After division by $`a_s`$, the resulting weights are bounded by $`C_T1_{\operatorname{supp}g}(x)e^{-|z|^2/4}`$. The same applies to an independent integration variable triple $`(w',x',z')`$ in the second moment. For $`x\ne x'`$ the four cross covariances of the two pairs at time $`s`$ all converge to the same finite $`K(x,x')`$, by interior off-diagonal convergence. Thus if either combination is a difference the cross covariance of the combinations tends to zero. If both are sums it stays bounded but both variances diverge. In both cases the covariance of the cosines tends to zero, by the formula for centered Gaussian $`U,V`$

```math
\operatorname{Cov}(\cos bU,\cos bV)
 =e^{-p(\operatorname{Var}U+\operatorname{Var}V)/2}
  (\cosh(p\operatorname{Cov}(U,V))-1).
```

Dominated convergence of the integral of the absolute covariance proves the near part tends to zero in $`L^2`$, uniformly in its upper endpoint. This proves $`B_{2,s,t}=o_P(a_s)`$ uniformly, and the bounds pass to the fixed-$`s`$ limit. We conclude that for some $`c_0>0`$

```math
P(L_s\le -c_0 a_s)\longrightarrow1. \tag{7}
```

This is the key additional estimate beyond existence of the model.

## 4. Descending to the field

The event in (7) only depends on $`X_s`$. Indeed BRV (6.2) expresses the conditional terms just using the field at time $`s`$ on the support and deterministic kernels. Equivalently the bracket rates (3.5) depend on the current field, and the future is obtained by adding independent increments. Take the limit along integers for a measurable version. From (5), the probability of this event under $`P^{[s]}`$ is at most $`Z^{-1}e^{-c_0a_s}+o_s(1)`$. Thus the total variation distance (supremum over events) of the two laws of $`X_s`$ tends to 1.

We verify that the field at infinity must be singular as well. In an orthonormal real Dirichlet eigenbasis with eigenvalues $`\lambda_j>0`$ for $`-\Delta_D`$, let $`k_{j,s}`$ be the eigenvalues of $`K_s`$ and $`k_j=2\pi/\lambda_j`$. The terminal coordinates $`X_j`$ exist under $`P`$ by square-integrable convergence. By (4) and its two-sided tail estimate,

```math
E_{P_t}|X_j-X_{j,r}|^2\le C(k_j-k_{j,r}),\qquad
 E_{P_t}|X_j|^2\le C k_j .
```

Thus finite vectors of terminal coordinates converge in law as $`t\to\infty`$ under $`P_t`$, by approximating at fixed $`r`$ and using the convergence on $`\mathcal F_r`$. This defines a field law $`\nu`$. For example the bounds give tightness in the Hilbert norm squared $`\sum_j (1+\lambda_j)^{-2}|X_j|^2`$ by uniform tail summability, using eigenvalue comparison with an enclosing square. These coordinates give distributions by pairing with compactly supported smooth functions. Conversely under the two laws the coordinates are measurable from the distribution by approximating each eigenfunction in $`L^2(D)`$ by smooth compactly supported tests. Indeed (4) gives the uniform bound $`C\|f\|_2^2`$ on second moments of linear evaluations, inherited by the limits. One can use the same subsequence almost surely under both laws. The field cutoff $`X_t`$ itself gives the same limit by the same tail estimates.

For fixed $`s`$ and $`t\ge s`$, under $`P`$ conditional on $`X_t`$ the coordinates at $`s`$ are independent normals with parameters

```math
\left(\frac{k_{j,s}}{k_{j,t}}X_{j,t},\quad k_{j,s}-\frac{k_{j,s}^2}{k_{j,t}}\right)
```

(mean and variance). This kernel is unchanged under $`P_t`$ because its likelihood is a function of $`X_t`$. Pass to the limit on every finite vector by the characteristic function formula. Both limiting laws of $`X_s`$ are therefore images by **the same probability kernel**, replacing $`k_{j,t},X_{j,t}`$ by $`k_j,X_j`$, of the free terminal law and $`\nu`$, respectively. The coordinate description suffices also for evaluations on the interior by smoothing, since the fixed-time laws are absolutely continuous with respect to the free fixed-time law by total variation convergence. Total variation cannot increase under this kernel. The terminal distance is consequently 1, proving mutual singularity as distributions.

## 5. Consequence for the activity

A finite real pairing $`V`$ measurable in $`\phi`$ with $`0<E e^V<\infty`$ gives an absolutely continuous field law by multiplying the free law by $`e^V/E e^V`$. This contradicts Section 4 if the law is the specified interacting one. This conclusion is about the required **representation**, without any assertion that every unrelated random variable with prescribed off-diagonal correlations must lack exponential moments. Zero activity, excluded in the question about the interacting law, gives the original reference probability.

## 6. What the vertex correlations specify

### 6.1. Obstruction for the ordinary vertex

There is no integrable random distribution $`V(X)`$ with $`E V(f)=\int f`$ and

```math
V(X+h)=e^{ibh}V(X)\qquad(h\in C_c^\infty(D;\mathbb R)).
```

Here integrability means $`E|V(f)|<\infty`$ for each test. This smooth shift property is that of the exponential under addition of a smooth function. In particular it is inherited by limits in probability of deterministic multiplicatively renormalized smoothings with the regularization of each such $`h`$ tending to $`h`$ locally smoothly, by Cameron–Martin equivalence and continuity of multiplication on distributions.

To prove the claim, decompose a field with law $`X`$ as $`X=\sum_{j=1}^m G_j h_j+Y`$ with independent standard normals $`G_j`$, an independent Gaussian remainder and real smooth compactly supported $`h_j`$. For each real vector $`a`$, tilting the normals gives

```math
E\left[V(f)e^{a\cdot G-|a|^2/2}\right]=\int f(x)e^{ib\sum a_j h_j(x)}dx.
```

Absolute integrability under the tilt follows from the shift rule applied to that fixed shift. By uniqueness of Laplace transforms of finite measures the conditional expectation given the normals equals

```math
\int f(x)\exp\left(ib\sum G_j h_j(x)+\tfrac p2\sum h_j(x)^2\right)dx.
```

Its $`L^1`$ norm is bounded by $`E|V(f)|`$.

For fixed $`s\ge1`$ take the first $`m`$ eigenfunctions multiplied by $`\sqrt{k_{j,s}}`$. They can be used in this inequality by approximation. In the Cameron–Martin norm their Gram matrix has largest eigenvalue at most $`e^{-\lambda_1 e^{-2s}}<1`$, so small perturbations preserve the covariance domination by $`K`$ required for the remainder. Approximate in $`H_0^1`$ by compact smooth functions agreeing with each eigenfunction on the test support, using a cutoff and interior smoothness. Then let $`m\to\infty`$. The smooth heat covariance series converges there with bounded diagonals, giving convergence of the integrals in $`L^1`$ by dominated convergence in space and Gaussian convergence. Hence the Wick pairing

```math
V_s(f)=\int f(x)e^{ibX_s(x)+pK_s(x,x)/2}\,dx
```

would be bounded in $`L^1`$ uniformly in $`s`$.

Choose $`f`$ smooth nonnegative, compactly supported and nonzero. Then $`E|V_s(f)|^2\asymp a_s`$ by integrating $`e^{pK_s(x,y)}`$. Also $`E|V_s(f)|^4\le C a_s^2`$. To see the latter, label the two plus points $`x_1,x_2`$ and the minus points $`y_1,y_2`$ and let $`d`$ be Euclidean distance truncated **from below** at $`e^{-s}`$, $`d_{ij}=d(x_i,y_j)`$. The Gaussian factor is bounded by a constant times

```math
\left(\frac{d(x_1,x_2)d(y_1,y_2)}
 {d_{11}d_{12}d_{21}d_{22}}\right)^p
 \le C\big((d_{11}d_{22})^{-p}+(d_{12}d_{21})^{-p}\big).
```

Indeed if $`d_{11}`$ is the smallest cross distance, the two numerator factors are at most $`2d_{21},2d_{12}`$ by the triangle inequality, and other choices just relabel the points. Integrate the matched pairs. Paley–Zygmund now gives probability bounded below of a modulus at least $`c\sqrt{a_s}`$. This contradicts the uniform bound, and also proves directly that the ordinary cutoff is not tight.

### 6.2. Existence for the literal off-diagonal moment conditions alone

The shift property is extra information. Here is an explicit construction showing why one cannot infer nonexistence from measurability and the stated off-diagonal moments alone. We allow contact terms, as is intrinsic to prescribing a distribution only at distinct points. The constructed realization is nonlocal and has no claim to be the ordinary Wick limit.

For signs $`\sigma_i=\pm1`$ the required moments at distinct points are

```math
m_{\boldsymbol\sigma}(\mathbf x)=
 \exp\left(-p\sum_{i<j}\sigma_i\sigma_j K(x_i,x_j)\right).
```

Write these as moments of two real components by the linear change $`U=(V+\bar V)/2,\ W=(V-\bar V)/(2i)`$, and take their formal joint cumulants by partition inversion. They are real by simultaneous sign reversal. At each order $`j\ge2`$, for each choice of $`j`$ component labels, this gives a function $`c`$ on the distinct-point locus. It has at most polynomial growth in the reciprocal minimum distance $`r`$ there. Indeed $`0\le K(x,y)\le \log(C/|x-y|)`$ by domain comparison with a disk, and only finitely many products occur.

Each such cumulant on disjoint tests can be written as a finite sum

```math
\int \prod_{a=1}^j \partial^{\alpha_a} f_a(z_a)\,d\mu(\mathbf z) \tag{8}
```

with finite signed real measures on distinct tuples in $`D^j`$, and with at most 6 derivatives in each slot as proved below. Here are details to avoid a positivity assumption about extending moments. On smooth test functions supported off the diagonals the integral against $`c`$ is bounded by a constant times a finite $`C^m`$ norm. Extend tests by zero in a box. Taylor expansion moving one point to the closest other point bounds their value by $`C r^m`$ times that norm, since all jets vanish on the diagonal. Choose $`m`$ large enough for the growth bound. Hahn–Banach extension on the vector of derivatives through order $`m`$ in a product of continuous-function spaces on the closed box and Riesz representation give (8). Points on the boundary, outside the domain, or on diagonals can be discarded for the disjoint tests. Signs of differentiation are included in the measures.

For every ordered choice of labels and every term of (8) run an independent Poisson process of tuples with intensity

```math
|d\mu|/(j!\,L_j^j).
```

At a tuple assign signs $`\epsilon_a`$ uniformly subject to $`\prod_a\epsilon_a=d\mu/d|\mu|`$ there. In the component specified by slot $`a`$ add the functional $`f\mapsto L_j\epsilon_a\partial^{\alpha_a}f(z_a)`$, summing over all slots. Start with the deterministic first moments. With $`T_j`$ the total variation summed over the finitely many measures at order $`j`$, take $`L_j\ge1`$ with $`T_j/L_j\le2^{-j}`$. Total intensity is finite, so almost surely the result is a finite sum of distributions plus the mean. All fixed smeared moments exist. In fact for any fixed moment order $`k`$, the total integrated absolute $`k`$th power of marks at orders $`j>k`$ is bounded, up to a fixed-test constant, by

```math
\sum_{j>k} j^k T_j L_j^{k-j}/j! <\infty .
```

The constant here depends on the $`C^6`$ norms of the tests by the uniform derivative bound below.

For disjoint supports, a joint cumulant of positive order for a compound Poisson sum is the integral of the product of the evaluations of a single mark, by differentiation of its characteristic function. A slot cannot serve two disjoint tests. Any nonempty proper subset of the signs has zero product mean. Thus only tuples of exactly the requested order can contribute, and all slots must occur bijectively. The $`j!`$ assignments, summing over ordered labels, exactly cancel the factorial since the cumulant family is symmetric under simultaneous permutations of slots and labels. The sign product restores $`d\mu`$. This gives precisely the formal cumulants off all diagonals, hence the moments. Disjoint tensor tests determine distributions on the distinct-point locus.

**Uniform derivative bound for (8).** Let $`r_a=\min(1,\min_{c\ne a}|x_a-x_c|)`$. We claim

```math
|c(\mathbf x)|\le C_j\prod_a r_a^{-p/2}. \tag{9}
```

For a moment in a compact interior subset this is the electrostatic inequality obtained by smearing each charge on a small disjoint circle of radius $`r_a/4`$ and using positivity of the energy. To keep the bound uniform all the way to an arbitrary boundary, one can instead use the Dirichlet heat decomposition. Integrate the quadratic form of $`Q_u`$ on the charges at each scale. Keep in a set $`I`$ the points with $`e^u r_a\le1`$. For the pairs within $`I`$, positivity gives

```math
-\sum_{a<c\in I}\sigma_a\sigma_c Q_u(x_a,x_c)
 \le \tfrac12\sum_{a\in I} Q_u(x_a,x_a)\le |I|/2\qquad (u\ge1).
```

Every other pair has a point outside $`I`$ and its absolute contribution, integrated over those scales, is bounded by a constant using $`0\le Q_u(x,y)\le e^{-e^{2u}|x-y|^2/4}`$. The initial $`K_1`$ is uniformly bounded by free heat domination at bounded times and the spectral gap for the tail. Integration proves (9) for moments, also for any product over a partition, since a within-block nearest distance is no smaller. This proves (9) for cumulants.

To gain **simultaneous** factors in the test bound, choose for each $`a`$ a nearest distinct index $`b(a)`$. The undirected graph of these choices is 3-colorable, since every induced subgraph on $`k`$ vertices has at most $`k`$ edges, hence a vertex of degree at most 2. For one color $`S`$, the target points $`x_{b(a)}`$ for $`a\in S`$ are fixed when the variables of $`S`$ move. Taylor expansion with integral remainder successively in those variables to order $`m`$ gives the factor $`C_j\prod_{a\in S}r_a^m`$ times the supremum of derivatives of order at most $`m`$ in **each** variable. For distances $`>1`$ use the bounded diameter of $`D`$ in $`C_j`$. The requisite vanishing holds also after differentiating in the other variables. Take the geometric mean over the three bounds, giving $`\prod_a r_a^{m/3}`$. Thus $`m=6`$ works for every $`j`$ by (9). Use this rectangular derivative list in the extension above. All the intensity estimates now hold with the fixed $`C^6`$ norm of each test.

Finally the processes and marks can be sampled measurably from one uniform random variable, for instance using independent streams of binary digits and sampling the finite intensity law on the countable disjoint union of tuple spaces. The Gaussian distribution function applied to a normalized nonzero free-field smearing provides such a uniform variable from $`X`$ itself. Therefore $`U+iW`$ is measurable in the original field. It answers the bare moment condition even with all smeared moments finite. The distinction between it and a genuine smooth-shift vertex has no effect on the negative density result.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
