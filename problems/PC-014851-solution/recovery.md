# Recovering the activity locally from one terminal field

Here the law $`\nu_g`$ and the normal-ordering convention are those of the [main proof](proof.md). We retain its notation $`X=\sqrt{2\pi}\phi`$, $`b=\beta/\sqrt{2\pi}`$, $`p=b^2\in[3,4)`$, $`\delta=2-p/2`$, $`a_s=e^{(p-2)s}`$, $`K_s`$ and $`Q_s`$. In particular $`g`$ includes the coupling and may be signed. We use the finite-scale estimates proved there from [Bonnefont–Rajamäki–Vargas](https://arxiv.org/pdf/2610.32927v1), including the signed comparison. We prove a stronger conclusion than separation from the free field.

**Theorem.** Fix the exponent, domain and heat prescription. On any open $`U\subset D`$ there is a measurable function of $`X|_U`$ recovering $`g|_U`$ almost surely under $`\nu_g`$, the same function for every $`g\in C_c^\infty(D;\mathbb R)`$. In particular the restrictions of any two such field laws are mutually singular on every open set where their profiles differ.

More explicitly, put

```math
\begin{aligned}
 R(x)&=\lim_{s\to\infty}(K_s(x,x)-s),\\
 J(z)&=\tfrac12\int_1^\infty (e^{-|z|^2/(4v)}-1)\,\frac{dv}{v},\qquad
 C_p=\tfrac12\int_{\mathbb R^2} e^{pJ(z)}\,dz,\\
 \tau&=e^{-2s},\qquad s'=s-\tfrac12\log 2,\qquad
 Y_s=e^{\tau\Delta_D}X .
 \end{aligned}
```

For each real $`h\in C_c^\infty(D)`$, along integers $`s\to\infty`$ we have almost surely

```math
\frac1{a_s}\int h(x)e^{pK_{s'}(x,x)/2}\cos(bY_s(x))\,dx
 \ \longrightarrow\ C_p\int h(x)g(x)e^{pR(x)}\,dx .
\tag{A}
```

For $`h`$ supported in $`U`$, one may replace $`Y_s`$ by heat evolution of $`\chi X`$ for any real $`\chi\in C_c^\infty(U)`$ equal to one near $`\operatorname{supp}h`$. We use the actual terminal field with no observation of its scale path. The distinction between $`s'`$ and $`s`$ in (A) is essential.

## 1. Normalization and a one-sided likelihood estimate

Write $`M_s(h)`$ for the stopped Wick cosine integral from the main proof with test $`h`$. In the Gaussian reference law,

```math
a_s^{-1}\operatorname{Cov}_P(M_s(g),M_s(h))
 \ \longrightarrow\ B(g,h):= C_p\int gh\,e^{pR}.
\tag{B}
```

Indeed at $`y=x+e^{-s}z`$ one has $`K_s(x,y)-s\to R(x)+J(z)`$, locally uniformly for interior $`x`$ and bounded $`z`$. Subtract the diagonal heat integral. The free planar small-time kernel gives $`J`$ by rescaling time by $`e^{-2s}`$, while the interior error converges by the exit estimate of Section 1 of the main proof. The same estimate and the large-time bounds give existence and interior smoothness of $`R`$. In the covariance formula with $`\cosh(pK_s)-1`$ the rescaled integrand is bounded by $`C(1+|z|)^{-p}`$ on the relevant supports. Its pointwise limit including the Jacobian and normalization is $`g(x)h(x)e^{pR(x)+pJ(z)}/2`$. This gives (B) and $`0<C_p<\infty`$.

Use the stopped exponent $`L_s(g)`$ and renormalized partition function $`Z(g)`$ of Sections 2–3 of the main proof. The stopped law on $`\mathcal F_s`$ is denoted $`P_g^{[s]}`$. In a comparison of finitely many test profiles take a common enlarged ball, Gaussian extension and Hölder cutoff $`E_s`$. There are constants $`C,c>0`$ depending on the profiles for which

```math
\begin{split}
 P_g^{[s]}(A)&\le Z(g)^{-1}E_P[1_A1_{E_s}e^{L_s(g)}]+Ce^{-cs}
 \qquad(A\in\mathcal F_s),\\
 E_P[1_{E_s}e^{L_s(g)}]&\le C,\qquad
 \sup_{E_s} L_s(g)\le C e^{ps/2}.
 \end{split}
\tag{C}
```

An essential supremum suffices. The **direction** in the first line lets us get a summable error without a rate of convergence of $`Z_t`$. At finite $`t`$ the first term with $`L_{s,t}`$ and $`Z_t`$ equals

```math
E_{P_t(g)}[1_A1_{E_s}e^{R_{s,t}-R_{t,t}}]
```

by conditioning the stochastic exponential, using the remainder notation of the main proof. It is at least $`P_t(g)(A)-P_t(g)(E_s^c)-E_{P_t(g)}|R_{t,t}-R_{s,t}|`$. Both errors are exponentially small uniformly in $`t\ge s`$ by Section 2.2 there, using the strict gaps in the exponents. Pass to the limit at fixed $`s`$. The upper bound on the whole stopped integral follows from (3) of the main proof. For the last bound in (C), $`|M_s(g)|\le C e^{ps/2}`$. The remaining terms of order $`i\ge2`$ are bounded on $`E_s`$ by

```math
C(1+s+e^{(2-i\delta+i\eta)s})
```

by (1) there. We chose $`\eta<\delta/4`$, so their exponent is smaller than $`p/2=2-\delta`$. In particular all terms of order $`i\ge3`$ are $`o(a_s)`$ on $`E_s`$. Also $`P_g^{[s]}(E_s^c)\le Ce^{-cs}`$ by (C).

## 2. The centered quadratic term under interacting laws

Let $`q`$ be **any fixed real smooth compactly supported comparison profile**, and let $`B_{2,s}(q)`$ be the fixed-$`s`$ limit of the centered conditional future term (6) of the main proof for that profile. For every $`\epsilon>0`$,

```math
\sum_{s\ge2,\ s\in\mathbb Z}
 P_g^{[s]}\{|B_{2,s}(q)|>\epsilon a_s\}<\infty .
\tag{D}
```

In particular $`q`$ need not be the profile of the sampling law. The free-law second moment argument by itself would not imply this assertion.

Take $`p/4<\alpha<1`$ and $`v>0`$ so small that

```math
\alpha-(p-2)v>p/4 .
\tag{F}
```

Write $`r=\alpha s`$. Split the time integral for $`B_{2,s}(q)/a_s`$ at $`s+vs`$. Write $`u=s+w`$ and use the sum and difference cosines and the deterministic prefactors in (6) there. For the time tail $`w>vs`$, the expected absolute value under $`P_g^{[s]}`$ is at most

```math
C\int_{vs}^\infty e^{(p-2)w}(e^{-pw}+e^{-2w})\,dw\le C e^{-c s}.
```

Indeed the sum prefactor is at most $`Ce^{-pw}`$, and for a difference the centered cosine costs at most $`C e^{2s}|x-y|^2`$ in mean. This follows from $`1-\cos t\le t^2/2`$ and the tilted bound (4) of the main proof applied to the Gaussian increment, with the variance taken in the free law. That linear-observable bound passes to the stopped limits by truncation. The same estimate under $`P`$ justifies the improper integral. The stopped law is absolutely continuous at fixed $`s`$ by total variation convergence on that filtration.

Denote the window $`0\le w\le vs`$ contribution, already divided by $`a_s`$, by $`D_s`$. Its dependence on $`X_s`$ is Lipschitz in $`L^2(D)`$ with constant

```math
C\int_0^{vs} e^{(p-2)w}\,dw \le C'e^{(p-2)vs}.
```

Indeed the sine or cosine derivatives are bounded, the conditional prefactors are at most one and $`\sup_x\int Q_u(x,y)dy\le C e^{-2u}`$, also with the variables reversed. Use the bounded support and smoothness of $`q`$.

Set $`\bar D_s=E_P[D_s\mid\mathcal F_r]`$, specifically a **free** conditional average. Under $`P`$ the remaining Gaussian increment has covariance operator norm

```math
\|K_s-K_r\|_{2\to2}\le 2\pi e^{-2r}
```

by the heat integral for large $`s`$. Thus

```math
P\{|D_s-\bar D_s|>\epsilon\}\le
 2\exp\big(-c_\epsilon e^{2(\alpha-(p-2)v)s}\big).
```

For clarity, the Gaussian Lipschitz bound used here follows by Jensen applied to an independent copy, then rotation of the two copies through angle $`\pi/2`$. At each angle the derivative of the rotated input is independent of the input and has the same covariance. Jensen on the angle integral and the Gaussian moment formula give an exponential moment bound $`\exp(\pi^2 t^2 L^2\|\Sigma\|/8)`$ at parameter $`t`$ for a centered $`L`$-Lipschitz observable of covariance-$`\Sigma`$ Gaussian input. One may first use smooth functions of finite projections and pass to the limit by approximation. The bound is uniform in the conditioned shift. By (C) and (F) the displayed probabilities remain summable under $`P_g^{[s]}`$, even after paying $`\exp(C e^{ps/2})`$ and the additive error of (C).

It remains to check the conditional average under that law. The sum cosine in $`\bar D_s`$ acquires a further factor bounded by $`C e^{-p(s-r)}`$ from the free increment, since the cross covariance of the increments is nonnegative. The free centering satisfies the same bound. For a difference, the conditional centering is a deterministic factor of modulus at most one times the difference of a time-$`r`$ cosine and its free mean. Its tilted absolute mean is bounded by $`C e^{2r}|x-y|^2`$ as before. Integrating the kernel, using its second spatial moment, gives

```math
E_{P_g^{[s]}}|\bar D_s|\le
 C\int_0^{vs}e^{(p-2)w}
 \left(e^{-pw-p(s-r)}+e^{-2w-2(s-r)}\right)dw
 \le C'e^{-c s}.
```

Markov's inequality and the tail bound prove (D).

## 3. Likelihood slopes determine the test integrals

Fix $`g,h`$ and a real scalar $`t`$, and put $`q=g+th`$. By (C), for each $`\epsilon>0`$,

```math
P_g^{[s]}\{L_s(q)-L_s(g)>\epsilon a_s\}
 \le C e^{-\epsilon a_s}+Ce^{-cs}.
\tag{G}
```

Indeed on the indicated event the integrand in the first line of (C) is bounded using $`e^{L_s(q)-\epsilon a_s}`$ and the common cutoff. By the expansion of $`L_s`$ and (D) for both profiles we have

```math
\frac{L_s(q)-L_s(g)}{a_s}
 =t\left(\frac{M_s(h)}{a_s}-B(g,h)\right)
     -\tfrac12 t^2 B(h,h)+o(1)
```

where for each fixed tolerance the probabilities of exceeding it in the error are summable under $`P_g^{[s]}`$. The deterministic convergence uses (B), $`E A^{(2,t_{\rm cut})}_s=\tfrac12\operatorname{Var}_P M_s`$ at each cutoff and $`M_0(h)/a_s\to0`$. No uniformity in the comparison profiles is necessary. Given $`\epsilon>0`$, take one positive and one negative $`t`$ small enough that $`|t|B(h,h)/2<\epsilon/2`$. Using (G) with a correspondingly smaller tolerance gives

```math
\sum_{s\ge2,\ s\in\mathbb Z}
 P_g^{[s]}\left\{\left|M_s(h)/a_s-B(g,h)\right|>\epsilon\right\}<\infty .
\tag{H}
```

These are estimates for individual stopped laws. We have not yet passed to the terminal observation.

## 4. A deterministic statistic of the terminal observation

By Section 4 of the main proof the law at scale $`s`$ can be generated from $`X\sim\nu_g`$ by the same kernel as under the free terminal law. Namely take

```math
X_s=Y_s+\xi_s,\qquad Y_s=e^{\tau\Delta_D}X,
 \qquad\operatorname{Cov}(\xi_s)=K_s-K_{s'} ,
```

with independent centered Gaussian $`\xi_s`$. Indeed the spectral covariance multipliers satisfy $`k_{j,s}=k_j e^{-\tau\lambda_j}`$ and $`k_{j,s}^2/k_j=k_{j,s'}`$ for large $`s`$. The conditional expectation of $`M_s(h)/a_s`$ is exactly the left side of (A) by the Wick factor. The map of the noise in $`L^2(D)`$ has Lipschitz constant at most $`C e^{ps/2}/a_s=C e^{\delta s}`$, whereas $`\|K_s-K_{s'}\|_{2\to2}\le2\pi\tau`$. The Gaussian bound of Section 2 makes deviations from that conditional mean at any fixed positive tolerance summable, uniformly in $`X`$, since $`\delta<1`$. By (H) the probabilities for the statistic in (A) itself to miss the limit by any fixed positive tolerance are summable under $`\nu_g`$. Borel–Cantelli proves (A). No simultaneous construction of the bridges in $`s`$ is needed.

For $`h`$ and $`\chi`$ as in the theorem, the omitted heat kernel $`(1-\chi(y))e^{\tau\Delta_D}(x,y)`$ has $`L^2(dy)`$ norm at most $`C\tau^{-1} e^{-c/\tau}`$ for $`x\in\operatorname{supp}h`$, by free heat domination and positive separation. The uniform linear second moment bound of Section 4 of the main proof therefore bounds the mean absolute change of the statistic by $`C e^{\delta s}\tau^{-1} e^{-c/\tau}`$, a summable sequence. This proves the local form of (A). The truncated kernel uses only smooth compactly supported test functions of $`X|_U`$, so its integral is measurable from that restriction, even for irregular outer boundary.

Finally take a countable real orthonormal basis of $`L^2(U)`$ made from smooth compactly supported functions, by Gram–Schmidt on a countable dense test family. In (A) use these basis functions multiplied by $`e^{-pR}/C_p`$ as the tests, with corresponding fixed cutoffs. All the limits hold simultaneously with probability one under each law. Their sequence gives the coefficients of $`g|_U`$. Taking the $`L^2`$ sum when these limits exist and are square summable, and zero otherwise, defines a single Borel reconstruction. This recovers the smooth profile since two continuous representatives of the same class agree everywhere. In particular the events that the reconstruction equals two distinct restrictions are disjoint, as claimed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
