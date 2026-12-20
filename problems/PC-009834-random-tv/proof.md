# PC-9834 · Law of distance to uniform

We condition on the sequence of matchings as in [the decision on #3232](https://github.com/OpenRSI-Foundation/physics-commons/issues/3232). For random schedules independent of gate draws, mix the resulting laws. There is no single graph-only answer. We give a general finite-sum characterization with uniform asymptotic error criteria and then an explicit cutoff and fluctuation law for a specified schedule. The two methods have very different costs.

## 1. Any schedule, any channel

Let $N=2^n$ and $D=\|p-U_N\|_{\rm TV}$. Compute the following deterministic numbers for positive integer $M$. Form a tensor network of density operators on $M$ copies, starting at $|0^n\rangle\langle0^n|^{\otimes M}$. At each gate occurrence apply the orthogonal projection, in Hilbert–Schmidt metric, onto the span of the permutations of its $M$ pair spaces, followed by the specified one-site channels on the two outputs on all copies. The projection uses the Gram pseudoinverse of the permutation operators, with entries of the Gram matrix $4^{\#\mathrm{cycles}(\pi^{-1}\sigma)}$. Use the identity on idle wires. Call the result $T_M$. This rule follows by Haar invariance and the tensor-power commutant theorem (Schur–Weyl duality), including $M>4$. Independence is between gate occurrences. All copies use the same draw at a given occurrence.

For count vectors $\sum_x k_x=M$, take any string list $\mathbf x$ with those counts and form

$$
w_k=\frac{M!}{\prod k_x!}\langle\mathbf x|T_M|\mathbf x\rangle,\qquad
d_k=\frac1{2M}\sum_x|k_x-M/N|,\qquad
F_M(z)=\sum_{d_k\le z}w_k .
$$

These are finite sums with no circuit sample input or remaining Haar integrals. They specify the law in the following quantitative sense. Put $e_M=\frac12\sqrt{(N-1)/M}$, $a=e_M+u$, $\xi=e^{-2Mu^2}$ for $u>0$. Then

$$
F_M(z-a)-\xi\le \Pr(D\le z)\le F_M(z+a)+\xi .
$$

The same bounds using strict inequalities or complementary events give both tails, including at atoms. In fact there is a coupling to $D_M$ with law $F_M$ having $\|D-D_M\|_2\le e_M$. To prove this, interpret the weights as the counts from $M$ independent reads **conditional** on one circuit. The difference is bounded by half the empirical $\ell_1$ error. Cauchy–Schwarz and multinomial variance give the stated quadratic bound. Changing one read costs at most $1/M$, so bounded differences give the exponential bound conditional on every circuit. This device integrates the read noise back out in the limit.

Here are precise asymptotic rules even when the noise and depth are arbitrary functions of $n$. Compute $\mu_M,\sigma_M$ by the weighted mean and standard deviation of $d_k$. Both have error at most $e_M$ (standard deviation is distance in $L^2$ to the constants). For example choose $M$ by doubling until $e_M\le \sigma_M/(n+1)$ whenever the distribution is nonconstant. Then

$$
\operatorname{sd} D=\sigma_M(1+O(1/n)),\qquad
\mathbb ED=\mu_M+O(\sigma_M/n).
$$

The standardized law is within $O(1/n)$ in Wasserstein-2 of the standardized discrete law by the same coupling and the triangle inequality. Thus this finite-sum prescription also works for sequences lacking a unique limiting shape. For quantile level $p$ the bracket is $[F_M^{-1}(p-\xi)-a,F_M^{-1}(p+\xi)+a]$ for interior arguments, with the usual left quantile. For very small scales use any finer $M$, for example $M\ge (N-1)/b^2+2\log(1/\xi)/b^2$ makes the horizontal error at most $b$. If $D$ is constant the additive rules still work. For algebraic channel data this case can also be detected by real polynomial feasibility: test if two allowed unitary lists can have different distances, splitting signs of the absolute values. Haar has full support and $D$ is continuous. For a finite random schedule law also compare across schedules of positive weight.

This is a distribution algorithm with no efficiency claim. It can require extremely many replicas. A cheap auxiliary bracket comes from $A=N^{-1}\sum_x(Np_x-1)^2,\ B=N^{-1}\sum_x(Np_x-1)^4$. Then $A^{3/2}/(2\sqrt B)\le D\le\sqrt A/2$ by interpolation, taking zero at uniformity. In particular $\Pr(D\ge z)\le \mathbb EA/(4z^2)$. For $0<a<\mathbb EA$ and $b>0$,

$$
\Pr(D<a^{3/2}/(2\sqrt b))
\le \frac{\operatorname{Var}A}{\operatorname{Var}A+(\mathbb EA-a)^2}+\frac{\mathbb EB}{b}
$$

by Cantelli and Markov, using at most four replicas. The larger calculation above avoids a fourth-moment assumption.

## 2. Explicit law for an independent-block schedule

Take $n=2m$ on a ring, apply the same perfect matching $(1,2),(3,4),\ldots$ at all $d\ge1$ layers, with fresh independent Haar gates and the same channel after every gate. This schedule allows growing depth and arbitrarily weak through constant noise. Let $p_i$ be a single pair output distribution and put

$$
y_{ia}=4p_i(a)-1,\qquad X_i=\tfrac14\sum_a y_{ia}^2,\qquad S=\sum_{i=1}^m X_i .
$$

The $p_i$ are iid. Set $w=1/4+\tau^2$ and $A_i(\tau)=\frac14\sum_a(1+y_{ia})^{1/2+i\tau}$ with zero contributing zero. The full conditional answer and every moment of its overlap $Z=1-D$ are

$$
Z=\int_{\mathbb R}\prod_i A_i(\tau)\frac{d\tau}{2\pi w},\qquad
\mathbb E Z^k=\int_{\mathbb R^k}
 \left[\mathbb E\prod_{j=1}^k A_1(\tau_j)\right]^m
 \prod_{j=1}^k\frac{d\tau_j}{2\pi(1/4+\tau_j^2)} .
$$

Indeed $\min(1,x)=\sqrt{x}\exp(-|\log x|/2)$, and the Fourier transform of $\exp(-|v|/2)$ is $1/(1/4+\tau^2)$. Average the likelihood ratio over independent uniform pair outcomes. Since $|A_i|\le1$, exchange of integrals and expectation is justified. A cutoff $|\tau_j|\le T$ costs at most $k/(\pi T)$ in absolute moment error. These compactly supported moments determine the law. In particular $\operatorname{Var}D=\mathbb EZ^2-(\mathbb EZ)^2$. The channel dependence is only through one four-dimensional state recursion, $\rho\mapsto\mathcal N^{\otimes2}(U\rho U^\dagger)$, starting at $|00\rangle$.

For finite-size tails, set $\mu=\mathbb EX_i,\ s=m\mu,\ \sigma^2=m\operatorname{Var}X_i$ and let $B_*$ bound $X_i$. With probability at least $1-2e^{-x}$, $S$ lies within $\sqrt{2\sigma^2 x}+2B_*x/3$ of $s$ by Bernstein. Convert either endpoint monotonically using

$$
1-e^{-S/18}\le D\le \sqrt{1-e^{-2S}},\qquad
\tfrac12 e^{-2S}\le 1-D\le e^{-S/18}.
$$

In fact the pair affinity $a_i=A_i(0)$ is at least $1/2$, and $X_i/18\le1-a_i\le X_i/2$ by rationalizing the square root. Multiply affinities and use $1-\prod a_i\le D\le\sqrt{1-\prod a_i^2}$. In particular if $s\to\infty$, $-\log(1-D)=\Theta(s)$ with probability $1-\exp[-\Omega(s)]$, using $B_*=3$. If $s\to0$, $D\to0$ in mean square. This holds for general channels.

For small $S$ the deterministic order is even $D\asymp\sqrt S$. To see the lower bound, under uniform sampling let $L=\prod_i(1+y_i)$ with independent centered $y_i$ of variances $X_i$. The linear term $T=\sum_i y_i$ has $\mathbb E_U T^4\le 4S^2$ by $|y_i|^2\le4X_i$ and the fourth-moment expansion. Hence $\mathbb E_U|T|\ge\sqrt S/2$. Orthogonality gives $\|L-1-T\|_2^2=\prod_i(1+X_i)-1-S=O(S^2)$. This proves the bound as $S\downarrow0$. Even deep in a small-signal regime, quantiles of the ordinary $m$-fold convolution of the law of $X_i$ thus give constant-factor scales.

## 3. Cutoff and width, including vanishing noise

Let $\mathcal N(\rho)=\lambda\rho+(1-\lambda){\bf1}/2$ on states, so the average infidelity is $\epsilon=(1-\lambda)/2$. For the fluctuation theorem take $\lambda_0\le\lambda\le1$ with any fixed $\lambda_0>0$, allowing $\lambda$ to vary with size. Then

$$
\theta=(6\lambda^2+9\lambda^4)/15,\quad
\mu=\frac{2\lambda^2+\lambda^4}{5}\theta^{d-1},\quad B_*=3\lambda^{2d}.
$$

In a Pauli expansion the squared traceless coefficient length starts at 3. Haar conjugation distributes its conditional second moment equally over the 15 coordinates, by irreducibility on traceless matrices. Six weight-one and nine weight-two coordinates survive with squared multipliers $\lambda^2,\lambda^4$. On measurement just the two single Z terms and ZZ remain. Pointwise length contracts in square by at least the factor expressed in the upper bound $B_*$. For an anisotropic Pauli channel with multipliers $\lambda_x,\lambda_y,\lambda_z$, replace $\theta$ by $(2a+a^2)/15$ with $a=\sum\lambda_j^2$ and the prefactor by $(2\lambda_z^2+\lambda_z^4)/5$. Thus even the controlling scale depends on more than infidelity. At complete depolarization $D=0$ exactly. A Z phase flip with probability $3/4$ has that same infidelity $1/2$ and leaves all Z statistics unchanged at depth one, giving $D\to1$ on this schedule.

For $0<\lambda<1$ the crossover center solves $s=1$, at

$$
d_*=1+\frac{\log[m(2\lambda^2+\lambda^4)/5]}{-\log\theta}.
$$

The scale of the window in depth is $1/|\log\theta|$, up to integer rounding. In the weak-noise limit $-\log\theta\sim 6.4\epsilon$, also covering $\epsilon n\log n\ll1$. Integer-depth oscillations can be kept by using the exact $s$.

**Fluctuation theorem.** As $m\to\infty$ with $s=O(1)$ and $s m^{1/3}\to\infty$, write $f(s)=2\Phi(\sqrt{s}/2)-1$ for the standard normal CDF $\Phi$. Then

$$
\begin{aligned}
\mathbb ED &= f(s)+o(\sqrt s),\\
D-\mathbb ED &= f'(s)(S-s)+o_{L^2}(\sigma/\sqrt s),\\
\operatorname{sd}D &\sim \frac{e^{-s/8}}{\sqrt{8\pi s}}\,\sigma,\qquad
\frac{D-\mathbb ED}{\operatorname{sd}D}\ \Longrightarrow\ N(0,1).
\end{aligned}
$$

In particular both fixed standardized tails converge to the corresponding normal tails. The CLT is centered at the exact mean from Section 2. Replacing that mean by $f(s)$ in the CLT would require a finer bias estimate. The width input $\sigma$ uses just up to four copies of the **pair** channel since $X_i^2$ is quartic in output probabilities. The theorem covers every nonzero finite crossover scale and part of the small-signal side, where $D\sim\sqrt{s/(2\pi)}$ in probability.

## 4. Uniform last-gate estimates

Here are details to control fluctuations of the nonsmooth TV statistic. Constants may depend on $\lambda_0$. Condition on the state before the last Haar gate and write its traceless part as $R H$ where $\|H\|_2=1$ in Hilbert–Schmidt norm. Then $y_a=R b_a(U,H,\lambda)$ with bounded smooth functions $b_a$. Also $R=o(1)$ uniformly in the regime of Section 3 since $R^2\le 3\lambda^{2(d-1)}/4$ and $\theta\ge\lambda^{16/5}$ by weighted AM–GM. In particular $B_*\le C(s/m)^{5/8}$ and $B_*\sqrt m/s\to0$.

The conditional mean of $X$ is comparable to $R^2$, and $\operatorname{Var}X\ge c\,\mathbb E X^2$ after averaging. For the latter, for each nonzero $H$ a flat change from the eigenbasis gives zero diagonal, whereas diagonalizing $H$ gives a nonzero output since the classical population map is invertible. Thus $\operatorname{Var}_U(X/R^2)>0$ uniformly by compactness on the unit traceless sphere and $[\lambda_0,1]$. This also proves $\sigma\ge c s/\sqrt m$, so $B_*/\sigma\to0$ and the independent-array CLT applies to $S$.

For $A=A_i(\tau)$ we need the bounds

$$
|1-A|\le Cw X,\quad
\operatorname{Var}_{\mathbb C}(A)\le Cw^2\mathbb E X^2,\qquad
q(\tau)=\mathbb E|A|^2\le\exp[-c w\mu/(1+w B_*)].
$$

Here complex variance is mean squared modulus after centering. The first bound follows by Taylor expansion through the linear term, which averages to zero. Its second derivative has modulus bounded by $Cw$ for $|y|<1/2$. This gives the second bound. For the last one the affinity already supplies $1-|A|^2\ge cX$. Subtracting $|A|^2$ from the squared affinity also gives a positive weighted sum of $1-\cos(\tau\log[(1+y_a)/(1+y_b)])$ with weights bounded below. For a fixed pair of distinct outcomes the function

$$
g(U)=R^{-1}\log[(1+R b_a)/(1+R b_b)]
$$

extends smoothly to $R=0$ and is nonconstant, uniformly over the compact parameter family for small $R$. At zero it is the pairing of $UHU^\dagger$ with a nonzero traceless diagonal observable by invertibility of the population map. Nonconstancy follows from the span of the conjugation orbit. A chart with a nonvanishing directional derivative and a smooth nonnegative bump in it exists around each parameter choice, and a finite subcover makes the derivative bound and bump mass uniform. For $|\tau R|$ large, integration by parts on this bump makes its cosine integral $O(1/|\tau R|)$. For intermediate nonzero arguments compactness and nonconstancy on a connected group give a positive minimum of the mean of $1-\cos$. Near zero use its quadratic bound and the positive uniform second moment of $g$. This gives a conditional lower bound $c\min(1,\tau^2 R^2)$. Combining with the affinity estimate, averaging and using $X\le C R^2$ and $X\le B_*$ proves the last inequality.

## 5. From the kernel to the CLT

Put $\tau=u/\sqrt s$, $b=s/4+u^2=sw$, and $\alpha=\mathbb E A$. The Fourier measure becomes $\sqrt s\,du/(2\pi b)$. For each bounded $u$, Taylor expansion gives

$$
A=1-wX/2+O\big(w X\sqrt{w B_*}\big).
$$

Indeed the third derivative has modulus at most $Cw^{3/2}$ on the shrinking support. Thus $\alpha^m-e^{-b/2}\to0$ and the same holds with power $m-1$. For the mean of $D$ use $(1-\alpha^m)/b$, bounded by $C\min(1,1/u^2)$. The comparison with $(1-e^{-b/2})/b$ is valid away from the single point $u=0$ and integrates by domination. The corresponding Gaussian kernel is the overlap for a log likelihood normal with mean $-s/2$ and variance $s$, hence gives $f(s)$.

Expand the centered product $\prod A_i-\alpha^m$ in orthogonal subsets of independent centered factors. Its singleton term is $\alpha^{m-1}\sum(A_i-\alpha)$. The sum of all terms of degree at least two has squared norm at most $\binom m2(\operatorname{Var}_{\mathbb C} A)^2 q^{m-2}$, by marking two centered factors. On bounded $u$, after division by $w\sigma$ its norm tends to zero since $m\operatorname{Var}_{\mathbb C} A\le C w^2\sigma^2$ and $\sigma/s\le\sqrt{B_*/s}\to0$. The centered Taylor remainder in the singleton term divided by $w\sigma$ is $O(\sqrt{w B_*})$ in $L^2$. It follows that

$$
\frac{\prod A_i-\alpha^m}{w\sigma}
+\frac{e^{-b/2}}{2}\frac{S-s}{\sigma}\longrightarrow0
\quad\text{in }L^2 .
$$

To integrate this assertion, the centered product has squared norm at most $m\operatorname{Var}_{\mathbb C} A\,q^{m-1}$. After division by $w\sigma$ this yields an integrable Gaussian majorant in $u$ on $b\le s/B_*$. Beyond that range use the undivided bound $q^{m/2}$ on its norm. The remaining integral of the normalized term is at most $C(s/\sigma)\exp(-cs/B_*)\int_{b>s/B_*}du/b=o(1)$ since $s/B_*\gg\sqrt m$. Minkowski's inequality now justifies the integrated $L^2$ limit. The minus sign in $D=1-Z$ gives coefficient $\int e^{-b/2}du/(4\pi)=e^{-s/8}/\sqrt{8\pi}$ after normalizing by $\sigma/\sqrt s$. This proves all claims.

## 6. Checks and scope

A numerical illustration from 768 independent circuits per row uses the conditional integral before taking any circuit average. The width proxy uses the empirical standard deviation of $S$.

|$\lambda$|depth|pairs|mean TV|$f(s)$|SD TV|linearized SD|
|---:|---:|---:|---:|---:|---:|---:|
|.85|5|19|.37152|.37992|.02527|.02773|
|.85|11|405|.38005|.38281|.00613|.00632|
|.93|24|397|.37965|.38281|.00616|.00636|

See [the simulation record](illustration.txt) and [checks of the transform, Haar factors and count law](check_output.txt). The width theorem concerns the stated matching. It makes no replacement of a connected mixing circuit by independent pairs. For other schedules Section 1 gives controlled distribution and tail approximants, potentially at high cost, without asserting a schedule-independent normal law. Relevant background includes [random sampling](https://arxiv.org/abs/2206.04079), [bounds on convergence](https://arxiv.org/abs/2112.00716) and [finite-depth probability statistics](https://arxiv.org/abs/2508.14975).
