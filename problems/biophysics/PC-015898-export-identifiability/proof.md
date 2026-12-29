# Separating input batches from division in sampled count spectra

Consider the stationary mean-field regulation of [Dessalles et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8891377/) including the extension posed in their [preprint](https://arxiv.org/abs/1906.07463). The object of inference must be specified. The distribution over **events** weights each type of clone by its event rate. The distribution over **incoming cells** has an additional factor of batch size. A spectrum over **detected identities** has neither weighting in general. We give identified sets, a human-data application and ways to break the ambiguity. The model is a statistical description of counts.

## 1. What the full law determines

Let the common loss rate at the homeostatic fixed point be $\mu>0$. Use its inverse as the time unit. In a stratum write $\theta=r/\mu<1$, $a_q=\alpha_q/\mu$, $\sum q a_q<\infty$ and $A_j=\sum_{q>j}a_q$. For the probability generating function $G$ of a single count, including zeros,
$$
 (1-\theta z)(\log G)'(z)=\sum_{j\ge0} A_j z^j,\quad
 G(1)=1,\qquad m=G'(1)=\frac{\sum_q q a_q}{1-\theta}.                 \tag{1}
$$
Indeed, the birth and loss terms give $(1-z)(1-\theta z)G'$, and a batch gives $a_q(z^q-1)G$. Equivalently write $b_j=\sum_{i=0}^j\theta^{j-i}A_i$. Then
$$
 G(z)=\exp\left[\sum_{j\ge0}\frac{b_j}{j+1}(z^{j+1}-1)\right].
$$
This is a compound Poisson law since $\sum b_j=m$. It solves the balance equations, hence gives the stationary distribution of the nonexplosive linear process. Immigration is a finite-rate compound Poisson process, and descendants of finite initial populations die out almost surely by the decaying first moment. This also proves uniqueness. Across $Q$ possible identities with parameter law $\pi$, impose $Q\int m\,d\pi=N_*$ and $\mu=\mu(N_*)$ throughout. Feedback is through this deterministic mean, as in the mean-field model.

For known independent cell capture $p>0$ the sampled generating function is $G(1-p+pz)$. An exact law including zeros determines $G$ by analytic uniqueness on the open disk. In practice continuing small-$p$ noisy data is highly ill-conditioned. If only positive bins are known, the probability of detection must be supplied or profiled as a nuisance variable.

For an unmixed distribution known exactly, expand $(\log G)'=\sum b_j z^j$ at zero, assuming $G(0)>0$. For each allowed $\theta$ compute
$$
 A_j=b_j-\theta b_{j-1},\qquad b_{-1}=0.                                \tag{2}
$$
Retain exactly the $\theta$ for which $A_0>0$, $A_j\ge A_{j+1}\ge0$ and $\sum A_j<\infty$, subject to the mean constraint. For finite mean model-compatible data $b$ is summable. The tests are then linear inequalities in one variable and give an interval for any interval of candidate rates. For every retained value take $a_q=A_{q-1}-A_q$. Equation (1) recovers the same law by equality near zero and normalization. This proves sharpness, including any open endpoints. In particular
$$
     \Pr_{\rm event}(q\ge2)=b_1/b_0-\theta .
$$
Known division gives all batch probabilities. The zero-immigration degenerate stratum carries no events.

**Exact ambiguity even before sampling.** A singleton model with rate $a$ and division $t<1$ has $b_j=a t^j$. A model with zero division and $a_q=a(1-t)t^{q-1}$ gives exactly the same $b_j$. Means and total event rates are unchanged. Apply this separately to every stratum, preserving the joint snapshot law for independent clones and therefore *any* subsequent cross-sectional sampling, including sampling without replacement. The second model replaces rate heterogeneity in division with heterogeneity in cluster laws. Even the mean population and the common regulated loss cannot resolve this. Restricting all batch laws a priori to support $\{1,2\}$ removes this particular infinite-tail equivalence.

## 2. Heterogeneous and incomplete data

There is a sharp finite-observation prescription. For each permitted parameter point compute $m,A_0,A_1$ and each recorded probability $s_i$ using (1) with the experimental sampling kernel. For a count bin use the corresponding coefficient after thinning. A pooling fraction conditional on detection gives a linear equation $\int(s_i-f_i s_{\rm det})d\pi=0$. For intervals replace equality by the two linear inequalities. For fractions weighted by sampled cells replace $s_i$ by $i s_i$ and $s_{\rm det}$ by $pm$. Include a detection bin where totals are available.

For $d$ raw probabilities take the ordinary convex hull of the vectors
$$
             (s_1,\ldots,s_d,m,A_0,A_1).
$$
Intersect with the data and mean constraints, retaining $\bar A_0>0$. The exact event-fraction limits are the infimum and supremum of $\bar A_1/\bar A_0$ on that slice. Linear feasibility at a proposed ratio uses just one more equality. Every feasible vector has a witness with at most $d+4$ strata. Indeed the expectation lies in the convex hull, even if it is not closed. In the relative interior of its closure this follows by approximating a surrounding simplex. On a supporting hyperplane equality of the supporting functional forces concentration on that hyperplane, reducing dimension. Then use Carathéodory. Conversely each finite mixture realizes the indicated expectations in the random-effects model. For fixed equal-weight identities one can instead impose integer multiplicities summing to $Q$. Profile unknown $Q,p,\mu$ outside this hull, maintaining the same nuisance values across strata. These are limits for compatible expected summaries. Sampling uncertainty can be included by enlarging the constraint region.

One simple screening test is independent of that optimization. Singleton immigration gives a Poisson or gamma-mixed Poisson law by integrating (1), hence a mixed Poisson count even after heterogeneity and binomial thinning. Thus expected sampled clone counts obey
$$
       (k! c_k)^2\le (k-1)!c_{k-1} (k+1)!c_{k+1}
$$
by Cauchy–Schwarz on the Poisson mixing measure weighted by $e^{-\lambda}$. A significant violation excludes all singleton models under these assumptions. Passing is inconclusive. For example, pure paired immigration without division has $G=\exp[a(z-1)+a(z^2-1)/2]$. It is not mixed Poisson: continuation of $G(1-s)$ eventually grows above 1 on $s>0$, impossible for a Laplace transform. Thinning replaces $s$ by $ps$, preserving this distinction for exact laws.

## 3. Application to three human subsamples

[De Greef et al., experiment 2, Fig. 2A](https://elifesciences.org/articles/49900) report 5,744 TCRβ identities detected in more than one of three subsamples, 0.61% of the detected identities before the memory exclusion. We use these two aggregate summaries, treating the displayed fraction as the target **ratio of expected counts** at its printed precision. We do not equate molecule multiplicities with cell counts. Assume each cell is captured in one of the three samples with probability $p/3$ each or missed, independently. Within-sample duplicates of a captured cell do not change incidence. The equal-capture model is a sensitivity analysis. Actual efficiencies, contamination and unequal splits are additional uncertainties.

Let $F(x)=1-\int G(1-x)d\pi$. The detected fraction is $F(p)$ and the fraction in multiple samples is
$$
                 3F(2p/3)-2F(p).                                           \tag{3}
$$
Indeed the single-sample-only probability for one designated sample is $F(p)-F(2p/3)$. Use the scenario $Q=10^{12}, N_*=10^{11}, m=0.1$, with $p$ unknown. These are modeling choices, not independent measurements of the donor. Set $D=5744/(.0061 Q)$.

**Every** fraction $\beta\in[0,1]$ of paired events is compatible with $F(p)=D$ and (3) equal to $.0061D$, even restricting batches to one or two. Give half the identities division ratio $1/2$, the rest $t\in[1/2,.9999]$. In each set $a_1=(1-\beta)a$, $a_2=\beta a$ with $a=m(1-\theta)/(1+\beta)$. Thus the mean is exactly $m$ in both groups, with the same homeostatic target. The event fraction is also $\beta$ after pooling. No physiological bound on the near-critical division ratio is inferred or assumed.

Here is a uniform proof. For a stratum write $d=\theta/(1-\theta)$, $b=\beta/(1+\beta)$. Then
$$
 -\log G(1-x)=m\int_0^x\frac{1-bu}{1+du}du
 =m\left[(1+b/d)\frac{\log(1+dx)}d-\frac{b x}d\right].
$$
For $0\le x\le P=2\times10^{-5}$ the detection probability differs from $m\log(1+dx)/d$ by at most $m x^2$ (integrand correction at most $mx^2/4$, exponential correction at most $(mx)^2/2$). It is at most $mx$ and at $P$ exceeds $D$, using $dP<.2$ and $\log(1+y)\ge y/(1+y)$. Thus the unique $p\in[D/m,P]$ solving the detection equation is continuous in $t$.

For the log approximation the multiple probability in a stratum is
$$
 \frac m d[3\log(1+2y/3)-2\log(1+y)],\quad y=dp .
$$
The bracket has derivative $2y/[3(1+2y/3)(1+y)]$, so it lies between $y^2/(3\cdot1.2^2)$ and $y^2/3$. The probability error is at most $4mp^2$. At $t=1/2$ the pooled ratio is at most $(4+1/3)mP^2/D<.0061$. At $t=.9999$ keep only the fast stratum and use $D\le mp$. The ratio is at least
$$
          \tfrac12\left[9999(D/m)/(3\cdot1.2^2)-4P\right]>.0061.
$$
Continuity proves the full interval. The accompanying program verifies the margins and reports representative fits. This statement concerns those two summaries only. It does not claim that every fit reproduces every bin in the original study.

## 4. How to distinguish the mechanisms

Additional cross-sectional depths cannot separate the identical full laws in Section 1. One sufficient source of information is temporal covariance in homogeneous strata. At lag $s$ the conditional mean is $m+(K_0-m)e^{-(\mu-r)s}$ by the linear drift. For stationary counts with finite nonzero variance, independent observation noise at each time and known capture fractions, the lagged covariance divided by both fractions is therefore $\operatorname{Var}(K)e^{-(\mu-r)s}$. Two positive lags determine the decay rate. With calibrated common loss, this determines $\theta$ and (2) then recovers all event fractions. Clone-specific repeated measurements or independently resolved rate strata are essential for this argument. Pooled covariance can contain between-stratum mean variance and mixtures of decays. This calculation assumes negligible sampling depletion and stationary mean-field regulation. Fluctuating common feedback requires its own temporal model.
